"""Choose rates per model and state space using independent simulation seeds."""

import argparse
import csv
import itertools
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import tskit
from an_pair_report import out, read, report
from an_pairs import Kernel, base, designs, models, proximity


def grid(model):
    for g, local in (
        [(0.25, 0), (1, 0), (4, 0)]
        if model == "global"
        else [(0.125, 0.125), (0.5, 0.5), (2, 2), (0.1, 0.9), (0.9, 0.1)]
    ):
        for mu in (0.002, 0.01, 0.04):
            yield g, local, mu


def score(job):
    design, i, params = job
    train = i < 10
    folder = base / design / str(i)
    dest = folder / ("train.csv" if train else "calibrated.csv")
    if dest.exists():
        return
    data = np.load(folder / "queries.npz")
    full = tskit.load(folder / "full.trees")
    y = data["truth"]
    if train:
        y = y[[0, 1, 12, 13]]
    with dest.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for source in ["true", "inferred"]:
            ts = tskit.load(folder / f"{source}.trees")
            solver = Kernel(ts, lambda x: x * 4e-4 / 128)
            for typed in (25, 100):
                h = np.full_like(y, -1)
                obs = data["markers"][:typed]
                h[:, obs] = y[:, obs]
                hidden = np.flatnonzero(h[0] < 0)
                probes = (
                    ()
                    if train
                    else hidden[np.linspace(0, len(hidden) - 1, 10, dtype=int)]
                )
                if not train:
                    dist = proximity(full, ts, probes, data["held"], data["donors"])
                for model, s in itertools.product(models, [0, 1]):
                    key = (source, typed, model, s)
                    for g, l, mu in grid(model) if train else [params[key]]:
                        results = [
                            solver.run(
                                batch,
                                model,
                                "global",
                                g,
                                l,
                                mu,
                                samples=bool(s),
                                sites=probes,
                            )
                            for batch in np.split(h, len(y) // 4)
                        ]
                        error = (np.vstack([r.prediction for r in results]) - y)[
                            :, hidden
                        ]
                        dosage = error[::2] + error[1::2]
                        sse = (dosage**2).sum()
                        if train:
                            w.writerow([*key, g, l, mu, sse])
                        else:
                            posterior = np.vstack([r.posterior for r in results])
                            tmrca = (posterior * dist).sum(axis=1).mean()
                            w.writerow(
                                [
                                    design,
                                    i,
                                    *key,
                                    dosage.size,
                                    sse,
                                    np.sum(error**2),
                                    tmrca,
                                ]
                            )
    dest.with_suffix(".tmp").replace(dest)
    print(design, i, flush=True)


def select():
    loss = {}
    for design, i in itertools.product(designs, range(10)):
        with (base / design / str(i) / "train.csv").open() as file:
            for src, n, m, s, g, l, mu, sse in csv.reader(file):
                key = src, int(n), m, int(s)
                rates = float(g), float(l), float(mu)
                loss.setdefault(key, {}).setdefault(rates, []).append(float(sse))
    assert len(loss) == 56 and all(
        len(v) == 30 for values in loss.values() for v in values.values()
    )
    best = {k: min(v, key=lambda x: sum(v[x])) for k, v in loss.items()}
    with (out / "simulation-settings.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["source", "typed", "model", "samples", "global", "local", "mu"])
        for k, rates in sorted(best.items()):
            w.writerow([*k, *rates])
    return best


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(score, itertools.product(designs, range(10), [None])))
        params = select()
        for d in designs:
            list(pool.map(score, [(d, i, params) for i in range(10, 40)]))
            report(d, read(d, "calibrated"), "calibrated")
