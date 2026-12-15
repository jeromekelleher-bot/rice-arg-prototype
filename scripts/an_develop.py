"""Successive calibration followed by frozen validation on phased rice."""

import argparse
import csv
import json
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import astuple, dataclass, replace

import numpy as np
from an_data import cache, dev, load, out
from an_kernel import Kernel, models
from an_screen_report import collect


@dataclass(frozen=True, order=True)
class Setting:
    model: str
    g: float
    local: float
    mu: float
    policy: str = "global"

    @property
    def key(self):
        return f"{self.model}-{self.g:g}-{self.local:g}-{self.mu:g}-{self.policy}"


def batches(start, stop):
    return [(i, min(i + 4, stop)) for i in range(start, stop, 4)]


def folder(name, size):
    return cache / "development" / str(size) / name


def run(name, size, candidates, start, stop, workers):
    path = folder(name, size)
    path.mkdir(parents=True, exist_ok=True)
    jobs = [
        (s, i, j, path / f"{s.key}-{i}-{j}.npz")
        for s in candidates
        for i, j in batches(start, stop)
    ]
    jobs = [j for j in jobs if not j[-1].exists()]
    if not jobs:
        return
    a = load(name, size)
    solver = Kernel(
        a.ts,
        lambda p: np.interp(p, a.bp, a.hazard),
        a.alleles,
        "work/allnodes/tiles8.so",
        8,
        compact=True,
    )
    hidden = ~a.typed

    def score(job):
        s, i, j, dest = job
        start_time = time.thread_time()
        p = solver.run(
            a.q[2 * i : 2 * j],
            s.model,
            s.policy,
            s.g,
            s.local,
            s.mu,
            tiled=True,
            block=40,
        ).prediction
        cpu = time.thread_time() - start_time
        assert p.min() > -1e-8 and p.max() < 1 + 1e-8
        dosage = p[::2] + p[1::2]
        errors = (dosage[:, hidden] - a.truth[i:j, hidden]) ** 2
        reference = (a.beagle[i:j, hidden].astype(float) - a.truth[i:j, hidden]) ** 2
        tmp = dest.with_suffix(".tmp.npz")
        np.savez(
            tmp,
            cpu=cpu,
            n=hidden.sum(),
            sse=errors.sum(axis=1),
            beagle=reference.sum(axis=1),
            dosage=dosage.astype("f4"),
        )
        tmp.replace(dest)
        print(
            name, size, s.key, i, j, round(cpu, 2), np.sqrt(errors.mean()), flush=True
        )

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(score, jobs))


def combine(s, size, start, stop, names=dev):
    total = np.zeros((stop - start, 2))
    n = 0
    cpu = 0.0
    for name in names:
        for i, j in batches(start, stop):
            with np.load(folder(name, size) / f"{s.key}-{i}-{j}.npz") as r:
                total[i - start : j - start, 0] += r["sse"]
                total[i - start : j - start, 1] += r["beagle"]
                n += (j - i) * r["n"]
                cpu += float(r["cpu"])
    scores = np.sqrt(total.sum(axis=0) / n)
    return {
        "calls": int(n),
        "rmse": float(scores[0]),
        "beagle": float(scores[1]),
        "ratio": float(scores[0] / scores[1]),
        "cpu": round(cpu, 2),
    }, total


def stage(tag, candidates, size, start, stop, workers):
    for name in dev:
        run(name, size, candidates, start, stop, workers)
    table = []
    for s in candidates:
        stats, loss = combine(s, size, start, stop)
        if start:
            draw = np.random.default_rng(42).integers(
                len(loss), size=(10000, len(loss))
            )
            totals = loss[draw].sum(axis=1)
            stats["lo"], stats["hi"] = np.quantile(
                np.sqrt(totals[:, 0] / totals[:, 1]), [0.025, 0.975]
            )
        table.append((s, stats))
    table.sort(key=lambda r: r[1]["rmse"])
    with (out / f"{tag}.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["model", "g", "local", "mu", "policy", *table[0][1].keys()])
        for s, stats in table:
            w.writerow([*astuple(s), *stats.values()])
    return [s for s, _ in table]


def refine(group):
    best = Setting(*group[0][:4])
    m, g, l, mu, _ = astuple(best)
    return sorted(
        {
            best,
            Setting(m, 3, 0 if m == "global" else 1, 0.04),
            Setting(
                m, g / 3 if g <= 0.1 else g / 2, l / 3 if l <= 0.1 else l / 2, mu / 2
            ),
            Setting(m, g, l, 0.04 if mu != 0.04 else 0.08),
            Setting(m, g, l, mu, "lineage"),
            Setting(m, g, l, mu, "loss"),
        }
    )


def neighbours(s):
    # Revisit boundary policies at the better ten-accession rates. Include
    # a compensating global/local change and a mismatch interaction.
    options = {replace(s, policy=p) for p in ("global", "loss", "lineage")}
    options.update(
        [
            replace(s, g=s.g / 2, local=s.local * 2),
            replace(s, g=s.g * 2, local=s.local / 2),
            replace(s, local=s.local * 2, mu=s.mu / 2),
        ]
    )
    if s.local >= 10:
        options.add(replace(s, local=3 * s.local))
    return options


def main(families, tag, workers, full):
    screen = collect()
    assert set(families) <= set(screen)
    grid = [s for model in families for s in refine(screen[model])]
    ranked = stage(tag + "-refine", grid, 10000, 0, 10, workers)
    finalists = [next(s for s in ranked if s.model == m) for m in families]
    if full:
        expanded = sorted(set(grid).union(*(neighbours(s) for s in finalists)))
        ranked = stage(tag + "-neighbours", expanded, 10000, 0, 10, workers)
        finalists = [next(s for s in ranked if s.model == m) for m in families]
    trained = stage(tag + "-train", finalists, None, 0, 10, workers)
    if full:
        assert set(families) == set(models)
        validated = stage(tag + "-validation", trained, None, 10, 50, workers)
        winners = [s for s in validated if s.model != "global"][:2]
        (out / "frozen.json").write_text(
            json.dumps([astuple(s) for s in winners], indent=2) + "\n"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--early", action="store_true")
    args = parser.parse_args()
    main(
        ["global", "hierarchy", "raw_hierarchy"] if args.early else models,
        "early" if args.early else "local",
        args.workers,
        not args.early,
    )
