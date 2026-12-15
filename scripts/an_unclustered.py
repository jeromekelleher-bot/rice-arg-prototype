"""Sensitivity to Beagle marker clustering in small dense panels."""

import csv
import itertools
import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from an_beagle import densities, errors, load, out, rates, score, stock
from an_pairs import base, designs


# Compare exact unclustered input to the original stock grid. Select using
# training errors only, after inspecting the first panmictic comparisons.
def calibrate(job):
    design, i = job
    a = load(design, i)
    path = a.directory / "unclustered-train.csv"
    if path.exists():
        return
    with path.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for n, g, mu in itertools.product(densities, rates, errors):
            s = ("manual", g, mu, 0)
            w.writerow([n, json.dumps(s), *score(a, n, stock(a, n, s))])
    path.with_suffix(".tmp").replace(path)
    print("train", design, i, flush=True)


def choose():
    data = {n: {} for n in densities}
    for d, i in itertools.product(designs, range(10)):
        with (base / d / str(i) / "unclustered-train.csv").open() as file:
            for n, s, calls, sse in csv.reader(file):
                data[int(n)].setdefault(tuple(json.loads(s)), []).append(
                    (int(calls), float(sse))
                )
    best = {}
    with (out / "unclustered-training.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["typed", "setting", "calls", "rmse", "selected"])
        for n, grid in data.items():
            assert all(len(results) == 30 for results in grid.values())
            totals = {s: np.sum(results, axis=0) for s, results in grid.items()}
            best[n] = min(grid, key=lambda s: totals[s][1])
            for s, (count, loss) in totals.items():
                w.writerow(
                    [
                        n,
                        json.dumps(s),
                        int(count),
                        np.sqrt(loss / count),
                        int(s == best[n]),
                    ]
                )
    print("frozen", best, flush=True)
    return best


def evaluate(job):
    d, i, best = job
    a = load(d, i)
    path = a.directory / "unclustered.csv"
    if path.exists():
        return
    with path.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for n in densities:
            s = best[n]
            for label, setting in [
                ("unclustered", s),
                ("cluster_only", ("manual", 1, 0.0005, 0)),
            ]:
                w.writerow([n, label, *score(a, n, stock(a, n, setting))])
    path.with_suffix(".tmp").replace(path)
    print("test", d, i, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(calibrate, itertools.product(designs, range(10))))
        best = choose()
        list(pool.map(evaluate, itertools.product(designs, range(10, 40), [best])))
