"""Choose phased simulation settings on training seeds and evaluate independent pairs."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np
from an_beagle import base, densities, load, native, out, prepare, score, stock, train
from an_pairs import designs


def select():
    values = {}
    for design, i, method in product(designs, range(10), ("beagle", "native")):
        with (base / design / str(i) / (method + "-settings.csv")).open() as file:
            for n, src, s, calls, sse in csv.reader(file):
                values.setdefault((int(n), src), {}).setdefault(
                    tuple(json.loads(s)), []
                ).append((int(calls), float(sse)))
    assert len(values) == 6
    best = {}
    with (out / "beagle-training.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["typed", "source", "setting", "calls", "rmse", "selected"])
        for key, grid in sorted(values.items()):
            assert all(len(v) == 30 for v in grid.values())
            totals = {s: np.sum(v, axis=0) for s, v in grid.items()}
            for label in ["tree_nodes", "conserving"]:
                if key[1] != "beagle":
                    best[(*key, label)] = min(
                        (s for s in grid if s[0] == label), key=lambda s: totals[s][1]
                    )
            best[key] = min(grid, key=lambda s: totals[s][1])
            for s, (n, loss) in totals.items():
                w.writerow(
                    [
                        *key,
                        json.dumps(s),
                        int(n),
                        np.sqrt(loss / n),
                        int(s == best[key]),
                    ]
                )
    print("selected", best, flush=True)
    return best


def evaluate(job):
    design, i, best = job
    a = load(design, i)
    path = a.directory / "comparison.csv"
    if path.exists():
        return
    prepare(a)
    with path.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for n in densities:
            for label, s in [
                ("beagle", best[n, "beagle"]),
                ("default", ("default",)),
                ("generating_ne", ("ne", 10000)),
            ]:
                w.writerow([n, label, *score(a, n, stock(a, n, s))])
            for src in a.trees:
                chosen = {src: best[n, src], src + "_frozen": best[n, "true"]}
                for model in ["tree_nodes", "conserving"]:
                    chosen[src + "_" + model] = best[n, src, model]
                scores = {
                    s: score(a, n, p)
                    for s, p in native(a, n, src, sorted(set(chosen.values())))
                }
                for label, s in chosen.items():
                    w.writerow([n, label, *scores[s]])
    path.with_suffix(".tmp").replace(path)
    print("evaluate", design, i, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(
            pool.map(
                lambda job: train(*job),
                product(designs, range(10), ("beagle", "native")),
            )
        )
        best = select()
        list(pool.map(evaluate, product(designs, range(10, 40), [best])))
