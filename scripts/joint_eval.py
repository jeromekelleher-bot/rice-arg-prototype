"""Paired panel scores. Model parameters fixed per density and shared across sources."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import numpy as np
from joint_beagle import panel, ab, designs, out
from joint_model import Joint
from smooth import Sparse, smooth


def score(a, n, t, dose, same):
    y = a.y[2 * t] + a.y[2 * t + 1]
    h = ab.hidden(a, n)
    truth = np.diff(a.y[2 * t, (~h) & (y == 1)]) == 0
    err = y[h] - dose[h]
    return [
        len(err),
        err @ err,
        len(truth),
        np.count_nonzero(truth != (same >= 0.5)),
        np.sum((truth - same) ** 2),
    ]


def grid(n):
    r = 1 if n == 25 else 4
    for m in ["conserving", "hierarchy", "global", "samples"]:
        for rate, mu in product([r / 2, r, r * 2], [0.0005, 0.002, 0.01]):
            frac = 0.5 if m == "hierarchy" else 0
            yield [m, rate * (1 - frac), rate * frac, mu]


def run(args):
    design, i, mode = args
    a = panel(design, i)
    path = a.directory / (mode + ".csv")
    if path.exists():
        return
    rows = []
    for src, ts in a.trees.items():
        if mode == "train" and src == "inferred":
            continue
        model = Joint(ts, lambda x: x * 4e-4 / 128, 4)
        donors = np.ascontiguousarray(ts.genotype_matrix(), dtype="i1")
        sparse = Sparse.from_panel(donors)
        for n in ab.densities:
            params = (
                list(grid(n))
                if mode == "train"
                else json.loads((out / "fit.json").read_text())[str(n)]
            )
            typed = ~ab.hidden(a, n)
            markers = donors[typed]
            for m, g, local, mu in params:
                if m == "samples" and src == "inferred":
                    continue
                for t, y in enumerate(a.y[::2] + a.y[1::2]):
                    if m == "samples":
                        p = smooth(
                            markers,
                            (a.positions - a.positions[0]) * (g * 4e-4 / 128),
                            typed,
                            y[typed],
                            mu,
                            4,
                            sparse,
                            merge=True,
                        )
                    else:
                        p = model.predict(np.where(typed, y, -1), m, g, local, mu)
                    rows.append(
                        [
                            n,
                            src,
                            m,
                            g,
                            local,
                            mu,
                            t,
                            *score(a, n, t, p.gp @ np.arange(3), p.same),
                        ]
                    )
    with path.with_suffix(".partial").open("w") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)
    path.with_suffix(".partial").replace(path)
    print(design, i, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mode")
    p.add_argument("start", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(run, product(designs, range(args.start, args.stop), [args.mode])))
