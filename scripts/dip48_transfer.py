"""Matched 2 Mb transfer tests and independent growth and constant controls."""

import csv
import hashlib
import sys
import time
from itertools import product
from pathlib import Path

import known
import numpy as np
import tskit
import tsls


def evaluate(n, growth, seed):
    a = known.simulate(n, seed, "growth-dense" if growth else "constant")
    trees = {"true": a.ref}
    if seed == 201:
        folder = Path("work/dip48" if n == 128 else "work/joint/breakpoints")
        trees["inferred"] = tskit.load(folder / f"{n}-{seed}.trees")
    for src, ts in trees.items():
        np.testing.assert_array_equal(ts.sites_position, a.ref.sites_position)
        np.testing.assert_array_equal(ts.genotype_matrix(), a.donors)
        tree = hashlib.sha256()
        for x in [
            ts.nodes_time,
            ts.edges_left,
            ts.edges_right,
            ts.edges_child,
            ts.edges_parent,
            ts.sites_position,
            ts.mutations_site,
            ts.mutations_node,
        ]:
            tree.update(x.tobytes())
        alg = tsls.Diploid(tsls.Index(ts, alleles=["0", "1"]), model="conserving")
        for mask, stride, rate in [("sparse", 3, 1), ("dense", 1, 4)]:
            typed = np.zeros_like(a.typed)
            typed[np.flatnonzero(a.typed)[::stride]] = True
            h = ts.sites_position * (rate * 4e-4 / n)
            rho = -np.expm1(-np.diff(h, prepend=h[0]))
            for t, pair in enumerate(a.targets):
                y = pair.sum(axis=0)
                calls = np.where(typed, y, -1)
                start = time.process_time()
                p = alg.run(calls, rho, 0.0005, rank=4)
                elapsed = time.process_time() - start
                r = known.score(pair, typed, p.dosage, p.same_phase)
                yield [
                    n,
                    growth,
                    seed,
                    src,
                    tree.hexdigest(),
                    mask,
                    t,
                    typed.sum(),
                    (~typed).sum(),
                    np.square(y[~typed] - p.dosage[~typed]).sum(),
                    r["links"],
                    r["switches"],
                    elapsed,
                ]


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        [
            "n",
            "growth",
            "seed",
            "source",
            "tree",
            "mask",
            "target",
            "typed",
            "hidden",
            "sse",
            "links",
            "switches",
            "cpu",
        ]
    )
    for n, (growth, seed) in product(
        [128, 2048], [(True, 201), (True, 7801), (False, 7802)]
    ):
        w.writerows(evaluate(n, growth, seed))
        sys.stdout.flush()
