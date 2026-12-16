"""Exploratory 2 Mb transfer with the published common-marker masks."""

import csv
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import numpy as np
import tskit
import tsls
import known


def evaluate(job):
    growth, n, seed, tiled = job
    a = known.simulate(n, seed, "growth-dense" if growth else "constant")
    trees = {"true": a.ref}
    if growth and seed >= 201:
        folder = (
            Path("work/joint/breakpoints")
            if n == 2048
            else Path(os.environ["TRANSFER_CACHE"])
        )
        trees["inferred"] = tskit.load(folder / f"{n}-{seed}.trees")
    rows = []
    for src, ts in trees.items():
        np.testing.assert_array_equal(ts.sites_position, a.ref.sites_position)
        np.testing.assert_array_equal(ts.genotype_matrix(), a.donors)
        index = tsls.Index(ts, alleles=["0", "1"])
        if not tiled:
            alg = tsls.Diploid(index, model="conserving")
        for mask, stride, rate in [("sparse", 3, 1), ("dense", 1, 4)]:
            if seed < 200 and n == 128 and stride == 1:
                continue
            typed = np.zeros_like(a.typed)
            typed[np.flatnonzero(a.typed)[::stride]] = True
            x = ts.sites_position
            h = x * (rate * 4e-4 / n)
            rho = -np.expm1(-np.diff(h, prepend=h[0]))
            for t, pair in enumerate(a.targets):
                y = pair.sum(axis=0)
                calls = np.where(typed, y, -1)
                same = np.diff(pair[0, calls == 1]) == 0
                for name, f in [
                    ("hierarchy", 0.5),
                    ("global", 0),
                    ("conserving", None),
                ]:
                    tic = time.process_time()
                    if tiled:
                        p = tsls.diploid(
                            index,
                            calls,
                            h,
                            0.0005,
                            model="conserving" if f is None else "hierarchy",
                            local_fraction=f,
                            rank=4,
                            block_size=96,
                        )
                    elif f is None:
                        p = alg.run(calls, rho, 0.0005)
                    else:
                        p = alg.run_map(calls, x, h, 0.0005, local_fraction=f)
                    cpu = time.process_time() - tic
                    err = y[~typed] - p.dosage[~typed]
                    rows.append(
                        [
                            "growth" if growth else "constant",
                            n,
                            seed,
                            src,
                            mask,
                            t,
                            name,
                            typed.sum(),
                            len(err),
                            err @ err,
                            len(same),
                            np.count_nonzero(same != (p.same_phase >= 0.5)),
                            np.square(same - p.same_phase).sum(),
                            cpu,
                        ]
                    )
            print(job, src, mask, sum(r[-1] for r in rows), flush=True)
    return rows


if __name__ == "__main__":
    jobs = (
        list(product([True], [128, 2048], range(201, 207)))
        + list(product([False, True], [2048], range(101, 107)))
        + list(product([True], [128], range(101, 107)))
    )
    tiled = "--tiles" in sys.argv
    if tiled:
        jobs = [job for job in jobs if job[1] == 2048]
    if "--small" in sys.argv:
        jobs = [job for job in jobs if job[1] == 128]
    if "--audit" in sys.argv:
        jobs = [job for job in jobs if job[1] == 2048 and job[2] in [201, 202]]
    jobs = [(*job, tiled) for job in jobs]
    with (
        Path(sys.argv[1]).open("x") as stream,
        ProcessPoolExecutor(int(sys.argv[2])) as pool,
    ):
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            "design donors seed source mask target model typed hidden sse links switches brier cpu".split()
        )
        for batch in pool.map(evaluate, jobs):
            w.writerows(batch)
            stream.flush()
