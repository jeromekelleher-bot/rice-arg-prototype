"""Compare native builds in separate processes on the same rice inputs."""

import argparse
import time
from pathlib import Path
import numpy as np
import tsls
import an_data


def benchmark(name, size, rank, mode):
    a = an_data.load(name, size)
    idx = tsls.Index(a.ts, alleles=a.alleles)
    calls = np.where(a.typed, a.truth[[3, 5]], -1)
    args = (3 * a.hazard, 0.04)
    opts = dict(positions=a.bp, rank=rank, block_size=96)
    start = time.process_time()
    if mode != "after":
        results = [tsls.diploid(idx, y, *args, **opts) for y in calls]
    else:
        results = tsls.diploid(idx, calls, *args, **opts)
    elapsed = time.process_time() - start
    base = Path("work/joint") / f"baseline-{name}-{size}-{rank}.npy"
    values = np.concatenate(
        [
            np.r_[p.genotype_probabilities.ravel(), p.same_phase, p.log_likelihood]
            for p in results
        ]
    )
    if mode == "before":
        np.save(base, values)
    diff = np.max(abs(values - np.load(base)))
    assert diff < 1e-8
    print(name, size, rank, mode, elapsed, diff, sep=",", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["before", "single", "after"])
    args = parser.parse_args()
    for name in ["pilot", "distal"]:
        for rank in [2, 4]:
            benchmark(name, 10000, rank, args.mode)
