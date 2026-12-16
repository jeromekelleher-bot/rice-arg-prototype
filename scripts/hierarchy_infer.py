"""Recreate the direct tsinfer.SampleData transfer input in a private cache."""

import sys
import warnings
from pathlib import Path
import numpy as np
import tsinfer
import known


def infer(folder, n, seed):
    a = known.simulate(n, seed, "growth-dense")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        data = tsinfer.SampleData.from_tree_sequence(a.ref, use_sites_time=False)
        ts = tsinfer.infer(data, recombination_rate=1e-8)
    np.testing.assert_array_equal(ts.sites_position, a.ref.sites_position)
    np.testing.assert_array_equal(ts.genotype_matrix(), a.donors)
    ts.dump(folder / f"{n}-{seed}.trees")


if __name__ == "__main__":
    for seed in range(201, 207):
        infer(Path(sys.argv[1]), int(sys.argv[2]), seed)
