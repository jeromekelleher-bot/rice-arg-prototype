"""Generate held-out panels only after committing the design and settings."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import numpy as np
from an_pairs import designs
from an_simulate import replicate


def create(job):
    d, i = job
    dest = Path("work/joint/panels") / d / str(i)
    seed = 50000 + 1000 * designs.index(d) + i
    if i < 40:
        seed = 1000 + 100 * designs.index(d) + i
    replicate(d, seed, dest)
    a = np.load(dest / "queries.npz")
    np.testing.assert_array_equal(a["held"][1::2], a["held"][::2] + 1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--training", action="store_true")
    args = parser.parse_args()
    ids = range(40) if args.training else range(70, 100)
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(create, product(designs, ids)))
