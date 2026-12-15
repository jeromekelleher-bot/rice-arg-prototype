"""Rebuild masked arm inputs from the validated panels."""

import time
from pathlib import Path

import numpy as np
from arm_scores import queries

base = Path("../rice-data/run/dev")
arms = ["chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30"]
root = Path("work/weights")

if __name__ == "__main__":
    root.mkdir(exist_ok=True, parents=True)
    for arm in arms:
        start = time.monotonic()
        path = root / (arm + ".npz")
        if not path.exists():
            data = queries(base, base / arm)
            np.savez(path, **data)
            print(arm, time.monotonic() - start, flush=True)
