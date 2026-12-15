"""Cache minor-allele carriers from the original validated ARG samples."""

import time

import numpy as np
import tskit
from weights_inputs import arms, base, root


def cache(arm):
    path = root / arm
    path.mkdir(exist_ok=True)
    if (path / "index.npz").exists():
        return
    ts = tskit.load(base / arm / "result.trees")
    data = np.load(root / (arm + ".npz"))
    np.testing.assert_array_equal(ts.sites_position, data["pos"])
    pairs = data["alleles"]
    offsets = np.zeros(ts.num_sites + 1, dtype="i8")
    flip = np.empty(ts.num_sites, dtype=bool)
    start = time.monotonic()
    with (path / "ids.bin").open("wb") as file:
        for i, v in enumerate(ts.variants(copy=False)):
            assert not v.has_missing_data and len(v.alleles) <= 2
            g = v.genotypes
            assert set(v.alleles) <= set(pairs[i])
            high = np.count_nonzero(g) > len(g) // 2
            flip[i] = v.alleles[int(high)] == pairs[i, 1]
            ids = np.flatnonzero(g != high).astype("i4")
            file.write(ids.tobytes())
            offsets[i + 1] = offsets[i] + len(ids)
            if i % 100000 == 0:
                print(arm, i, offsets[i + 1], time.monotonic() - start, flush=True)
    np.savez(path / "index.npz", flip=flip, offsets=offsets, n=ts.num_samples)


if __name__ == "__main__":
    for arm in arms:
        cache(arm)
