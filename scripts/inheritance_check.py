"""Cross-check projected donor alleles against the full carrier index."""

import numpy as np
import tskit
from inheritance_panel import arms, root, weights
from inheritance_rice import subtree


def check(arm, target):
    folder = root / arm
    src = np.load(weights / (arm + ".npz"))
    typed = src["typed"]
    raw = np.load(folder / "tree.npz")
    anc = raw["ancestral"]
    s = np.load(folder / "selection.npz")
    selected = s["selected"]
    windows = s["windows"]
    ts, j, ids = subtree(folder, target, raw["times"], anc, typed)
    idx = np.load(weights / arm / "index.npz")
    offsets = idx["offsets"]
    flip = idx["flip"]
    donors = np.memmap(weights / arm / "ids.bin", mode="r", dtype=np.int32)
    variant = tskit.Variant(ts, alleles=("0", "1"), isolated_as_missing=False)
    n = 0
    samples = ids[ts.samples()]
    for k in np.unique(np.r_[j[::113], np.arange(0, len(anc), 257)]):
        u = np.unique(selected[windows[k], target])
        expected = np.isin(u, donors[offsets[k] : offsets[k + 1]]) ^ bool(flip[k])
        a = np.searchsorted(j, k)
        if a < len(j) and j[a] == k:
            variant.decode(a)
            observed = variant.genotypes[np.searchsorted(samples, u)]
        else:
            observed = np.full(len(u), anc[k])
        np.testing.assert_array_equal(observed, expected, err_msg=f"{arm} {k}")
        n += len(u)
    print(arm, target, n, flush=True)


if __name__ == "__main__":
    for arm in arms:
        check(arm, 0)
