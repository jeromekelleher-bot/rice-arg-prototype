"""Extract target-specific marginal trees using only unphased typed genotypes."""

import ctypes as ct
import sys
import time
from pathlib import Path
import numpy as np
import tskit

base = Path("../rice-data/run/dev")
root = Path("work/inheritance")
weights = Path("work/weights")
arms = ["chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30"]


def choose(lib, arm, typed, y):
    idx = np.load(weights / arm / "index.npz")
    flip = idx["flip"]
    offsets = idx["offsets"]
    n = int(idx["n"])
    ids = np.memmap(weights / arm / "ids.bin", mode="r", dtype=np.int32)
    sites = np.flatnonzero(typed)
    starts = np.unique(np.r_[np.arange(0, len(sites) - 64, 32), len(sites) - 64])
    centers = sites[starts + 32]
    windows = np.clip(
        np.searchsorted(centers, np.arange(len(typed))) - 1, 0, len(starts) - 2
    ).astype("i4")
    selected = np.empty((len(starts), len(y), lib.donor_count()), dtype="i4")
    one = selected.shape[:2]
    h = np.zeros(one, dtype="u8")
    a = np.zeros(one, dtype="u8")
    panel = np.zeros((len(starts), n), dtype="u8")
    for w, start in enumerate(starts):
        for k, j in enumerate(sites[start : start + 64]):
            bit = np.uint64(1 << k)
            if flip[j]:
                panel[w] |= bit
            panel[w, ids[offsets[j] : offsets[j + 1]]] ^= bit
            h[w, y[:, j] == 1] |= bit
            a[w, y[:, j] == 2] |= bit
    lib.choose.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 4
    lib.choose.restype = None
    lib.choose(
        n, len(y), len(starts), *[x.ctypes.data for x in [panel, h, a, selected]]
    )
    assert selected.min() >= 0 and selected.max() < n
    return np.concatenate([selected[:-1], selected[1:]], axis=2), windows


def project(lib, folder, ts, selected, windows, alleles):
    assert selected.shape[2] == 2 * lib.donor_count() and selected.shape[1] < 64
    assert np.array_equal(ts.samples(), np.arange(ts.num_samples))
    assert np.all(ts.edges_parent >= ts.num_samples)
    assert np.all(ts.nodes_time[ts.samples()] == 0)
    anc = ts.sites_ancestral_state
    mut = ts.mutations_derived_state
    assert np.all((anc == alleles[:, 0]) | (anc == alleles[:, 1]))
    assert np.all(
        (mut == alleles[ts.mutations_site, 0]) | (mut == alleles[ts.mutations_site, 1])
    )
    ancestral = (anc == alleles[:, 1]).astype("i1")
    derived = (mut == alleles[ts.mutations_site, 1]).astype("i1")
    arrays = [
        selected,
        windows,
        ts.sites_position,
        ts.edges_left,
        ts.edges_right,
        ts.edges_parent,
        ts.edges_child,
        ts.indexes_edge_insertion_order,
        ts.indexes_edge_removal_order,
        ts.mutations_site,
        ts.mutations_node,
        derived,
    ]
    for arr, dtype in zip(
        arrays, ["i4"] * 2 + ["f8"] * 3 + ["i4"] * 6 + ["i1"], strict=True
    ):
        assert arr.flags.c_contiguous and arr.dtype == dtype
    np.savez(folder / "tree.npz", times=ts.nodes_time, ancestral=ancestral)
    lib.project.argtypes = [ct.c_char_p] + [ct.c_int] * 5 + [ct.c_void_p] * len(arrays)
    ret = lib.project(
        str(folder).encode(),
        ts.num_nodes,
        selected.shape[1],
        ts.num_sites,
        ts.num_edges,
        ts.num_mutations,
        *[x.ctypes.data for x in arrays],
    )
    if ret != 0:
        raise OSError("panel projection failed")


def prepare(arm, directory=root, limit=None):
    start = time.monotonic()
    folder = directory / arm
    folder.mkdir(exist_ok=True)
    lib = ct.CDLL(str(directory / "panel.so"))
    data = np.load(weights / (arm + ".npz"))
    typed = data["typed"]
    calls = data["queries"].sum(axis=1, dtype="i1")
    assert np.all(calls[:, ~typed] == -2)
    selected, windows = choose(lib, arm, typed, calls[:limit])
    np.savez(folder / "selection.npz", selected=selected, windows=windows)
    print(arm, "selection", time.monotonic() - start, flush=True)
    ts = tskit.load(base / arm / "result.trees")
    np.testing.assert_array_equal(ts.sites_position, data["pos"])
    project(lib, folder, ts, selected, windows, data["alleles"])
    print(arm, "projection", time.monotonic() - start, flush=True)


if __name__ == "__main__":
    for arm in sys.argv[1:] or arms:
        prepare(arm)
