"""Compile query-independent partitions and hidden allele counts from the rice ARG."""

import argparse
import ctypes as ct
import time
from pathlib import Path

import numpy as np
import tskit

from prepare import ARM
from smooth import Sparse


def native():
    lib = ct.CDLL(str(Path(__file__).with_name("partition.so")))
    lib.partition.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 5
    lib.partition.restype = ct.c_int
    lib.counts.argtypes = [ct.c_int] * 2 + [ct.c_void_p] * 5
    lib.counts.restype = ct.c_int64
    return lib


def labels(panel):
    packed = np.packbits(panel.T, axis=1)
    width = packed.shape[1]
    keys = np.ascontiguousarray(packed).view(f"V{width}").ravel()
    return np.unique(keys, return_inverse=True)[1].astype("i4")


def partition(lib, tree, samples, states):
    post = tree.postorder()
    groups = np.empty(len(samples), dtype="u2")
    arrays = (post, tree.parent_array, samples, states, groups)
    assert all(x.dtype == np.int32 and x.flags.c_contiguous for x in arrays[:-1])
    size = lib.partition(
        len(samples),
        tree.tree_sequence.num_nodes,
        len(post),
        *(x.ctypes.data for x in arrays),
    )
    assert size > 0
    return groups


def compile_panel(dest, markers, typed, positions, carrier, width, flank, ts=None):
    lib = native()
    dest.mkdir(exist_ok=True, parents=True)
    sites = np.flatnonzero(typed)
    m, n = markers.shape
    assert n <= 65535
    assert m == len(sites)
    carrier.validate(len(typed), n)
    if ts is not None:
        tree = ts.first()
        samples = ts.samples()
        assert len(samples) == n
        assert not np.isin(ts.edges_parent, samples).any()
        np.testing.assert_array_equal(ts.sites_position, positions)
    starts = np.arange(0, m, width)
    bounds = np.r_[0, sites[starts[1:]], len(typed)]
    groups = np.empty((len(starts), n), dtype="u2")
    offsets = np.zeros(len(typed) + 1, dtype="i8")
    compressed = []
    sizes = []
    with open(dest / "counts.bin", "wb") as file:
        for j, lo in enumerate(starts):
            hi = min(lo + width, m)
            states = labels(markers[max(0, lo - flank) : hi + flank])
            if ts is not None:
                tree.seek(positions[sites[(lo + hi) // 2]])
                groups[j] = partition(lib, tree, samples, states)
            else:
                groups[j] = states
            count = int(groups[j].max()) + 1
            first = np.full(count, n)
            np.minimum.at(first, groups[j], np.arange(n))
            np.testing.assert_array_equal(states[first[groups[j]]], states)
            compressed.append(markers[lo:hi, first].copy(order="C").ravel())
            sizes.append((states.max() + 1, count))
            a, b = bounds[j : j + 2]
            off = carrier.offsets[a : b + 1]
            pairs = np.empty((off[-1] - off[0], 2), dtype="u2")
            ends = offsets[a + 1 : b + 1]
            arrays = (groups[j], off, carrier.ids, ends, pairs)
            used = lib.counts(n, b - a, *(x.ctypes.data for x in arrays))
            ends += offsets[a]
            pairs[:used].tofile(file)
    np.savez(
        dest / "panel.npz",
        width=width,
        groups=groups,
        sizes=sizes,
        offsets=offsets,
        flip=carrier.flip,
        markers=np.concatenate(compressed),
    )
    print(dest, np.mean(sizes, axis=0), offsets[-1], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("width", type=int)
    parser.add_argument("flank", type=int)
    parser.add_argument("--plain", action="store_true")
    args = parser.parse_args()
    start = time.monotonic()
    path = Path("../work/weights") / ARM
    idx = np.load(path / "index.npz")
    carrier = Sparse(
        idx["offsets"], np.memmap(path / "ids.bin", mode="r", dtype="i4"), idx["flip"]
    )
    data = np.load(args.folder / "rice.npz")
    markers = np.load(args.folder / "markers.npy", mmap_mode="r")
    method = "plain" if args.plain else "tree"
    ts = (
        None
        if args.plain
        else tskit.load(Path("../../rice-data/run/dev") / ARM / "result.trees")
    )
    dest = args.folder / f"{method}-{args.width}-{args.flank}"
    compile_panel(
        dest, markers, data["typed"], data["pos"], carrier, args.width, args.flank, ts
    )
    print("seconds", time.monotonic() - start, flush=True)
