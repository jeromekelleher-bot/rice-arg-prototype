"""Prototype a tsinfer final sample group matcher on the pilot checkpoint."""

import ctypes
from dataclasses import dataclass

import numpy as np
import tskit
from path_groups import cache
from weights_inputs import base

folder = base / "tuning/a2"
libpath = cache / "path.so"
integer = ctypes.c_int
ptr = ctypes.c_void_p
cap = 128


def checkpoint():
    return tskit.load(folder / "ancestors/matched.trees")


def allele_table(ts):
    np.testing.assert_array_equal(ts.mutations_site, np.arange(ts.num_sites))
    return [[s.ancestral_state, s.mutations[0].derived_state] for s in ts.sites()]


def prepare(ts, k, folder):
    """The pilot has a single mutation per inference site and one root (0)."""
    assert ts.num_nodes < 2**22 and 1 <= k <= 512
    assert np.isin(ts.breakpoints(as_array=True)[1:-1], ts.sites_position).all()
    np.testing.assert_array_equal(ts.mutations_site, np.arange(ts.num_sites))
    fn = ctypes.CDLL(str(libpath)).pack
    fn.argtypes = [integer] * 3 + [ptr] * 6
    last = np.full(ts.num_nodes, -2, dtype="i4")
    rank = np.empty_like(last)
    sizes = np.empty_like(last)
    offsets = np.empty(ts.num_sites, dtype="i8")
    counts = np.empty(ts.num_sites, dtype="i4")
    groups = np.empty_like(counts)
    left = np.empty_like(counts)
    right = np.empty_like(counts)
    mut = ts.mutations_node
    positions = ts.sites_position
    total = 0
    start = 0
    with (folder / "order.tmp").open("wb") as f:
        for j, t in enumerate(ts.trees()):
            end = np.searchsorted(positions, t.interval.right)
            if start == end:
                continue
            order = t.preorder(0)
            assert order.dtype == np.int32 and len(order) == t.num_edges + 1
            packed = np.empty(len(order), dtype="u4")
            arrays = [order, t.parent_array, last, rank, sizes, packed]
            ng = fn(j, len(order), k, *(a.ctypes.data for a in arrays))
            assert ng > 0
            packed.tofile(f)
            sl = slice(start, end)
            assert np.all(last[mut[sl]] == j)
            left[sl] = rank[mut[sl]]
            right[sl] = left[sl] + sizes[mut[sl]]
            offsets[sl] = total
            counts[sl] = len(order)
            groups[sl] = ng
            total += len(order)
            start = end
    assert start == ts.num_sites
    (folder / "order.tmp").replace(folder / "order.bin")
    np.savez(
        folder / "index.npz",
        n=ts.num_nodes,
        k=k,
        offset=offsets,
        count=counts,
        left=left,
        right=right,
        pos=positions,
        groups=groups,
    )
    print(total, counts.mean(), groups.mean(), flush=True)


@dataclass
class Path:
    parent: np.ndarray
    score: float
    links: int


class Index:
    def __init__(self, folder=cache):
        data = np.load(folder / "index.npz")
        self.rows = np.memmap(folder / "order.bin", mode="r", dtype="u4")
        self.n = int(data["n"])
        self.k = int(data["k"])
        self.pos = data["pos"]
        self.offset = data["offset"]
        self.count = data["count"]
        self.left = data["left"]
        self.right = data["right"]
        assert self.offset[-1] + self.count[-1] == len(self.rows)

    def decode(self, q, r, g, l, mu):
        assert q.shape == r.shape == self.pos.shape
        assert np.isin(q, [-1, 0, 1]).all() and np.all((r >= 0) & (r < 1))
        assert g > 0 and l >= 0 and 0 < mu < 1
        q = np.ascontiguousarray(q, dtype="i1")
        r = np.ascontiguousarray(r, dtype="f8")
        path = np.empty(len(q), dtype="i4")
        cost = ctypes.c_double()
        links = integer()
        fn = ctypes.CDLL(str(libpath)).ancestor_viterbi
        fn.argtypes = [integer] * 3 + [ptr] * 7 + [ctypes.c_double] * 3 + [ptr] * 3
        arrays = [self.rows, self.offset, self.count, self.left, self.right, q, r]
        status = fn(
            self.n,
            len(q),
            self.k,
            *(a.ctypes.data for a in arrays),
            g,
            l,
            mu,
            path.ctypes.data,
            ctypes.byref(cost),
            ctypes.byref(links),
        )
        if status:
            raise RuntimeError(f"Viterbi failed {status}")
        return Path(path, cost.value, links.value)


if __name__ == "__main__":
    prepare(checkpoint(), cap, cache)
