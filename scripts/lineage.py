"""Exact posterior for piecewise constant, nested ARG partitions."""

import ctypes
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from leaf_ls import check_index

root = Path("work/lineage")
levels = (8, 32, 128, 512, 2048)
ptr = ctypes.c_void_p
integer = ctypes.c_int
real = ctypes.c_double


@dataclass
class Schedule:
    edges: np.ndarray
    starts: np.ndarray
    rows: np.ndarray


def schedule(x, typed, boundaries=None):
    """Split at each observation and each change of partition."""
    obs = np.flatnonzero(typed)
    if boundaries is None:
        assert len(obs)
        boundaries = (x[obs[1:]] + x[obs[:-1]]) / 2
        changes = np.minimum(
            obs[1:], np.maximum(obs[:-1] + 1, np.searchsorted(x, boundaries))
        )
    else:
        changes, boundaries = boundaries
    # Stable sorting puts changes before observations at coincident positions.
    idx = np.r_[0, changes, obs, len(x)]
    coords = np.r_[x[0], boundaries, x[obs], x[-1]]
    change = np.r_[0, np.ones(len(changes), int), np.zeros(len(obs) + 1, int)]
    order = np.lexsort((coords, idx))
    edges = np.ascontiguousarray(coords[order], dtype="f8")
    starts = idx[order].astype("i4")
    rows = np.cumsum(change[order])[:-1].astype("i4")
    assert np.all(np.diff(edges) >= 0)
    return Schedule(edges, starts, rows)


def partitions(ts, positions, caps, tree=None):
    """Group samples by their highest ancestor with at most cap descendants."""
    fn = ctypes.CDLL(str(root / "kernel.so")).partition
    fn.restype = None
    fn.argtypes = [integer] * 3 + [ptr] * 3 + [integer, ptr, ptr]
    samples = ts.samples().astype("i4")
    assert 0 < len(samples) <= 65535
    caps = np.ascontiguousarray(caps, dtype="i4")
    assert len(caps) <= 5 and min(caps) > 0 and np.all(np.diff(caps) > 0)
    if tree is None:
        tree = ts.first()
    dest = np.empty((len(positions), len(caps), len(samples)), dtype="u2")
    if tree.index == 0 and np.isin(ts.edges_parent, samples).any():
        raise ValueError("This prototype requires leaf samples")
    for j, pos in enumerate(positions):
        tree.seek(pos)
        post = tree.postorder()
        assert post.dtype == np.int32 and post.flags.c_contiguous
        fn(
            len(samples),
            len(post),
            ts.num_nodes,
            samples.ctypes.data,
            post.ctypes.data,
            tree.parent_array.ctypes.data,
            len(caps),
            caps.ctypes.data,
            dest[j].ctypes.data,
        )
    return dest


@dataclass
class Panel:
    n: int
    ids: np.ndarray
    offsets: np.ndarray
    x: np.ndarray
    typed: np.ndarray
    flip: np.ndarray

    def __post_init__(self):
        check_index(self.n, self.ids, self.offsets)
        assert self.x.dtype == np.float64 and self.x.flags.c_contiguous
        assert self.x.ndim == 1 and len(self.offsets) == len(self.x) + 1
        assert self.typed.shape == self.flip.shape == self.x.shape
        assert self.typed.dtype == self.flip.dtype == bool
        assert np.all(np.diff(self.x) >= 0) and np.isfinite(self.x).all()

    def posterior(self, q, plan, groups, g, l, mu, block=96, library=None):
        fn = ctypes.CDLL(
            str(root / "kernel.so" if library is None else library)
        ).lineage
        fn.restype = None
        fn.argtypes = [integer] * 4 + [ptr] * 8 + [real] * 3 + [ptr]
        assert q.shape == self.x.shape and np.array_equal(q >= 0, self.typed)
        assert np.isin(q[self.typed], [0, 1]).all()
        assert block > 0 and min(g, l) >= 0 and 0 < mu < 1
        assert plan.starts[0] == 0 and plan.starts[-1] == len(q)
        assert len(plan.rows) + 1 == len(plan.starts) == len(plan.edges)
        assert plan.rows.dtype == plan.starts.dtype == np.int32
        assert plan.edges.dtype == np.float64 and plan.rows.min() >= 0
        assert all(a.flags.c_contiguous for a in (plan.rows, plan.starts, plan.edges))
        q = np.ascontiguousarray(np.where(self.typed, q ^ self.flip, -1), dtype="i1")
        if not l:
            groups = np.empty((1, 0, self.n), dtype="u2")
        else:
            assert groups.shape[0] > plan.rows.max() and groups.shape[2] == self.n
            assert 0 < groups.shape[1] <= 5 and groups.dtype == np.uint16
            assert groups.flags.c_contiguous
        out = np.empty_like(self.x)
        arrays = (
            self.ids,
            self.offsets,
            q,
            self.x,
            plan.edges,
            plan.starts,
            plan.rows,
            groups,
        )
        fn(
            self.n,
            len(plan.rows),
            groups.shape[1],
            block,
            *(a.ctypes.data for a in arrays),
            g,
            l,
            mu,
            out.ctypes.data,
        )
        assert out.min() > -1e-8 and out.max() < 1 + 1e-8
        out[self.flip] = 1 - out[self.flip]
        return out
