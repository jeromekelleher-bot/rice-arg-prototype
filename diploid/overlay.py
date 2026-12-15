"""Operations on a common refinement of nearest-labelled-ancestor vectors."""

import ctypes as ct
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from adaptive import Mixture, contract


def library():
    lib = ct.CDLL(str(Path(__file__).with_name("forest.so")))
    ptr = ct.c_void_p
    size = ct.c_int
    lib.create_forest.argtypes = [size]
    lib.create_forest.restype = ptr
    lib.destroy_forest.argtypes = [ptr]
    lib.destroy_forest.restype = None
    lib.advance_forest.argtypes = [ptr, ct.c_double, size] + [ptr] * 6
    lib.advance_forest.restype = size
    lib.overlay.argtypes = [ptr, size] + [ptr] * 5
    lib.overlay.restype = size
    lib.inherit.argtypes = [size, size, ptr, ptr, ptr]
    lib.inherit.restype = None
    return lib


@dataclass
class Vector:
    nodes: np.ndarray
    values: np.ndarray
    default: float = 0.0


@dataclass
class Frame:
    nodes: np.ndarray
    above: np.ndarray
    mass: np.ndarray
    rows: np.ndarray

    def compress(self, values, default=0.0):
        """Remove redundant changes, preserving root defaults."""
        parent = np.where(self.above < 0, default, values[self.above])
        keep = values != parent
        return Vector(self.nodes[keep], values[keep], default)

    def combine(self, weights):
        return self.compress(weights @ self.rows)

    def product(self, i, j):
        return self.compress(self.rows[i] * self.rows[j])

    def sums(self):
        return self.rows @ self.mass

    def normalise(self):
        z = self.sums()
        return self.rows / z[:, None], z

    def dot(self, i, j):
        return (self.rows[i] * self.rows[j]) @ self.mass

    def l1(self, i, j):
        return abs(self.rows[i] - self.rows[j]) @ self.mass

    def subtree(self, i, root):
        # The requested root must be marked in this frame.
        j = int(np.flatnonzero(self.nodes == root)[0])
        total = 0.0
        for k, m in enumerate(self.mass):
            p = k
            while p >= 0 and p != j:
                p = self.above[p]
            if p == j:
                total += m * self.rows[i, k]
        return total

    def mixture(self, w):
        k = len(w)
        return Mixture(w, self.rows[:k] * self.mass, self.rows[k : 2 * k] * self.mass)

    def posterior(self, left, right):
        """Rows contain left U,V, right U,V, then ALT probabilities."""
        start = 2 * len(left)
        a = self.rows[:start]
        b = self.rows[start:-1]
        p = self.rows[-1]
        alt = (a * (p * self.mass)) @ b.T
        ref = (a * ((1 - p) * self.mass)) @ b.T
        return contract(left, right, np.ones(3), ref, alt)


class Forest:
    def __init__(self, ts):
        self.lib = library()
        self.ts = ts
        self.ptr = self.lib.create_forest(ts.num_nodes)
        self.edges = (
            ts.edges_left,
            ts.edges_right,
            ts.edges_parent,
            ts.edges_child,
            ts.indexes_edge_insertion_order,
            ts.indexes_edge_removal_order,
        )
        self.position = -1

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.lib.destroy_forest(self.ptr)
        self.ptr = None

    def advance(self, x):
        if x < self.position:
            raise ValueError("Forest sweep requires increasing positions")
        self.roots = self.lib.advance_forest(
            self.ptr, x, self.ts.num_edges, *(a.ctypes.data for a in self.edges)
        )
        self.position = x

    def frame(self, vectors):
        marks = np.ascontiguousarray(
            np.concatenate([v.nodes for v in vectors]), dtype="i4"
        )
        assert marks.ndim == 1
        if len(marks):
            assert marks.min() >= 0 and marks.max() < self.ts.num_nodes
        arrays = np.empty((3, len(marks) + self.roots), dtype="i4")
        mapping = np.empty_like(marks)
        k = self.lib.overlay(
            self.ptr,
            len(marks),
            marks.ctypes.data,
            *(v.ctypes.data for v in arrays),
            mapping.ctypes.data,
        )
        nodes, above, mass = arrays[:, :k]
        values = np.full((len(vectors), k), -1.0)
        defaults = np.array([v.default for v in vectors], dtype=float)
        start = 0
        for row, v in zip(values, vectors):
            ix = mapping[start : start + len(v.nodes)]
            # Ignore values at inactive nodes. Same-node mutations use the last allele.
            if len(ix) and ix.min() < 0:
                row[ix[ix >= 0]] = v.values[ix >= 0]
            else:
                row[ix] = v.values
            start += len(ix)
        self.lib.inherit(
            k, len(values), above.ctypes.data, values.ctypes.data, defaults.ctypes.data
        )
        return Frame(nodes, above, mass.astype(float), values)


def mutation_vector(site, alt):
    changes = {m.node: float(m.derived_state == alt) for m in site.mutations}
    return Vector(
        np.array(list(changes), dtype="i4"),
        np.array(list(changes.values())),
        float(site.ancestral_state == alt),
    )


def transfer(forest, diff, vectors):
    """Move through one edge difference with loss. New nodes start at zero.

    Call in order for every diff following the first. Refining on both
    endpoints captures changed inheritance and inactive-to-active roots.
    """
    edges = list(diff.edges_out) + list(diff.edges_in)
    endpoints = np.unique(np.array([(e.parent, e.child) for e in edges], dtype="i4"))
    probe = Vector(endpoints, np.zeros(len(endpoints)))
    before = forest.frame([*vectors, probe])
    entering = np.setdiff1d(endpoints, before.nodes)
    nodes = np.concatenate([before.nodes, entering])
    split = [
        Vector(nodes, np.r_[row, np.zeros(len(entering))]) for row in before.rows[:-1]
    ]
    forest.advance(diff.interval.left)
    after = forest.frame(split)
    return [after.compress(row) for row in after.rows]
