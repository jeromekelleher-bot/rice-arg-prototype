"""Lossless within-group variation for the fixed-width phase mixture."""

from dataclasses import dataclass

import numpy as np

from diploid_model import Factors, Result, allele
from smooth import kernel

expand = kernel("expand")


@dataclass
class Affine:
    """Value for donor d in group g is scale[g] * base[d] + shift[g].

    Rows alternate between homologs. The base and group totals are shared
    until a heterozygote mixes the rows or the partition changes.
    """

    base: np.ndarray
    totals: np.ndarray
    scale: np.ndarray
    shift: np.ndarray
    w: np.ndarray
    cap: int

    @classmethod
    def begin(cls, state, group):
        base = np.stack((state.u, state.v), axis=1).reshape(-1, len(group))
        totals = np.stack([np.bincount(group, weights=row) for row in base])
        return cls(
            base,
            totals,
            np.ones_like(totals),
            np.zeros_like(totals),
            state.w,
            state.cap,
        )

    def decode(self, group):
        rows, n = self.base.shape
        out = np.empty_like(self.base)
        arrays = (group, self.base, self.scale, self.shift, out)
        expand(n, rows, self.scale.shape[1], *(a.ctypes.data for a in arrays))
        return out

    def factors(self, group):
        data = self.decode(group)
        return Factors(self.w, data[::2], data[1::2], self.cap, True)

    def advance(self, group, sizes, stay, g, p):
        if g == 1:
            dense = self.factors(group).move(stay)
            updated, z = dense.observe(g, p[group])
            return Affine.begin(updated, group), z
        e = p if g == 2 else 1 - p
        scale = self.scale * (stay * e)
        shift = (stay * self.shift + (1 - stay) / len(group)) * e
        norm = np.einsum("ij,ij->i", scale, self.totals) + shift @ sizes
        w = self.w * norm[::2] * norm[1::2]
        z = w.sum()
        return Affine(
            self.base,
            self.totals,
            scale / norm[:, None],
            shift / norm[:, None],
            w / z,
            self.cap,
        ), z


def smooth_affine(panel, x, typed, calls, error, cap, carrier):
    sites = np.flatnonzero(typed)
    m = len(sites)
    x = np.ascontiguousarray(x, dtype=float)
    assert len(calls) == m == sum(len(rows) for rows in panel.markers)
    assert len(x) == len(typed)
    stay = np.exp(-np.diff(x[sites], prepend=x[sites[0]]))
    gp = np.zeros((len(x), 3))
    gp[typed] = np.eye(3)[calls]
    fn = kernel("bridge")

    def gap(a, b, left, right, group):
        if right <= left + 1:
            return
        t = left + 1
        u = a.decode(group)
        v = b.decode(group)
        fn(
            panel.n,
            len(a.w),
            len(b.w),
            u.ctypes.data,
            v.ctypes.data,
            a.w.ctypes.data,
            b.w.ctypes.data,
            x[max(0, left)],
            x[min(len(x) - 1, right)],
            right - t,
            x[t:].ctypes.data,
            carrier.offsets[t:].ctypes.data,
            carrier.ids.ctypes.data,
            carrier.flip[t:].ctypes.data,
            gp[t:].ctypes.data,
            panel.n,
            None,
        )

    checkpoints = []
    log_z = 0.0
    uniform = Factors.start(panel.n, cap, True)
    base = uniform
    for j, rows in enumerate(panel.markers):
        group = panel.groups[j]
        sizes = panel.sizes[j]
        checkpoints.append(base)
        state = Affine.begin(base, group)
        for i, row in enumerate(rows, j * panel.width):
            state, z = state.advance(
                group, sizes, stay[i], calls[i], allele(row, error)
            )
            log_z += np.log(z)
        base = state.factors(group)
    base = uniform
    same = []
    for j in reversed(range(len(checkpoints))):
        sizes = panel.sizes[j]
        group = panel.groups[j]
        right = Affine.begin(base, group)
        state = Affine.begin(checkpoints.pop(), group)
        forward = []
        start = j * panel.width
        for i, row in enumerate(panel.markers[j], start):
            p = allele(row, error)
            state, _ = state.advance(group, sizes, stay[i], calls[i], p)
            forward.append((state, p))
        for i in reversed(range(start, start + len(forward))):
            left, p = forward.pop()
            gap(left, right, sites[i], sites[i + 1] if i + 1 < m else len(x), group)
            s = stay[i + 1] if i + 1 < m else 1.0
            if calls[i] == 1:
                mass = left.factors(group).overlap(right.factors(group).move(s))
                same.append(mass[0] / mass.sum())
            right, _ = right.advance(group, sizes, s, calls[i], p)
        base = right.factors(group)
    gap(Affine.begin(uniform, group), right, -1, sites[0], group)
    np.testing.assert_allclose(gp.sum(axis=1), 1, atol=1e-7)
    assert gp.min() > -1e-7
    return Result(log_z, gp, np.array(same[:0:-1]))
