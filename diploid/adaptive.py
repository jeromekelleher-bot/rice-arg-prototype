"""Nonnegative mixtures of oriented haploid products with local L1 budgets."""

from dataclasses import dataclass, field
import numpy as np
from general import positive


@dataclass
class Mixture:
    w: np.ndarray
    u: np.ndarray
    v: np.ndarray

    @classmethod
    def start(cls, v):
        return cls(np.ones(1), v[None, :], v[None, :])

    def move(self, apply):
        return Mixture(self.w, apply(self.u), apply(self.v))

    def observe(self, site):
        p = site.p
        q = 1 - p
        l0, l1, l2 = site.likelihood
        u, v, w = self.u, self.v, self.w
        if site.anchor:
            if np.array_equal(u, v):
                w = 2 * w
            else:
                u, v = np.vstack((u, v)), np.vstack((v, u))
                w = np.tile(w, 2)
            u = u * q
            v = v * (l1 * p)
        elif l0 == l1 == l2:
            w = w * l0
        elif l1 == 0 and (l0 == 0 or l2 == 0):
            e = p if l0 == 0 else q
            u = u * e
            v = v * e
            w = w * (l0 + l2)
        else:
            # Split on the first homolog's allele. The other allele is summed out.
            u = np.vstack((u * q, u * p))
            v = np.vstack((v * (l0 * q + l1 * p), v * (l1 * q + l2 * p)))
            w = np.tile(w, 2)
        a = u.sum(axis=1)
        b = v.sum(axis=1)
        mass = w * a * b
        z = positive(mass.sum())
        keep = mass > 0
        return Mixture(
            mass[keep] / z, u[keep] / a[keep, None], v[keep] / b[keep, None]
        ), z

    def same(self, right):
        w = self.w[:, None] * right.w
        aligned = np.sum(w * (self.u @ right.u.T) * (self.v @ right.v.T))
        crossed = np.sum(w * (self.u @ right.v.T) * (self.v @ right.u.T))
        return aligned / positive(aligned + crossed)

    def posterior(self, right, site):
        # Both alignments, both alleles and every pair of components in one batch.
        a = np.vstack((self.u, self.v))
        b = np.vstack((right.u, right.v))
        alt = (a * site.p) @ b.T
        ref = (a * (1 - site.p)) @ b.T
        return contract(self.w, right.w, site.likelihood, ref, alt)

    def dense(self):
        return (self.u.T * self.w) @ self.v


def contract(left, right, likelihood, ref, alt):
    """Quadrants index (u,u), (u,v), (v,u), (v,v) overlaps."""
    k = len(left)
    h = len(right)

    def pair(a, b):
        values = a[:k, :h] * b[k:, h:] + a[:k, h:] * b[k:, :h]
        return left @ values @ right

    mass = likelihood * np.array(
        [pair(ref, ref), pair(ref, alt) + pair(alt, ref), pair(alt, alt)]
    )
    return mass / positive(mass.sum())


@dataclass
class Reduction:
    index: int
    backward: bool
    before: int
    after: int
    bound: float
    forced: int


def merge(state, i, j):
    """Merge normalised components, dropping j and replacing i in-place on a copy."""
    w = state.w
    keep = np.arange(len(w)) != j
    total = w[i] + w[j]

    def average(rows):
        out = rows[keep]
        out[i] = (w[i] * rows[i] + w[j] * rows[j]) / total
        return out

    new = w[keep]
    new[i] = total
    return Mixture(new, average(state.u), average(state.v))


def costs(state):
    i, j = np.triu_indices(len(state.w), 1)
    w = state.w
    d = w[i] * w[j] / (w[i] + w[j])
    for rows in (state.u, state.v):
        d *= np.abs(rows[i] - rows[j]).sum(axis=1)
    return i, j, d


@dataclass
class Adaptive:
    budget: float
    cap: int | None = None
    history: list = field(default_factory=list)

    def __post_init__(self):
        if self.budget < 0 or (self.cap is not None and self.cap < 1):
            raise ValueError("Invalid merge budget or cap")

    def __call__(self, state, index, backward):
        initial = len(state.w)
        spent = 0.0
        forced = 0
        while len(state.w) > 1:
            i, j, d = costs(state)
            r = d.argmin()
            if spent + d[r] > self.budget:
                if self.cap is None or len(state.w) <= self.cap:
                    break
                forced += 1
            spent += d[r]
            state = merge(state, i[r], j[r])
        self.history.append(
            Reduction(index, backward, initial, len(state.w), spent, forced)
        )
        return state
