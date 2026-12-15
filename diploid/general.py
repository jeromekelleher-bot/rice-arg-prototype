"""Diploid reference with a different active state space at every event."""

import itertools
from dataclasses import dataclass

import numpy as np
from diploid_model import Result


@dataclass
class Matrix:
    """Rows are source states. T can lose mass and change dimension."""

    t: np.ndarray

    def forward(self, rows):
        return rows @ self.t

    def backward(self, rows):
        return rows @ self.t.T


@dataclass
class Site:
    p: np.ndarray
    likelihood: np.ndarray

    def __post_init__(self):
        if not np.all((0 <= self.p) & (self.p <= 1)):
            raise ValueError("Invalid ALT probability")
        if self.likelihood.shape != (3,) or not np.all(self.likelihood >= 0):
            raise ValueError("Expected three nonnegative likelihoods")

    @property
    def anchor(self):
        return self.likelihood[0] == 0 and self.likelihood[2] == 0

    def emissions(self):
        p = self.p
        q = 1 - p
        return np.array(
            [np.outer(q, q), np.outer(q, p) + np.outer(p, q), np.outer(p, p)]
        )


@dataclass
class Chain:
    initial: np.ndarray
    sites: list
    steps: list

    def __post_init__(self):
        if len(self.steps) + 1 != len(self.sites):
            raise ValueError("One transition between consecutive events is required")
        if self.initial.shape != self.sites[0].p.shape or not np.all(self.initial >= 0):
            raise ValueError("Invalid initial weights")


def positive(z):
    if not np.isfinite(z) or z <= 0:
        raise ValueError("No compatible path with positive weight")
    return z


@dataclass
class Joint:
    # First homolog has REF at the closest hard heterozygote in this direction.
    a: np.ndarray

    @classmethod
    def start(cls, v):
        return cls(np.outer(v, v))

    def move(self, apply):
        b = apply(self.a)
        return Joint(apply(b.T).T)

    def observe(self, site):
        if site.anchor:
            emission = site.likelihood[1] * np.outer(1 - site.p, site.p)
            b = (self.a + self.a.T) * emission
        else:
            b = self.a * np.einsum("i,ijk->jk", site.likelihood, site.emissions())
        z = positive(b.sum())
        return Joint(b / z), z

    def posterior(self, right, site):
        # The two possible alignments of the flanking orientation labels.
        b = self.a * (right.a + right.a.T)
        mass = site.likelihood * np.einsum("ij,kij->k", b, site.emissions())
        return mass / positive(mass.sum())

    def same(self, right):
        aligned = (self.a * right.a).sum()
        crossed = (self.a * right.a.T).sum()
        return aligned / positive(aligned + crossed)


def smooth(chain, start=Joint.start, reduce=None):
    """Use a forward filter and the adjoint likelihood recursion.

    Each move is unnormalised. The next observation absorbs its scale,
    including survival and the initial mass. The terminal likelihood is one.
    """
    state = start(chain.initial)
    log_z = 0.0
    before = []
    for i, site in enumerate(chain.sites):
        if i:
            state = state.move(chain.steps[i - 1].forward)
        before.append(state)
        state, z = state.observe(site)
        log_z += np.log(z)
        if reduce is not None:
            state = reduce(state, i, False)
    right = start(np.ones_like(chain.sites[-1].p))
    gp = np.empty((len(before), 3))
    same = []
    seen = False
    for i in reversed(range(len(before))):
        site = chain.sites[i]
        left = before[i]
        gp[i] = left.posterior(right, site)
        if site.anchor:
            if seen:
                oriented, _ = left.observe(site)
                same.append(oriented.same(right))
            seen = True
        if i:
            right, _ = right.observe(site)
            if reduce is not None:
                right = reduce(right, i, True)
            right = right.move(chain.steps[i - 1].backward)
    return Result(log_z, gp, np.array(same[::-1]))


def enumerate_paths(chain):
    """Independent tiny oracle over labelled donor paths and emitted alleles."""
    m = len(chain.sites)
    het = [i for i, s in enumerate(chain.sites) if s.anchor]
    gp = np.zeros((m, 3))
    same = np.zeros(max(0, len(het) - 1))
    total = 0.0
    paths = []
    for path in itertools.product(*(range(len(s.p)) for s in chain.sites)):
        w = chain.initial[path[0]]
        for j, step in enumerate(chain.steps):
            w *= step.t[path[j], path[j + 1]]
        if w > 0:
            paths.append((path, w))
    for (a, wa), (b, wb) in itertools.product(paths, repeat=2):
        weights = []
        for i, s in enumerate(chain.sites):
            p = s.p[a[i]]
            q = s.p[b[i]]
            weights.append(
                np.array([(1 - p) * (1 - q), (1 - p) * q, p * (1 - q), p * q])
                * s.likelihood[[0, 1, 1, 2]]
            )
        # Sum over the four labelled allele pairs separately at each event.
        norms = np.sum(weights, axis=1)
        w = wa * wb * norms.prod()
        if w > 0:
            total += w
            pairs = np.array(weights) / norms[:, None]
            gp[:, 0] += w * pairs[:, 0]
            gp[:, 1] += w * (pairs[:, 1] + pairs[:, 2])
            gp[:, 2] += w * pairs[:, 3]
            for j, (u, v) in enumerate(itertools.pairwise(het)):
                same[j] += w * (pairs[u, 1:3] @ pairs[v, 1:3])
    return Result(np.log(positive(total)), gp / total, same / total)
