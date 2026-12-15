"""Small-panel adaptive controls with the true donor genealogy."""

from dataclasses import dataclass

import numpy as np

import general
from adaptive import Adaptive, Mixture


@dataclass
class Refresh:
    stay: float
    weights: np.ndarray

    def forward(self, x):
        return (
            self.stay * x
            + (1 - self.stay) * x.sum(axis=1, keepdims=True) * self.weights
        )

    def backward(self, y):
        return self.stay * y + (1 - self.stay) * (y @ self.weights)[:, None]


class Boundary:
    def __init__(self, old, new, weights):
        self.weights = weights
        self.n = len(old)
        _, self.src, self.dest = np.intersect1d(old, new, return_indices=True)
        self.lost = np.ones(len(old), bool)
        self.lost[self.src] = False

    def forward(self, x):
        out = x[:, self.lost].sum(axis=1, keepdims=True) * self.weights
        out[:, self.dest] += x[:, self.src]
        return out

    def backward(self, y):
        out = np.empty((len(y), self.n))
        out[:, self.lost] = (y @ self.weights)[:, None]
        out[:, self.src] = y[:, self.dest]
        return out


@dataclass
class Template:
    initial: np.ndarray
    steps: list
    alleles: list
    indices: np.ndarray
    typed: np.ndarray

    def infer(self, calls):
        likelihood = np.ones((len(self.alleles), 3))
        likelihood[self.typed] = np.eye(3)[calls]
        sites = [general.Site(p, gl) for p, gl in zip(self.alleles, likelihood)]
        chain = general.Chain(self.initial, sites, self.steps)
        policy = Adaptive(0.001, 4)

        def reduce(state, i, backward):
            if sites[i].anchor:
                return policy(state, i, backward)
            return state

        result = general.smooth(chain, Mixture.start, reduce)
        return result.gp[self.indices] @ np.arange(3), result.same


def template(panel, mode):
    n = panel.donors.shape[1]
    rate = 4 * 10000 * 1e-8 / n
    steps = []
    alleles = []
    indices = []
    old = None
    for tree in panel.ref.trees():
        nodes = (
            tree.tree_sequence.samples()
            if mode == "samples"
            else np.array(list(tree.nodes()))
        )
        weights = np.ones(len(nodes))
        if mode == "weighted":
            weights = np.array([tree.num_samples(u) for u in nodes], float)
        weights /= weights.sum()
        if old is None:
            initial = weights
        else:
            steps.append(Boundary(old, nodes, weights))
        alleles.append(np.zeros(len(nodes)))
        prev = tree.interval.left
        for site in tree.sites():
            steps.append(Refresh(np.exp(-rate * (site.position - prev)), weights))
            prev = site.position
            if mode == "samples":
                p = panel.donors[site.id].astype(float)
            else:
                derived = {m.node: int(m.derived_state) for m in site.mutations}
                state = {-1: int(site.ancestral_state)}
                for u in nodes:
                    state[u] = derived.get(u, state[tree.parent(u)])
                p = np.array([state[u] for u in nodes], float)
            if panel.typed[site.id]:
                p = 0.01 + 0.98 * p
            indices.append(len(alleles))
            alleles.append(p)
        steps.append(Refresh(np.exp(-rate * (tree.interval.right - prev)), weights))
        alleles.append(np.zeros(len(nodes)))
        old = nodes
    typed = np.zeros(len(alleles), bool)
    typed[indices] = panel.typed
    return Template(initial, steps, alleles, np.array(indices), typed)
