"""Small-tree oracle. Use explicit stochastic operators, including at topology changes."""

import itertools
from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm

models = ("global", "parent", "gnn", "grand", "hierarchy", "diffusion", "raw_hierarchy")
policies = ("global", "loss", "lineage")


def domain(tree, samples=False):
    if samples:
        return tree.tree_sequence.samples()
    return np.flatnonzero(
        (tree.parent_array[:-1] >= 0) | (tree.left_child_array[:-1] >= 0)
    )


def generator(tree, model, g, l, samples=False):
    ids = domain(tree, samples)
    n = len(ids)
    eye = np.eye(n)
    q = g * (1 / n - eye)
    if model == "global":
        return q

    def below(u):
        return np.array([tree.is_descendant(v, u) for v in ids])

    local = np.zeros_like(q)
    if model in ("parent", "gnn", "grand"):
        for i, u in enumerate(ids):
            a = tree.parent(u)
            if a < 0:
                a = u
            eligible = below(a)
            if model != "parent":
                while eligible.sum() == 1 and tree.parent(a) >= 0:
                    a = tree.parent(a)
                    eligible = below(a)
                if model == "grand":
                    v = tree.parent(a)
                    while v >= 0 and tree.num_children(v) == 1:
                        v = tree.parent(v)
                    if v >= 0:
                        eligible = below(v)
                eligible[i] = False
            if eligible.any():
                local[i] = eligible / eligible.sum() - eye[i]
    elif model.endswith("hierarchy"):
        for u in domain(tree):
            if tree.num_children(u):
                eligible = below(u)
                if eligible.any():
                    local[np.ix_(eligible, eligible)] += 1 / eligible.sum()
                    local[eligible] -= eye[eligible]
        if model == "hierarchy" and np.trace(local) < 0:
            local /= -np.trace(local) / n
    elif model == "diffusion":
        # Eliminate non-samples by harmonic extension in the sample control.
        nodes = domain(tree)
        adj = tree.parent_array[nodes, None] == nodes
        lap = adj.astype(float) + adj.T
        lap -= np.diag(lap.sum(1))
        if samples:
            a = np.searchsorted(nodes, ids)
            b = np.setdiff1d(np.arange(len(nodes)), a)
            local = (
                lap[np.ix_(a, a)]
                - lap[np.ix_(a, b)]
                @ np.linalg.pinv(lap[np.ix_(b, b)])
                @ lap[np.ix_(b, a)]
            )
        else:
            local = lap
        if np.trace(local) < 0:
            local /= -np.trace(local) / n
    else:
        raise ValueError(model)
    return q + l * local


def boundary(old, new, policy, samples=False):
    prev = domain(old, samples)
    ids = domain(new, samples)
    b = (prev[:, None] == ids).astype(float)
    if policy != "loss":
        for i in np.flatnonzero(b.sum(1) == 0):
            a = prev[i]
            while a != -1 and a not in ids:
                a = old.parent(a)
            keep = np.ones(len(ids), bool)
            if a != -1 and policy == "lineage":
                keep = np.array([new.is_descendant(u, a) for u in ids])
            b[i] = keep / keep.sum()
    return b


@dataclass
class Step:
    site: int
    ids: np.ndarray
    allele: np.ndarray
    emission: np.ndarray
    matrix: np.ndarray


def steps(ts, coordinates, h, model, policy, g, l, mu, samples=False):
    # coordinates is a function of physical position
    first, last = ts.sites_position[[0, -1]]
    bp = ts.breakpoints(as_array=True)
    points = np.union1d(ts.sites_position, bp[(bp > first) & (bp <= last)])
    old = None
    prev = first
    for pos in points:
        tree = ts.at(pos)
        ids = domain(tree, samples)
        if old is None:
            transition = np.ones((1, len(ids))) / len(ids)
        else:
            transition = expm(
                generator(old, model, g, l, samples)
                * (coordinates(pos) - coordinates(prev))
            ) @ boundary(old, tree, policy, samples)
        j = np.searchsorted(ts.sites_position, pos)
        allele = np.zeros(len(ids))
        emission = np.ones(len(ids))
        if pos == ts.sites_position[j]:
            s = ts.site(j)
            allele[:] = int(s.ancestral_state)
            for m in s.mutations:
                allele[[tree.is_descendant(u, m.node) for u in ids]] = int(
                    m.derived_state
                )
            if h[j] >= 0:
                emission = np.where(allele == h[j], 1 - mu, mu)
        else:
            j = -1
        yield Step(j, ids, allele, emission, transition)
        old, prev = tree, pos


def smooth(*args, enumerate_paths=False, **kwargs):
    events = list(steps(*args, **kwargs))
    pred = []
    if enumerate_paths:
        weights = np.zeros(len(events))
        total = 0.0
        for path in itertools.product(*(range(len(e.ids)) for e in events)):
            w = 1.0
            u = 0
            for v, e in zip(path, events, strict=True):
                w *= e.matrix[u, v] * e.emission[v]
                u = v
            total += w
            weights += w * np.array(
                [e.allele[i] for i, e in zip(path, events, strict=True)]
            )
        return np.array(
            [weights[k] / total for k, e in enumerate(events) if e.site >= 0]
        )
    f = np.ones(1)
    saved = []
    for e in events:
        f = (f @ e.matrix) * e.emission
        f /= f.sum()
        saved.append(f)
    b = np.ones_like(f)
    for e, f in reversed(list(zip(events, saved, strict=True))):
        if e.site >= 0:
            pred.append((f * b) @ e.allele / (f @ b))
        b = e.matrix @ (e.emission * b)
        b /= b.sum()
    return np.array(pred[::-1])
