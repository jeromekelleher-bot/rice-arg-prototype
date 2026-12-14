"""Experimental subtree selectors. Samples are indexed by their position in ts.samples()."""

import time

import numpy as np


def windows(positions, width, stride):
    last = len(positions) - width
    starts = np.unique(np.r_[np.arange(0, last, stride), last])
    centers = (positions[starts] + positions[starts + width - 1]) / 2
    return starts, centers


class Clades:
    """Preorder and postorder encounter the same leaves in the same order."""

    def __init__(self, tree, sample_index):
        pre = tree.preorder()
        post = tree.postorder()
        a = sample_index[pre] >= 0
        b = sample_index[post] >= 0
        self.leaves = sample_index[pre[a]]
        self.nodes = pre[~a]
        self.left = np.cumsum(a)[~a]
        ends = np.empty(len(sample_index), dtype="i4")
        ends[post[~b]] = np.cumsum(b)[~b]
        self.right = ends[self.nodes]
        self.size = self.right - self.left
        self.parent = tree.parent_array.copy()
        self.index = np.full(len(sample_index), -1, dtype="i4")
        self.index[self.nodes] = np.arange(len(self.nodes))

    def descendants(self, i):
        return self.leaves[self.left[i] : self.right[i]]

    def cover(self, seeds, samples, cap=None):
        """Maximal pure subtrees, or maximal expansions up to cap."""
        ancestors = {}
        for s in seeds:
            u = self.parent[samples[s]]
            while u != -1:
                i = int(self.index[u])
                if self.size[i] > (len(seeds) if cap is None else cap):
                    break
                ancestors[i] = ancestors.get(i, 0) + 1
                u = self.parent[u]
        roots = []
        for s in seeds:
            u = samples[s]
            while self.parent[u] != -1:
                p = self.parent[u]
                i = int(self.index[p])
                if i not in ancestors or (cap is None and ancestors[i] != self.size[i]):
                    break
                u = p
            if u not in roots:
                roots.append(int(u))
        return roots

    def choose(self, ranks, budget, fallback, rng):
        """Take non-overlapping clades, subsampling the final one to match budget."""
        chosen = []
        intervals = []
        for i in ranks:
            l, r = self.left[i], self.right[i]
            if any(l < y and r > x for x, y in intervals):
                continue
            intervals.append((l, r))
            members = self.leaves[l:r]
            k = budget - len(chosen)
            if len(members) > k:
                members = rng.choice(members, k, replace=False)
            chosen.extend(members)
            if len(chosen) == budget:
                break
        missing = budget - len(chosen)
        if missing:
            chosen.extend([s for s in fallback if s not in chosen][:missing])
        return chosen, len(intervals), missing


def marker_states(ts, sites, alleles):
    """Paint mutation subtrees in parent-before-child mutation order."""
    samples = ts.samples()
    assert not np.intersect1d(ts.edges_parent, samples).size
    states = np.full((len(sites), ts.num_nodes), -1, dtype="i1")
    tree = ts.first()
    for row, j in zip(states, sites, strict=True):
        site = ts.site(j)
        tree.seek(site.position)
        pair = list(alleles[j])
        row[tree.preorder()] = pair.index(site.ancestral_state)
        for mut in site.mutations:
            row[tree.preorder(mut.node)] = pair.index(mut.derived_state)
    assert states[:, samples].min() >= 0
    return states


def build(
    ts,
    sites,
    states,
    queries,
    width,
    stride,
    budget,
    caps,
    seed=42,
    diagnose=False,
    reference_cost=None,
):
    """Only observed markers are available to selection."""
    samples = ts.samples()
    ix = np.full(ts.num_nodes, -1, dtype="i4")
    ix[samples] = np.arange(len(samples))
    starts, centers = windows(ts.sites_position[sites], width, stride)
    shape = len(queries), len(starts), budget
    panels = {"ibs": np.empty(shape, dtype="i4")}
    for cap in caps:
        for method in ("seed", "mean", "ancestor"):
            panels[f"{method}-{cap}"] = np.empty(shape, dtype="i4")
    # Preserve query-major tie breaking from local_panel.select.
    rng = np.random.default_rng(seed)
    tie_states = []
    for _ in queries:
        tie_states.append(rng.bit_generator.state)
        rng.bit_generator.advance(len(samples) * len(starts))
    ties = []
    for state in tie_states:
        stream = np.random.default_rng()
        stream.bit_generator.state = state
        ties.append(stream)
    rng = np.random.default_rng(seed + 10000)
    random = np.random.default_rng(seed + 20000)
    tree = ts.first()
    left_tree = ts.first()
    right_tree = ts.first()
    info = []
    stats = {key: np.zeros(4) for key in panels}
    for w, (start, center) in enumerate(zip(starts, centers, strict=True)):
        tree.seek(center)
        block = slice(start, start + width)
        if diagnose:
            left_tree.seek(ts.sites_position[sites[start]])
            right_tree.seek(ts.sites_position[sites[start + width - 1]])
        c = Clades(tree, ix)
        # Exact Hamming distances on active nodes via binary inner products.
        nodes = np.r_[samples, c.nodes]
        x = states[block][:, nodes].astype("f4")
        observed = queries[:, block].astype("f4")
        active = x >= 0
        x[~active] = 0
        dist = (1 - 2 * observed) @ x + observed @ active.astype("f4")
        coverage = active[:, len(samples) :].sum(0)
        cost = dist[:, : len(samples)]
        if reference_cost is not None:
            np.testing.assert_array_equal(cost, reference_cost[:, w])
        cum = np.cumsum(cost[:, c.leaves], axis=1, dtype="i4")
        cum = np.pad(cum, ((0, 0), (1, 0)))
        mean = (cum[:, c.right] - cum[:, c.left]) / c.size
        ancient = dist[:, len(samples) :] / np.maximum(coverage, 1)
        for q in range(len(queries)):
            then = time.process_time()
            noisy = cost[q] + ties[q].random(len(samples))
            seeds = np.argpartition(noisy, budget)[:budget]
            panels["ibs"][q, w] = seeds
            stats["ibs"][0] += time.process_time() - then
            stats["ibs"][3] += len(c.cover(seeds, samples))
            if diagnose:
                for kind, group in [
                    ("ibs", seeds),
                    ("random", random.choice(len(samples), budget, replace=False)),
                ]:
                    for cap in [None, *caps]:
                        roots = c.cover(group, samples, cap)
                        members = set()
                        for u in roots:
                            members.update(tree.samples(u))
                        assert set(samples[group]) <= members
                        persistence = []
                        for t in (left_tree, right_tree):
                            other = set()
                            for u in roots:
                                if t.parent(u) != -1 or t.num_children(u) or ix[u] >= 0:
                                    other.update(t.samples(u))
                            persistence.append(
                                len(other & members) / len(other | members)
                            )
                        info.append(
                            (
                                kind,
                                cap or 0,
                                len(roots),
                                len(members),
                                budget / len(members),
                                np.mean(persistence),
                            )
                        )
            for cap in caps:
                valid = (c.size >= 2) & (c.size <= cap)
                for method, score in [
                    ("seed", None),
                    ("mean", mean[q]),
                    ("ancestor", ancient[q]),
                ]:
                    then = time.process_time()
                    key = f"{method}-{cap}"
                    if method == "seed":
                        roots = c.cover(seeds[np.argsort(noisy[seeds])], samples, cap)
                        rank = [c.index[u] for u in roots if ix[u] < 0]
                    else:
                        ids = np.flatnonzero(
                            valid
                            if method == "mean"
                            else valid & (coverage >= width / 2)
                        )
                        # Break exact score ties randomly. Distinct fractions differ by >=1/denominator^2.
                        v = score[ids] + rng.random(len(ids)) * 1e-6
                        rank = ids[np.argsort(v)]
                    selected, nroots, fallback = c.choose(rank, budget, seeds, rng)
                    panels[key][q, w] = selected
                    stats[key] += (
                        time.process_time() - then,
                        nroots,
                        fallback,
                        len(c.cover(selected, samples)),
                    )
    return centers, panels, info, stats


def with_votes(ts, counts):
    """Add mutation-free children so each selected leaf has one state per vote."""
    tables = ts.dump_tables()
    for parent, count in zip(ts.samples(), counts, strict=True):
        for _ in range(count - 1):
            child = tables.nodes.add_row(time=ts.node(parent).time - 1)
            tables.edges.add_row(0, ts.sequence_length, parent, child)
    tables.sort()
    result = tables.tree_sequence()
    assert result.num_nodes == ts.num_nodes + counts.sum() - len(counts)
    return result
