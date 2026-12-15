"""Matched numbers of age-specific nearest-neighbour interchanges."""

import sys
import numpy as np
import tskit

from joint_loss import age_groups, cache, metrics


def rotate(ts, seed, recent, count=16):
    # Moving a child past an unmutated internal edge preserves all alleles.
    # Choose priorities once per sequence to keep the same edits on adjacent trees.
    silent = np.bincount(ts.mutations_node, minlength=ts.num_nodes) == 0
    young = ts.nodes_time <= age_groups(ts)
    rng = np.random.default_rng(seed)
    candidates = rng.permutation(
        np.flatnonzero(silent & (ts.nodes_time > 0) & (young == recent))
    )
    priority = rng.random(ts.num_nodes)
    tables = ts.dump_tables()
    tables.edges.clear()
    tables.mutations.time = np.full(ts.num_mutations, tskit.UNKNOWN_TIME)
    old = np.full(ts.num_nodes, -1)
    start = np.zeros(ts.num_nodes)
    for tree in ts.trees():
        parent = tree.parent_array[:-1].copy()
        left = tree.left_child_array
        right = tree.right_child_array
        used = set()
        edits = 0
        for u in candidates[parent[candidates] >= 0]:
            p = parent[u]
            if p in used or u in used:
                continue
            sibling = right[p] if left[p] == u else left[p]
            if ts.nodes_time[sibling] >= ts.nodes_time[u]:
                continue
            a, b = left[u], right[u]
            child = a if priority[a] < priority[b] else b
            used.update((p, u))
            parent[sibling] = u
            parent[child] = p
            edits += 1
            if edits == count:
                break
        assert edits == count
        changed = np.flatnonzero(parent != old)
        for u in changed[old[changed] >= 0]:
            tables.edges.add_row(start[u], tree.interval.left, old[u], u)
        start[changed] = tree.interval.left
        old = parent
    for u in np.flatnonzero(old >= 0):
        tables.edges.add_row(start[u], ts.sequence_length, old[u], u)
    tables.sort()
    result = tables.tree_sequence()
    np.testing.assert_array_equal(
        result.breakpoints(as_array=True), ts.breakpoints(as_array=True)
    )
    return result


if __name__ == "__main__":
    for seed in map(int, sys.argv[1:]):
        ref = tskit.load(cache / f"{seed}-true.trees")
        targets = np.load(cache / f"{seed}.npy")
        donors = ref.genotype_matrix()
        for recent in [True, False]:
            ts = rotate(ref, seed, recent)
            mode = "rotate-recent" if recent else "rotate-ancient"
            for row in metrics(ts, seed, mode, targets, donors):
                print(*row, sep=",", flush=True)
