"""Try extending disappearing bifurcations across unresolved sibling groups."""

import collections
import itertools
from pathlib import Path

import numpy as np
import tskit

cache = Path("work/joint/breakpoints")


def oracle_pairs(tree, truth, parent, children, ids, heights, tables):
    # Diagnostic only. Insert a binary split when both true children
    # already occur as siblings in an inferred polytomy. Never use targets.
    masks = {}
    for u in tree.nodes(order="postorder"):
        if tree.is_sample(u):
            masks[u] = 1 << int(u)
        else:
            masks[u] = sum(masks[c] for c in children[u])
    inferred = {v: k for k, v in masks.items()}
    for u in truth.nodes(order="postorder"):
        if truth.is_sample(u):
            masks[u] = 1 << int(u)
            continue
        x, y = truth.children(u)
        masks[u] = masks[x] | masks[y]
        a = inferred.get(masks[x])
        b = inferred.get(masks[y])
        if a is None or b is None:
            continue
        p = parent[a]
        if p == -1 or p != parent[b] or len(children[p]) < 3:
            continue
        key = p, u
        if key not in ids:
            # Use the same ID across neighbouring intervals and place
            # inserted nodes strictly above all original children of p.
            floor, ceiling = heights[p]
            fraction = (1 + u) / (1 + truth.tree_sequence.num_nodes)
            ids[key] = tables.nodes.add_row(time=floor + (ceiling - floor) * fraction)
        v = ids[key]
        parent[v] = p
        parent[a] = v
        parent[b] = v
        children[p].remove(a)
        children[p].remove(b)
        children[p].append(v)
        children[v] = [a, b]
        inferred[masks[u]] = v


def extend(ts, reverse=False, ref=None):
    if ref is not None:
        truth = ref.first()
        ids = {}
        floor = np.zeros(ts.num_nodes)
        np.maximum.at(floor, ts.edges_parent, ts.nodes_time[ts.edges_child])
        heights = list(zip(floor, ts.nodes_time, strict=True))
        assert np.all(ref.edges_parent > ref.edges_child)
    tables = ts.dump_tables()
    edges = tables.edges
    edges.clear()
    active = {}
    previous = {}
    trees = ts.trees()
    if reverse:
        trees = reversed(trees)
    for tree in trees:
        parent = {u: tree.parent(u) for u in tree.nodes()}
        children = collections.defaultdict(list)
        for u, p in parent.items():
            children[p].append(u)
        if ref is not None:
            truth.seek(sum(tree.interval) / 2)
            oracle_pairs(tree, truth, parent, children, ids, heights, tables)
        else:
            for u, (p, a, b) in previous.items():
                if (
                    u not in parent
                    and parent.get(a) == p
                    and parent.get(b) == p
                    and len(children[p]) >= 3
                ):
                    parent[u] = p
                    parent[a] = u
                    parent[b] = u
                    children[p].remove(a)
                    children[p].remove(b)
                    children[p].append(u)
                    children[u] = [a, b]
            previous = {
                u: (parent[u], *pair)
                for u, pair in children.items()
                if u != -1 and len(pair) == 2 and parent[u] != -1
            }
        start, end = tree.interval
        if reverse:
            start, end = end, start
        for u, (p, x) in list(active.items()):
            if parent.get(u) != p:
                edges.add_row(min(start, x), max(start, x), p, u)
                del active[u]
        for u, p in parent.items():
            if p != -1 and u not in active:
                active[u] = p, start
    for u, (p, x) in active.items():
        edges.add_row(min(end, x), max(end, x), p, u)
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence()


if __name__ == "__main__":
    for seed, direction in itertools.product(
        range(201, 207), ["oracle", "forward", "reverse"]
    ):
        ts = tskit.load(cache / f"{seed}-map.trees")
        ref = (
            tskit.load(cache / f"input-{seed}.trees") if direction == "oracle" else None
        )
        result = extend(ts, reverse=direction == "reverse", ref=ref)
        np.testing.assert_array_equal(result.genotype_matrix(), ts.genotype_matrix())
        print(seed, direction, ts.num_edges, result.num_edges, flush=True)
        result.dump(cache / f"{seed}-{direction}.trees")
