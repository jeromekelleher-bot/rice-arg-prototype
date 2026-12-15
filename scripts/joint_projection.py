"""Hold the common clades fixed and vary their identities across intervals."""

import sys

import numpy as np
import tskit

from joint_loss import age_groups, cache, metrics, repaint


def masks(tree):
    descendants = {}
    for u in tree.nodes(order="postorder"):
        if tree.is_sample(u):
            descendants[u] = 1 << int(u)
        else:
            descendants[u] = sum(descendants[c] for c in tree.children(u))
    return descendants


def projection(ref, ts, donors):
    # The binary reference has one node per clade. Take the oldest inferred
    # representative if a unary chain contains the same clade more than once.
    tables = [x.dump_tables() for x in (ref, ts)]
    for t in tables:
        t.mutations.clear()
        t.edges.clear()
        t.edges.drop_metadata()
    active = [{}, {}]
    old = other = -1
    counts = np.zeros((2, 2))
    age = age_groups(ref)
    recent = ref.nodes_time <= age
    for interval, a, b in ref.coiterate(ts):
        if (
            interval.right <= ref.sites_position[0]
            or interval.left > ref.sites_position[-1]
        ):
            continue
        stop = interval.right
        if a.index != old:
            old = a.index
            left = masks(a)
            preorder = list(a.nodes())
        if b.index != other:
            other = b.index
            right = {v: k for k, v in masks(b).items()}
        assert a.num_roots == b.num_roots == 1
        keep = {}
        edges = [{}, {}]
        for u in preorder:
            p = a.parent(u)
            v = right.get(left[u])
            if p != -1 and u >= ref.num_samples:
                counts[int(recent[u]), int(v is not None)] += interval.span
            if v is None:
                keep[u] = keep[p]
                continue
            keep[u] = u
            if p != -1:
                parent = keep[p]
                edges[0][u] = parent
                edges[1][v] = right[left[parent]]
        for t, live, new in zip(tables, active, edges, strict=True):
            for u, (p, start) in list(live.items()):
                if new.get(u) != p:
                    t.edges.add_row(start, interval.left, p, u)
                    del live[u]
            for u, p in new.items():
                if u not in live:
                    live[u] = p, interval.left
    for t, live in zip(tables, active, strict=True):
        for u, (p, start) in live.items():
            t.edges.add_row(start, stop, p, u)
        t.sort()
    results = [repaint(t.tree_sequence(), donors) for t in tables]
    np.testing.assert_array_equal(results[0].mutations_site, results[1].mutations_site)
    return results, counts


if __name__ == "__main__":
    for seed in map(int, sys.argv[1:]):
        ref = tskit.load(cache / f"{seed}-true.trees")
        ts = tskit.load(cache / f"{seed}-map.trees")
        targets = np.load(cache / f"{seed}.npy")
        donors = ref.genotype_matrix()
        results, counts = projection(ref, ts, donors)
        np.save(cache / f"{seed}-counts.npy", counts)
        for result, mode in zip(results, ["common-true", "common-map"], strict=True):
            for row in metrics(result, seed, mode, targets, donors):
                print(*row, sep=",", flush=True)
