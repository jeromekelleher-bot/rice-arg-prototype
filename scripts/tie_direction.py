"""Classify improvements on the original seed by donor relationship."""

from collections import Counter

import numpy as np
from ancestor_path import checkpoint
from path_groups import cache, write


def run():
    data = np.load(cache / "targets.npz")
    hidden = np.flatnonzero(data["hidden"])
    truth = data["truth"][:, hidden]
    ts = checkpoint()
    age = ts.nodes_time
    mut = ts.mutations_node[hidden]
    paths = []
    for policy in ("stock", "seeded"):
        paths.append(
            np.stack(
                [
                    np.load(cache / f"{policy}-masked" / f"{j}.npz")["path"][hidden]
                    for j in range(len(truth))
                ]
            )
        )
    old, new = paths
    counter = Counter()
    tree = ts.first()
    for i, x in enumerate(ts.sites_position[hidden]):
        tree.seek(x)
        for j in np.flatnonzero(old[:, i] != new[:, i]):
            a, b = old[j, i], new[j, i]
            pa = tree.is_descendant(a, mut[i])
            pb = tree.is_descendant(b, mut[i])
            relation = (
                "descendant"
                if tree.is_descendant(b, a)
                else "ancestor"
                if tree.is_descendant(a, b)
                else "other"
            )
            direction = (
                "older" if age[b] > age[a] else "younger" if age[b] < age[a] else "same"
            )
            change = "same" if pa == pb else "gain" if pb == truth[j, i] else "loss"
            counter[direction, relation, change] += 1
    rows = [
        {"age": d, "relationship": r, "change": c, "calls": v}
        for (d, r, c), v in sorted(counter.items())
    ]
    print(counter)
    write("tie_direction", rows)


if __name__ == "__main__":
    run()
