"""Measure geometry effects at exactly matched mean switch probability."""

import csv
from pathlib import Path

import numpy as np
import tskit
from an_pairs import base, designs, models
from an_reference import boundary, domain
from scipy.linalg import expm

out = Path("results/allnodes")


def local_generator(tree, ids, model):
    # A row contains the ancestors of one donor, including itself.
    n = len(ids)
    ancestors = np.eye(n, dtype=bool)
    parents = tree.parent_array[ids]
    rank = np.searchsorted(ids, parents)
    degree = np.bincount(rank[parents >= 0], minlength=n)
    for i in np.argsort(tree.tree_sequence.nodes_time[ids])[::-1]:
        if parents[i] >= 0:
            ancestors[i] |= ancestors[rank[i]]
    if model == "diffusion":
        adj = parents[:, None] == ids
        q = adj.astype(float) + adj.T
        q -= np.diag(q.sum(1))
        q *= n / -np.trace(q)
    elif model.endswith("hierarchy"):
        a = ancestors[:, degree > 0].astype(float)
        q = (a / a.sum(0)) @ a.T - np.diag(a.sum(1))
        if model == "hierarchy":
            q *= n / -np.trace(q)
    else:
        anchor = np.where(parents < 0, np.arange(n), rank)
        if model == "grand":
            for i, j in enumerate(anchor):
                while parents[j] >= 0:
                    j = rank[j]
                    if degree[j] > 1:
                        anchor[i] = j
                        break
        q = ancestors[:, anchor].T.astype(float)
        if model != "parent":
            np.fill_diagonal(q, 0)
        q /= q.sum(1)[:, None]
        q -= np.eye(n)
    return q


def matched(P):
    # A uniform redraw reselects its source with probability 1/n.
    n = len(P)
    r = (n - np.trace(P)) / (n - 1)
    assert 0 <= r <= 1
    return (1 - r) * np.eye(n) + r / n


def score(events, h, y):
    # The leading dimension indexes local, uniform, and relabelled transitions.
    f = np.full((3, len(h), events[0][2].shape[0]), 1 / events[0][2].shape[0])
    states = []
    for j, matrix, alleles in events:
        if matrix is not None:
            f = f @ matrix
        emission = np.ones((len(h), f.shape[2]))
        if j >= 0 and h[0, j] >= 0:
            emission = np.where(h[:, j, None] == alleles, 0.99, 0.01)
        f = f * emission
        f /= f.sum(axis=2, keepdims=True)
        states.append((f, emission))
    b = np.ones_like(f)
    errors = np.zeros(3)
    for (j, matrix, alleles), (f, e) in zip(
        reversed(events), reversed(states), strict=True
    ):
        if j >= 0 and h[0, j] < 0:
            w = f * b
            pred = (w @ alleles) / w.sum(axis=2)
            diff = pred - y[:, j]
            errors += ((diff[:, ::2] + diff[:, 1::2]) ** 2).sum(axis=1)
        if matrix is not None:
            b = (b * e) @ matrix.transpose(0, 2, 1)
            b /= b.sum(axis=2, keepdims=True)
    return errors


def run(design, i):
    folder = base / design / str(i)
    dest = folder / "mechanism.csv"
    if dest.exists():
        return
    ts = tskit.load(folder / "inferred.trees")
    data = np.load(folder / "queries.npz")
    y = data["truth"]
    h = np.full_like(y, -1)
    h[:, data["markers"]] = y[:, data["markers"]]
    mid = ts.num_sites // 2
    sites = np.arange(mid - 32, mid + 32)
    pos = ts.sites_position[sites]
    bp = ts.breakpoints(as_array=True)
    points = np.union1d(pos, bp[(bp > pos[0]) & (bp < pos[-1])])
    # Permute within sample status using one random ordering throughout
    # the window. Restrict it to active IDs in each successive tree.
    key = np.random.default_rng(42 + i).random(ts.num_nodes)
    sample = ts.nodes_flags & 1
    with dest.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for model in models[1:]:
            events = []
            old = None
            Q = None
            perm = None
            prev = points[0]
            drift = []
            for x in points:
                tree = ts.at(x)
                ids = domain(tree)
                alleles = np.zeros(len(ids))
                j = np.searchsorted(ts.sites_position, x)
                if ts.sites_position[j] != x:
                    j = -1
                else:
                    site = ts.site(j)
                    alleles.fill(int(site.ancestral_state))
                    for mut in site.mutations:
                        alleles[[tree.is_descendant(u, mut.node) for u in ids]] = int(
                            mut.derived_state
                        )
                matrix = None
                if old is not None:
                    d = (x - prev) * 4e-4 / 128
                    P = expm(Q * d)
                    G = matched(P)
                    B = boundary(old, tree, "global")
                    matrix = np.stack([P, G, P[np.ix_(perm, perm)]]) @ B
                events.append((j, matrix, alleles))
                if old is None or old.index != tree.index:
                    Q = 0.5 * local_generator(tree, ids, model) + 0.5 * (
                        1 / len(ids) - np.eye(len(ids))
                    )
                    perm = np.arange(len(ids))
                    for flag in (0, 1):
                        ix = np.flatnonzero(sample[ids] == flag)
                        perm[ix] = ix[np.argsort(key[ids[ix]])]
                    stationary = np.linalg.solve(
                        Q.T + 1 / len(ids), np.full(len(ids), 1 / len(ids))
                    )
                    drift.append(np.abs(stationary - 1 / len(ids)).sum() / 2)
                old = tree
                prev = x
            w.writerow(
                [
                    model,
                    (h[0, sites] < 0).sum() * 12,
                    *score(events, h, y),
                    np.mean(drift),
                ]
            )
    dest.with_suffix(".tmp").replace(dest)
    print(design, i, flush=True)


def report():
    with (out / "mechanism.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "design",
                "model",
                "calls",
                "rmse",
                "matched_uniform",
                "shuffled",
                "ratio_to_uniform",
                "uniform_lower",
                "uniform_upper",
                "ratio_to_shuffled",
                "shuffled_lower",
                "shuffled_upper",
                "stationary_tv",
            ]
        )
        for design in designs:
            if not all(
                (base / design / str(i) / "mechanism.csv").exists()
                for i in range(10, 40)
            ):
                continue
            groups = {model: [] for model in models[1:]}
            for i in range(10, 40):
                with (base / design / str(i) / "mechanism.csv").open() as f:
                    for m, *values in csv.reader(f):
                        groups[m].append(list(map(float, values)))
            boot = np.random.default_rng(42).integers(30, size=(10000, 30))
            for m, rows in groups.items():
                a = np.array(rows)
                n = a[:, 0].sum()
                scores = np.sqrt(a[:, 1:4].sum(0) / n)
                draws = a[boot, 1:4].sum(axis=1)
                metrics = []
                for k in (1, 2):
                    metrics.extend(
                        [
                            scores[0] / scores[k],
                            *np.quantile(
                                np.sqrt(draws[:, 0] / draws[:, k]), [0.025, 0.975]
                            ),
                        ]
                    )
                w.writerow([design, m, n, *scores, *metrics, a[:, 4].mean()])


if __name__ == "__main__":
    for design in designs:
        for i in range(10, 40):
            run(design, i)
    report()
