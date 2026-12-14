"""Paired simulation of donor recovery, copying and local-tree persistence."""

import csv
from pathlib import Path

import numpy as np
from simulate_gap import references
from subtree_panels import Clades, build, marker_states
from weighted_ls import all_nodes, posterior, regions


def track(ts, centers, panel, region, active):
    """Follow midpoint root identities, updating descendants at every tree."""
    samples = ts.samples()
    ix = np.full(ts.num_nodes, -1, dtype="i4")
    ix[samples] = np.arange(len(samples))
    preferred = np.zeros_like(active)
    tree = ts.first()
    fallback = 0
    for w, center in enumerate(centers):
        tree.seek(center)
        roots = Clades(tree, ix).cover(panel[w], samples)
        for j in np.flatnonzero(region == w):
            tree.seek(ts.sites_position[j])
            for u in roots:
                if active[j, u]:
                    preferred[j, tree.preorder(u)] = True
            if not preferred[j].any():
                preferred[j, samples[panel[w]]] = True
                fallback += 1
    return preferred, fallback


def nearest_donors(full, n, centers):
    """Evaluation only. Include all donors tied for first coalescence."""
    tree = full.first()
    donors = full.samples()[:n]
    targets = full.samples()[n:]
    assert np.array_equal(donors, np.arange(n))
    nearest = np.zeros((len(targets), len(centers), n), bool)
    for w, pos in enumerate(centers):
        tree.seek(pos)
        for q, u in enumerate(targets):
            while not nearest[q, w].any():
                u = tree.parent(u)
                assert u != -1
                for v in tree.samples(u):
                    if v < n:
                        nearest[q, w, v] = True
    return nearest


def simulate(seed):
    rng, n, truth, true, inferred, g, alleles, full = references(seed)
    common = np.flatnonzero(np.abs(g.mean(axis=1) - 0.5) < 0.4)
    rng.shuffle(common)
    ids = np.where(g)[1].astype("i4")
    offsets = np.r_[0, g.sum(axis=1).cumsum()]
    x = true.sites_position * 5e-6
    for label, ts in [("true", true), ("inferred", inferred)]:
        states = marker_states(ts, np.arange(ts.num_sites), alleles)
        np.testing.assert_array_equal(states[:, ts.samples()], g)
        for count in (25, 100):
            sites = np.sort(common[:count])
            typed = np.isin(np.arange(len(x)), sites)
            queries = np.where(typed, truth, -1).astype("i1")
            centers, panels, _, stats = build(
                ts,
                sites,
                states[sites],
                queries[:, sites],
                8,
                2,
                6,
                [8],
                seed=seed,
            )
            nearest = nearest_donors(full, n, centers)
            reg = regions(ts.sites_position, centers)

            def record(
                name,
                p,
                roots,
                recall,
                hit,
                fallback=0,
                count=count,
                label=label,
                typed=typed,
            ):
                residual = (np.array(p) - truth[: len(p)]).reshape(-1, 2, len(x)).sum(1)
                return {
                    "seed": seed,
                    "markers": count,
                    "tree": label,
                    "model": name,
                    "n": len(p) // 2,
                    "mse": np.mean(residual[:, ~typed] ** 2),
                    "roots": roots,
                    "ibs_recall": recall,
                    "nearest_hit": hit,
                    "fallback": fallback,
                }

            for name, panel in panels.items():
                roots = stats[name][-1] / np.prod(panel.shape[:2])
                recall = (
                    (panel[:, :, :, None] == panels["ibs"][:, :, None, :])
                    .any(axis=3)
                    .mean()
                )
                hit = np.take_along_axis(nearest, panel, axis=2).any(2).mean()
                for mode in ["union", "refresh", "soft", "hard"] + (
                    ["global"] if name == "ibs" else []
                ):
                    preds = []
                    for q, sets in zip(queries, panel, strict=True):
                        if mode == "union":
                            sets = np.unique(sets)[None, :]
                        if mode == "global":
                            sets = np.arange(n)[None, :]
                        preds.append(
                            posterior(
                                n,
                                ids,
                                offsets,
                                np.zeros_like(typed),
                                q,
                                x,
                                0.001,
                                reg if len(sets) > 1 else reg * 0,
                                sets,
                                0.1 if mode == "soft" else 0,
                                mode == "hard",
                            )
                        )
                    yield record(name + "-" + mode, preds, roots, recall, hit)
                if name == "seed-8":
                    active = states >= 0
                    ps = {k: [] for k in ["global", "refresh", "hard", "soft"]}
                    fallbacks = 0
                    for i in range(2):
                        pref, lost = track(ts, centers, panel[i], reg, active)
                        fallbacks += lost
                        for mode, p in ps.items():
                            p.append(
                                all_nodes(
                                    active,
                                    states,
                                    queries[i],
                                    x,
                                    0.001,
                                    active if mode == "global" else pref,
                                    0.1 if mode == "soft" else 0,
                                    mode == "hard",
                                )
                            )
                    for mode, p in ps.items():
                        yield record(
                            "nodes-" + mode,
                            p,
                            roots,
                            recall,
                            hit,
                            fallbacks / (2 * len(x)),
                        )


if __name__ == "__main__":
    with Path("results/pilot-100k/subtrees/simulation.csv").open("w") as f:
        for seed in range(1, 21):
            for row in simulate(seed):
                if f.tell() == 0:
                    writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
            print(seed, flush=True)
            f.flush()
