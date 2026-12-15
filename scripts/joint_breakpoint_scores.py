"""Paired downstream and clade diagnostics on unchanged donor genotypes."""

import argparse
import csv
from pathlib import Path

import numpy as np
import tskit
import tsls

import known
from joint_beagle import out


cache = Path("work/joint/breakpoints")


def clades(tree):
    descendants = {}
    groups = set()
    for u in tree.nodes(order="postorder"):
        if tree.is_sample(u):
            descendants[u] = 1 << int(u)
        else:
            descendants[u] = sum(descendants[c] for c in tree.children(u))
            if 1 < descendants[u].bit_count() < tree.tree_sequence.num_samples:
                groups.add(descendants[u])
    return groups


def structure(ref, ts):
    for tree_seq in (ref, ts):
        np.testing.assert_array_equal(tree_seq.samples(), np.arange(ts.num_samples))
    counts = np.zeros(3)
    # Equally spaced donor sites, so no reference or inferred empty flanks.
    for j in np.linspace(0, ts.num_sites - 1, 200, dtype=int):
        x = ts.sites_position[j]
        truth = clades(ref.at(x))
        predicted = clades(ts.at(x))
        counts += [len(truth), len(predicted), len(truth & predicted)]
    active = np.zeros(ts.num_nodes, dtype=int)
    departures = 0
    exposure = 0
    for interval, removed, added in ts.edge_diffs():
        leaving = set()
        for edge in removed:
            for u in (edge.parent, edge.child):
                active[u] -= 1
                if active[u] == 0:
                    leaving.add(u)
        for edge in added:
            for u in (edge.parent, edge.child):
                active[u] += 1
        departures += (
            sum(active[u] == 0 for u in leaving)
            if interval.left <= ts.sites_position[-1]
            else 0
        )
        exposure += interval.span * np.count_nonzero(active)
    return [
        ts.num_trees,
        ts.num_mutations - ts.num_sites,
        departures,
        exposure / ts.sequence_length,
        *counts,
    ]


def snapped(ts):
    # Right-snap every true breakpoint to its next donor site. Topology and
    # node identities at each observation are unchanged. Site-free trees can
    # disappear along with the exact continuous-time event positions.
    pos = np.r_[ts.sites_position, ts.sequence_length]
    tables = ts.dump_tables()
    edges = tables.edges
    left = pos[np.searchsorted(pos, edges.left)]
    right = pos[np.searchsorted(pos, edges.right)]
    left[edges.left == 0] = 0
    keep = left < right
    edges.set_columns(
        left=left[keep],
        right=right[keep],
        parent=edges.parent[keep],
        child=edges.child[keep],
    )
    tables.sort()
    result = tables.tree_sequence()
    return result


def rows(seed, modes, n):
    panel = known.simulate(n, seed, "growth-dense")
    for mode in modes:
        if mode == "true":
            ts = panel.ref
        elif mode == "snapped":
            ts = snapped(panel.ref)
        elif mode == "unary":
            raw = tskit.load(cache / f"raw-{seed}-map.trees")
            tables = raw.dump_tables()
            tables.edges.drop_metadata()
            tables.simplify(keep_unary=True)
            ts = tables.tree_sequence()
        else:
            ts = tskit.load(cache / f"{seed}-{mode}.trees")
        np.testing.assert_array_equal(ts.sites_position, panel.ref.sites_position)
        np.testing.assert_array_equal(ts.genotype_matrix(), panel.donors)
        info = structure(panel.ref, ts)
        idx = tsls.Index(ts, alleles=["0", "1"])
        for mask, stride, g in [("sparse", 3, 1), ("dense", 1, 4)]:
            typed = np.zeros_like(panel.typed)
            typed[np.flatnonzero(panel.typed)[::stride]] = True
            y = panel.targets.sum(axis=1)
            calls = np.where(typed, y, -1)
            results = tsls.diploid(
                idx, calls, ts.sites_position * (g * 4e-4 / n), 0.0005
            )
            if mode in ("true", "map", "map-shared", "pars", "root"):
                np.save(
                    cache / f"{seed}-{mode}-{mask}.npy",
                    np.stack([r.dosage for r in results]),
                )
            sse = 0
            switches = 0
            links = 0
            for i, p in enumerate(results):
                err = p.dosage[~typed] - y[i, ~typed]
                sse += err @ err
                same = np.diff(panel.targets[i, 0, typed & (y[i] == 1)]) == 0
                switches += np.count_nonzero(same != (p.same_phase >= 0.5))
                links += len(same)
            yield [
                seed,
                mode,
                mask,
                *info,
                len(y) * (~typed).sum(),
                sse,
                links,
                switches,
            ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("modes", nargs="*")
    parser.add_argument("--seeds", type=int, nargs="+", default=range(201, 207))
    parser.add_argument("--output", default="breakpoints")
    parser.add_argument("--donors", type=int, choices=[128, 2048], default=128)
    args = parser.parse_args()
    n = args.donors
    if n == 2048:
        cache = cache / "large"
    cache.mkdir(parents=True, exist_ok=True)
    if not args.modes:
        for i in args.seeds:
            known.simulate(n, i, "growth-dense").ref.dump(cache / f"input-{i}.trees")
    else:
        with (out / f"{args.output}.csv").open("w") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                "seed mode mask trees extra_mutations departures mean_active true_clades inferred_clades matched_clades hidden sse links switches".split()
            )
            for i in args.seeds:
                writer.writerows(rows(i, args.modes, n))
                f.flush()
                print(i, flush=True)
