"""Intervene on hidden singleton sites and score the same unphased targets."""

import argparse
from pathlib import Path
import numpy as np
import tskit
import tsls
from joint_loss import cache

out = Path("work/joint/terminal")


def terminal(ts, sites, carriers):
    tables = ts.dump_tables()
    keep = ~np.isin(ts.mutations_site, sites)
    tables.mutations.keep_rows(keep)
    for site, u in zip(sites, carriers, strict=True):
        tables.mutations.add_row(site, u, "1")
    tables.sort()
    return tables.tree_sequence()


def predict(seed, models):
    ref = tskit.load(cache / f"{seed}-true.trees")
    g = ref.genotype_matrix()
    ac = g.sum(axis=1)
    n = ref.num_samples
    common = np.flatnonzero(np.minimum(ac, n - ac) >= 0.05 * n)
    sites = np.flatnonzero(ac == 1)
    carriers = np.argmax(g[sites], axis=1)
    y = np.load(cache / f"{seed}.npy").sum(axis=1)
    for model in models:
        if model == "true":
            ts = ref
        elif model == "omit":
            ts = tskit.load(out / f"{seed}-omit.trees")
        else:
            ts = tskit.load(cache / f"{seed}-map.trees")
            if model == "terminal":
                ts = terminal(ts, sites, carriers)
        np.testing.assert_array_equal(ts.sites_position, ref.sites_position)
        np.testing.assert_array_equal(ts.genotype_matrix(), g)
        idx = tsls.Index(ts, alleles=["0", "1"])
        for mask, stride, rate in [("dense", 4, 4), ("sparse", 12, 1)]:
            typed = np.zeros(len(ac), bool)
            typed[common[::stride]] = True
            calls = np.where(typed, y, -1)
            results = tsls.diploid(
                idx, calls, ts.sites_position * (rate * 4e-4 / n), 0.0005
            )
            dosage = np.stack([r.dosage for r in results])
            phase = np.concatenate([r.same_phase for r in results])
            np.savez(out / f"{seed}-{model}-{mask}.npz", dosage=dosage, phase=phase)
            print(seed, model, mask, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("models", nargs="+")
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    args = parser.parse_args()
    for seed in args.seeds:
        predict(seed, args.models)
