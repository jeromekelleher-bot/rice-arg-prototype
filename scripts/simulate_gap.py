"""Paired simulated reference panels, with the targets excluded before inference."""

import csv
from pathlib import Path

import msprime
import numpy as np
import tsinfer
import tsls
from leaf_ls import posterior


def references(seed):
    rng = np.random.default_rng(seed)
    n = 128
    anc = msprime.sim_ancestry(
        samples=(n + 24) // 2,
        population_size=10000,
        sequence_length=250000,
        recombination_rate=1e-8,
        random_seed=seed,
    )
    full = msprime.sim_mutations(
        anc, rate=2e-8, model=msprime.BinaryMutationModel(), random_seed=seed + 100
    )
    g = full.genotype_matrix()
    full = full.delete_sites(np.flatnonzero(np.ptp(g[:, :n], axis=1) == 0))
    truth = full.genotype_matrix()[:, n:].T
    true = full.simplify(np.arange(n))
    donor = true.genotype_matrix()
    samples = tsinfer.SampleData.from_tree_sequence(true, use_sites_time=False)
    inferred = tsinfer.infer(samples, recombination_rate=1e-8)
    np.testing.assert_array_equal(inferred.sites_position, true.sites_position)
    np.testing.assert_array_equal(inferred.genotype_matrix(), donor)
    alleles = [("0", "1")] * true.num_sites
    return rng, n, truth, true, inferred, donor, alleles, full


def replicate(seed):
    rng, n, truth, true, inferred, donor, alleles, _ = references(seed)
    engines = {
        key: tsls.AlleleProbabilities(
            tsls.Index(ts, alleles=alleles), model="tree_nodes"
        )
        for key, ts in [("true", true), ("inferred", inferred)]
    }
    ids = np.where(donor)[1].astype("i4")
    offsets = np.r_[0, donor.sum(axis=1).cumsum()]
    common = np.flatnonzero(np.abs(donor.mean(axis=1) - 0.5) < 0.4)
    rng.shuffle(common)
    for count in (25, 100):
        typed = np.zeros(true.num_sites, bool)
        typed[common[:count]] = True
        query = np.where(typed, truth, -1).astype("i1")
        for rate in (1e-6, 5e-6, 2e-5):
            x = true.sites_position * rate
            r = -np.expm1(-np.diff(x, prepend=0))
            for error in (0.001, 0.03):
                preds = {
                    "leaf": posterior(
                        n, typed, ids, offsets, np.zeros_like(typed), query, x, error
                    )
                }
                for key, engine in engines.items():
                    preds[key] = np.array(
                        [engine.run(h, r, error)[0][:, 1] for h in query]
                    )
                for key, p in preds.items():
                    resid = (
                        (p - truth).reshape(-1, 2, len(typed)).sum(axis=1)[:, ~typed]
                    )
                    yield {
                        "seed": seed,
                        "sites": len(typed),
                        "markers": typed.sum(),
                        "rate": rate,
                        "error": error,
                        "model": key,
                        "mse": np.mean(resid**2),
                    }


if __name__ == "__main__":
    with Path("results/pilot-100k/gap/simulation.csv").open("w") as f:
        for seed in range(1, 21):
            for row in replicate(seed):
                if f.tell() == 0:
                    writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
            f.flush()
            print(seed, flush=True)
