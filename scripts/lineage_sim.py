"""Simulate paired donor-only genealogies and query diploids."""

import warnings

import msprime
import numpy as np
import tsinfer
from lineage import Panel, partitions, schedule
from lineage_rice import write


def replicate(seed, structured):
    demo = msprime.Demography()
    demo.add_population(name="A", initial_size=10000)
    samples = {"A": 76}
    if structured:
        demo.add_population(name="B", initial_size=10000)
        demo.add_population(name="AB", initial_size=10000)
        demo.add_population_split(time=5000, derived=["A", "B"], ancestral="AB")
        samples = {"A": 38, "B": 38}
    anc = msprime.sim_ancestry(
        samples=samples,
        demography=demo,
        sequence_length=250000,
        recombination_rate=1e-8,
        random_seed=seed,
    )
    full = msprime.sim_mutations(
        anc, rate=2e-8, model=msprime.BinaryMutationModel(), random_seed=seed + 100
    )
    held = np.r_[64:76, 140:152]
    donors = np.setdiff1d(full.samples(), held)
    g = full.genotype_matrix()
    full = full.delete_sites(np.flatnonzero(np.ptp(g[:, donors], axis=1) == 0))
    truth = full.genotype_matrix()[:, held].T
    true = full.simplify(donors)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        data = tsinfer.SampleData.from_tree_sequence(true, use_sites_time=False)
        inferred = tsinfer.infer(data, recombination_rate=1e-8)
    np.testing.assert_array_equal(inferred.sites_position, true.sites_position)
    g = true.genotype_matrix()
    np.testing.assert_array_equal(g, full.genotype_matrix()[:, donors])
    np.testing.assert_array_equal(inferred.genotype_matrix(), g)
    common = np.flatnonzero(abs(g.mean(1) - 0.5) < 0.4)
    typed = np.zeros(len(g), bool)
    typed[np.random.default_rng(seed).choice(common, 100, replace=False)] = True
    q = np.where(typed, truth, -1).astype("i1")
    panel = Panel(
        len(donors),
        np.nonzero(g)[1].astype("i4"),
        np.r_[0, g.sum(1).cumsum()],
        true.sites_position * 4e-4 / len(donors),
        typed,
        np.zeros_like(typed),
    )
    plan = schedule(panel.x, typed)
    for name, ts in [("true", true), ("inferred", inferred)]:
        cuts = partitions(ts, ts.sites_position[typed], [8, 32])
        for k, groups in [
            (0, None),
            (8, cuts[:, 0:1].copy()),
            (32, cuts[:, 1:].copy()),
        ]:
            if k == 0 and name == "inferred":
                continue
            for rate in [0.3, 1, 3] if not k else [0.3, 1]:
                for local in [0] if not k else [1, 3]:
                    p = np.array(
                        [panel.posterior(h, plan, groups, rate, local, 0.01) for h in q]
                    )
                    err = (p - truth).reshape(12, 2, -1).sum(1)[:, ~typed]
                    yield {
                        "population": "split" if structured else "panmictic",
                        "seed": seed,
                        "tree": name if k else "uniform",
                        "cap": k,
                        "g": rate,
                        "l": local,
                        "sites": err.shape[1],
                        "rmse": np.sqrt(np.mean(err**2)),
                    }


if __name__ == "__main__":
    rows = []
    for seed in range(41, 51):
        for structured in [False, True]:
            rows.extend(replicate(seed, structured))
            print(seed, structured, flush=True)
    write("simulation", rows)
