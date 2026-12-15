"""Generate independent calibration and evaluation reference panels."""

import warnings
from pathlib import Path

import msprime
import numpy as np
import tsinfer


def replicate(design, seed, folder):
    demo = msprime.Demography()
    for pop in ["a"] if design == "pan" else ["a", "b", "anc"]:
        demo.add_population(name=pop, initial_size=10000)
    samples = {"a": 76}
    if design != "pan":
        samples = {"a": 38, "b": 38}
        if design == "mix":
            demo.set_symmetric_migration_rate(["a", "b"], rate=2e-5)
            demo.add_mass_migration(time=50, source="b", dest="a", proportion=0.25)
        demo.add_population_split(time=5000, derived=["a", "b"], ancestral="anc")
    anc = msprime.sim_ancestry(
        samples=samples,
        demography=demo,
        sequence_length=250000,
        recombination_rate=1e-8,
        random_seed=seed,
    )
    full = msprime.sim_mutations(
        anc, rate=2e-8, model=msprime.BinaryMutationModel(), random_seed=seed + 10000
    )
    held = np.r_[64:76, 140:152]
    donors = np.setdiff1d(full.samples(), held)
    g = full.genotype_matrix()
    full = full.delete_sites(np.flatnonzero(np.ptp(g[:, donors], axis=1) == 0))
    truth = full.genotype_matrix()[:, held].T.astype("i1")
    true = full.simplify(donors)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        data = tsinfer.SampleData.from_tree_sequence(true, use_sites_time=False)
        inferred = tsinfer.infer(data, recombination_rate=1e-8)
    np.testing.assert_array_equal(inferred.sites_position, true.sites_position)
    g = true.genotype_matrix()
    np.testing.assert_array_equal(g, full.genotype_matrix()[:, donors])
    np.testing.assert_array_equal(inferred.genotype_matrix(), g)
    common = np.flatnonzero(abs(g.mean(1) - 0.5) < 0.4)
    markers = np.random.default_rng(seed).choice(common, 100, replace=False)
    folder.mkdir(parents=True, exist_ok=True)
    for name, t in zip(
        ["full", "true", "inferred"], [full, true, inferred], strict=True
    ):
        t.dump(folder / f"{name}.trees")
    np.savez(
        folder / "queries.npz", truth=truth, markers=markers, held=held, donors=donors
    )


if __name__ == "__main__":
    for i in range(40):
        for j, design in enumerate(["pan", "split", "mix"]):
            folder = Path("work/allnodes/sim") / design / str(i)
            if not (folder / "queries.npz").exists():
                replicate(design, 1000 + 100 * j + i, folder)
                print(design, i, flush=True)
