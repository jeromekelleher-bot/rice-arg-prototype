"""Is the dense growth advantage retained when we infer the donor ARG?"""

import argparse
import csv
from pathlib import Path
import warnings

import numpy as np
import tsinfer
import tsls

import known
from joint_beagle import out
from joint_model import Joint


def evaluate(seed, n=128):
    panel = known.simulate(n, seed, "growth-dense")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        data = tsinfer.SampleData.from_tree_sequence(panel.ref, use_sites_time=False)
        ts = tsinfer.infer(data, recombination_rate=1e-8)
    np.testing.assert_array_equal(ts.sites_position, panel.ref.sites_position)
    np.testing.assert_array_equal(ts.genotype_matrix(), panel.donors)
    cache = Path("work/joint/breakpoints")
    cache.mkdir(parents=True, exist_ok=True)
    ts.dump(cache / f"{n}-{seed}.trees")
    print(seed, ts.num_sites, ts.num_trees, ts.num_nodes, flush=True)
    idx = tsls.Index(ts, alleles=["0", "1"])
    engine = Joint(ts, lambda x: x * 4e-4 / n, 4)
    for mask, stride, g in [("sparse", 3, 0.5), ("dense", 1, 2)]:
        typed = np.zeros_like(panel.typed)
        typed[np.flatnonzero(panel.typed)[::stride]] = True
        calls = np.where(typed, panel.targets.sum(axis=1), -1)
        results = tsls.diploid(
            idx, calls, ts.sites_position * (2 * g * 4e-4 / n), 0.0005
        )
        for i, pair in enumerate(panel.targets):
            p = results[i]
            q = engine.predict(calls[i], "hierarchy", g, g, 0.0005, samples=True)
            for label, dose, same in [
                ("inferred-all", p.dosage, p.same_phase),
                ("inferred-tips", q.gp @ np.arange(3), q.same),
            ]:
                scores = known.score(pair, typed, dose, same)
                yield [n, seed, mask, i, label, *scores.values()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--donors", type=int, choices=[128, 2048], default=128)
    n = parser.parse_args().donors
    name = "growth-inferred.csv" if n == 128 else "growth-inferred-large.csv"
    with (out / name).open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "donors seed mask target method typed hidden links switches rmse r2".split()
        )
        for seed in range(201, 207):
            writer.writerows(evaluate(seed, n))
            f.flush()
            print(seed, flush=True)
