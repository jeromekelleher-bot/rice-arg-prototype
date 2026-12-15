"""Paired imputation and phasing against simulated haplotypes."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import msprime
import numpy as np
import tskit

import human_beagle
import known_arg
import smooth
from run import metrics


@dataclass
class Panel:
    ref: tskit.TreeSequence
    pos: np.ndarray
    donors: np.ndarray
    typed: np.ndarray
    targets: np.ndarray


def simulate(n, seed, scenario):
    demography = msprime.Demography()
    if scenario.startswith("growth"):
        demography.add_population(initial_size=1e6, growth_rate=np.log(100) / 200)
        demography.add_population_parameters_change(
            time=200, initial_size=10000, growth_rate=0
        )
    else:
        demography.add_population(initial_size=10000)
    ts = msprime.sim_ancestry(
        n // 2 + 8,
        demography=demography,
        sequence_length=2_000_000,
        recombination_rate=1e-8,
        random_seed=seed,
    )
    ts = msprime.sim_mutations(
        ts, rate=1.25e-8, model="binary", random_seed=seed + 1000
    )
    # Remove target lineages before constructing any copying states.
    ref = ts.simplify(ts.samples()[16:], filter_sites=False)
    ac = ref.genotype_matrix().sum(axis=1)
    keep = (ac > 0) & (ac < n)
    ref = ref.delete_sites(np.flatnonzero(~keep))
    donors = np.ascontiguousarray(ref.genotype_matrix(), dtype="i1")
    targets = ts.genotype_matrix(samples=ts.samples()[:16])[keep].T.reshape(8, 2, -1)
    pos = ref.sites_position.astype(int) + 1
    common = np.flatnonzero(np.minimum(ac[keep], n - ac[keep]) >= 0.05 * n)
    typed = np.zeros(len(pos), bool)
    stride = 12 if scenario in ("growth", "constant-sparse") else 4
    typed[common[::stride]] = True
    return Panel(ref, pos, donors, typed, targets)


def score(pair, typed, dose, same):
    truth = pair.sum(axis=0)
    first = pair[0, typed & (truth == 1)]
    links = np.diff(first) == 0
    assert same.shape == links.shape
    return dict(
        typed=typed.sum(),
        hidden=(~typed).sum(),
        links=len(links),
        switches=np.count_nonzero((same >= 0.5) != links),
        **metrics(truth[~typed], dose[~typed]),
    )


def evaluate(folder, jar, n, seed, scenario):
    panel = simulate(n, seed, scenario)
    typed = panel.typed
    calls = panel.targets.sum(axis=1)[:, typed]
    phase, dose = human_beagle.predict(
        folder, jar, panel.pos, panel.donors, typed, calls
    )
    sparse = smooth.Sparse.from_panel(panel.donors)
    markers = panel.donors[typed]
    x = (panel.pos - panel.pos[0]) * 4 * 10000 * 1e-8 / n
    for i, pair in enumerate(panel.targets):
        header = dict(n=n, seed=seed, target=i)
        het = calls[i] == 1
        same = np.diff(phase[i, typed][het]) == 0
        yield dict(**header, method="beagle", **score(pair, typed, dose[i], same))
        for cap in (2, 4):
            result = smooth.smooth(
                markers, x, typed, calls[i], 0.01, cap, sparse, merge=True
            )
            yield dict(
                **header,
                method=f"merge{cap}",
                **score(pair, typed, result.gp @ np.arange(3), result.same),
            )

    if n == 128:
        for mode in ("samples", "uniform", "weighted"):
            model = known_arg.template(panel, mode)
            for i, pair in enumerate(panel.targets):
                pred, same = model.infer(calls[i])
                yield dict(
                    n=n,
                    seed=seed,
                    target=i,
                    method=mode,
                    **score(pair, typed, pred, same),
                )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "scenario", choices=["constant", "growth", "constant-sparse", "growth-dense"]
    )
    parser.add_argument("n", type=int)
    parser.add_argument("seed", type=int)
    args = parser.parse_args()
    folder = args.folder / args.scenario / f"{args.n}-{args.seed}"
    folder.mkdir(exist_ok=True, parents=True)
    rows = list(
        evaluate(folder, Path("../work/beagle.jar"), args.n, args.seed, args.scenario)
    )
    with open(folder / "scores.csv", "w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
