"""Fixed-rate simulation comparison. Keep each replicate paired across treatments."""

import argparse
import csv
import itertools
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import tskit
from an_kernel import Kernel, models

base = Path("work/allnodes/sim")
designs = ["pan", "split", "mix"]


def proximity(full, ts, sites, held, donors):
    # For an ancestral donor average over its descendant reference haplotypes.
    result = np.zeros((len(held), ts.num_nodes, len(sites)))
    for k, j in enumerate(sites):
        pos = ts.sites_position[j]
        truth = full.at(pos)
        tree = ts.at(pos)
        values = result[:, :, k]
        values[:, ts.samples()] = [
            [truth.tmrca(int(u), int(v)) for v in donors] for u in held
        ]
        for u in tree.nodes(order="postorder"):
            if not tree.is_sample(u):
                values[:, u] = sum(
                    tree.num_samples(c) * values[:, c] for c in tree.children(u)
                ) / tree.num_samples(u)
    return result


def run(job):
    design, i = job
    folder = base / design / str(i)
    dest = folder / "fixed.csv"
    if dest.exists():
        return
    data = np.load(folder / "queries.npz")
    full = tskit.load(folder / "full.trees")
    y = data["truth"]
    with dest.with_suffix(".tmp").open("w") as file:
        writer = csv.writer(file, lineterminator="\n")
        for source in ["true", "inferred"]:
            ts = tskit.load(folder / f"{source}.trees")
            solver = Kernel(ts, lambda x: x * 4e-4 / 128)
            for typed in (25, 100):
                h = np.full_like(y, -1)
                obs = data["markers"][:typed]
                h[:, obs] = y[:, obs]
                hidden = np.flatnonzero(h[0] < 0)
                probes = hidden[np.linspace(0, len(hidden) - 1, 10, dtype=int)]
                dist = proximity(full, ts, probes, data["held"], data["donors"])
                for model, samples in itertools.product(models, [False, True]):
                    g = 1 if model == "global" else 0.5
                    local = 0 if model == "global" else 0.5
                    results = [
                        solver.run(
                            batch,
                            model,
                            "global",
                            g,
                            local,
                            0.01,
                            samples=samples,
                            sites=probes,
                        )
                        for batch in np.split(h, 6)
                    ]
                    pred = np.vstack([r.prediction for r in results])
                    posterior = np.vstack([r.posterior for r in results])
                    np.testing.assert_allclose(
                        posterior.sum(axis=1), 1, atol=1e-9, rtol=0
                    )
                    error = (pred - y)[:, hidden]
                    dosage = error[::2] + error[1::2]
                    tmrca = np.mean((posterior * dist).sum(axis=1))
                    writer.writerow(
                        [
                            design,
                            i,
                            source,
                            typed,
                            model,
                            int(samples),
                            dosage.size,
                            np.sum(dosage**2),
                            np.sum(error**2),
                            tmrca,
                        ]
                    )
    dest.with_suffix(".tmp").replace(dest)
    print(design, i, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(run, itertools.product(designs, range(10, 40))))
