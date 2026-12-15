"""Run native joint inference, including a subset of typed singleton sites."""

import csv
import sys
import numpy as np
import tsls
import tskit
from inheritance_screen import weights
from joint_terminal import cache
from joint_terminal_report import cohort, results


def evaluate(seed, writer):
    truth = np.load(cache / f"{seed}.npy")
    for model in ["map", "true"]:
        ts = tskit.load(cache / f"{seed}-{model}.trees")
        ac = ts.genotype_matrix().sum(axis=1)
        n = ts.num_samples
        sites, prior = weights(ts, ac)
        mask = np.zeros(len(ac), bool)
        mask[np.flatnonzero(np.minimum(ac, n - ac) >= 0.05 * n)[::4]] = True
        mask[sites[::4]] = True
        hidden = sites[~mask[sites]]
        rho = -np.expm1(-np.diff(ts.sites_position, prepend=0) * (4 * 4e-4 / n))
        rho[0] = 0
        solver = tsls.Diploid(tsls.Index(ts, alleles=["0", "1"]), model="conserving")
        for method in ["copy", "half", "spectrum", "edge"]:
            p = np.ones(len(ac))
            p[sites] = prior[method]
            for i, h in enumerate(truth):
                y = h.sum(axis=0)
                calls = np.where(mask, y, -1)
                same = np.diff(h[0, calls == 1]) == 0
                res = solver.run(calls, rho, 0.0005, rank=4, terminal_inheritance=p)
                loss = (y - res.dosage) ** 2
                writer.writerow(
                    [
                        seed,
                        cohort(seed),
                        model,
                        i,
                        method,
                        (~mask).sum(),
                        loss[~mask].sum(),
                        len(hidden),
                        loss[hidden].sum(),
                        len(same),
                        np.sum((res.same_phase >= 0.5) != same),
                    ]
                )
        print(seed, model, flush=True)


if __name__ == "__main__":
    with (results / f"inheritance-sim-{sys.argv[1]}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "seed cohort model target method hidden sse singletons singleton_sse links switches".split()
        )
        for seed in range(701 + int(sys.argv[1]), 713, 3):
            evaluate(seed, writer)
            f.flush()
