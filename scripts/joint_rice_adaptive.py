"""Paired CPU and accuracy measurements for two-target native batches."""

import csv
import time

import numpy as np
import tsls

import an_data
from joint_report import out


def evaluate(name):
    a = an_data.load(name, 10000)
    idx = tsls.Index(a.ts, alleles=a.alleles)
    targets = [3, 5]
    calls = np.where(a.typed, a.truth[targets], -1)
    for rank in [2, 4]:
        for tolerance in [None, 0.001]:
            start = time.process_time()
            results = tsls.diploid(
                idx,
                calls,
                3 * a.hazard,
                0.04,
                positions=a.bp,
                rank=rank,
                block_size=96,
                merge_tolerance=tolerance,
            )
            elapsed = time.process_time() - start
            for i, p in zip(targets, results, strict=True):
                truth = a.truth[i]
                hidden = ~a.typed
                rmse = np.sqrt(np.mean((truth[hidden] - p.dosage[hidden]) ** 2))
                same = np.diff(a.q[2 * i, a.typed & (truth == 1)]) == 0
                switches = np.count_nonzero(same != (p.same_phase >= 0.5))
                retained = forced = ""
                if p.reductions is not None:
                    ranks = p.reductions[:, :, 0]
                    if np.any(ranks):
                        retained = ranks[ranks > 0].mean()
                        forced = p.reductions[:, :, 2].sum()
                yield [
                    name,
                    i,
                    rank,
                    tolerance,
                    rmse,
                    len(same),
                    switches,
                    retained,
                    forced,
                    elapsed,
                ]


if __name__ == "__main__":
    with (out / "adaptive-rice.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "panel target rank tolerance rmse links switches mean_rank forced batch_cpu_s".split()
        )
        for name in ["pilot", "distal"]:
            writer.writerows(evaluate(name))
            f.flush()
