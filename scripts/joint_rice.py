"""End-to-end diploid prediction on donor-only rice ARGs."""

import argparse
import csv
import resource
import time
import numpy as np
import tsls
import an_data


def evaluate(name, size, targets, rank, model, tolerance=None):
    start = time.monotonic()
    a = an_data.load(name, size)
    ts = a.ts
    print(name, ts.num_nodes, ts.num_sites, ts.num_edges, flush=True)
    t = time.monotonic()
    idx = tsls.Index(ts, alleles=a.alleles)
    print("index", time.monotonic() - t, flush=True)
    for i in targets:
        cpu = time.process_time()
        t = time.monotonic()
        y = a.truth[i]
        p = tsls.diploid(
            idx,
            np.where(a.typed, y, -1),
            3 * a.hazard,
            0.04,
            positions=a.bp,
            rank=rank,
            merge_tolerance=tolerance,
            model=model,
            block_size=96,
        )
        elapsed = time.monotonic() - t
        cpu = time.process_time() - cpu
        h = ~a.typed
        het = a.typed & (y == 1)
        same = np.diff(a.q[2 * i, het]) == 0
        row = [
            name,
            len(y),
            rank,
            model,
            i,
            h.sum(),
            np.sqrt(np.mean((p.dosage[h] - y[h]) ** 2)),
            len(same),
            np.count_nonzero(same != (p.same_phase >= 0.5)),
            elapsed,
            time.monotonic() - start,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        ]
        if tolerance is not None:
            stats = p.reductions
            ranks = stats[:, :, 0]
            kept = ranks[ranks > 0]
            row.extend(
                [tolerance, cpu, len(kept), kept.sum(), int(stats[:, :, 2].sum())]
            )
            with open(
                f"work/joint/adaptive-{name}-{len(y)}-{rank}-{model}-{i}.csv", "w"
            ) as f:
                writer = csv.writer(f, lineterminator="\n")
                writer.writerow(
                    "panel sites rank method target hidden rmse links switches solve_s elapsed_s peak_mib tolerance solve_cpu_s reductions rank_sum forced".split()
                )
                writer.writerow(row)
            print(row, flush=True)
            continue
        print(row, flush=True)
        with open(f"work/joint/rice-{name}-{len(y)}-{rank}-{model}-{i}.csv", "w") as f:
            csv.writer(f, lineterminator="\n").writerow(row)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("size", type=int)
    p.add_argument("rank", type=int)
    p.add_argument("model")
    p.add_argument("targets", type=int, nargs="+")
    p.add_argument("--tolerance", type=float)
    args = p.parse_args()
    evaluate(
        args.name,
        args.size or None,
        args.targets,
        args.rank,
        args.model,
        args.tolerance,
    )
