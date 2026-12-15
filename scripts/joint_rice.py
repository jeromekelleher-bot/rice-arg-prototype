"""End-to-end diploid prediction on donor-only rice ARGs."""

import argparse
import csv
import resource
import time
import numpy as np
import tsls
import an_data


def evaluate(name, size, targets, rank, model):
    start = time.monotonic()
    a = an_data.load(name, size)
    ts = a.ts
    print(name, ts.num_nodes, ts.num_sites, ts.num_edges, flush=True)
    t = time.monotonic()
    idx = tsls.Index(ts, alleles=a.alleles)
    print("index", time.monotonic() - t, flush=True)
    for i in targets:
        t = time.monotonic()
        y = a.truth[i]
        p = tsls.diploid(
            idx,
            np.where(a.typed, y, -1),
            3 * a.hazard,
            0.04,
            positions=a.bp,
            rank=rank,
            model=model,
            block_size=96,
        )
        elapsed = time.monotonic() - t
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
    args = p.parse_args()
    evaluate(args.name, args.size or None, args.targets, args.rank, args.model)
