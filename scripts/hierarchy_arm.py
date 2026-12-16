"""Run the historical compressed solver on the benchmark target only."""

import csv
import resource
import sys
import time
from pathlib import Path
import numpy as np
import tsls
import an_data


def evaluate(rank):
    tic = time.monotonic()
    name = "chr3-right-t30"
    a = an_data.load(name, None)
    ts = a.ts
    np.testing.assert_allclose(np.interp(ts.sites_position, a.bp, a.hazard), a.x)
    y = a.truth[3]
    np.testing.assert_array_equal(y[a.typed], a.q[6:8].sum(axis=0)[a.typed])
    calls = np.where(a.typed, y, -1)
    truth = np.diff(a.q[6, calls == 1]) == 0
    prep = time.monotonic() - tic
    tic = time.monotonic()
    idx = tsls.Index(ts, alleles=a.alleles)
    index = time.monotonic() - tic
    tic = time.monotonic()
    cpu = time.process_time()
    p = tsls.diploid(
        idx,
        calls,
        3 * a.hazard,
        0.04,
        positions=a.bp,
        rank=rank,
        model="hierarchy",
        local_fraction=0.5,
        block_size=96,
    )
    elapsed = time.monotonic() - tic
    cpu = time.process_time() - cpu
    err = y[~a.typed] - p.dosage[~a.typed]
    switches = np.count_nonzero((p.same_phase >= 0.5) != truth)
    if rank == 2:
        assert switches == 783 and len(truth) == 3165
        np.testing.assert_allclose(
            np.sqrt(err @ err / len(err)), 0.1579785326443284, atol=1e-10, rtol=0
        )
    return [
        name,
        3,
        rank,
        ts.num_samples,
        ts.num_sites,
        ts.num_edges,
        len(err),
        err @ err,
        len(truth),
        switches,
        np.square(p.same_phase - truth).sum(),
        prep,
        index,
        elapsed,
        cpu,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    ]


if __name__ == "__main__":
    row = evaluate(int(sys.argv[1]))
    with Path(sys.argv[2]).open("x") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            "arm target rank samples sites edges hidden sse links switches brier prep index wall cpu peak_mib".split()
        )
        w.writerow(row)
    print(row)
