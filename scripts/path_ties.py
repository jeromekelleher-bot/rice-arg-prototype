"""Measure masked prediction sensitivity to ties in stock Viterbi."""

import concurrent.futures
import threading

import numpy as np
import tsls
from ancestor_path import allele_table, checkpoint
from path_groups import cache, write
from path_match import mu, query_data, recombination
from path_summary import column, comparison, read


def evaluate(repeats):
    ts = checkpoint()
    index = tsls.Index(ts, alleles=np.asarray(allele_table(ts), dtype=object))
    hidden = np.load(cache / "targets.npz")["hidden"]
    q, pos = query_data(True)
    truth = np.load(cache / "targets.npz")["truth"]
    r = recombination(pos)
    local = threading.local()

    def sample(job):
        i, j = job
        if not hasattr(local, "engine"):
            local.engine = tsls.Viterbi(index)
        seed = i * len(q) + j + 1
        match = local.engine.run(q[j], r, mu, seed=seed)
        h = match.matched_haplotype
        assert np.isin(h, [0, 1]).all()
        return {
            "repeat": i,
            "hap": j,
            "seed": seed,
            "errors": np.sum(h[hidden] != truth[j, hidden]),
            "observed_mismatches": np.sum(h[~hidden] != q[j, ~hidden]),
            "switches": len(match.parent) - 1,
        }

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        rows = []
        for i in range(repeats):
            subset = list(pool.map(sample, [(i, j) for j in range(len(q))]))
            print(i, sum(r["errors"] for r in subset), flush=True)
            rows.extend(subset)
            write("ties", rows)
    errors = column(rows, "errors").reshape(repeats, len(q))
    np.testing.assert_array_equal(
        errors[0], column(read("paths-seeded-masked"), "errors")
    )
    write(
        "tie_pairs",
        [
            dict(
                reference=m,
                **comparison(
                    errors.mean(0), column(read(f"paths-{m}-masked"), "errors")
                ),
            )
            for m in ("stock", "uniform", "local", "split")
        ],
    )


if __name__ == "__main__":
    evaluate(5)
