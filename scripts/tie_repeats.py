"""Repeat the stochastic ablations with a common seed schedule."""

import concurrent.futures
import threading

import numpy as np
import tsls
from ancestor_path import allele_table, checkpoint
from path_groups import cache, write
from path_match import mu, recombination
from path_summary import read
from tie_experiment import rules


def run():
    ts = checkpoint()
    index = tsls.Index(ts, alleles=np.asarray(allele_table(ts), dtype=object))
    data = np.load(cache / "targets.npz")
    truth, hidden, pos = data["truth"], data["hidden"], data["pos"]
    q = truth.copy()
    q[:, hidden] = -1
    r = recombination(pos)
    local = threading.local()
    baseline = np.array(
        [
            float(row["score"])
            for row in read("probe-42-0.1")
            if row["policy"] == "stock"
        ]
    )
    rows = []

    def match(j):
        if not hasattr(local, "engine"):
            local.engine = tsls.Viterbi(index)
        seed = 100 * rep + j + 1
        # The probe decodes the selector separately from the stream.
        path = local.engine.run(
            q[j], r, mu, seed=20000 + rules.index(policy) * 1000 + seed
        )
        h = path.matched_haplotype
        cuts = np.searchsorted(pos, path.left[:-1])
        mismatch = np.count_nonzero((h != truth[j]) & ~hidden)
        switch_prob = r[cuts] / ts.num_nodes
        cost = np.log(
            switch_prob / (1 - r[cuts] + switch_prob)
        ).sum() + mismatch * np.log(mu / (1 - mu))
        np.testing.assert_allclose(cost, baseline[j], rtol=0, atol=1e-8)
        return {
            "policy": policy,
            "repeat": rep,
            "hap": j,
            "seed": seed,
            "errors": int(np.sum(h[hidden] != truth[j, hidden])),
        }

    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        for rep in range(3):
            for policy in ("listed", "endpoint", "predecessor"):
                part = list(pool.map(match, range(len(q))))
                rows.extend(part)
                write("tie_repeats", rows)
                print(policy, rep, sum(row["errors"] for row in part), flush=True)


if __name__ == "__main__":
    run()
