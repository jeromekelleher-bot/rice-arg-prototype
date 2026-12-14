"""Compare tie rules while holding the Viterbi objective fixed."""

import argparse
import concurrent.futures
import threading
import time

import numpy as np
import tskit
import tsls
from ancestor_path import allele_table, checkpoint
from path_groups import cache, write
from path_match import mu, recombination

rules = [
    "random",
    "youngest",
    "oldest",
    "first",
    "listed",
    "endpoint",
    "predecessor",
    "recorded",
    "medoid",
    "largest",
    "min_id",
    "branch",
    "medoid_high",
    "max_id",
]


def evaluate(mask_seed, fraction, policies, workers, probe, arm):
    ts = checkpoint() if arm is None else tskit.load(cache / f"{arm}.trees")
    index = tsls.Index(ts, alleles=np.asarray(allele_table(ts), dtype=object))
    data = np.load(cache / ("targets.npz" if arm is None else f"{arm}.npz"))
    truth = data["truth"]
    pos = data["pos"]
    hidden = data["hidden"].copy()
    if arm is not None or mask_seed != 42 or fraction != 0.1:
        hidden[:] = False
        rng = np.random.default_rng(mask_seed)
        hidden[
            rng.choice(
                np.arange(1, len(pos) - 1), int(len(pos) * fraction), replace=False
            )
        ] = True
    q = truth.copy()
    q[:, hidden] = -1
    r = recombination(pos)
    local = threading.local()
    tag = (
        "residual"
        if "max_id" in policies
        else "central"
        if probe and "medoid" in policies
        else "probe"
        if probe
        else "validate"
    ) + f"-{mask_seed}-{fraction:g}"
    if arm is not None:
        tag += f"-{arm}"
    scores = []
    rows = []

    def match(j):
        if not hasattr(local, "engine"):
            local.engine = tsls.Viterbi(index)
        options = {}
        if policy == "random" or (probe and policy != "stock"):
            options["seed"] = rules.index(policy) * 1000 + j + 1
        elif policy != "stock":
            options["tie_break"] = policy
        t = time.thread_time()
        path = local.engine.run(q[j], r, mu, **options)
        cpu = time.thread_time() - t
        h = path.matched_haplotype
        cuts = np.searchsorted(pos, path.left[:-1])
        mismatch = np.count_nonzero((h != truth[j]) & ~hidden)
        switch_prob = r[cuts] / ts.num_nodes
        cost = np.log(
            switch_prob / (1 - r[cuts] + switch_prob)
        ).sum() + mismatch * np.log(mu / (1 - mu))
        if policy == "stock":
            scores.append((j, cost))
        else:
            np.testing.assert_allclose(cost, baseline[j], rtol=0, atol=1e-8)
        fn = np.sum((truth[j] == 1) & (h == 0) & hidden)
        fp = np.sum((truth[j] == 0) & (h == 1) & hidden)
        idx = np.searchsorted(path.left[::-1], pos[hidden], side="right") - 1
        age = ts.nodes_time[path.parent[::-1][idx]]
        return {
            "policy": policy,
            "hap": j,
            "errors": fn + fp,
            "fn": fn,
            "fp": fp,
            "age": age.mean(),
            "switches": len(cuts),
            "observed": mismatch,
            "score": cost,
            "cpu": cpu,
        }

    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        for policy in policies:
            part = list(pool.map(match, range(len(q))))
            if policy == "stock":
                baseline = dict(scores)
            rows.extend(part)
            write(tag, rows)
            print(
                tag,
                policy,
                *[
                    sum(row[k] for row in part)
                    for k in ("errors", "fn", "fp", "switches", "observed")
                ],
                np.mean([row["age"] for row in part]),
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--residual", action="store_true")
    parser.add_argument("--central", action="store_true")
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--arm")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--fraction", type=float, default=0.1)
    args = parser.parse_args()
    policies = ["random", "medoid"]
    if args.central:
        policies = rules[8:12]
    elif args.residual:
        policies = rules[12:]
    elif args.probe:
        policies = rules[:8]
    evaluate(
        args.seed,
        args.fraction,
        ["stock", *policies],
        args.workers,
        args.probe or args.central or args.residual,
        args.arm,
    )
