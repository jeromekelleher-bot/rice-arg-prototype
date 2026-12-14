"""Interleaved end-to-end single-query CPU regression check on the pilot."""

import argparse
import time

import numpy as np
from lineage import root, schedule
from lineage_controls import selected
from lineage_rice import groups_for, load, pilot, write


def benchmark(arm, n):
    data = load(arm)
    m = selected()
    groups = groups_for(data, m.cap)
    p = data.panel
    plan = schedule(p.x, p.typed)
    libraries = [root / "before.so", root / "kernel.so"]
    rows = []
    for j in range(min(n, len(data.queries))):
        predictions = {}
        times = {}
        for k in [j % 2, 1 - j % 2]:
            begin = time.thread_time()
            predictions[k] = p.posterior(
                data.queries[j],
                plan,
                groups,
                m.g,
                m.l,
                m.mu,
                library=libraries[k],
            )
            times[k] = time.thread_time() - begin
        delta = np.max(abs(predictions[0] - predictions[1]))
        assert delta < 1e-10
        rows.append(
            {
                "arm": arm,
                "haplotype": j,
                "first": "before" if j % 2 == 0 else "after",
                "before_cpu": times[0],
                "after_cpu": times[1],
                "max_difference": delta,
            }
        )
        print(rows[-1], flush=True)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=10)
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--arm", default=pilot)
    args = parser.parse_args()
    rows = benchmark(args.arm, args.n)
    if args.save:
        write("benchmark-" + args.arm, rows)
