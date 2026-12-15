"""Interleave policies on the same thread, rotating their order by query."""

import itertools
import time

import numpy as np
import tsls
from ancestor_path import allele_table, checkpoint
from path_groups import write
from path_match import mu, query_data, recombination
from path_summary import read


def benchmark(reference):
    ts = checkpoint()
    index = tsls.Index(ts, alleles=np.asarray(allele_table(ts), dtype=object))
    engine = tsls.Viterbi(index)
    q, pos = query_data(True)
    r = recombination(pos)
    policies = ["stock", "random", "medoid"]
    orders = list(itertools.permutations(policies))
    options = {"stock": {}, "medoid": {"tie_break": "medoid"}, "random": {"seed": 1}}
    for p in policies:
        engine.run(q[-1], r, mu, **options[p])
    rows = []
    for j in range(24):
        options["random"]["seed"] = j + 1
        row = {"hap": j, "first": orders[j % 6][0]}
        for p in orders[j % 6]:
            begin = time.thread_time()
            match = engine.run(q[j], r, mu, **options[p])
            row[p] = time.thread_time() - begin
            assert len(match.parent) == 1 + int(reference[p, j]["switches"])
        rows.append(row)
    write("tie_benchmark", rows)


if __name__ == "__main__":
    reference = {(r["policy"], int(r["hap"])): r for r in read("validate-42-0.1")}
    benchmark(reference)
