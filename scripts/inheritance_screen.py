"""Screen branch priors at hidden, unambiguously terminal donor singletons."""

import csv
import numpy as np
import tskit
from inheritance import edge_probability
from joint_terminal import cache, out
from joint_terminal_report import scale, cohort, results


def weights(ts, ac):
    j = ts.mutations_site
    counts = np.bincount(j, minlength=ts.num_sites)
    sample = ts.mutations_node < ts.num_samples
    clean = (counts[j] == 1) & sample & (ac[j] == 1)
    edges = ts.mutations_edge[clean]
    assert np.all(edges >= 0)
    span = ts.edges_right[edges] - ts.edges_left[edges]
    expected = span * len(edges) / ts.num_samples / ts.sequence_length
    local = np.bincount(edges)[edges]
    prior = scale(ac, ts.num_samples)
    return j[clean], {
        "copy": 1.0,
        "half": 0.5,
        "spectrum": prior,
        "edge": edge_probability(prior, local, expected),
        "edge-half": edge_probability(0.5, local, expected),
    }


if __name__ == "__main__":
    with (results / "inheritance-screen.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("seed cohort model mask method n sse".split())
        for seed in [*range(701, 713), *range(801, 805), *range(901, 909)]:
            y = np.load(cache / f"{seed}.npy").sum(axis=1)
            for model in ["true", "map"]:
                ts = tskit.load(cache / f"{seed}-{model}.trees")
                ac = ts.genotype_matrix().sum(axis=1)
                sites, params = weights(ts, ac)
                for mask in ("dense", "sparse"):
                    p = np.load(out / f"{seed}-{model}-{mask}.npz")["dosage"][:, sites]
                    for name, v in params.items():
                        writer.writerow(
                            [
                                seed,
                                cohort(seed),
                                model,
                                mask,
                                name,
                                len(sites),
                                np.sum((v * p - y[:, sites]) ** 2),
                            ]
                        )
