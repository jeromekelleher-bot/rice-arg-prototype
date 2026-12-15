"""Reanalyse the fresh panel errors with NumPy alone."""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

out = Path("results/allnodes")


def read_pairs(path):
    data = defaultdict(dict)
    with path.open() as file:
        for record in csv.DictReader(file):
            key = record["design"], int(record["replicate"]), int(record["markers"])
            model = record["method"]
            if model in data[key]:
                raise ValueError(f"duplicate {key} {model}")
            data[key][model] = (int(record["calls"]), float(record["sse"]))
    labels = sorted(next(iter(data.values())))
    panels = []
    for design in ("pan", "split", "mix"):
        group = []
        for i in range(40, 70):
            masks = []
            for n in (25, 100):
                row = data[design, i, n]
                if sorted(row) != labels or len({v[0] for v in row.values()}) != 1:
                    raise ValueError("unpaired observations")
                masks.append([row[k][1] for k in labels])
            group.append(np.sum(masks, axis=0))
        panels.append(group)
    return labels, np.array(panels)


def estimate(loss, draws=1000000):
    """Resample within each design and keep both masks in a single panel."""
    n_designs, n_reps, n_methods = loss.shape
    totals = loss.sum((0, 1))
    excluded = totals - loss.reshape(-1, n_methods)
    rng = np.random.default_rng(20261215)
    boot = np.empty((draws, n_methods))
    for start in range(0, draws, 2000):
        batch = boot[start : start + 2000]
        counts = rng.multinomial(
            n_reps, np.full(n_reps, 1 / n_reps), size=(len(batch), n_designs)
        )
        batch[:] = counts.reshape(len(batch), -1) @ loss.reshape(-1, n_methods)
    return totals, excluded, boot


def report():
    labels, loss = read_pairs(out / "confirmation-pairs.csv")
    totals, excluded, boot = estimate(loss)
    comparisons = [
        ("true_conserving", "beagle"),
        ("inferred_conserving", "true_conserving"),
    ]
    for model in ["grand", "hierarchy"]:
        for source in ["true", "inferred"]:
            comparisons.append((f"{source}_{model}_all", f"{source}_conserving"))
            comparisons.append((f"{source}_{model}_all", f"{source}_{model}_samples"))
    with (out / "robustness.csv").open("w") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "method",
                "reference",
                "ratio",
                "lower95",
                "upper95",
                "min_leave_one_out",
                "max_leave_one_out",
            ]
        )
        for method, reference in comparisons:
            a, b = labels.index(method), labels.index(reference)
            ratio = np.sqrt(totals[a] / totals[b])
            ci = np.quantile(np.sqrt(boot[:, a] / boot[:, b]), [0.025, 0.975])
            loo = np.sqrt(excluded[:, a] / excluded[:, b])
            writer.writerow([method, reference, ratio, *ci, loo.min(), loo.max()])


if __name__ == "__main__":
    report()
