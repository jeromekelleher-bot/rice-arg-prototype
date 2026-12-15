"""Re-score the same panels against training-selected Beagle short-window settings."""

import csv
from collections import defaultdict

import numpy as np
from an_beagle import base, densities, out
from an_pairs import designs
from an_sim_report import bootstrap, compare, panel


def benchmark():
    trials = {
        "beagle": "beagle-training.csv",
        "unclustered": "unclustered-training.csv",
        "short": "short-training.csv",
    }
    loss = {n: {} for n in densities}
    for key, path in trials.items():
        with (out / path).open() as f:
            for row in csv.DictReader(f):
                if row["selected"] == "1" and row.get("source", "beagle") == "beagle":
                    loss[int(row["typed"])][key] = float(row["rmse"])
    assert all(len(v) == 3 for v in loss.values())
    return {n: min(v, key=v.get) for n, v in loss.items()}


def estimates(design, i, chosen):
    values = panel(design, i)
    for tag in ("short", "unclustered"):
        with (base / design / str(i) / (tag + ".csv")).open() as f:
            for n, label, calls, sse in csv.reader(f):
                values[int(n), label] = int(calls), float(sse)
    for n in densities:
        values[n, "expanded"] = values[n, chosen[n]]
    return values


def write():
    chosen = benchmark()
    print("Selected", chosen)
    data = {(d, i): estimates(d, i, chosen) for d in designs for i in range(10, 40)}
    columns = [
        "design",
        "typed",
        "numerator",
        "denominator",
        "calls",
        "rmse",
        "reference",
        "ratio",
        "lower95",
        "upper95",
        "wins",
        "pairs",
    ]
    rows = defaultdict(list)
    for design in ["pooled", *designs]:
        ids = [k for k in data if k[0] == design or design == "pooled"]
        indices = bootstrap(len(ids) // 30)
        for mask in ("both", *densities):
            ns = densities if mask == "both" else (mask,)
            keys = {m for n, m in data[ids[0]] if n == ns[0]}
            table = {
                key: np.array(
                    [np.sum([data[k][n, key] for n in ns], axis=0) for k in ids]
                )
                for key in keys
            }
            for key, values in sorted(table.items()):
                if key == "expanded" or key.startswith("fixed_"):
                    continue
                tag = "local" if key.startswith("calibrated_") else "native"
                rows[tag].append(
                    [
                        design,
                        mask,
                        key,
                        "expanded",
                        *compare(values, table["expanded"], indices),
                    ]
                )
            for key in ("cluster_only", "step_only", "unclustered", "short"):
                rows["native"].append(
                    [
                        design,
                        mask,
                        key,
                        "beagle",
                        *compare(table[key], table["beagle"], indices),
                    ]
                )
    for tag, values in rows.items():
        with (out / f"expanded-{tag}.csv").open("w") as file:
            w = csv.writer(file, lineterminator="\n")
            w.writerow(columns)
            w.writerows(values)
    with (out / "expanded-replicates.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "design",
                "replicate",
                "typed",
                "method",
                "calls",
                "expanded_sse",
                "unclustered_sse",
                "short_sse",
            ]
        )
        for (design, i), values in data.items():
            for n in densities:
                w.writerow(
                    [
                        design,
                        i,
                        n,
                        chosen[n],
                        *values[n, "expanded"],
                        values[n, "unclustered"][1],
                        values[n, "short"][1],
                    ]
                )


if __name__ == "__main__":
    write()
