"""Descriptive associations between posterior donor composition and dosage error."""

import csv
from pathlib import Path

import numpy as np
from an_data import cache, dev, out


def association(name, model):
    data = np.load(
        Path("../rice-data/run/dev/tuning/queries.npz")
        if name == "pilot"
        else Path("work/weights/chr2-left-t24.npz")
    )
    beagle = np.load(
        "work/gap/beagle.npy"
        if name == "pilot"
        else "work/weights/chr2-left-t24/beagle.npy",
        mmap_mode="r",
    )
    section = slice(None) if name == "pilot" else slice(-100000, None)
    y = data["truth"][:2, section]
    valid = ~data["typed"][section]
    with np.load(cache / f"diagnostics-{name}-{model}-None.npz") as result:
        st = result["stats"]
        pred = result["pred"]
        flow = result["flow"]

    def dosage(p):
        return p[::2] + p[1::2]

    error = (dosage(pred) - y) ** 2
    reference = (beagle[:2, section].astype(float) - y) ** 2
    mass = dosage(st[:, 7] + st[:, 8])
    # Donor time and expiry conditional on ancestral copying remove the
    # mechanical correlation with the amount of sample copying.
    features = {
        "internal_mass": mass / 2,
        "conditional_time": dosage(st[:, 1]) / mass,
        "conditional_short": dosage(st[:, 7]) / mass,
        "depth": dosage(st[:, 2]) / 2,
        "effective_donors": dosage(1 / st[:, 4]) / 2,
        "departures": dosage(flow[:, 0]) / 2,
    }
    for feature, values in features.items():
        # Exact zeros can tie across quantiles. Keep equal values together.
        bounds = np.unique(np.quantile(values[:, valid], [0.25, 0.5, 0.75]))
        rank = np.searchsorted(bounds, values)
        for k in range(len(bounds) + 1):
            mask = (rank == k) & valid
            if mask.any():
                yield [
                    name,
                    model,
                    feature,
                    k,
                    int(mask.sum()),
                    values[mask].mean(),
                    np.sqrt(error[mask].mean()),
                    np.sqrt(reference[mask].mean()),
                    (error - reference)[mask].mean(),
                ]


if __name__ == "__main__":
    rows = []
    for name in dev:
        for model in ["conserving", "tree_nodes"]:
            rows.extend(association(name, model))
    with (out / "posterior-associations.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "interval",
                "model",
                "feature",
                "group",
                "calls",
                "mean_value",
                "rmse",
                "beagle",
                "excess_mse",
            ]
        )
        w.writerows(rows)
