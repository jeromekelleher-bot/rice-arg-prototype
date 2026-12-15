"""Summarise complete pairs of upstream calibration runs."""

import csv
import json

import numpy as np
from an_data import cache, dev, load, out


def report():
    counts = {}
    baseline = {}
    rows = {}
    for name in dev:
        panel = load(name)
        mask = ~panel.typed
        counts[name] = int(mask.sum())
        errors = panel.beagle[:10, mask].astype(float) - panel.truth[:10, mask]
        baseline[name] = (errors**2).mean(axis=1)
        for path in sorted((cache / "train" / name).glob("*.json")):
            record = json.loads(path.read_text())
            key = tuple(record["model"])
            assert len(record["mse"]) == 10
            rows.setdefault(key, {})[name] = record["mse"]
        del panel
    assert len(rows) == 12 and all(len(r) == len(dev) for r in rows.values())

    def scores(row):
        means = [np.mean(row[name]) for name in dev]
        pooled = np.average(means, weights=list(counts.values()))
        return np.sqrt([*means, pooled])

    reference = scores(baseline)
    with (out / "calibration.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["model", "map", "g", "mu", *dev, "pooled_rmse", "ratio"])
        for key, row in [
            (("beagle", "", "", ""), baseline),
            *sorted(rows.items(), key=lambda item: scores(item[1])[-1]),
        ]:
            values = scores(row)
            writer.writerow(
                [
                    *key,
                    *(f"{v:.8f}" for v in values),
                    f"{values[-1] / reference[-1]:.6f}",
                ]
            )


if __name__ == "__main__":
    report()
