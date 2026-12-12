"""Estimate the effect of changing ancestor matching at fixed sample settings."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import rematch


def paired_effect(reference, mapped):
    """Inputs contain one mean squared dosage error for each diploid."""
    assert reference.shape == mapped.shape
    rng = np.random.default_rng(42)
    draws = rng.integers(len(reference), size=(10000, len(reference)))
    effects = np.sqrt(mapped[draws].mean(axis=1)) - np.sqrt(
        reference[draws].mean(axis=1)
    )
    low, high = np.quantile(effects, [0.025, 0.975])
    baseline = np.sqrt(reference.mean())
    treatment = np.sqrt(mapped.mean())
    return {
        "reference_rmse": baseline,
        "mapped_rmse": treatment,
        "delta_rmse": treatment - baseline,
        "paired_low": low,
        "paired_high": high,
        "improved_diploids": int(np.sum(mapped < reference)),
    }


def errors(job, truth, masks, calibration):
    report = json.loads((job / "validation.json").read_text())
    assert report["sites"] == truth.shape[1]
    scores = job / "scores"
    stats = json.loads((scores / "fixed.json").read_text())
    assert stats["tsls"] == "0.1.0a2"
    assert stats["label"] == calibration
    predictions = np.load(scores / f"{calibration}.npy", mmap_mode="r")
    squared = (predictions.sum(axis=1) - truth) ** 2
    result = {}
    for key, mask in masks.items():
        mse = squared[:, mask].mean(axis=1, dtype=np.float64)
        np.testing.assert_allclose(np.sqrt(mse.mean()), stats[key])
        result[key] = mse
    return result


def compare(root, label):
    out = root / "stages" / label
    with np.load(root.parent / "queries.npz") as data:
        truth = data["truth"]
        untyped = ~data["typed"]
    masks = {
        "dosage_rmse": untyped,
        "variable_rmse": untyped & (np.ptp(truth, axis=0) > 0),
    }
    default = root / "default"
    calibration = json.loads((default / "scores/fixed.json").read_text())["label"]
    rows = []
    for sample_map, reference, mapped in [
        ("default", default, out / "ancestors"),
        (label, root / label, out / "both"),
    ]:
        first = errors(reference, truth, masks, calibration)
        second = errors(mapped, truth, masks, calibration)
        for key in masks:
            row = {"ancestor_map": label, "sample_map": sample_map, "metric": key}
            row.update(paired_effect(first[key], second[key]))
            rows.append(row)
    with (out / "effects.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print((out / "effects.csv").read_text(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("label", choices=rematch.TREATMENTS[1:])
    args = parser.parse_args()
    compare(args.root, args.label)
