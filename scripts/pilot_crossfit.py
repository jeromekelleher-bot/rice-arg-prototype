"""Cross-fit hyperparameter selection on the fixed grids, excluding adaptive trials."""

import argparse
import concurrent.futures
import json
from pathlib import Path

import beagle_trials
import numpy as np


def crossfit(errors):
    """Choose one setting per training fold and pool squared errors on its complement."""
    labels = sorted(errors)
    losses = np.stack([errors[key] for key in labels])
    indices = np.random.default_rng(42).permutation(losses.shape[1])
    held = np.empty_like(losses[0])
    selected = []
    for test in np.array_split(indices, 5):
        train = np.setdiff1d(indices, test)
        best = np.argmin(losses[:, train, 0].mean(axis=1))
        selected.append(labels[best])
        held[test] = losses[best, test]
    return {
        "selected": selected,
        "dosage_rmse": float(np.sqrt(held[:, 0].mean())),
        "variable_rmse": float(np.sqrt(held[:, 1].mean())),
        "candidates": len(labels),
    }


def losses(base, label):
    root = base / "tuning"
    with np.load(root / "queries.npz") as data:
        truth = data["truth"]
        masked = ~data["typed"]
        if label.startswith(("tree_nodes", "all_nodes", "conserving")):
            folder = root / "a2/baseline-grid"
            dosages = np.load(folder / f"{label}.npy").sum(axis=1)
        else:
            folder = root / "beagle"
            ids = json.loads((base / "panel.json").read_text())["masked"]
            dosages = beagle_trials.dosage(
                folder / f"{label}.vcf.gz", ids, data["pos"], data["alleles"]
            )
    variable = masked & (np.ptp(truth, axis=0) > 0)
    squared = (dosages - truth) ** 2
    values = np.stack(
        [squared[:, mask].mean(axis=1, dtype=float) for mask in [masked, variable]],
        axis=1,
    )
    stats = json.loads((folder / f"{label}.json").read_text())
    np.testing.assert_allclose(
        np.sqrt(values.mean(axis=0)), [stats["dosage_rmse"], stats["variable_rmse"]]
    )
    return values


def run(base):
    tune = base / "tuning"
    grids = {
        mode: [s.name() for s in beagle_trials.screen(mode)]
        for mode in ["phased", "unphased"]
    }
    grids["tsls"] = [
        path.stem for path in (tune / "a2/baseline-grid").glob("*_nodes-*.npy")
    ]
    grids["tsls"].extend(
        path.stem for path in (tune / "a2/baseline-grid").glob("conserving-*.npy")
    )
    assert len(grids["tsls"]) == 11
    results = {}
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        for name, labels in grids.items():
            tasks = {label: pool.submit(losses, base, label) for label in labels}
            results[name] = crossfit({k: t.result() for k, t in tasks.items()})
            print(name, results[name], flush=True)
    (tune / "beagle/crossfit.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    run(parser.parse_args().base)
