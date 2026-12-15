"""Lock sample-only candidates on two chr2 intervals before transfer."""

import csv

import numpy as np
from weights_project import run
from weights_run import inputs, pilot, root

dev_arm = "chr2-left-t24"
settings = [
    "ibs-" + m
    for m in ["fixed", "pool1", "pool5", "pool21", "pool110", "cm1", "cm5", "cm10"]
] + ["seed-fixed", "seed-pool110"]
grid = [
    f"ibs-pool110-{r}-{mu}-0"
    for r in [0.5, 1, 2]
    for mu in [0.04, 0.08, 0.12]
    if (r, mu) != (1, 0.08)
]
mix = [f"ibs-pool110-1-0.08-{x}" for x in [0.001, 0.01, 0.1, 0.5]]
results = root.parents[1] / "results/weights"


def score(arm, methods, limit):
    dev = arm != pilot
    run(arm, methods, limit, dev)
    data, _, _, _, inv = inputs(arm)
    mask = ~data["typed"]
    if dev:
        mask = mask[-100000:]
    truth = data["truth"][:limit, -len(mask) :][:, mask]
    rows = []
    for method in methods:
        path = root / arm / (("dev-" if dev else "projection-") + method)
        p = np.stack([np.load(path / f"{i}.npy")[mask] for i in inv[: limit * 2]])
        mse = ((p.reshape(limit, 2, -1).sum(1) - truth) ** 2).mean(axis=1, dtype=float)
        rows.append(
            {
                "arm": arm,
                "method": method,
                "train": np.sqrt(mse[:10].mean()),
                "remaining": np.sqrt(mse[10:].mean()) if limit > 10 else "",
            }
        )
    return rows


if __name__ == "__main__":
    results.mkdir(exist_ok=True, parents=True)
    records = []
    for arm in [pilot, dev_arm]:
        records.extend(score(arm, settings + grid, 50))
        records.extend(score(arm, mix, 10))
        with (results / "development.csv").open("w") as f:
            writer = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
