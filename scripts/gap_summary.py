"""Recompute paired comparisons and the decomposition of squared dosage error."""

import csv

import numpy as np
from copying_gap import data, out, pos, results, tune


def write(name, rows):
    with (results / name).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare(a, b):
    # One row per accession (or per independent simulation).
    ids = np.random.default_rng(42).integers(len(a), size=(10000, len(a)))
    delta = np.sqrt(a[ids].mean(1)) - np.sqrt(b[ids].mean(1))
    low, high = np.quantile(delta, [0.025, 0.975])
    return {
        "delta": np.sqrt(a.mean()) - np.sqrt(b.mean()),
        "lower": low,
        "upper": high,
        "wins": int((a < b).sum()),
    }


def simulation():
    s = np.genfromtxt(
        results / "simulation.csv",
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf8",
    )
    rows = []
    for markers in np.unique(s["markers"]):
        for rate in np.unique(s["rate"]):
            for error in np.unique(s["error"]):
                sub = s[
                    (s["markers"] == markers)
                    & (s["rate"] == rate)
                    & (s["error"] == error)
                ]
                scores = {}
                for model in ["true", "inferred", "leaf"]:
                    records = sub[sub["model"] == model]
                    np.testing.assert_array_equal(records["seed"], np.arange(1, 21))
                    scores[model] = records["mse"]
                for first, second in [
                    ("inferred", "true"),
                    ("true", "leaf"),
                    ("inferred", "leaf"),
                ]:
                    a, b = scores[first], scores[second]
                    rows.append(
                        dict(
                            markers=markers,
                            rate=rate,
                            error=error,
                            first=first,
                            second=second,
                            rmse_first=np.sqrt(a.mean()),
                            rmse_second=np.sqrt(b.mean()),
                            **compare(a, b),
                        )
                    )
    write("simulation-summary.csv", rows)


def rice():
    mask = ~data["typed"]
    y = data["truth"][:, mask]
    variable = np.ptp(y, axis=0) > 0
    assert y.shape == (50, 96156) and variable.sum() == 13799
    maf = np.diff(np.load(out / "index.npz")["offsets"])[mask] / 37870
    j = np.searchsorted(pos[data["typed"]], pos[mask])
    markers = np.r_[-np.inf, pos[data["typed"]], np.inf]
    dist = np.minimum(pos[mask] - markers[j], markers[j + 1] - pos[mask])
    groups = {
        "variable": variable,
        "constant": ~variable,
        "maf<1%": maf < 0.01,
        "maf1-5%": (maf >= 0.01) & (maf < 0.05),
        "maf>=5%": maf >= 0.05,
        "near<=500": dist <= 500,
        "mid500-2000": (dist > 500) & (dist <= 2000),
        "far>2000": dist > 2000,
    }
    baseline = np.load(tune / "a2/baseline-grid/tree_nodes-1e-05-0.001.npy").sum(axis=1)
    stock = np.load(out / "beagle.npy")
    losses = {}
    variable_losses = {}
    metrics = []
    strata = []
    for path in [None, *sorted(out.glob("*.npy"))]:
        name = "baseline" if path is None else path.stem
        pred = baseline if path is None else np.load(path)
        if name == "stock":
            np.testing.assert_array_equal(pred, stock)
        assert pred.shape == baseline.shape and np.isfinite(pred).all()
        assert pred.min() >= -1e-6 and pred.max() <= 2 + 1e-6
        squared = (pred[:, mask] - y) ** 2
        variable_losses[name] = squared[:, variable].mean(axis=1)
        losses[name] = squared.mean(axis=1)
        metrics.append(
            {
                "model": name,
                "rmse": np.sqrt(squared.mean()),
                "variable_rmse": np.sqrt(squared[:, variable].mean()),
                "sse": squared.sum(),
                "prediction_rms_vs_baseline": np.sqrt(
                    np.mean((pred[:, mask] - baseline[:, mask]) ** 2)
                ),
            }
        )
        for group, sites in groups.items():
            subset = squared[:, sites]
            strata.append(
                {
                    "model": name,
                    "group": group,
                    "n": subset.size,
                    "sse": subset.sum(),
                    "rmse": np.sqrt(subset.mean()),
                }
            )
        for dose in range(3):
            subset = squared[y == dose]
            strata.append(
                {
                    "model": name,
                    "group": f"dose{dose}",
                    "n": subset.size,
                    "sse": subset.sum(),
                    "rmse": np.sqrt(subset.mean()),
                }
            )
    write("rice.csv", metrics)
    write("strata.csv", strata)
    write(
        "accession-mse.csv",
        [
            {"row": i, **{model: score[i] for model, score in losses.items()}}
            for i in range(len(y))
        ],
    )
    sizes = []
    for line in (out / "union.stdout").read_text().splitlines():
        if line.startswith("IBS "):
            _, query, unique, kept = line.split()
            sizes.append(
                {"query": int(query), "distinct": int(unique), "retained": int(kept)}
            )
    assert len(sizes) == 100
    write("panels.csv", sizes)
    rows = []
    for first, loss in losses.items():
        for second in [
            "beagle",
            "baseline",
            "stock0",
            "full",
            "union",
            "exact-matched",
            "leaf-ibs-original",
            "leaf-ibs-matched",
            "tree-local-matched",
            "tree-nam,1.7534549252825783e-5,0.08",
        ]:
            if second in losses and first != second:
                rows.append(
                    dict(
                        first=first,
                        second=second,
                        **compare(loss, losses[second]),
                        **{
                            "variable_" + k: v
                            for k, v in compare(
                                variable_losses[first], variable_losses[second]
                            ).items()
                        },
                    )
                )
    write("paired.csv", rows)


if __name__ == "__main__":
    simulation()
    rice()
