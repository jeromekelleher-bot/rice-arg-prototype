"""Score paired imputation calls. Resample accessions jointly across arms."""

import csv

import numpy as np
from weights_inputs import arms, base, root
from weights_run import inputs
from weights_tune import results


def write(name, rows):
    with (results / (name + ".csv")).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dosage(arm, method, inv):
    path = root / arm
    if method == "beagle":
        return np.load(path / "beagle.npy", mmap_mode="r")
    if method in ("baseline", "rematched"):
        source = (
            base
            / "tuning/a2/arms/uniform"
            / arm
            / "assessment/tree_nodes-1e-05-0.001"
            / method
        )
        return np.stack([np.load(source / f"{i}.npy") for i in range(50)])
    source = path / (
        "ibs-uniform-tree_nodes" if method == "calibrated" else "projection-" + method
    )
    return np.stack(
        [
            np.load(source / f"{a}.npy") + np.load(source / f"{b}.npy")
            for a, b in inv.reshape(-1, 2)
        ]
    )


def comparisons(errors):
    pairs = []
    indices = np.random.default_rng(42).integers(50, size=(10000, 50))
    for arm, methods in errors.items():
        for key, a in methods.items():
            for control in [
                "baseline",
                "beagle",
                "ibs-fixed",
                "ibs-pool110",
                "calibrated",
            ]:
                if key == control or control not in methods:
                    continue
                b = methods[control]
                delta = np.sqrt(a[indices].mean(1)) - np.sqrt(b[indices].mean(1))
                lo, hi = np.quantile(delta, [0.025, 0.975])
                pairs.append(
                    {
                        "arm": arm,
                        "method": key,
                        "reference": control,
                        "difference": np.sqrt(a.mean()) - np.sqrt(b.mean()),
                        "lower": lo,
                        "upper": hi,
                        "wins": int((a < b).sum()),
                    }
                )
    return pairs


def score(arm, methods, load_dosage=dosage):
    data, _panels, cm, _, inv = inputs(arm)
    mask = ~data["typed"]
    typed = cm[~mask]
    i = np.searchsorted(typed, cm)
    dist = np.minimum(
        abs(cm - typed[np.maximum(0, i - 1)]),
        abs(cm - typed[np.minimum(len(typed) - 1, i)]),
    )
    cache = np.load(root / arm / "index.npz")
    maf = np.diff(cache["offsets"]) / float(cache["n"])
    y = data["truth"]
    variable = np.ptp(y, axis=0) > 0
    groups = {
        "all": np.ones(len(mask), bool),
        "variable": variable,
        "maf<.01": maf < 0.01,
        "maf.01-.05": (maf >= 0.01) & (maf < 0.05),
        "maf>=.05": maf >= 0.05,
        "distance<.001": dist < 0.001,
        "distance.001-.01": (dist >= 0.001) & (dist < 0.01),
        "distance>=.01": dist >= 0.01,
    }
    block = data["pos"] // 1000000
    rows = []
    blocks = []
    calibration = []
    errors = {}
    for method in methods:
        p = load_dosage(arm, method, inv)
        assert p.shape == y.shape and p.min() >= -1e-6 and p.max() <= 2.000001
        totals = np.zeros(len(mask))
        matches = np.zeros(len(mask))
        sums = np.zeros((3, len(mask)))
        individual = np.zeros(50)
        bins = np.zeros((3, 10))
        truth = np.zeros((3, 3))
        for a in range(0, len(mask), 20000):
            sl = slice(a, a + 20000)
            obs = y[:, sl].astype(float)
            pred = p[:, sl].astype(float)
            include = mask[sl]
            sq = (pred - obs) ** 2
            totals[sl] = sq.sum(0)
            matches[sl] = (np.rint(pred) == obs).sum(0)
            individual += sq[:, include].sum(1)
            u = obs - obs.mean(0)
            v = pred - pred.mean(0)
            sums[:, sl] = [(u * v).sum(0), (u * u).sum(0), (v * v).sum(0)]
            idx = np.clip((pred[:, include] * 5).astype(int), 0, 9).ravel()
            g = obs[:, include].astype(int).ravel()
            for j, values in enumerate([None, pred[:, include].ravel(), g]):
                bins[j] += np.bincount(idx, weights=values, minlength=10)
            for j, values in enumerate(
                [None, sq[:, include].ravel(), (np.rint(pred[:, include]).ravel() == g)]
            ):
                truth[j] += np.bincount(g, weights=values, minlength=3)
        errors[method] = individual / mask.sum()
        for group, m in groups.items():
            keep = mask & m
            if keep.any():
                xy, xx, yy = sums[:, keep].sum(1)
                count = int(keep.sum()) * 50
                rows.append(
                    {
                        "arm": arm,
                        "method": method,
                        "group": group,
                        "calls": count,
                        "rmse": np.sqrt(totals[keep].sum() / count),
                        "concordance": matches[keep].sum() / count,
                        "within_r2": xy**2 / (xx * yy) if xx * yy else "",
                    }
                )
        for j, (count, sse, hits) in enumerate(truth.T):
            rows.append(
                {
                    "arm": arm,
                    "method": method,
                    "group": f"truth{j}",
                    "calls": int(count),
                    "rmse": np.sqrt(sse / count),
                    "concordance": hits / count,
                    "within_r2": "",
                }
            )
        for j, (count, est, obs) in enumerate(bins.T):
            if count:
                calibration.append(
                    {
                        "arm": arm,
                        "method": method,
                        "bin": j,
                        "calls": int(count),
                        "predicted": est / count,
                        "observed": obs / count,
                    }
                )
        for j in np.unique(block):
            keep = mask & (block == j)
            if keep.any():
                blocks.append(
                    {
                        "arm": arm,
                        "method": method,
                        "mb": int(j),
                        "sites": int(keep.sum()),
                        "rmse": np.sqrt(totals[keep].mean() / 50),
                    }
                )
        print(arm, method, np.sqrt(errors[method].mean()), flush=True)
        del p
    return rows, blocks, calibration, errors, int(mask.sum())


def summary(methods):
    all_rows = []
    all_blocks = []
    calibration = []
    errors = {}
    sites = {}
    for arm in arms:
        rows, blocks, cals, errors[arm], sites[arm] = score(arm, methods)
        all_rows.extend(rows)
        all_blocks.extend(blocks)
        calibration.extend(cals)
    for name, subset in [("transfer", arms[1:]), ("all", arms)]:
        sites[name] = sum(sites[a] for a in subset)
        errors[name] = {
            key: sum(errors[a][key] * sites[a] for a in subset) / sites[name]
            for key in methods
        }
    write("strata", all_rows)
    write("blocks", all_blocks)
    write("calibration", calibration)
    write("paired", comparisons(errors))
    write(
        "rmse",
        [
            dict(
                arm=a,
                sites=sites[a],
                **{k: np.sqrt(v.mean()) for k, v in values.items()},
            )
            for a, values in errors.items()
        ],
    )
    write(
        "accessions",
        [
            dict(arm=a, index=i, **{k: np.sqrt(v[i]) for k, v in values.items()})
            for a, values in errors.items()
            for i in range(50)
        ],
    )


if __name__ == "__main__":
    methods = [
        "baseline",
        "rematched",
        "beagle",
        "ibs-fixed",
        "ibs-pool110",
        "seed-pool110",
        "ibs-pool110-2-0.12-0",
    ]
    if all(
        len(list((root / arm / "ibs-uniform-tree_nodes").glob("*.npy")))
        == len(np.load(root / arm / "panels.npz")["ibs"])
        for arm in arms
    ):
        methods.append("calibrated")
    summary(methods)
