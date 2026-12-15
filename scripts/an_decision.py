"""Paired one-percent decision on frozen chromosome transfer predictions."""

import csv
from collections import defaultdict

import numpy as np
from an_data import out
from an_transfer import arms, batches, candidates, rematched, root
from weights_run import inputs
from weights_run import root as source


def interval(errors, ref, draws, comparisons):
    ratios = np.sqrt(errors[draws].sum(1) / ref[draws].sum(1))
    tail = 0.025 / comparisons
    return np.quantile(ratios, [tail, 1 - tail])


def decision(lower, upper):
    if upper < 1.01:
        return "meets"
    if lower > 1.01:
        return "fails"
    return "inconclusive"


def save(stem, rows):
    with (out / (stem + ".csv")).open("w") as file:
        w = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def summarize(name, settings, tables):
    arm = name.removesuffix("-rematch")
    data, _, cm, _, _ = inputs(arm)
    mask = ~data["typed"]
    y = data["truth"]
    expected = np.load(source / arm / "beagle.npy", mmap_mode="r")
    index = np.load(source / arm / "index.npz")
    af = np.diff(index["offsets"]) / float(index["n"])
    maf = np.minimum(af, 1 - af)
    obs = cm[~mask]
    k = obs.searchsorted(cm)
    dist = np.minimum(
        abs(obs[np.maximum(0, k - 1)] - cm), abs(obs[np.minimum(len(obs) - 1, k)] - cm)
    )
    groups = {
        "maf<.01": maf < 0.01,
        "maf.01-.05": (maf >= 0.01) & (maf < 0.05),
        "maf>=.05": maf >= 0.05,
        "distance<.001": dist < 0.001,
        "distance.001-.01": (dist >= 0.001) & (dist < 0.01),
        "distance>=.01": dist >= 0.01,
    }
    pop = np.load(
        "work/paths/groups" + ("3" if arm.startswith("chr2") else "2") + ".npz"
    )["target5"]
    _, blocks = np.unique(data["pos"][mask] // 1000000, return_inverse=True)
    by_accession = []
    by_block = []
    n = int(mask.sum())
    for method in [None, *settings]:
        label = "beagle" if method is None else method.key
        totals = np.zeros(len(mask))
        losses = np.zeros(50)
        bins = np.zeros((3, 10))
        cpu = 0
        peak = 0
        for i, j in batches(0, 50):
            if method is None:
                p = expected[i:j].astype(float)
            else:
                with np.load(root / name / f"{method.key}-{i}.npz") as r:
                    p = r["dosage"].astype(float)
                    cpu += float(r["cpu"])
                    peak = max(peak, int(r["peak_kib"]))
            assert np.all(np.isfinite(p)) and p.shape == y[i:j].shape
            truth = y[i:j].astype(float)
            sq = (p - truth) ** 2
            totals += sq.sum(0)
            losses[i:j] = sq[:, mask].sum(1)
            pred = p[:, mask].ravel()
            ids = np.clip((5 * pred).astype(int), 0, 9)
            for k, values in enumerate([None, pred, truth[:, mask].ravel()]):
                bins[k] += np.bincount(ids, weights=values, minlength=10)
        by_accession.append(losses)
        by_block.append(np.bincount(blocks, weights=totals[mask]))
        np.testing.assert_allclose(by_block[-1].sum(), losses.sum(), rtol=1e-10)
        if method is not None:
            tables["costs"].append(
                {
                    "arm": name,
                    "method": label,
                    "cpu_seconds": cpu,
                    "process_peak_kib": peak,
                }
            )
        for i, (count, pred, actual) in enumerate(bins.T):
            if count:
                tables["dosage"].append(
                    {
                        "arm": name,
                        "method": label,
                        "bin": i,
                        "calls": int(count),
                        "predicted": pred / count,
                        "observed": actual / count,
                    }
                )
        for group, which in groups.items():
            keep = mask & which
            if keep.any():
                tables["strata"].append(
                    {
                        "arm": name,
                        "method": label,
                        "group": group,
                        "calls": int(keep.sum()) * 50,
                        "rmse": np.sqrt(totals[keep].sum() / (50 * keep.sum())),
                    }
                )
        for group in np.unique(pop):
            keep = pop == group
            tables["strata"].append(
                {
                    "arm": name,
                    "method": label,
                    "group": f"opposite_chr_group_{group}",
                    "calls": n * int(keep.sum()),
                    "rmse": np.sqrt(losses[keep].mean() / n),
                }
            )
    return n, np.array(by_accession), np.array(by_block)


def evaluate(settings):
    tables = defaultdict(list)
    values = {name: summarize(name, settings, tables) for name in arms + rematched}
    draws = np.random.default_rng(42).integers(50, size=(10000, 50))
    for label, subset in [
        ("transfer", arms),
        ("rematched", rematched),
        ("matched_original", arms[:2]),
        *((a, [a]) for a in arms + rematched),
    ]:
        n = sum(values[a][0] for a in subset)
        loss = sum(values[a][1] for a in subset)
        blocks = np.concatenate([values[a][2] for a in subset], axis=1)
        bd = np.random.default_rng(91).integers(
            blocks.shape[1], size=(10000, blocks.shape[1])
        )
        ref = np.sqrt(loss[0].mean() / n)
        for i, setting in enumerate(settings, 1):
            rmse = np.sqrt(loss[i].mean() / n)
            lo, hi = interval(loss[i], loss[0], draws, len(settings))
            blo, bhi = interval(blocks[i], blocks[0], bd, len(settings))
            tables["decision"].append(
                {
                    "cohort": label,
                    "method": setting.key,
                    "calls": n * 50,
                    "rmse": rmse,
                    "beagle": ref,
                    "ratio": rmse / ref,
                    "lower": lo,
                    "upper": hi,
                    "decision": decision(lo, hi),
                    "block_lower": blo,
                    "block_upper": bhi,
                }
            )
            for j in range(50):
                tables["individual"].append(
                    {
                        "cohort": label,
                        "method": setting.key,
                        "accession": j,
                        "rmse": np.sqrt(loss[i, j] / n),
                        "beagle": np.sqrt(loss[0, j] / n),
                        "ratio_excluding": np.sqrt(
                            (loss[i].sum() - loss[i, j]) / (loss[0].sum() - loss[0, j])
                        ),
                    }
                )
    for name, rows in tables.items():
        save("transfer-" + name, rows)


if __name__ == "__main__":
    evaluate(candidates())
