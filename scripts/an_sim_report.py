"""Paired dosage RMSE contrasts on independent simulation panels."""

import csv
from collections import defaultdict

import numpy as np
from an_beagle import densities, out
from an_pairs import base, designs


def panel(design, i):
    folder = base / design / str(i)
    scores = {}
    with (folder / "comparison.csv").open() as file:
        for n, label, calls, sse in csv.reader(file):
            scores[int(n), label] = int(calls), float(sse)
    for tag in ("fixed", "calibrated"):
        path = folder / (tag + ".csv")
        if not path.exists():
            continue
        with path.open() as file:
            for d, rep, src, n, model, sample, calls, sse, *_ in csv.reader(file):
                assert d == design and int(rep) == i
                states = "samples" if int(sample) else "all"
                key = f"{tag}_{src}_{model}_{states}"
                assert scores[int(n), "beagle"][0] == int(calls)
                scores[int(n), key] = int(calls), float(sse)
    return scores


def bootstrap(k):
    rng = np.random.default_rng(42)
    return np.hstack([rng.integers(30, size=(10000, 30)) + 30 * j for j in range(k)])


def compare(numer, denom, indices):
    np.testing.assert_array_equal(numer[:, 0], denom[:, 0])
    calls = int(numer[:, 0].sum())
    a = numer[:, 1]
    b = denom[:, 1]
    point = np.sqrt(a.sum() / b.sum())
    draws = np.sqrt(a[indices].sum(1) / b[indices].sum(1))
    return [
        calls,
        np.sqrt(a.sum() / calls),
        np.sqrt(b.sum() / calls),
        point,
        *np.quantile(draws, [0.025, 0.975]),
        np.sum(a < b),
        len(a),
    ]


def contrasts(data, ids, markers):
    ns = densities if markers == "both" else (markers,)
    keys = set.intersection(*[{label for n, label in data[k] if n in ns} for k in ids])
    arrays = {
        label: np.array(
            [np.sum([data[key][n, label] for n in ns], axis=0) for key in ids]
        )
        for label in keys
    }
    boot = bootstrap(len(ids) // 30)
    for label in sorted(keys - {"beagle"}):
        yield [label, "beagle", *compare(arrays[label], arrays["beagle"], boot)]
    for left, right in [
        ("inferred_frozen", "true"),
        ("inferred", "true"),
        ("true", "default"),
        ("true", "generating_ne"),
    ]:
        yield [left, right, *compare(arrays[left], arrays[right], boot)]


def report():
    data = {}
    rows = defaultdict(list)
    for design in designs:
        ids = [(design, i) for i in range(10, 40)]
        if all((base / d / str(i) / "comparison.csv").exists() for d, i in ids):
            for d, i in ids:
                data[d, i] = panel(d, i)
    if not data:
        return
    for label in [*designs, "pooled"]:
        ids = [key for key in data if label in ("pooled", key[0])]
        if len(ids) != (90 if label == "pooled" else 30):
            continue
        for n in ("both", *densities):
            for row in contrasts(data, ids, n):
                tag = (
                    "local"
                    if row[0].startswith(("fixed_", "calibrated_"))
                    else "native"
                )
                rows[tag].append([label, n, *row])
    for tag, values in rows.items():
        with (out / ("beagle-" + tag + ".csv")).open("w") as file:
            w = csv.writer(file, lineterminator="\n")
            w.writerow(
                [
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
            )
            w.writerows(values)
    with (out / "beagle-replicates.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "design",
                "replicate",
                "typed",
                "calls",
                "beagle_sse",
                "true_sse",
                "inferred_frozen_sse",
                "inferred_sse",
            ]
        )
        for (design, i), values in data.items():
            for n in densities:
                w.writerow(
                    [
                        design,
                        i,
                        n,
                        values[n, "beagle"][0],
                        *[
                            values[n, m][1]
                            for m in ("beagle", "true", "inferred_frozen", "inferred")
                        ],
                    ]
                )


if __name__ == "__main__":
    report()
