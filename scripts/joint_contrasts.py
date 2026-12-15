"""Secondary paired bootstrap comparisons on the confirmation cohort."""

import csv
from itertools import product
import numpy as np
from joint_report import out, save, metrics, designs


def inputs(extra=()):
    data = {}
    for filename in ["confirm-pairs", "native", "sensitivity", *extra]:
        with (out / (filename + ".csv")).open() as f:
            for row in csv.DictReader(f):
                key = (
                    row["design"],
                    int(row["replicate"]),
                    int(row["markers"]),
                    row["method"],
                )
                data[key] = np.array(
                    [
                        float(row[k] or "nan")
                        for k in ("hidden", "sse", "links", "switches")
                    ]
                )
    return data


def contrasts(data, pairs=None):
    rng = np.random.default_rng(1974)
    draws = rng.multinomial(30, np.full(30, 1 / 30), size=(10000, 3)).reshape(10000, -1)
    if pairs is None:
        pairs = [
            ("hierarchy", m)
            for m in [
                "samples",
                "global",
                "conserving",
                "beagle-phase",
                "true-phase",
                "matched-samples",
                "grand",
                "rank8",
            ]
        ] + [("rank2", "hierarchy"), ("inferred_hierarchy", "hierarchy")]
    for masks in [(25, 100), (25,), (100,)]:

        def collect(m):
            return np.array(
                [
                    sum(data[d, i, n, m] for n in masks)
                    for d, i in product(designs, range(70, 100))
                ]
            )

        for method, ref in pairs:
            a = collect(method)
            b = collect(ref)
            np.testing.assert_array_equal(a[:, 0], b[:, 0])
            r, s = metrics(a.sum(0))
            rr, ss = metrics(b.sum(0))
            x, y = metrics(draws @ a)
            xx, yy = metrics(draws @ b)
            phase = (
                [] if np.isnan(ss) else [s - ss, *np.quantile(y - yy, [0.025, 0.975])]
            )
            yield [
                "both" if len(masks) == 2 else masks[0],
                method,
                ref,
                r,
                rr,
                r / rr,
                *np.quantile(x / xx, [0.025, 0.975]),
                *(phase or [""] * 3),
            ]


if __name__ == "__main__":
    save(
        "contrasts.csv",
        "markers method reference rmse reference_rmse ratio lo hi switch_diff sw_lo sw_hi",
        contrasts(inputs()),
    )
