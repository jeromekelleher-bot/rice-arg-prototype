"""Recompute descriptive summaries from committed per-target records."""

import csv
from collections import defaultdict
import numpy as np
from joint_report import out, save


def groups(files, keys):
    data = defaultdict(list)
    for name in files:
        with (out / (name + ".csv")).open() as f:
            for row in csv.DictReader(f):
                data[tuple(row[k] for k in keys)].append(row)
    return data


def total(rows, k):
    return sum(float(row[k] or 0) for row in rows)


def growth():
    for key, rows in groups(
        [
            "growth",
            "transfer",
            "growth-tips",
            "growth-inferred",
            "growth-inferred-large",
        ],
        ["donors", "mask", "method"],
    ).items():
        assert len(rows) == 48
        rmse = np.sqrt(
            sum(float(r["rmse"]) ** 2 * int(r["hidden"]) for r in rows)
            / total(rows, "hidden")
        )
        yield [
            *key,
            rmse,
            total(rows, "switches") / total(rows, "links"),
            total(rows, "hidden"),
            total(rows, "links"),
        ]


def ranks():
    for key, rows in groups(["rank"], ["rank"]).items():
        assert len(rows) == 360

        def pooled(key):
            return np.sqrt(total(rows, key) / total(rows, "hidden"))

        events = total(rows, "reductions")
        yield [
            *key,
            pooled("sse"),
            total(rows, "switches") / total(rows, "links"),
            pooled("dosage_delta_sse"),
            total(rows, "phase_delta_abs") / total(rows, "links"),
            total(rows, "rank_sum") / events if events else "",
            total(rows, "forced") if events else "",
        ]


def strata():
    for (name, band), rows in groups(["strata"], ["statistic", "bin"]).items():
        assert len(rows) == 180
        n = total(rows, "count")
        x = total(rows, "sum1") / n
        y = total(rows, "sum2") / n
        if name == "mac":
            yield [name, band, n, np.sqrt(x), np.sqrt(y)]
        elif name == "confidence":
            yield [name, band, n, x, y]
        elif name == "default":
            yield [name, band, n, np.sqrt(x), total(rows, "sum3") / total(rows, "sum2")]
        elif name == "rank":
            yield [name, band, n, np.sqrt(x), total(rows, "sum3") / total(rows, "sum2")]


if __name__ == "__main__":
    save(
        "growth-summary.csv",
        "donors mask method rmse switch_rate hidden links",
        growth(),
    )
    save(
        "rank-summary.csv",
        "rank rmse switch_rate rms_change phase_mae mean_rank forced_merges",
        ranks(),
    )
    save("strata-summary.csv", "statistic bin count metric1 metric2", strata())
