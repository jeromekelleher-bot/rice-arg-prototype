"""Resample panels jointly across targets, methods and masks."""

import csv
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path
import numpy as np
from joint_report import designs, metrics


def values(r):
    return np.array(
        [float(r[k] or "nan") for k in ["hidden", "sse", "links", "switches", "brier"]]
    )


def summary(v):
    if v[2] == 0:
        return [*v[:4], np.sqrt(v[1] / v[0]), np.nan, np.nan]
    r, s = metrics(v[:4])
    return [*v[:4], r, s, v[4] / v[2]]


def save(path, header, rows):
    with path.open("w") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def interval(value, boot):
    return [value, *np.quantile(boot, [0.025, 0.975])]


def confirmation(folder):
    data = defaultdict(lambda: np.zeros(5))
    rows = list(csv.DictReader((folder / "confirm.csv").open()))
    assert len(rows) == 90 * 2 * 12 * 9
    for row in rows:
        key = row["source"] + "-" + row["model"]
        data[row["design"], int(row["panel"]), int(row["markers"]), key] += values(row)
    methods = sorted({k[-1] for k in data})
    rng = np.random.default_rng(1974)
    contrasts = []
    scores = []
    for ds in [designs, *[[d] for d in designs]]:
        design = "pooled" if len(ds) > 1 else ds[0]
        counts = rng.multinomial(30, [1 / 30] * 30, size=(10000, len(ds))).reshape(
            10000, -1
        )
        for ns in [[25, 100], [25], [100]]:
            n = "both" if len(ns) > 1 else ns[0]
            vals = {}
            for name in methods:
                panels = np.array(
                    [
                        sum(data[d, i, m, name] for m in ns)
                        for d, i in product(ds, range(70, 100))
                    ]
                )
                point = panels.sum(axis=0)
                scores.append([design, n, name, *summary(point)])
                vals[name] = [
                    *metrics(point[:4]),
                    *metrics(counts @ panels[:, :4]),
                    panels[:, [0, 2]],
                ]
            for src in ["true", "inferred"]:
                r, s, rb, sb, denom = vals[src + "-hierarchy"]
                for ref in [
                    "shared-tuned",
                    "shared-default",
                    "shared-samples",
                    src + "-global",
                    src + "-conserving",
                ]:
                    rr, ss, rrb, ssb, other = vals[ref]
                    np.testing.assert_array_equal(denom, other)
                    contrasts.append(
                        [
                            design,
                            n,
                            src,
                            ref,
                            *interval(r / rr, rb / rrb),
                            *interval(r - rr, rb - rrb),
                            *interval(s - ss, sb - ssb),
                        ]
                    )
    save(
        folder / "scores.csv",
        "design markers method hidden sse links switches rmse switch_rate brier",
        scores,
    )
    save(
        folder / "contrasts.csv",
        "design markers source control ratio lo hi rmse_diff rmse_lo rmse_hi switch_diff sw_lo sw_hi",
        contrasts,
    )
    for name in ["gp_diff", "link_diff", "log_diff", "flips"]:
        v = [float(r[name]) for r in rows if r[name]]
        print(name, max(v), sum(v))
    for src, name in product(
        ["true", "inferred"], ["hierarchy", "global", "conserving"]
    ):
        v = [
            float(r["seconds"])
            for r in rows
            if r["source"] == src and r["model"] == name
        ]
        print(src, name, sum(v), np.median(v))


def aggregate(folder, name, keys):
    data = defaultdict(lambda: np.zeros(5))
    for row in csv.DictReader((folder / f"{name}.csv").open()):
        if name == "slices" and (row["sites"] != "2000" or row["rank"] != "4"):
            continue
        key = [row[k] for k in keys]
        if name == "transfer":
            key[0] += "-" + row["seed"][0] + "xx"
        for label in [key[0], "pooled"] if name != "transfer" else [key[0]]:
            for target in (
                ["all", "3" if row["target"] == "3" else "others"]
                if name != "transfer"
                else ["all"]
            ):
                data[label, *key[1:], target, row["model"]] += values(row)
    save(
        folder / f"{name}-scores.csv",
        " ".join(keys)
        + " targets model hidden sse links switches rmse switch_rate brier",
        [[*k, *summary(v)] for k, v in sorted(data.items())],
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    for name in sys.argv[2:]:
        if name == "confirm":
            confirmation(folder)
        else:
            aggregate(
                folder,
                name,
                {
                    "arms": ["arm"],
                    "slices": ["panel", "donors"],
                    "windows": ["panel", "donors"],
                    "transfer": ["design", "donors", "source", "mask"],
                }[name],
            )
