"""Combine complete transfer batches and enforce replication checks."""

import csv
import sys
from pathlib import Path
import numpy as np


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def key(row):
    return tuple(
        row[k]
        for k in ["design", "donors", "seed", "source", "mask", "target", "model"]
    )


def verify(rows, reference):
    for row in rows:
        other = reference[key(row)]
        for col in ["typed", "hidden", "links", "switches"]:
            assert row[col] == other[col], (key(row), col)
        for col in ["sse", "brier"]:
            np.testing.assert_allclose(
                float(row[col]), float(other[col]), rtol=0, atol=1e-8
            )


def combine(folder):
    small = read(folder / "small.csv")
    large = read(folder / "large.csv")
    audit = read(folder / "audit.csv")
    assert len(small) == 720 and len(large) == 1152 and len(audit) == 192
    data = {key(r): r for r in small + large}
    assert len(data) == len(small) + len(large)
    verify(audit, data)
    for fname, src in [
        ("growth", "true"),
        ("growth-inferred", "inferred"),
        ("growth-inferred-large", "inferred"),
    ]:
        for row in read(Path("diploid/results/joint") / (fname + ".csv")):
            if row["method"] not in ["hierarchy", "inferred-all"]:
                continue
            k = (
                "growth",
                row["donors"],
                row["seed"],
                src,
                row["mask"],
                row["target"],
                "hierarchy",
            )
            r = data[k]
            np.testing.assert_allclose(
                float(row["rmse"]),
                np.sqrt(float(r["sse"]) / float(r["hidden"])),
                atol=1e-10,
                rtol=0,
            )
            assert all(
                row[col] == r[col] for col in ["hidden", "typed", "links", "switches"]
            )
    with (folder / "transfer.csv").open("w") as stream:
        w = csv.DictWriter(
            stream, fieldnames=list(small[0]) + ["engine"], lineterminator="\n"
        )
        w.writeheader()
        for row in small + large:
            w.writerow(
                dict(row, engine="native" if row["donors"] == "128" else "tile96")
            )


def replay(folder, cache):
    for prefix in ["dev", "confirm"]:
        first = read(folder / (prefix + ".csv"))
        second = read(cache / ("check-" + prefix + ".csv"))
        assert len(first) == len(second)
        for a, b in zip(first, second, strict=True):
            for col in a:
                if col != "seconds":
                    assert a[col] == b[col], (a, b)


def check_arms(folder):
    main = {(r["arm"], r["target"], r["model"]): r for r in read(folder / "arms.csv")}
    audit = read(folder / "tie-audit.csv")
    assert len(main) == 800 and len(audit) == 600
    for r in audit:
        row = main[r["arm"], r["target"], r["model"]]
        for col in ["links", "switches"]:
            assert r[col] == row[col]
    with (folder / "tie-summary.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "model links ties switches switches_away_from_ties half_credit_errors half_credit_rate".split()
        )
        for model in ["conserving", "global", "hierarchy"]:
            group = [r for r in audit if r["model"] == model]
            counts = [
                sum(int(r[col]) for r in group)
                for col in ["links", "ties", "switches", "switches_away_from_ties"]
            ]
            errors = counts[3] + counts[1] / 2
            writer.writerow([model, *counts, errors, errors / counts[0]])
    ref = [r for r in audit if r["model"] == "conserving"]
    print(
        "Maximum dose and phase differences",
        *[max(float(r[k]) for r in ref) for k in ["dose_diff", "link_diff"]],
    )
    print("Changed decisions", sum(int(r["flips"]) for r in ref))
    assert all(int(r["flips_away_from_ties"]) == 0 for r in ref)


if __name__ == "__main__":
    if "--arms" in sys.argv:
        check_arms(Path(sys.argv[1]))
    elif len(sys.argv) > 2:
        replay(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        combine(Path(sys.argv[1]))
