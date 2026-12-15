"""Aggregate by transition family, weighting designs equally."""

import csv
from pathlib import Path
import sys
import numpy as np
from summarize import write


def aggregate(rows):
    groups = {}
    for row in rows:
        key = row["dataset"], row["budget"], row["cap"]
        groups.setdefault(key, []).append(row)
    for (name, budget, cap), group in sorted(groups.items()):
        assert len(group) == 4

        def values(key, group=group):
            return np.array([float(r[key]) for r in group if r[key] != ""])

        link = values("phase_mae")
        yield dict(
            dataset=name,
            budget=budget,
            cap=cap,
            mean_k=values("mean_k").mean(),
            max_k=int(values("max_k").max()),
            forced=int(values("forced").sum()),
            mean_tv=values("mean_tv").mean(),
            max_tv=values("max_tv").max(),
            dose_rms=np.sqrt(np.mean(values("delta") ** 2)),
            phase_mae=link.mean() if len(link) else "",
            max_abs_log_diff=abs(values("log_diff")).max(),
        )


if __name__ == "__main__":
    rows = []
    for path in sorted(Path(sys.argv[1]).glob("adaptive-*.csv")):
        with path.open() as f:
            rows.extend(csv.DictReader(f))
    assert len(rows) == 224
    write(Path("results/adaptive.csv"), rows)
    write(Path("results/adaptive-summary.csv"), list(aggregate(rows)))
