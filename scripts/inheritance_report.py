"""Combine complete rice and simulation runs, summing losses before pooling."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

from inheritance_panel import arms, root

results = Path("diploid/results/joint")
fields = "arm target method sites retained edges hidden sse singleton_sse links switches solve_s cumulative_s peak_mib".split()


def pool(rows, keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    for label, group in groups.items():

        def total(k):
            return sum(float(row[k]) for row in group)

        rmse = (total("sse") / total("hidden")) ** 0.5
        print(
            *label,
            len(group),
            int(total("hidden")),
            f"{rmse:.8f}",
            round(total("singleton_sse"), 3),
            int(total("switches")),
            int(total("links")),
        )


def rice(directory=root, regions=arms, targets=50, name="rice"):
    rows = []
    for arm in regions:
        for i in range(targets):
            with (directory / arm / f"{i}.csv").open() as f:
                part = list(csv.DictReader(f, fieldnames=fields))
            assert [r["method"] for r in part] == [
                "beagle",
                "copy",
                "singleton",
                "terminal",
            ]
            assert all(r["arm"] == arm and int(r["target"]) == i for r in part)
            assert len({(r["hidden"], r["links"]) for r in part}) == 1
            rows.extend(part)
    with (results / f"inheritance-{name}.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    pool(rows, ["arm", "method"])
    pool(rows, ["method"])
    pool([r for r in rows if r["target"] != "3"], ["method"])
    for k in range(4):
        part = rows[k::4]
        print(
            part[0]["method"],
            "wins over copy",
            sum(
                float(a["sse"]) < float(b["sse"])
                for a, b in zip(part, rows[1::4], strict=True)
            ),
            "median solve",
            median(float(a["solve_s"]) for a in part),
        )
    print(
        "retained",
        sum(int(a["retained"]) for a in rows) / sum(int(a["sites"]) for a in rows),
        "peak MiB",
        max(float(a["peak_mib"]) for a in rows),
    )


def simulation():
    rows = []
    for i in range(3):
        with (results / f"inheritance-sim-{i}.csv").open() as f:
            rows.extend(csv.DictReader(f))
    assert len(rows) == 12 * 2 * 4 * 8
    pool(rows, ["cohort", "model", "method"])


if __name__ == "__main__":
    rice()
    simulation()
    rice(Path("work/inheritance-wide"), arms[3:], 6, "wide")
