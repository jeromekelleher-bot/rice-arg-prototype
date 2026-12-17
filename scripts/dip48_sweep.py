"""Validate the window grid and pool errors across eight rice accessions."""

import csv
import itertools
import json
import math
import statistics
from pathlib import Path

MODELS = ("conserving", "tree_nodes", "all_nodes")
RANKS = (2, 4)


def summarize(directory, panel, size):
    groups = {key: [] for key in itertools.product(MODELS, RANKS)}
    for target in range(8):
        path = directory / f"{panel}-{size}-{target}.log"
        header, *rows = map(json.loads, path.read_text().splitlines())
        metadata = (header["rev"], header["sites"], header["typed"])
        if target == 0:
            reference = metadata
        keys = [(row["model"], row["rank"]) for row in rows]
        if (
            metadata != reference
            or header["panel"] != panel
            or sorted(keys) != sorted(groups)
            or len({row["links"] for row in rows}) != 1
        ):
            raise ValueError(f"Inconsistent sweep in {path}")
        for key, row in zip(keys, rows, strict=True):
            if (
                row["panel"] != panel
                or row["target"] != target
                or row["m"] != header["sites"]
                or row["hidden"] != row["m"] - header["typed"]
            ):
                raise ValueError(f"Unexpected data in {path}")
            groups[key].append(row)

    for (model, rank), rows in groups.items():
        hidden = sum(row["hidden"] for row in rows)
        links = sum(row["links"] for row in rows)
        cpu = [row["cpu"] for row in rows]
        yield {
            "revision": header["rev"],
            "panel": panel,
            "sites": header["sites"],
            "typed": header["typed"],
            "model": model,
            "rank": rank,
            "hidden": hidden,
            "rmse": math.sqrt(sum(row["sse"] for row in rows) / hidden),
            "links": links,
            "switches": sum(row["switches"] for row in rows),
            "brier": sum(row["brier"] for row in rows) / links if links else None,
            "cpu": sum(cpu),
            "cpu_3": cpu[3],
            "median_cpu_others": statistics.median(cpu[:3] + cpu[4:]),
            "rmse_3": math.sqrt(rows[3]["sse"] / rows[3]["hidden"]),
            "links_3": rows[3]["links"],
            "switches_3": rows[3]["switches"],
        }


def main():
    directory = Path("work/dip48/sweep")
    rows = [
        row
        for panel in ("pilot", "distal")
        for size in (2000, 10000, 100000)
        for row in summarize(directory, panel, size)
    ]
    if len({row["revision"] for row in rows}) != 1:
        raise ValueError("Mixed tsls revisions")
    with open("results/dip48/sweep.csv", "w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
