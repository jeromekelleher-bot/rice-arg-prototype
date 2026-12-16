"""Summarise the interleaved implementation experiments, omitting local paths."""

import csv
import json
from pathlib import Path

cache = Path("work/dip48")
out = Path("results/dip48")


def collect():
    for name in ["order", "order2", "parent"]:
        for line in (cache / f"{name}.log").read_text().splitlines():
            row = json.loads(line)
            if "rev" in row:
                variant = "tune48" in row["python"]
                continue
            if name == "parent":
                label = "parent" if variant else "active"
            else:
                label = "ordered" if variant else "original"
            yield [
                label,
                row["panel"],
                row["m"],
                row["rank"],
                row["rep"],
                row["cpu"],
                row["rss"],
                row["delta"]["genotype_probabilities"][0],
                row["delta"]["flips"],
            ]


if __name__ == "__main__":
    with (out / "experiments.csv").open("w") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            [
                "variant",
                "panel",
                "sites",
                "rank",
                "rep",
                "cpu",
                "peak_kib",
                "max_gp",
                "flips",
            ]
        )
        w.writerows(collect())
