"""Pool hidden squared errors and phase links across paired targets."""

import argparse
import csv
from pathlib import Path
import numpy as np


def summarize(rows):
    hidden = sum(r["hidden"] for r in rows)
    links = sum(r["links"] for r in rows)
    switches = sum(r["switches"] for r in rows)
    return dict(
        targets=len(rows),
        hidden=hidden,
        links=links,
        switches=switches,
        rmse=np.sqrt(sum(r["hidden"] * r["rmse"] ** 2 for r in rows) / hidden),
        mean_r2=np.mean([r["r2"] for r in rows]),
        switch_rate=switches / links,
    )


def collect(folder):
    for scenario, n in [
        ("constant", 2048),
        ("constant-sparse", 2048),
        ("growth-dense", 2048),
        ("growth", 2048),
        ("growth", 128),
    ]:
        expected = {"beagle", "merge2", "merge4"}
        if n == 128:
            expected.update(["samples", "uniform", "weighted"])
        for seed in range(101, 107):
            with open(folder / scenario / f"{n}-{seed}" / "scores.csv") as f:
                rows = list(csv.DictReader(f))
            assert len(rows) == 8 * len(expected)
            for i in range(8):
                paired = [r for r in rows if int(r["target"]) == i]
                assert {r["method"] for r in paired} == expected
                assert len({(r["typed"], r["hidden"], r["links"]) for r in paired}) == 1
                for r in paired:
                    assert int(r["seed"]) == seed and int(r["n"]) == n
                    result = dict(scenario=scenario, method=r["method"])
                    for key in (
                        "n",
                        "seed",
                        "target",
                        "typed",
                        "hidden",
                        "links",
                        "switches",
                    ):
                        result[key] = int(r[key])
                    for key in ("rmse", "r2"):
                        result[key] = float(r[key])
                    yield result


def write(name, rows):
    with open(Path("results") / name, "w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def aggregate(rows):
    groups = {}
    for r in rows:
        key = r["scenario"], r["n"], r["method"]
        groups.setdefault(key, []).append(r)
    for (scenario, n, method), group in groups.items():
        yield dict(scenario=scenario, n=n, method=method, **summarize(group))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    rows = list(collect(args.folder))
    write("known-targets.csv", rows)
    write("known-summary.csv", list(aggregate(rows)))
