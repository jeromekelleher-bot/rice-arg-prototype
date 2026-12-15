"""Publish paired rows only for model families with a complete rice grid."""

import csv
import json

import numpy as np
from an_data import cache, dev, out
from an_rice_screen import models, settings


def collect():
    records = {}
    for name in dev:
        for path in (cache / "local_screen" / name).glob("*.json"):
            r = json.loads(path.read_text())
            key = r["model"], r["g"], r["local"], r["mu"]
            records.setdefault(key, {})[name] = r
    grid = list(settings())
    result = {}
    for model in models:
        keys = [key for key in grid if key[0] == model]
        if all(len(records.get(key, {})) == 2 for key in keys):
            rows = []
            for key in keys:
                pair = [records[key][name] for name in dev]
                n = sum(r["calls"] for r in pair)
                scores = [np.sqrt(r["sse"] / r["calls"]) for r in pair]
                pooled = np.sqrt(sum(r["sse"] for r in pair) / n)
                reference = np.sqrt(sum(r["beagle_sse"] for r in pair) / n)
                rows.append([*key, *scores, pooled, reference, pooled / reference])
            result[model] = sorted(rows, key=lambda row: row[6])
    return result


def write(result):
    with (out / "screen.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["model", "g", "local", "mu", *dev, "pooled", "beagle", "ratio"])
        for rows in result.values():
            print(rows[0][:4], rows[0][6:])
            w.writerows(rows)


if __name__ == "__main__":
    write(collect())
