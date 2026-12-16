"""Summarise the 90 matched panels, transfer controls and rice windows."""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from dip48 import cache

out = Path("results/dip48")


def rows(name):
    with (cache / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def stats(r):
    return np.array(
        [
            float(r.get(k) or "nan")
            for k in ("hidden", "sse", "links", "switches", "brier")
        ]
    )


def metrics(v):
    hidden, sse, links, switches, brier = v.T
    return np.sqrt(sse / hidden), switches / links, brier / links


def save(name, header, values):
    with (out / f"{name}.csv").open("w") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(values)


def simulation():
    data = rows("frozen")
    assert len(data) == 6480
    rng = np.random.default_rng(1974)
    weights = rng.multinomial(30, [1 / 30] * 30, size=(10000, 3)).reshape(10000, 90)
    scores = []
    paired = []
    for mask in ("both", "25", "100"):
        by = defaultdict(lambda: np.zeros(5))
        for r in data:
            if mask in ("both", r["markers"]):
                by[r["source"], r["design"], r["panel"]] += stats(r)
        for source in ("shared", "true", "inferred"):
            panels = np.array(
                [
                    by[source, d, str(i)]
                    for d in ("pan", "split", "mix")
                    for i in range(70, 100)
                ]
            )
            point = panels.sum(axis=0)
            boot = np.array(metrics(weights @ panels))
            scores.append([mask, source, *point, *metrics(point)])
            if source == "shared":
                control = boot
                ref = point
            else:
                np.testing.assert_array_equal(point[[0, 2]], ref[[0, 2]])
                for i, name in enumerate(("rmse", "switch_rate")):
                    diff = metrics(point)[i] - metrics(ref)[i]
                    paired.append(
                        [
                            mask,
                            source,
                            name,
                            diff,
                            *np.quantile(boot[i] - control[i], [0.025, 0.975]),
                        ]
                    )
    save(
        "frozen",
        "markers source hidden sse links switches brier_sum rmse switch_rate brier",
        scores,
    )
    save("paired", "markers source metric difference lo hi", paired)
    dev = rows("dev")
    base = rows("dev-base")
    assert len(dev) == len(base) == 864
    grouped = defaultdict(lambda: np.zeros(5))
    for a, b in zip(dev, base):
        key = tuple(a[k] for k in ("source", "model", "rank"))
        for k in ("design", "panel", "source", "model", "rank", "markers", "target"):
            assert a[k] == b[k]
        np.testing.assert_allclose(stats(a), stats(b), atol=1e-8, rtol=0)
        grouped[key] += stats(a)
    save(
        "dev",
        "source model rank hidden sse links switches brier_sum rmse switch_rate brier",
        [[*k, *v, *metrics(v)] for k, v in sorted(grouped.items())],
    )
    transfer = defaultdict(lambda: np.zeros(5))
    for r in rows("transfer"):
        k = tuple(r[c] for c in ("n", "growth", "seed", "source", "tree", "mask"))
        transfer[k] += stats(r)
    save(
        "transfer",
        "donors growth seed source tree mask hidden sse links switches rmse switch_rate",
        [[*k, *v[:4], *metrics(v)[:2]] for k, v in sorted(transfer.items())],
    )


def windows():
    results = []
    differences = []
    runs = ("base", "base2", "tri", "sparse", "gap", "tune", "win", "paired", "final")
    fields = (
        "panel m model rank target rep wall cpu rss hidden sse links switches brier"
    )
    arrays = (
        "genotype_probabilities",
        "dosage",
        "same_phase",
        "normalisation_factor",
        "logp",
    )
    for name in runs:
        path = cache / f"{name}.log"
        if not path.exists():
            continue
        for line in path.read_text().splitlines():
            row = json.loads(line)
            if "rev" in row:
                rev = row["rev"]
            else:
                delta = row["delta"]
                results.append(
                    [
                        name,
                        rev,
                        *[row[k] for k in fields.split()],
                        *[delta.get(k, [""])[0] for k in arrays],
                        *[delta.get(k, "") for k in ("flips", "away", "phased")],
                    ]
                )
                if delta and row["rep"] == 0:
                    for k in arrays:
                        peak, p99, index = delta[k]
                        if index is not None and k == "genotype_probabilities":
                            index //= 3
                        differences.append(
                            [
                                name,
                                rev,
                                row["panel"],
                                row["m"],
                                row["model"],
                                row["rank"],
                                row["target"],
                                k,
                                peak,
                                p99,
                                index,
                            ]
                        )
    save(
        "differences",
        "run rev panel sites model rank target value max p99 worst_index",
        differences,
    )
    save(
        "windows",
        "run rev panel sites model rank target rep wall cpu peak_kib hidden sse links switches brier_sum gp_max dosage_max link_max norm_max log_diff flips away phased",
        results,
    )


if __name__ == "__main__":
    simulation()
    windows()
