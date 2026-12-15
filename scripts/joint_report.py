"""Frozen per-density settings and paired panel bootstrap."""

from collections import defaultdict
import csv
import json
import sys
from itertools import product

import numpy as np
from joint_beagle import ab, base, designs, out, settings


def read(mode, start, stop):
    for d, i in product(designs, range(start, stop)):
        p = base / "runs" / d / str(i)
        for file in ("stock", mode):
            with (p / f"{file}.csv").open() as f:
                for row in csv.reader(f):
                    n = int(row[0])
                    if file == "stock":
                        key = ("beagle", int(row[1]))
                        values = row[3:]
                    else:
                        key = (row[2], *map(float, row[3:6]))
                        if row[1] == "inferred":
                            key = ("inferred_" + key[0], *key[1:])
                        values = row[7:11]
                    yield d, i, n, key, np.array(values, float)


def metrics(v):
    return np.sqrt(v[..., 1] / v[..., 0]), v[..., 3] / v[..., 2]


def save(name, header, rows):
    with (out / name).open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def train():
    data = defaultdict(lambda: np.zeros(4))
    for _, _, n, key, v in read("train", 0, 10):
        data[n, key] += v
    fit = {}
    stock = {}
    rows = []
    for n in ab.densities:

        def score(key):
            return metrics(data[n, key])

        keys = [key for count, key in data if count == n]
        best = min([k for k in keys if k[0] == "beagle"], key=score)
        stock[n] = [best[1]]
        fit[n] = []
        for model in ["beagle", "conserving", "samples", "hierarchy", "global"]:
            group = [k for k in keys if k[0] == model]
            allowed = [k for k in group if score(k)[1] <= score(best)[1] + 0.005]
            chosen = min(allowed or group, key=score)
            if model != "beagle":
                fit[n].append(chosen)
            print(n, chosen, score(chosen))
            for k in group:
                rows.append(
                    [
                        n,
                        model,
                        json.dumps(settings[k[1]] if model == "beagle" else k[1:]),
                        *score(k),
                        int(chosen == k),
                    ]
                )
    save("training.csv", "typed model parameters rmse switch_rate selected", rows)
    for name, obj in [("fit", fit), ("beagle", stock)]:
        (out / f"{name}.json").write_text(json.dumps(obj, indent=2) + "\n")


def report(mode, start, stop):
    data = defaultdict(lambda: np.zeros(4))
    for d, i, n, k, v in read(mode, start, stop):
        data[d, i, n, k[0]] += v
    names = sorted(set(k[-1] for k in data))
    save(
        mode + "-pairs.csv",
        "design replicate markers method hidden sse links switches",
        ([*k, *v] for k, v in sorted(data.items())),
    )
    rows = []
    rng = np.random.default_rng(1974)
    for ds in [designs, *[[d] for d in designs]]:
        m = stop - start
        counts = rng.multinomial(m, [1 / m] * m, size=(10000, len(ds))).reshape(
            10000, -1
        )
        for ns in [[25, 100], [25], [100]]:

            def panels(name):
                return np.array(
                    [
                        sum(data[d, i, n, name] for n in ns)
                        for d, i in product(ds, range(start, stop))
                    ]
                )

            ref = panels("beagle")
            rm, sw = metrics(ref.sum(0))
            rms, sws = metrics(counts @ ref)
            for name in names:
                values = panels(name)
                assert np.array_equal(values[:, ::2], ref[:, ::2])
                r, s = metrics(values.sum(0))
                rr, ss = metrics(counts @ values)
                row = [
                    "pooled" if len(ds) > 1 else ds[0],
                    sum(ns) if len(ns) == 1 else "both",
                    name,
                    r,
                    s,
                    r / rm,
                    *np.quantile(rr / rms, [0.025, 0.975]),
                    s - sw,
                    *np.quantile(ss - sws, [0.025, 0.975]),
                    np.sum(values[:, 1] < ref[:, 1]),
                ]
                rows.append(row)
                if len(ds) > 1 and len(ns) > 1:
                    print(name, np.round(row[3:], 6))
    save(
        mode + ".csv",
        "design markers method rmse switch_rate ratio lo hi switch_diff sw_lo sw_hi wins",
        rows,
    )


if __name__ == "__main__":
    if sys.argv[1] == "train":
        train()
    else:
        report(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
