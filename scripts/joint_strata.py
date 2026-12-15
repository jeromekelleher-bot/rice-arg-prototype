"""Secondary frequency and calibration analyses with the native hierarchy."""

import csv
from itertools import product
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import tsls
from joint_beagle import ab, designs, panel, run, settings
from joint_report import save


def evaluate(job):
    d, i = job
    a = panel(d, i)
    ts = a.trees["true"]
    index = tsls.Index(ts, alleles=["0", "1"])
    ac = ts.genotype_matrix().sum(axis=1)
    mac = np.minimum(ac, 128 - ac)
    bands = np.digitize(mac, [2, 7, 26])
    with (a.directory / "stock.csv").open() as f:
        stock = {int(row[0]): int(row[1]) for row in csv.reader(f)}
    rows = []
    for n in ab.densities:
        g = 1 if n == 25 else 4
        h = ab.hidden(a, n)
        default = np.array(run(a, n, 0))[:, 3:].sum(0)
        rows.append([d, i, n, "default", "all", *default])
        dose = ab.stock(a, n, settings[stock[n]])
        freq = np.zeros((4, 3))
        cal = np.zeros((5, 3))
        rankdiff = np.zeros(4)
        for t, y in enumerate(a.y[::2] + a.y[1::2]):
            query = np.where(h, -1, y)
            p = tsls.diploid(index, query, ts.sites_position * (4e-4 / 128) * g, 0.0005)
            q = tsls.diploid(
                index, query, ts.sites_position * (4e-4 / 128) * g, 0.0005, rank=2
            )
            predicted = p.dosage
            rankdiff += [
                h.sum(),
                np.sum((predicted[h] - q.dosage[h]) ** 2),
                len(p.same_phase),
                np.sum(abs(p.same_phase - q.same_phase)),
            ]
            for k in range(4):
                sel = h & (bands == k)
                freq[k] += [
                    sel.sum(),
                    np.sum((y[sel] - predicted[sel]) ** 2),
                    np.sum((y[sel] - dose[t, sel]) ** 2),
                ]
            same = np.diff(a.y[2 * t, (~h) & (y == 1)]) == 0
            confidence = np.maximum(p.same_phase, 1 - p.same_phase)
            correct = same == (p.same_phase >= 0.5)
            bins = np.digitize(confidence, [0.6, 0.8, 0.9, 0.99])
            for k in range(5):
                sel = bins == k
                cal[k] += [sel.sum(), confidence[sel].sum(), correct[sel].sum()]
        for label, v in zip(["1", "2-6", "7-25", "26-64"], freq, strict=True):
            rows.append([d, i, n, "mac", label, *v, ""])
        for label, v in zip(["0.50", "0.60", "0.80", "0.90", "0.99"], cal, strict=True):
            rows.append([d, i, n, "confidence", label, *v, ""])
        rows.append([d, i, n, "rank", "all", *rankdiff])
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(1) as pool:
        batches = pool.map(evaluate, product(designs, range(70, 100)))
        save(
            "strata.csv",
            "design replicate markers statistic bin count sum1 sum2 sum3",
            [row for rows in batches for row in rows],
        )
