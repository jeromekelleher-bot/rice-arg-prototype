"""Stock Beagle with genuinely unphased targets and separate caches."""

import argparse
import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
import an_beagle as ab
from an_pairs import designs
from an_short import grid

base = Path("work/joint")
out = Path("diploid/results/joint")
ab.base = base / "panels"
settings = [("default",), ("ne", 10000), *grid("short")]


def panel(design, i):
    a = ab.load(design, i)
    a.directory = base / "runs" / design / str(i)
    a.directory.mkdir(parents=True, exist_ok=True)
    return a


def prepare(a):
    d = ab.prepare(a)
    for n in ab.densities:
        p = d / f"gt{n}.vcf"
        p.write_text(p.read_text().replace("1|0", "0/1").replace("|", "/"))
    return d


def run(a, n, k):
    param = settings[k]
    dose = ab.stock(a, n, param)
    path = a.directory / "beagle" / ("-".join(map(str, (n, *param))) + ".vcf.gz")
    with gzip.open(path, "rt") as f:
        calls = [line.split()[9:] for line in f if not line.startswith("#")]
    keep = np.sort(a.markers[:n])
    gt = np.array([[int(v[0]) for v in calls[j]] for j in keep]).T
    truth = a.y[::2] + a.y[1::2]
    h = ab.hidden(a, n)
    rows = []
    for t, y in enumerate(truth):
        het = y[keep] == 1
        same = np.diff(a.y[2 * t, keep][het]) == 0
        pred = np.diff(gt[t, het]) == 0
        error = dose[t, h] - y[h]
        rows.append(
            [
                n,
                k,
                t,
                len(error),
                error @ error,
                len(same),
                np.count_nonzero(pred != same),
            ]
        )
    return rows


def job(args):
    design, i, choices = args
    a = panel(design, i)
    prepare(a)
    path = a.directory / "stock.csv"
    with path.with_suffix(".tmp").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        for n in ab.densities:
            for k in choices[str(n)]:
                w.writerows(run(a, n, k))
    path.with_suffix(".tmp").replace(path)
    print(design, i, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("start", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    choices = (
        {str(n): range(len(settings)) for n in ab.densities}
        if args.start == 0
        else json.loads((out / "beagle.json").read_text())
    )
    with ProcessPoolExecutor(args.workers) as pool:
        list(
            pool.map(
                job,
                [
                    (d, i, choices)
                    for d, i in product(designs, range(args.start, args.stop))
                ],
            )
        )
