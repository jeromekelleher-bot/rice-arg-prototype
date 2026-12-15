"""Tune stock Beagle for very short simulated chromosomes on training data."""

import csv
import itertools
import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from an_beagle import densities, errors, load, out, rates, score, stock
from an_pairs import base, designs


def grid(tag):
    if tag == "unclustered":
        return [("manual", g, e, 0) for g, e in itertools.product(rates, errors)]
    if tag == "short":
        settings = [
            ("manual", g, e, 0.0005, 0.005, 0.1)
            for g, e in itertools.product(rates, errors)
        ]
        settings.extend(
            ("manual", 1, 0.0005, 0.0005, step, 0.1) for step in (0.001, 0.01, 0.02)
        )
        settings.extend(
            ("manual", g, e, 0, 0.005, 0.1)
            for g, e in itertools.product((1, 4), (0.0005, 0.002, 0.01))
        )
        return settings
    raise ValueError(tag)


def train(job):

    design, i, tag = job
    a = load(design, i)
    path = a.directory / f"{tag}-train.csv"
    if path.exists():
        return
    with path.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for n in densities:
            settings = grid(tag)
            for s in settings:
                w.writerow([n, json.dumps(s), *score(a, n, stock(a, n, s))])
    path.with_suffix(".tmp").replace(path)
    print("train", design, i, flush=True)


def choose(tag):
    data = {n: {} for n in densities}
    for d, i in itertools.product(designs, range(10)):
        with (base / d / str(i) / f"{tag}-train.csv").open() as file:
            for n, s, calls, sse in csv.reader(file):
                data[int(n)].setdefault(tuple(json.loads(s)), []).append(
                    (int(calls), float(sse))
                )
    best = {}
    with (out / f"{tag}-training.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["typed", "setting", "calls", "rmse", "selected"])
        for n, grid in data.items():
            assert all(len(results) == 30 for results in grid.values())
            totals = {s: np.sum(results, axis=0) for s, results in grid.items()}
            best[n] = min(grid, key=lambda s: totals[s][1])
            for s, (count, loss) in totals.items():
                w.writerow(
                    [
                        n,
                        json.dumps(s),
                        int(count),
                        np.sqrt(loss / count),
                        int(s == best[n]),
                    ]
                )
    print("frozen", best, flush=True)
    return best


def evaluate(job):
    d, i, best, tag = job
    a = load(d, i)
    path = a.directory / f"{tag}.csv"
    if path.exists():
        return
    with path.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for n in densities:
            s = best[n]
            control = (
                ("step_only", ("manual", 1, 0.0005, 0.0005, 0.005, 0.1))
                if tag == "short"
                else ("cluster_only", ("manual", 1, 0.0005, 0))
            )
            for label, setting in [(tag, s), control]:
                w.writerow([n, label, *score(a, n, stock(a, n, setting))])
    path.with_suffix(".tmp").replace(path)
    print("test", d, i, flush=True)


def run(tag):
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(train, itertools.product(designs, range(10), [tag])))
        best = choose(tag)
        list(
            pool.map(evaluate, itertools.product(designs, range(10, 40), [best], [tag]))
        )


if __name__ == "__main__":
    run("short")
