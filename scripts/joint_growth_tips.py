"""Repeat the 2 Mb comparison with hierarchical refresh among samples."""

import csv
from itertools import product

import numpy as np
import known
from joint_beagle import out
from joint_model import Joint


def evaluate(n, seed):
    panel = known.simulate(n, seed, "growth-dense")
    engine = Joint(panel.ref, lambda x: x * 4e-4 / n, 4)
    for mask, stride, g in [("sparse", 3, 0.5), ("dense", 1, 2)]:
        typed = np.zeros_like(panel.typed)
        typed[np.flatnonzero(panel.typed)[::stride]] = True
        for i, pair in enumerate(panel.targets):
            calls = np.where(typed, pair.sum(axis=0), -1)
            p = engine.predict(calls, "hierarchy", g, g, 0.0005, samples=True)
            scores = known.score(pair, typed, p.gp @ np.arange(3), p.same)
            yield [n, seed, mask, i, "tips", *scores.values()]


if __name__ == "__main__":
    with (out / "growth-tips.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "donors seed mask target method typed hidden links switches rmse r2".split()
        )
        for n, seed in product([128, 2048], range(201, 207)):
            writer.writerows(evaluate(n, seed))
            f.flush()
            print(n, seed, flush=True)
