"""Transfer both short-panel fittings and check matched sample copying."""

import csv
from itertools import product
from pathlib import Path
import numpy as np
from joint_beagle import out
import human_beagle
import known
from smooth import Sparse, smooth


def evaluate(n, seed):
    a = known.simulate(n, seed, "growth-dense")
    sparse = Sparse.from_panel(a.donors)
    for label, step in [("sparse", 3), ("dense", 1)]:
        typed = np.zeros_like(a.typed)
        typed[np.flatnonzero(a.typed)[::step]] = True
        folder = Path("work/joint/transfer") / f"{n}-{seed}-{label}"
        folder.mkdir(exist_ok=True, parents=True)
        calls = a.targets.sum(axis=1)[:, typed]
        error = 0.0005 if step == 3 else 0.002
        options = [
            "em=false",
            "ne=40000",
            f"err={error}",
            "cluster=0",
            "imp-step=0.005",
            "imp-segment=0.1",
        ]
        phase, dose = human_beagle.predict(
            folder,
            Path("work/beagle.jar"),
            a.pos,
            a.donors,
            typed,
            calls,
            options=options,
        )
        rate = 1 if step == 3 else 4
        x = rate * (a.pos - a.pos[0]) * 4e-4 / n
        for i, pair in enumerate(a.targets):
            y = pair.sum(axis=0)
            same = np.diff(phase[i, typed & (y == 1)]) == 0
            result = smooth(
                a.donors[typed], x, typed, calls[i], 0.0005, 4, sparse, merge=True
            )
            for name, p, q in [
                ("beagle-transfer", dose[i], same),
                ("matched-samples", result.gp @ np.arange(3), result.same),
            ]:
                scores = known.score(pair, typed, p, q)
                yield [n, seed, label, i, name, *scores.values()]


if __name__ == "__main__":
    with (out / "transfer.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "donors seed mask target method typed hidden links switches rmse r2".split()
        )
        for n, seed in product([128, 2048], range(201, 207)):
            writer.writerows(evaluate(n, seed))
            f.flush()
            print(n, seed, flush=True)
