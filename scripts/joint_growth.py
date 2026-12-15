"""Fresh 2 Mb growth panels with nested common-marker masks."""

import csv
from itertools import product
from pathlib import Path
import numpy as np
import tsls
import human_beagle
import known
from joint_beagle import out


def run(n, seed):
    rows = []
    panel = known.simulate(n, seed, "growth-dense")
    idx = tsls.Index(panel.ref, alleles=["0", "1"])
    for label, step in [("sparse", 3), ("dense", 1)]:
        typed = np.zeros_like(panel.typed)
        typed[np.flatnonzero(panel.typed)[::step]] = True
        folder = Path("work/joint/growth") / f"{n}-{seed}-{label}"
        folder.mkdir(exist_ok=True, parents=True)
        calls = panel.targets.sum(axis=1)[:, typed]
        phase, dose = human_beagle.predict(
            folder, Path("work/beagle.jar"), panel.pos, panel.donors, typed, calls
        )
        # Transfer settings using the nearer marker density per bp.
        rate = 1 if step == 3 else 4
        for i, pair in enumerate(panel.targets):
            y = pair.sum(axis=0)
            same = np.diff(phase[i, typed & (y == 1)]) == 0
            result = tsls.diploid(
                idx, np.where(typed, y, -1), rate * panel.pos * 4e-4 / n, 0.0005
            )
            for name, p, q in [
                ("beagle-default", dose[i], same),
                ("hierarchy", result.dosage, result.same_phase),
            ]:
                scores = known.score(pair, typed, p, q)
                rows.append([n, seed, label, i, name, *scores.values()])
    return rows


if __name__ == "__main__":
    with (out / "growth.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "donors seed mask target method typed hidden links switches rmse r2".split()
        )
        for n, seed in product([128, 2048], range(201, 207)):
            writer.writerows(run(n, seed))
            f.flush()
            print(n, seed, flush=True)
