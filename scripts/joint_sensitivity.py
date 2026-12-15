"""Secondary kernel, rank and matched hazard checks on true trees."""

import csv
from itertools import product
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from joint_eval import score
from joint_beagle import ab, designs, panel, out
from joint_model import Joint
from smooth import Sparse, smooth


def run(job):
    design, i = job
    a = panel(design, i)
    ts = a.trees["true"]
    rows = []
    solvers = {r: Joint(ts, lambda x: x * 4e-4 / 128, r) for r in [2, 4, 8]}
    donors = np.ascontiguousarray(ts.genotype_matrix(), dtype="i1")
    sparse = Sparse.from_panel(donors)
    for n in ab.densities:
        g = 1 if n == 25 else 4
        typed = ~ab.hidden(a, n)
        losses = {}
        for t, y in enumerate(a.y[::2] + a.y[1::2]):
            query = np.where(typed, y, -1)
            for name in ["rank2", "rank4", "rank8", "matched-samples", "grand"]:
                if name == "matched-samples":
                    p = smooth(
                        donors[typed],
                        (a.positions - a.positions[0]) * (g * 4e-4 / 128),
                        typed,
                        y[typed],
                        0.0005,
                        4,
                        sparse,
                        merge=True,
                    )
                elif name == "grand":
                    p = solvers[4].predict(query, "grand", g / 2, g / 2, 0.002)
                else:
                    p = solvers[int(name[-1])].predict(
                        query, "hierarchy", g / 2, g / 2, 0.0005
                    )
                pred = p.gp @ np.arange(3)
                result = score(a, n, t, pred, p.same)
                err = p.gp[~typed] - np.eye(3)[y[~typed]]
                result.append((err**2).sum())
                losses.setdefault(name, np.zeros(6))
                losses[name] += result
        for name, value in losses.items():
            rows.append([design, i, n, name, *value])
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool, (out / "sensitivity.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "design replicate markers method hidden sse links switches phase_brier_sum genotype_brier_sum".split()
        )
        for batch in pool.map(run, product(designs, range(70, 100))):
            writer.writerows(batch)
            f.flush()
