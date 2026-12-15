"""Measure rank convergence on a fixed subset of true confirmation panels."""

import csv
from itertools import product
import numpy as np
from joint_beagle import ab, designs, out, panel
from joint_model import Joint
from joint_eval import score


def measure():
    for d, i in product(designs, range(70, 75)):
        a = panel(d, i)
        engines = {
            r: Joint(a.trees["true"], lambda x: x * 4e-4 / 128, r)
            for r in (16, 8, 4, 2)
        }
        for n in ab.densities:
            g = 0.5 if n == 25 else 2
            hidden = ab.hidden(a, n)
            for t, y in enumerate(a.y[::2] + a.y[1::2]):
                query = np.where(hidden, -1, y)
                for r in (16, 8, 4, 2, "adaptive4", "adaptive8"):
                    adaptive = isinstance(r, str)
                    model = engines[int(r[-1]) if adaptive else r]
                    p = model.predict(
                        query, "hierarchy", g, g, 0.0005, adaptive=adaptive
                    )
                    dose = p.gp @ np.arange(3)
                    if r == 16:
                        base = dose
                        phase = p.same
                    delta = dose[hidden] - base[hidden]
                    log = []
                    if adaptive:
                        values = p.reductions.reshape(-1, 3)
                        events = values[values[:, 0] > 0]
                        log = [len(events), events[:, 0].sum(), events[:, 2].sum()]
                    yield [
                        d,
                        i,
                        n,
                        t,
                        r,
                        *score(a, n, t, dose, p.same),
                        delta @ delta,
                        np.abs(p.same - phase).sum(),
                        *(log or [""] * 3),
                    ]


if __name__ == "__main__":
    with (out / "rank.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "design replicate markers target rank hidden sse links switches phase_brier_sum dosage_delta_sse phase_delta_abs reductions rank_sum forced".split()
        )
        writer.writerows(measure())
