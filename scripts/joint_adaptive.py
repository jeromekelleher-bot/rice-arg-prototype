"""Compare adaptive native predictions to the prototype and fixed rank four."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product

import numpy as np
import tsls
from joint_beagle import ab, designs, panel
from joint_contrasts import contrasts, inputs
from joint_eval import score
from joint_model import Joint
from joint_report import save


def evaluate(job):
    design, i = job
    a = panel(design, i)
    rows = []
    for src, ts in a.trees.items():
        idx = tsls.Index(ts, alleles=["0", "1"])
        engine = Joint(ts, lambda x: x * 4e-4 / 128, 4)
        for n in ab.densities:
            g = 0.5 if n == 25 else 2
            y = np.where(ab.hidden(a, n), -1, a.y[::2] + a.y[1::2])
            results = tsls.diploid(
                idx,
                y,
                ts.sites_position * (4e-4 / 128) * (2 * g),
                0.0005,
                merge_tolerance=0.001,
            )
            total = np.zeros(5)
            diffs = np.zeros(3)
            ranks = np.zeros(5, dtype=int)
            forced = 0
            for t, (calls, p) in enumerate(zip(y, results, strict=True)):
                q = engine.predict(calls, "hierarchy", g, g, 0.0005, adaptive=True)
                np.testing.assert_allclose(
                    p.reductions, q.reductions[calls == 1], atol=1e-9, rtol=0
                )
                diffs = np.maximum(
                    diffs,
                    [
                        abs(p.genotype_probabilities - q.gp).max(),
                        abs(p.same_phase - q.same).max(initial=0),
                        abs(p.log_likelihood - q.logp),
                    ],
                )
                total += score(a, n, t, p.dosage, p.same_phase)
                ranks += np.bincount(
                    p.reductions[:, :, 0].astype(int).ravel(), minlength=5
                )
                forced += int(p.reductions[:, :, 2].sum())
            assert diffs.max() < 1e-9
            rows.append(
                [design, i, n, "adaptive-" + src, *total, *ranks[1:], forced, *diffs]
            )
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        batches = pool.map(evaluate, product(designs, range(70, 100)))
        rows = [row for batch in batches for row in batch]
    save(
        "adaptive.csv",
        "design replicate markers method hidden sse links switches phase_brier_sum rank1 rank2 rank3 rank4 forced max_gp_diff max_link_diff log_diff",
        rows,
    )
    data = inputs()
    for d, i, n, name, *scores in rows:
        data[d, i, n, name] = np.array(scores[:4])
    pairs = [
        ("adaptive-true", "hierarchy"),
        ("adaptive-inferred", "inferred_hierarchy"),
        ("adaptive-true", "rank8"),
    ]
    save(
        "adaptive-summary.csv",
        "markers method reference rmse reference_rmse ratio lo hi switch_diff sw_lo sw_hi",
        contrasts(data, pairs),
    )
