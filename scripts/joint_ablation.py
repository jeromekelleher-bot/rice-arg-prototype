"""Hold the hierarchy fixed while restricting donor eligibility to samples."""

import argparse
import csv
from functools import partial
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import numpy as np
from joint_beagle import ab, designs, out, panel
from joint_contrasts import contrasts, inputs
from joint_eval import score
from joint_model import Joint
from joint_report import save


def evaluate(job, adaptive=False):
    design, i = job
    a = panel(design, i)
    rows = []
    for src, ts in a.trees.items():
        engine = Joint(ts, lambda x: x * 4e-4 / 128, 4)
        for n in ab.densities:
            g = 0.5 if n == 25 else 2
            hidden = ab.hidden(a, n)
            for name, local in [("tips-" + src, g), ("tips-global", 0)]:
                if local == 0 and src != "true":
                    continue
                total = np.zeros(5)
                for t, y in enumerate(a.y[::2] + a.y[1::2]):
                    calls = np.where(hidden, -1, y)
                    p = engine.predict(
                        calls,
                        "hierarchy",
                        2 * g - local,
                        local,
                        0.0005,
                        samples=True,
                        adaptive=adaptive,
                    )
                    total += score(a, n, t, p.gp @ np.arange(3), p.same)
                if adaptive:
                    name = "adaptive-" + name
                rows.append([design, i, n, name, *total])
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--adaptive", action="store_true")
    args = parser.parse_args()
    prefix = "ablation-adaptive" if args.adaptive else "ablation"
    data = inputs(["adaptive", "ablation"] if args.adaptive else [])
    run = partial(evaluate, adaptive=args.adaptive)
    with ProcessPoolExecutor(2) as pool, (out / f"{prefix}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "design replicate markers method hidden sse links switches phase_brier_sum".split()
        )
        for batch in pool.map(run, product(designs, range(70, 100))):
            for d, i, n, name, *scores in batch:
                if name == "tips-global":
                    np.testing.assert_allclose(
                        scores[:4], data[d, i, n, "matched-samples"], atol=1e-9, rtol=0
                    )
                data[d, i, n, name] = np.array(scores[:4])
            writer.writerows(batch)
            f.flush()
    pairs = [
        ("hierarchy", "tips-true"),
        ("inferred_hierarchy", "tips-inferred"),
        ("global", "tips-global"),
        ("inferred_global", "tips-global"),
        ("tips-true", "tips-global"),
        ("tips-inferred", "tips-global"),
    ]
    if args.adaptive:
        pairs = [
            ("adaptive-true", "adaptive-tips-true"),
            ("adaptive-inferred", "adaptive-tips-inferred"),
            ("adaptive-tips-true", "adaptive-tips-global"),
            ("adaptive-tips-inferred", "adaptive-tips-global"),
            ("adaptive-tips-true", "tips-true"),
            ("adaptive-tips-inferred", "tips-inferred"),
        ]
    save(
        f"{prefix}-summary.csv",
        "markers method reference rmse reference_rmse ratio lo hi switch_diff sw_lo sw_hi",
        contrasts(data, pairs),
    )
