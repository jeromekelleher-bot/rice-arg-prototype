"""Verify the tsls implementation on all confirmation panels and quantify phase costs."""

import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import numpy as np
import tsls
from an_kernel import Kernel
from joint_beagle import ab, designs, out, panel, settings
from joint_eval import score
from joint_model import Joint


def compare(job):
    design, i = job
    a = panel(design, i)
    rows = []
    for src, ts in a.trees.items():
        idx = tsls.Index(ts, alleles=["0", "1"])
        engine = Joint(ts, lambda x: x * 4e-4 / 128, 4)
        for n in ab.densities:
            g = 1 if n == 25 else 4
            typed = ~ab.hidden(a, n)
            diff = np.zeros(3)
            pooled = np.zeros(5)
            for t, y in enumerate(a.y[::2] + a.y[1::2]):
                calls = np.where(typed, y, -1)
                p = tsls.diploid(
                    idx, calls, ts.sites_position * (4e-4 / 128) * g, 0.0005
                )
                q = engine.predict(calls, "hierarchy", g / 2, g / 2, 0.0005)
                diff = np.maximum(
                    diff,
                    [
                        abs(p.genotype_probabilities - q.gp).max(),
                        abs(p.same_phase - q.same).max(initial=0),
                        abs(p.log_likelihood - q.logp),
                    ],
                )
                pooled += score(a, n, t, p.dosage, p.same_phase)
            assert diff.max() < 1e-8, diff
            rows.append([design, i, n, src, *pooled, *diff])
            if src == "true":
                k = json.loads((out / "beagle.json").read_text())[str(n)][0]
                path = (
                    a.directory
                    / "beagle"
                    / ("-".join(map(str, (n, *settings[k]))) + ".vcf.gz")
                )
                with gzip.open(path, "rt") as f:
                    calls = np.array(
                        [
                            [int(v[0]) for v in line.split()[9:]]
                            for line in f
                            if not line.startswith("#")
                        ],
                        dtype="i1",
                    ).T
                phased = a.y.copy()
                phased[::2] = calls
                phased[1::2] = a.y[::2] + a.y[1::2] - calls
                kernel = Kernel(
                    ts, lambda x: x * 4e-4 / 128, library="work/joint/r2.so"
                )
                for name, h in [("true-phase", a.y), ("beagle-phase", phased)]:
                    queries = np.where(typed, h, -1).astype("i1")
                    assert np.isin(queries[:, typed], [0, 1]).all()
                    probs = np.vstack(
                        [
                            kernel.run(
                                batch, "hierarchy", "global", g / 2, g / 2, 0.0005
                            ).prediction
                            for batch in np.split(queries, 6)
                        ]
                    )
                    count, sse = ab.score(a, n, probs[::2] + probs[1::2])
                    rows.append([design, i, n, name, count, sse, *([""] * 6)])
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool, (out / "native.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "design replicate markers method hidden sse links switches phase_brier_sum max_gp_diff max_link_diff log_diff".split()
        )
        for batch in pool.map(compare, product(designs, range(70, 100))):
            writer.writerows(batch)
            f.flush()
