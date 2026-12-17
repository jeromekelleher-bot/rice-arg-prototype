"""Replay the joint study with the public per-site API."""

import csv
import json
import sys
import time
from itertools import product

import numpy as np
import tsls
from dip48 import models
from hierarchy_sim import check
from joint_beagle import ab, designs, out, panel, run, settings
from joint_eval import score


def evaluate(design, i):
    a = panel(design, i)
    check(a, design, i)
    for src, ts in a.trees.items():
        idx = tsls.Index(ts, alleles=["0", "1"])
        for model in models if i < 70 else ["conserving"]:
            alg = tsls.Diploid(idx, model=model)
            for n in ab.densities:
                h = ts.sites_position * ((1 if n == 25 else 4) * 4e-4 / 128)
                rho = -np.expm1(-np.diff(h, prepend=h[0]))
                typed = ~ab.hidden(a, n)
                for rank in [2, 4] if i < 70 else [4]:
                    for t, y in enumerate(a.y[::2] + a.y[1::2]):
                        calls = np.where(typed, y, -1)
                        start = time.process_time()
                        p = alg.run(calls, rho, 0.0005, rank=rank)
                        cpu = time.process_time() - start
                        np.testing.assert_allclose(
                            p.genotype_probabilities.sum(axis=1), 1, atol=1e-10, rtol=0
                        )
                        yield [
                            design,
                            i,
                            n,
                            src,
                            model,
                            rank,
                            t,
                            *score(a, n, t, p.dosage, p.same_phase),
                            cpu,
                        ]
    if i >= 70:
        for n in ab.densities:
            k = json.loads((out / "beagle.json").read_text())[str(n)][0]
            job = "-".join(map(str, (n, *settings[k])))
            folder = a.directory / "beagle"
            np.testing.assert_array_equal(
                ab.read_predictions(folder / (job + ".vcf.gz"), a, n),
                np.load(folder / (job + ".npz"))["dosage"],
            )
            for _, _, t, *metrics in run(a, n, k):
                yield [design, i, n, "shared", "beagle", 0, t, *metrics, ""]


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        [
            "design",
            "panel",
            "markers",
            "source",
            "model",
            "rank",
            "target",
            "hidden",
            "sse",
            "links",
            "switches",
            "brier",
            "cpu",
        ]
    )
    for design, i in product(designs, [10] if "--dev" in sys.argv else range(70, 100)):
        w.writerows(evaluate(design, i))
        sys.stdout.flush()
