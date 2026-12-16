"""Replay frozen inputs, keeping target-level scores and numerical checks."""

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
import tskit
import tsls
from joint_beagle import ab, designs, out, panel, run, settings
from joint_eval import score
from joint_model import Joint


def check(a, design, i):
    path = ab.base / design / str(i)
    data = np.load(path / "queries.npz")
    full = tskit.load(path / "full.trees")
    G = full.genotype_matrix(alleles=("0", "1"))
    assert not np.intersect1d(data["held"], data["donors"]).size
    np.testing.assert_array_equal(a.y, G[:, data["held"]].T)
    for ts in a.trees.values():
        assert ts.num_samples == 128
        np.testing.assert_array_equal(ts.sites_position, full.sites_position)
        np.testing.assert_array_equal(
            ts.genotype_matrix(alleles=("0", "1")), G[:, data["donors"]]
        )

    seed = (
        50000 + 1000 * designs.index(design) + i
        if i >= 70
        else 1000 + 100 * designs.index(design) + i
    )
    common = np.flatnonzero(abs(G[:, data["donors"]].mean(axis=1) - 0.5) < 0.4)
    np.testing.assert_array_equal(
        a.markers, np.random.default_rng(seed).choice(common, 100, replace=False)
    )
    for n in ab.densities:
        path = a.directory / "beagle" / f"gt{n}.vcf"
        rows = [
            line.split()
            for line in path.read_text().splitlines()
            if not line.startswith("#")
        ]
        keep = np.sort(a.markers[:n])
        np.testing.assert_array_equal([int(row[1]) for row in rows], a.positions[keep])
        codes = ["0/0", "0/1", "1/1"]
        calls = np.array([[codes.index(v) for v in row[9:]] for row in rows])
        np.testing.assert_array_equal(calls.T, (a.y[::2] + a.y[1::2])[:, keep])


def evaluate(job):
    design, i = job
    a = panel(design, i)
    check(a, design, i)
    rows = []
    for src, ts in a.trees.items():
        engine = Joint(ts, lambda x: x * 4e-4 / 128, 4)
        alg = tsls.Diploid(tsls.Index(ts, alleles=["0", "1"]), model="conserving")
        for n in ab.densities:
            total = 1 if n == 25 else 4
            x = ts.sites_position * (total * 4e-4 / 128)
            rho = -np.expm1(-np.diff(x, prepend=x[0]))
            typed = ~ab.hidden(a, n)
            mu = 0.0005
            for t, y in enumerate(a.y[::2] + a.y[1::2]):
                calls = np.where(typed, y, -1)
                for name, f in [
                    ("hierarchy", 0.5),
                    ("global", 0),
                    ("conserving", None),
                ]:
                    start = time.perf_counter()
                    if f is None:
                        p = alg.run(calls, rho, mu)
                    else:
                        p = alg.run_map(
                            calls, ts.sites_position, x, mu, local_fraction=f
                        )
                    elapsed = time.perf_counter() - start
                    diff = [""] * 4
                    if f == 0.5:
                        q = engine.predict(calls, name, total / 2, total / 2, mu)
                        delta = (
                            p.log_likelihood
                            - q.logp
                            - 2 * (~typed).sum() * np.log1p(-mu)
                        )
                        flips = (p.same_phase >= 0.5) != (q.same >= 0.5)
                        diff = [
                            abs(p.genotype_probabilities - q.gp).max(),
                            abs(p.same_phase - q.same).max(initial=0),
                            abs(delta),
                            flips.sum(),
                        ]
                        assert max(diff[:2]) < 1e-10 and abs(delta) < 1e-8, (
                            job,
                            n,
                            t,
                            src,
                            diff,
                        )
                    rows.append(
                        [
                            n,
                            src,
                            name,
                            t,
                            *score(a, n, t, p.dosage, p.same_phase),
                            elapsed,
                            *diff,
                        ]
                    )
    if i >= 70:
        for n in ab.densities:
            for name, k in [
                ("default", 0),
                ("tuned", json.loads((out / "beagle.json").read_text())[str(n)][0]),
            ]:
                job_name = "-".join(map(str, (n, *settings[k])))
                folder = a.directory / "beagle"
                np.testing.assert_array_equal(
                    ab.read_predictions(folder / (job_name + ".vcf.gz"), a, n),
                    np.load(folder / (job_name + ".npz"))["dosage"],
                )
                for _, _, t, *metrics in run(a, n, k):
                    rows.append([n, "shared", name, t, *metrics, *([""] * 6)])
        for n, src, name, g, local, mu, t, *metrics in csv.reader(
            (a.directory / "confirm.csv").open()
        ):
            if name == "samples":
                fit = json.loads((out / "fit.json").read_text())[n]
                assert [name, float(g), float(local), float(mu)] in fit
                rows.append([n, "shared", name, t, *metrics, *([""] * 5)])
        assert len(rows) == 216
    return [[design, i, *row] for row in rows]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--dev", action="store_true")
    args = parser.parse_args()
    with args.output.open("x") as stream, ProcessPoolExecutor(3) as pool:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            "design panel markers source model target hidden sse links switches brier seconds gp_diff link_diff log_diff flips".split()
        )
        for batch in pool.map(
            evaluate, product(designs, [10] if args.dev else range(70, 100))
        ):
            w.writerows(batch)
            stream.flush()
            print(batch[0][:2], flush=True)
