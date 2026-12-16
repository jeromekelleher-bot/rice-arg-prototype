"""Secondary arm experiment using the frozen marker-projected conditioning panels."""

import csv
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import numpy as np
import tsls
from inheritance_panel import arms, root, base, weights
from inheritance_rice import subtree


def batch(job):
    arm, start, audit = job
    folder = root / arm
    src = np.load(weights / (arm + ".npz"))
    typed = src["typed"]
    pos = src["pos"]
    truth = src["truth"]
    observed = src["queries"][:, :, typed]
    raw = np.load(folder / "tree.npz")
    ancestral = raw["ancestral"]
    times = raw["times"]
    bp, g = np.loadtxt(
        base / "tuning/beagle" / arm / "nam-1.hapmap", skiprows=1, usecols=(1, 3)
    ).T
    H = np.interp(pos, bp, g) * (3 * 0.04 * 3e6 / 37870)
    beagle = np.load(folder / "beagle-dosage.npy", mmap_mode="r")
    phase = np.load(folder / "beagle-phase.npy")
    rows = []
    for t in range(start, start + 5):
        tic = time.perf_counter()
        ts, j, _ = subtree(folder, t, times, ancestral, typed)
        prep = time.perf_counter() - tic
        tic = time.perf_counter()
        alg = tsls.Diploid(tsls.Index(ts, alleles=["0", "1"]), model="conserving")
        index = time.perf_counter() - tic
        y = truth[t]
        np.testing.assert_array_equal(observed[t].sum(axis=0), y[typed])
        np.testing.assert_allclose(beagle[t, typed], y[typed], atol=0.001)
        het = y[typed] == 1
        same = np.diff(observed[t, 0, het]) == 0
        calls = np.where(typed[j], y[j], -1)
        h = H[j]
        rho = -np.expm1(-np.diff(h, prepend=h[0]))
        if audit:
            # Reproduce the historical ancestral-first encoding and map scaling.
            ref = tsls.Diploid(tsls.Index(ts), model="conserving")
            flipped = calls.copy()
            flip = ancestral[j].astype(bool) & typed[j]
            flipped[flip] = 2 - calls[flip]
            old_h = np.interp(pos[j], bp, g) * (0.04 * 3e6 / 37870) * 3
            old = ref.run(flipped, -np.expm1(-np.diff(old_h, prepend=old_h[0])), 0.04)
            flip_link = np.diff(ancestral[typed][het]) != 0
            old_link = np.where(flip_link, 1 - old.same_phase, old.same_phase)
            old_dose = np.where(ancestral[j], 2 - old.dosage, old.dosage)
            with (folder / f"{t}.csv").open() as stream:
                frozen = list(csv.reader(stream))[1]
            assert int(frozen[10]) == np.count_nonzero((old_link >= 0.5) != same)
        for model, f in [
            ("beagle", None),
            ("conserving", None),
            ("global", 0),
            ("hierarchy", 0.5),
        ]:
            tic = time.perf_counter()
            cpu = time.process_time()
            if model == "beagle":
                dose = beagle[t].astype(float)
                link = np.diff(phase[t, het]) == 0
            else:
                if f is None:
                    p = alg.run(calls, rho, 0.04)
                else:
                    p = alg.run_map(calls, ts.sites_position, h, 0.04, local_fraction=f)
                dose = 2.0 * ancestral
                dose[j] = p.dosage
                link = p.same_phase
            elapsed = time.perf_counter() - tic
            cpu = time.process_time() - cpu
            err = dose[~typed] - y[~typed]
            if audit:
                if model == "beagle":
                    continue
                ties = abs(link - 0.5) < 1e-10
                check = [""] * 4
                if model == "conserving":
                    diff = abs(old_link - link).max(initial=0)
                    flips = (old_link >= 0.5) != (link >= 0.5)
                    check = [
                        abs(old_dose - p.dosage).max(),
                        diff,
                        flips.sum(),
                        np.count_nonzero(flips & ~ties),
                    ]
                    assert max(check[:2]) < 1e-10 and check[3] == 0, (arm, t, check)
                errors = (link >= 0.5) != same
                rows.append(
                    [
                        arm,
                        t,
                        model,
                        len(link),
                        ties.sum(),
                        errors.sum(),
                        errors[~ties].sum(),
                        *check,
                    ]
                )
                continue
            rows.append(
                [
                    arm,
                    t,
                    model,
                    len(y),
                    len(j),
                    ts.num_edges,
                    len(err),
                    err @ err,
                    len(same),
                    np.count_nonzero((link >= 0.5) != same),
                    ""
                    if model == "beagle"
                    else np.square(same.astype(float) - link).sum(),
                    prep,
                    index,
                    elapsed,
                    cpu,
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                ]
            )
        print(arm, t, rows[-1][-3:], flush=True)
    return rows


if __name__ == "__main__":
    audit = "--ties" in sys.argv
    with (
        Path(sys.argv[1]).open("x") as stream,
        ProcessPoolExecutor(int(sys.argv[2])) as pool,
    ):
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            "arm target model links ties switches switches_away_from_ties dose_diff link_diff flips flips_away_from_ties".split()
            if audit
            else "arm target model sites retained edges hidden sse links switches brier prep index wall cpu peak_mib".split()
        )
        for rows in pool.map(batch, product(arms, range(0, 50, 5), [audit])):
            w.writerows(rows)
            stream.flush()
