"""Fixed-window donor selection and full-donor timing on matched rice slices."""

import csv
import ctypes as ct
import resource
import sys
import time
from pathlib import Path
import numpy as np
import tsls
import an_data


def choose(a, t):
    # One short window, the same complement search as inheritance_panel.
    lib = ct.CDLL(str(cache / "choose.so"))
    lib.choose.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 4
    lib.choose.restype = None
    assert a.typed.sum() <= 64
    panel = np.zeros(37870, "u8")
    ones = np.zeros(1, "u8")
    twos = np.zeros(1, "u8")
    ids = np.empty(96, "i4")
    for k, j in enumerate(np.flatnonzero(a.typed)):
        variant = next(
            a.ts.variants(
                left=a.ts.site(j).position,
                alleles=tuple(a.alleles[j]),
                isolated_as_missing=False,
            )
        )
        assert variant.site.id == j
        bit = np.uint64(1 << k)
        panel[variant.genotypes == 1] |= bit
        if a.truth[t, j] == 1:
            ones[0] |= bit
        if a.truth[t, j] == 2:
            twos[0] |= bit
    lib.choose(37870, 1, 1, *[x.ctypes.data for x in [panel, ones, twos, ids]])
    assert len(set(ids)) == 96
    return a.ts.samples()[ids]


def run(name, m, t, k, rank, tiles):
    tic = time.perf_counter()
    a = an_data.load(name, m)
    ts = a.ts
    pos = ts.sites_position
    assert np.all(np.diff(a.bp) > 0)
    np.testing.assert_allclose(np.interp(pos, a.bp, a.hazard), a.x)
    y = a.truth[t]
    calls = np.where(a.typed, y, -1)
    np.testing.assert_array_equal(
        a.q[2 * t : 2 * t + 2].sum(axis=0)[a.typed], calls[a.typed]
    )
    truth = np.diff(a.q[2 * t, calls == 1]) == 0
    if k < 37870:
        ts = ts.simplify(choose(a, t)[:k], filter_sites=False, keep_unary=True)
    bp = ts.breakpoints(as_array=True)
    extra = np.setdiff1d(bp[(bp > pos[0]) & (bp <= pos[-1])], pos)
    assert len(extra) == 0
    prep = time.perf_counter() - tic
    tic = time.perf_counter()
    idx = tsls.Index(ts, alleles=a.alleles)
    index = time.perf_counter() - tic
    prefix = cache / f"{name}-{m}-{t}-{rank}"
    if tiles:
        models = [("tile", tile) for tile in tiles]
    else:
        alg = tsls.Diploid(idx, model="conserving")
        models = [("hierarchy", 0.5), ("global", 0), ("conserving", None)]
        if m != 2000 or rank != 4:
            models = models[:1]
    for model, f in models:
        tic = time.perf_counter()
        cpu = time.process_time()
        if tiles:
            p = tsls.diploid(
                idx, calls, 3 * a.hazard, 0.04, positions=a.bp, rank=rank, block_size=f
            )
        elif f is None:
            p = alg.run(
                calls, -np.expm1(-3 * np.diff(a.x, prepend=a.x[0])), 0.04, rank=rank
            )
        else:
            p = alg.run_map(
                calls, a.bp, 3 * a.hazard, 0.04, local_fraction=f, rank=rank
            )
        elapsed = time.perf_counter() - tic
        cpu = time.process_time() - cpu
        diff = [""] * 3
        if tiles:
            ref = np.load(str(prefix) + ".npz")
            diff = [
                abs(p.genotype_probabilities - ref["gp"]).max(),
                abs(p.same_phase - ref["same"]).max(initial=0),
                abs(p.log_likelihood - ref["ll"]),
            ]
            assert max(diff[:2]) < 1e-10, diff
        elif model == "hierarchy" and k == 37870:
            np.savez(
                prefix,
                gp=p.genotype_probabilities,
                same=p.same_phase,
                ll=p.log_likelihood - 2 * (~a.typed).sum() * np.log1p(-0.04),
            )
        err = p.dosage[~a.typed] - y[~a.typed]
        row = [
            name,
            m,
            t,
            k,
            rank,
            model,
            f,
            len(err),
            err @ err,
            len(truth),
            np.count_nonzero(truth != (p.same_phase >= 0.5)),
            np.square(truth - p.same_phase).sum(),
            ts.num_trees,
            len(extra),
            prep,
            index,
            elapsed,
            cpu,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            *diff,
        ]
        print(row, flush=True)
        yield row


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    old = sys.argv[2] == "tiles"
    with Path(sys.argv[3]).open("x") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            "panel sites target donors rank model parameter hidden sse links switches brier trees offsite prep index wall cpu peak_mib gp_diff link_diff log_diff".split()
        )
        for name in ["pilot", "distal"]:
            for m, t, rank in [
                (250, 3, 2),
                (1000, 3, 2),
                (2000, 3, 2),
                (2000, 3, 4),
                (2000, 5, 4),
            ]:
                tiles = ([1, 16, 96] if m == 250 else [96]) if old else []
                for k in [24, 96, 37870] if rank == 4 and not old else [37870]:
                    w.writerows(run(name, m, t, k, rank, tiles))
                    stream.flush()
