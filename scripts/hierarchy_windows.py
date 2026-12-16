"""Cross transitions and conditioning widths in matched 10k-site windows."""

import csv
import ctypes as ct
import resource
import sys
import tempfile
import time
from pathlib import Path
import numpy as np
import tsls
import an_data
from inheritance_panel import project
from inheritance_rice import subtree


def select(lib, a):
    # Rebuild the packed input to inheritance_panel.choose from the exact slice.
    sites = np.flatnonzero(a.typed)
    starts = np.unique(np.r_[np.arange(0, len(sites) - 64, 32), len(sites) - 64])
    centers = sites[starts + 32]
    windows = np.clip(
        np.searchsorted(centers, np.arange(len(a.typed))) - 1, 0, len(starts) - 2
    ).astype("i4")
    calls = a.truth[:8]
    panel = np.zeros((len(starts), 37870), "u8")
    ones = np.zeros((len(starts), 8), "u8")
    twos = np.zeros_like(ones)
    typed = []
    for j in sites:
        v = next(
            a.ts.variants(
                left=a.ts.site(j).position,
                alleles=tuple(a.alleles[j]),
                isolated_as_missing=False,
            )
        )
        assert v.site.id == j
        typed.append(v.genotypes.copy())
    for w, start in enumerate(starts):
        for k, j in enumerate(sites[start : start + 64]):
            bit = np.uint64(1 << k)
            panel[w, typed[start + k] == 1] |= bit
            ones[w, calls[:, j] == 1] |= bit
            twos[w, calls[:, j] == 2] |= bit
    ids = np.empty((len(starts), 8, lib.donor_count()), "i4")
    lib.choose.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 4
    lib.choose.restype = None
    lib.choose(
        37870, 8, len(starts), *[arr.ctypes.data for arr in [panel, ones, twos, ids]]
    )
    assert ids.min() >= 0 and ids.max() < 37870
    return np.concatenate([ids[:-1], ids[1:]], axis=2), windows


def panels(a, width, cache):
    tic = time.monotonic()
    if width == 37870:
        idx = tsls.Index(a.ts, alleles=a.alleles)
        elapsed = time.monotonic() - tic
        for t in range(8):
            yield t, idx, elapsed
        return
    lib = ct.CDLL(str(cache / f"select{width}.so"))
    selected, windows = select(lib, a)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        project(lib, folder, a.ts, selected, windows, a.alleles)
        raw = np.load(folder / "tree.npz")
        shared = time.monotonic() - tic
        for t in range(8):
            tic = time.monotonic()
            ts, sites, _ = subtree(
                folder, t, raw["times"], raw["ancestral"], np.ones_like(a.typed)
            )
            np.testing.assert_array_equal(sites, np.arange(len(a.typed)))
            idx = tsls.Index(ts, alleles=["0", "1"])
            yield t, idx, shared + time.monotonic() - tic


def run(name, cache):
    a = an_data.load(name, 10000)
    x = a.ts.sites_position
    bp = a.ts.breakpoints(as_array=True)
    assert np.isin(bp[(bp > x[0]) & (bp <= x[-1])], x).all()
    np.testing.assert_allclose(np.interp(x, a.bp, a.hazard), a.x)
    frozen = list(csv.DictReader(Path("diploid/results/joint/rice.csv").open()))
    for width in [24, 96, 37870]:
        for t, idx, prep in panels(a, width, cache):
            y = a.truth[t]
            calls = np.where(a.typed, y, -1)
            np.testing.assert_array_equal(
                a.q[2 * t : 2 * t + 2].sum(axis=0)[a.typed], y[a.typed]
            )
            truth = np.diff(a.q[2 * t, calls == 1]) == 0
            for name_model, f in [
                ("hierarchy", 0.5),
                ("global", 0),
                ("conserving", None),
            ]:
                tic = time.monotonic()
                cpu = time.process_time()
                p = tsls.diploid(
                    idx,
                    calls,
                    3 * a.x,
                    0.04,
                    model="conserving" if f is None else "hierarchy",
                    local_fraction=f,
                    rank=4,
                    block_size=96,
                )
                cpu = time.process_time() - cpu
                elapsed = time.monotonic() - tic
                err = p.dosage[~a.typed] - y[~a.typed]
                switches = np.count_nonzero(truth != (p.same_phase >= 0.5))
                if width == 37870 and name_model == "hierarchy":
                    ref = next(
                        r
                        for r in frozen
                        if r["panel"] == name
                        and int(r["sites"]) == 10000
                        and int(r["rank"]) == 4
                        and int(r["target"]) == t
                    )
                    assert switches == int(ref["switches"])
                    np.testing.assert_allclose(
                        np.sqrt(err @ err / len(err)),
                        float(ref["rmse"]),
                        atol=1e-10,
                        rtol=0,
                    )
                print(name, width, t, name_model, cpu, flush=True)
                yield [
                    name,
                    width,
                    t,
                    name_model,
                    len(err),
                    err @ err,
                    len(truth),
                    switches,
                    np.square(truth - p.same_phase).sum(),
                    prep,
                    elapsed,
                    cpu,
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                ]


if __name__ == "__main__":
    with Path(sys.argv[2]).open("x") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            "panel donors target model hidden sse links switches brier prep wall cpu peak_mib".split()
        )
        for name in ["pilot", "distal"]:
            for row in run(name, Path(sys.argv[1])):
                w.writerow(row)
                stream.flush()
