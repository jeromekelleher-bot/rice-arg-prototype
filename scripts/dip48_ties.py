"""Audit threshold changes in the full chromosome 3 right stress comparison."""

import argparse
import time
from pathlib import Path

import numpy as np
import tskit
import tsls
from inheritance_panel import base, weights

arm = "chr3-right-t30"
cache = Path("work/dip48/threshold.npz")


def run(save):
    data = np.load(weights / (arm + ".npz"))
    typed = data["typed"]
    calls = np.where(typed, data["truth"][5], -1)
    bp, g = np.loadtxt(
        base / "tuning/beagle" / arm / "nam-1.hapmap", skiprows=1, usecols=(1, 3)
    ).T
    h = np.interp(data["pos"], bp, g) * (3 * 0.04 * 3e6 / 37870)
    rho = -np.expm1(-np.diff(h, prepend=h[0]))
    ts = tskit.load(base / arm / "result.trees")
    alg = tsls.Diploid(tsls.Index(ts, alleles=data["alleles"]), model="conserving")
    start = time.perf_counter()
    p = alg.run(calls, rho, 0.04, rank=2)
    print("seconds", time.perf_counter() - start)
    assert len(p.same_phase) == 4
    if save:
        np.savez(cache, **vars(p), dosage=p.dosage, logp=p.log_likelihood)
    else:
        with np.load(cache) as q:
            for k, x in dict(vars(p), dosage=p.dosage, logp=p.log_likelihood).items():
                if k != "haplotypes":
                    delta = abs(q[k] - x)
                    print(k, delta.max(), np.quantile(delta, 0.99), delta.argmax())
                    np.testing.assert_allclose(q[k], x, atol=1e-10, rtol=1e-10)
            flips = (q["same_phase"] >= 0.5) != (p.same_phase >= 0.5)
            ties = abs(q["same_phase"] - 0.5) <= 1e-10
            print(
                "links, ties, flips, away, phased",
                len(flips),
                ties.sum(),
                flips.sum(),
                (flips & ~ties).sum(),
                (p.haplotypes != q["haplotypes"]).sum(),
            )
            assert not (flips & ~ties).any()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--save", action="store_true")
    run(parser.parse_args().save)
