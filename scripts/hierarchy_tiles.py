"""Cross-check historical tiled predictions against the independent C implementation."""

import csv
import sys
import time
from pathlib import Path
import numpy as np
import tsls
import tskit
import known
from joint_beagle import panel, ab


def cases():
    a = panel("mix", 10)
    for src, ts in a.trees.items():
        yield (
            src,
            ts,
            np.where(ab.hidden(a, 100), -1, a.y[0] + a.y[1]),
            4e-4 * 4 / 128,
            [1, 16, 96],
        )
    a = known.simulate(2048, 201, "growth-dense")
    for src, ts in [
        ("growth", a.ref),
        ("growth-inferred", tskit.load("work/joint/breakpoints/2048-201.trees")),
    ]:
        yield (
            src,
            ts,
            np.where(a.typed, a.targets[0].sum(axis=0), -1),
            4e-4 * 4 / 2048,
            [96],
        )


def check(cache, old):
    for src, ts, calls, rate, tiles in cases():
        idx = tsls.Index(ts, alleles=["0", "1"])
        if not old:
            alg = tsls.Diploid(idx, model="conserving")
        x = ts.sites_position
        h = x * rate
        rho = -np.expm1(-np.diff(h, prepend=h[0]))
        mu = 0.0005
        for model, f in [("hierarchy", 0.5), ("global", 0), ("conserving", None)]:
            file = cache / f"tile-{src}-{model}.npz"
            if old:
                ref = np.load(file)
                for tile in tiles:
                    tic = time.process_time()
                    p = tsls.diploid(
                        idx,
                        calls,
                        h,
                        mu,
                        model="conserving" if f is None else "hierarchy",
                        local_fraction=f,
                        rank=4,
                        block_size=tile,
                    )
                    cpu = time.process_time() - tic
                    diffs = [
                        np.max(abs(p.genotype_probabilities - ref["gp"])),
                        np.max(abs(p.same_phase - ref["same"]), initial=0),
                        abs(p.log_likelihood - ref["ll"]),
                    ]
                    print(src, model, tile, diffs, flush=True)
                    assert max(diffs[:2]) < 1e-10 and diffs[2] < 1e-8
                    yield [
                        src,
                        model,
                        tile,
                        ts.num_sites,
                        ts.num_samples,
                        ref["cpu"],
                        cpu,
                        *diffs,
                    ]
            else:
                tic = time.process_time()
                if f is None:
                    p = alg.run(calls, rho, mu)
                else:
                    p = alg.run_map(calls, x, h, mu, local_fraction=f)
                cpu = time.process_time() - tic
                print(src, model, cpu, flush=True)
                np.savez(
                    file,
                    gp=p.genotype_probabilities,
                    same=p.same_phase,
                    ll=p.log_likelihood - 2 * (calls < 0).sum() * np.log1p(-mu),
                    cpu=cpu,
                )


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    if len(sys.argv) == 2:
        list(check(cache, False))
    else:
        with Path(sys.argv[2]).open("x") as stream:
            w = csv.writer(stream, lineterminator="\n")
            w.writerow(
                "panel model tile sites donors native_cpu tile_cpu gp_diff link_diff log_diff".split()
            )
            w.writerows(check(cache, True))
