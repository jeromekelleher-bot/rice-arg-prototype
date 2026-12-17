"""Full donor differential and resource measurements. Run once per build."""

import argparse
import hashlib
import json
import resource
import subprocess
import time
from pathlib import Path

import _tsls
import an_data
import numpy as np
import tsls

cache = Path("work/dip48")
baseline = "78b95a0"
models = ["conserving", "tree_nodes", "all_nodes"]


def compare(x, y):
    d = abs(x - y).ravel()
    if not d.size:
        return [0, 0, None]
    np.testing.assert_allclose(x, y, atol=1e-10, rtol=1e-10)
    return [float(d.max()), float(np.quantile(d, 0.99)), int(d.argmax())]


def run(args):
    build = Path(_tsls.__file__).resolve().parent
    assert Path(tsls.__file__).resolve().parents[1] == build
    rev = subprocess.check_output(
        ["git", "-C", build, "rev-parse", "--short=7", "HEAD"], text=True
    ).strip()
    start = time.perf_counter()
    a = an_data.load(args.panel, args.size)
    np.testing.assert_allclose(np.interp(a.ts.sites_position, a.bp, a.hazard), a.x)
    h = 3 * a.x
    rho = -np.expm1(-np.diff(h, prepend=h[0]))
    digest = hashlib.sha256()
    for x in (
        a.ts.nodes_flags,
        a.ts.edges_left,
        a.ts.edges_right,
        a.ts.edges_parent,
        a.ts.edges_child,
        a.ts.sites_position,
        a.ts.mutations_site,
        a.ts.mutations_node,
        a.ts.tables.sites.ancestral_state,
        a.ts.tables.mutations.derived_state,
        a.alleles,
        rho,
    ):
        digest.update(x.tobytes())
    loaded = time.perf_counter()
    idx = tsls.Index(a.ts, alleles=a.alleles)
    ready = time.perf_counter()
    print(
        json.dumps(
            {
                "rev": rev,
                "python": tsls.__file__,
                "extension": _tsls.__file__,
                "panel": args.panel,
                "sites": a.ts.num_sites,
                "nodes": a.ts.num_nodes,
                "edges": a.ts.num_edges,
                "mutations": a.ts.num_mutations,
                "typed": int(a.typed.sum()),
                "load": loaded - start,
                "index": ready - loaded,
            }
        ),
        flush=True,
    )
    for model in args.models:
        alg = tsls.Diploid(idx, model=model)
        for t in args.targets:
            y = a.truth[t]
            calls = np.where(a.typed, y, -1)
            np.testing.assert_array_equal(
                a.q[2 * t : 2 * t + 2].sum(axis=0)[a.typed], y[a.typed]
            )
            truth = np.diff(a.q[2 * t, calls == 1]) == 0
            key = digest.copy()
            key.update(calls.tobytes())
            for rank in args.ranks:
                name = f"{key.hexdigest()}-{model}-{rank}-0.04"
                ref = cache / f"{name}-{baseline}.npz"
                for rep in range(args.repeat):
                    start = time.perf_counter()
                    cpu = time.process_time()
                    p = alg.run(calls, rho, 0.04, rank=rank)
                    cpu = time.process_time() - cpu
                    wall = time.perf_counter() - start
                    results = dict(
                        vars(p), dosage=p.dosage, logp=np.array(p.log_likelihood)
                    )
                    np.testing.assert_allclose(
                        p.genotype_probabilities.sum(axis=1), 1, atol=1e-10, rtol=0
                    )
                    assert all(np.isfinite(v).all() for v in results.values())
                    delta = {}
                    if ref.exists():
                        with np.load(ref) as q:
                            delta = {
                                k: compare(v, q[k])
                                for k, v in results.items()
                                if k != "haplotypes"
                            }
                            flips = (p.same_phase >= 0.5) != (q["same_phase"] >= 0.5)
                            far = flips & (abs(q["same_phase"] - 0.5) > 1e-10)
                            delta.update(
                                flips=int(flips.sum()),
                                away=int(far.sum()),
                                phased=int((p.haplotypes != q["haplotypes"]).sum()),
                            )
                            assert not far.any()
                    elif rev == baseline:
                        np.savez(ref, **results)
                    err = p.dosage[~a.typed] - y[~a.typed]
                    print(
                        json.dumps(
                            {
                                "panel": args.panel,
                                "m": len(y),
                                "model": model,
                                "rank": rank,
                                "target": t,
                                "rep": rep,
                                "wall": wall,
                                "cpu": cpu,
                                "rss": resource.getrusage(
                                    resource.RUSAGE_SELF
                                ).ru_maxrss,
                                "hidden": len(err),
                                "sse": float(err @ err),
                                "links": len(truth),
                                "switches": int(((p.same_phase >= 0.5) != truth).sum()),
                                "brier": float(np.square(p.same_phase - truth).sum()),
                                "delta": delta,
                            }
                        ),
                        flush=True,
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("panel")
    parser.add_argument("size", type=int)
    parser.add_argument("--targets", nargs="+", type=int, default=[3, 5])
    parser.add_argument("--models", nargs="+", default=models)
    parser.add_argument("--ranks", nargs="+", type=int, default=[4, 2])
    parser.add_argument("--repeat", type=int, default=1)
    run(parser.parse_args())
