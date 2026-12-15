"""Generate predictions without scoring transfer arms during model selection."""

import argparse
import gc
import json
import resource
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from an_data import cache, load, out
from an_develop import Setting, batches
from an_kernel import Kernel

arms = ("chr2-right-t40", "chr3-left-t34", "chr3-right-t30")
rematched = tuple(f"{name}-rematch" for name in arms[:2])
native = Setting("conserving", 3, 0, 0.04)
root = cache / "transfer"


def candidates(baseline=False):
    if baseline:
        return [native]
    selected = json.loads((out / "frozen.json").read_text())
    assert len(selected) == 2
    return [native, *[Setting(*s) for s in selected]]


def predict(name, settings, workers):
    folder = root / name
    folder.mkdir(parents=True, exist_ok=True)
    jobs = [
        (s, i, j, folder / f"{s.key}-{i}.npz")
        for s in settings
        for i, j in batches(0, 50)
    ]
    jobs = [job for job in jobs if not job[3].exists()]
    if not jobs:
        return
    t = time.process_time()
    a = load(name)
    solver = Kernel(
        a.ts,
        lambda p, bp=a.bp, hazard=a.hazard: np.interp(p, bp, hazard),
        a.alleles,
        "work/allnodes/transfer.so",
        8,
    )
    q = a.q
    del a
    gc.collect()
    print(
        name,
        "prepared",
        time.process_time() - t,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )

    def score(job):
        s, i, j, path = job
        start = time.thread_time()
        p = solver.run(
            q[2 * i : 2 * j],
            "global" if s == native else s.model,
            s.policy,
            s.g,
            s.local,
            s.mu,
            block=40,
            tiled=True,
            discrete=s == native,
        ).prediction
        elapsed = time.thread_time() - start
        assert p.min() > -1e-8 and p.max() < 1 + 1e-8
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        tmp = path.with_suffix(".tmp.npz")
        np.savez(
            tmp, cpu=elapsed, peak_kib=peak, dosage=(p[::2] + p[1::2]).astype("f4")
        )
        tmp.replace(path)
        print(name, s.key, i, j, elapsed, peak, flush=True)

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(score, jobs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--arms", choices=arms + rematched, nargs="+", default=arms + rematched
    )
    args = parser.parse_args()
    for name in args.arms:
        predict(name, candidates(args.baseline), args.workers)
