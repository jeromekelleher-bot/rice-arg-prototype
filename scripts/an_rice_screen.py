"""Resumable every-tree screen on four phased queries per rice interval."""

import argparse
import itertools
import json
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from an_data import cache, dev, load
from an_kernel import Kernel, models


def settings():
    for mu, g in itertools.product((0.08, 0.04, 0.12, 0.01), (1, 0.1, 10)):
        yield "global", g, 0, mu
        for local, model in itertools.product((1, 0.1, 10), models[1:]):
            yield model, g, local, mu


def run(workers=3):
    panels = {}
    for name in dev:
        a = load(name, 10000)
        solver = Kernel(
            a.ts,
            lambda p, a=a: np.interp(p, a.bp, a.hazard),
            a.alleles,
            library="work/allnodes/tiles.so",
            compact=True,
        )
        panels[name] = (a, solver)
        (cache / "local_screen" / name).mkdir(parents=True, exist_ok=True)

    def score(job):
        name, (model, g, local, mu) = job
        path = cache / "local_screen" / name / f"{model}-{g}-{local}-{mu}.json"
        if path.exists():
            return
        a, solver = panels[name]
        start = time.thread_time()
        pred = solver.run(
            a.q[:4],
            model,
            "global",
            g,
            local,
            mu,
            tiled=True,
            block=40,
        ).prediction
        cpu = time.thread_time() - start
        mask = ~a.typed
        truth = a.truth[:2, mask]
        dosage = (pred[::2] + pred[1::2])[:, mask]
        beagle = a.beagle[:2, mask].astype(float)
        assert np.isfinite(dosage).all()
        record = {
            "interval": name,
            "model": model,
            "g": g,
            "local": local,
            "mu": mu,
            "cpu": cpu,
            "calls": truth.size,
            "sse": float(np.sum((dosage - truth) ** 2)),
            "beagle_sse": float(np.sum((beagle - truth) ** 2)),
        }
        path.with_suffix(".tmp").write_text(json.dumps(record))
        path.with_suffix(".tmp").replace(path)
        print(record, flush=True)

    with ThreadPoolExecutor(workers) as pool:
        ordered = sorted(
            settings(),
            key=lambda m: m[0] not in ("global", "hierarchy", "raw_hierarchy"),
        )
        list(pool.map(score, ((name, s) for s in ordered for name in dev)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    run(parser.parse_args().workers)
