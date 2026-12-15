"""Check native tsls against the frozen clade prototype, one arm per process."""

import argparse
import concurrent.futures
import gc
import json
import resource
import time
from pathlib import Path

import numpy as np
import tskit
import tsls
from weights_run import base, inputs, pilot


def evaluate(name, workers, limit):
    arm = name.removesuffix("-rematch")
    job = (base / "tuning/a2/arms/uniform" if arm != name else base) / arm
    data, _, cm, first, inv = inputs(arm)
    mask = data["typed"]
    queries = data["queries"].reshape(-1, len(cm))[first]
    folder = Path("work/lineage") / name / "128-0.1-3-0.12"
    dest = Path("work/native") / name
    dest.mkdir(parents=True, exist_ok=True)
    t = time.monotonic()
    ts = tskit.load(job / "result.trees")
    np.testing.assert_array_equal(ts.sites_position, data["pos"])
    index = tsls.Index(ts, alleles=data["alleles"])
    t1 = time.monotonic()
    print(name, "index", t1 - t, flush=True)
    panel = tsls.CladeImputation(
        index, cm * 0.04 * 3e6 / ts.num_samples, mask, max_clade_size=128
    )
    build = time.monotonic() - t1
    del index, ts
    gc.collect()
    print(name, "build", build, flush=True)

    def predict(i):
        start = time.thread_time()
        p, norm = panel.run(queries[i], global_rate=0.1, local_rate=3, mismatch=0.12)
        cpu = time.thread_time() - start
        expected = np.load(folder / f"{i}.npy")
        diff = np.abs(p[:, 1] - expected).max()
        np.testing.assert_allclose(p[:, 1], expected, atol=5e-8, rtol=0)
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-10, rtol=0)
        assert np.all(norm > 0)
        np.save(dest / f"{i}.npy", p[:, 1])
        return cpu, float(diff)

    selected = np.unique(inv[: 2 * limit])
    start = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        stats = list(pool.map(predict, selected))
    wall = time.monotonic() - start
    mse = []
    for truth, (a, b) in zip(
        data["truth"][:limit], inv[: 2 * limit].reshape(-1, 2), strict=True
    ):
        dosage = np.load(dest / f"{a}.npy") + np.load(dest / f"{b}.npy")
        mse.append(np.mean((dosage[~mask] - truth[~mask]) ** 2))
    cpu, errors = np.array(stats).T
    row = {
        "name": name,
        "haplotypes": len(selected),
        "sites": len(cm),
        "max_abs": max(errors),
        "rmse": np.sqrt(np.mean(mse)),
        "index_s": t1 - t,
        "build_s": build,
        "workers": workers,
        "median_cpu_s": np.median(cpu),
        "wall_s": wall,
        "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    print(row, flush=True)
    (dest / "metrics.json").write_text(json.dumps(row))
    np.save(dest / "mse.npy", mse)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name", nargs="?", default=pilot)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit", type=int, default=50)
    evaluate(**vars(parser.parse_args()))
