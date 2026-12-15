"""Run native tsls on the original node IDs, including zero-weight states."""

import argparse
import concurrent.futures
import hashlib
import json
import resource
import threading
import time
from pathlib import Path

import numpy as np
import tskit
import tsls
from subtree_panels import windows

root = Path("work/weights")
base = Path("../rice-data/run/dev")
pilot = "chr2-100000-t12"


def schedule(idx, panel, centers, pos, mode, cm):
    ts = idx.ts
    samples = ts.samples()
    if mode == "uniform":
        return None
    if mode == "samples":
        return np.bincount(samples, minlength=ts.num_nodes)
    if mode in ["fixed", "union"]:
        nodes, counts = np.unique(panel, return_counts=True)
        return tsls.CopyingWeights(
            idx,
            [0],
            [0, len(nodes)],
            samples[nodes],
            counts if mode == "fixed" else np.ones(len(nodes)),
        )
    width = len(panel)
    mix = 0
    if mode.startswith("mix"):
        mix = float(mode[3:])
        width = 1
    elif mode.startswith("pool"):
        width = min(int(mode[4:]), width)
    starts = np.r_[
        0, np.searchsorted(pos, (centers[:-1] + centers[1:]) / 2, side="right")
    ]
    offsets = [0]
    ids = []
    values = []
    genetic = np.interp(centers, pos, cm)
    if mode.startswith("cm"):
        radius = float(mode[2:]) / 2
    # Empty intervals between site indexes do not take a transition. Keep
    # their votes in the pool and apply the last row at coincident starts.
    used = np.flatnonzero(np.diff(np.r_[starts, len(pos)]) > 0)
    for j in used:
        a = np.clip(j - width // 2, 0, len(panel) - width)
        block = panel[a : a + width]
        if mode.startswith("cm"):
            block = panel[(abs(genetic - genetic[j]) <= radius)]
        nodes, counts = np.unique(block, return_counts=True)
        ids.extend(samples[nodes])
        values.extend((1 - mix) * counts / block.size + mix / len(samples))
        if mix:
            # Mixture with the full sample panel. Internal nodes stay at zero.
            extra = np.setdiff1d(samples, samples[nodes], assume_unique=True)
            ids.extend(extra)
            values.extend(np.full(len(extra), mix / len(samples)))
        offsets.append(len(ids))
    return tsls.CopyingWeights(idx, starts[used], offsets, ids, values)


def inputs(arm):
    if arm == pilot:
        data = dict(np.load(base / "tuning/queries.npz"))
        panels = dict(np.load("work/subtrees/panels.npz"))
        panels["seed"] = panels["seed-8"]
        map_path = base / "tuning/nam-1.map"
    else:
        data = dict(np.load(root / (arm + ".npz")))
        panels = dict(np.load(root / arm / "panels.npz"))
        map_path = base / "tuning/beagle" / arm / "nam-1.hapmap"
    bp, g = np.loadtxt(map_path, skiprows=1, usecols=(1, 3)).T
    pos = data["pos"].astype(float)
    cm = np.interp(pos, bp, g)
    typed = data["typed"]
    np.testing.assert_array_equal(windows(pos[typed], 64, 16)[1], panels["centers"])
    obs = data["queries"][:, :, typed].reshape(-1, typed.sum())
    _, first, inv = np.unique(obs, axis=0, return_index=True, return_inverse=True)
    if "inverse" in panels:
        np.testing.assert_array_equal(panels["inverse"], inv.ravel())
    assert (data["queries"][:, :, ~typed] == -1).all()
    return data, panels, cm, first, inv.ravel()


def run(arm, methods, limit, rematch, workers=1):
    data, panels, cm, first, inv = inputs(arm)
    pos = data["pos"]
    job = base / arm
    if rematch:
        job = base / "tuning/a2/arms/uniform" / arm
        np.testing.assert_array_equal(
            np.load(job / "site_to_vcz.npy"), np.load(base / arm / "site_to_vcz.npy")
        )
        assert (job / "samples.tsv").read_bytes() == (
            base / arm / "samples.tsv"
        ).read_bytes()
    assert (job / "validation.json").exists()
    ts = tskit.load(job / "result.trees")
    np.testing.assert_array_equal(ts.sites_position, pos)
    idx = tsls.Index(ts, alleles=data["alleles"])
    x = cm * 0.04 * 3e6 / ts.num_samples
    queries = data["queries"].reshape(-1, len(pos))[first]
    print(arm, ts.num_nodes, len(first), tsls.__version__, flush=True)

    def run_method(method):
        parts = method.split("-")
        key, mode, model = parts[:3]
        local = threading.local()
        r = -np.expm1(
            -np.diff(x, prepend=0) * (float(parts[3]) if len(parts) > 3 else 1)
        )
        mu = float(parts[4]) if len(parts) > 4 else 0.08
        out = root / arm / (method + ("-rematch" if rematch else ""))
        out.mkdir(exist_ok=True, parents=True)
        fingerprint = hashlib.sha256()
        for a in [pos, first, queries, r, panels[key], data["alleles"]]:
            fingerprint.update(a.tobytes())
        fingerprint.update(
            str((method, (job / "result.trees").stat().st_mtime_ns)).encode()
        )
        check = out / "fingerprint"
        if check.exists():
            assert check.read_text() == fingerprint.hexdigest()
        else:
            check.write_text(fingerprint.hexdigest())
        start = time.monotonic()

        def impute(i):
            dest = out / f"{i}.npy"
            if dest.exists():
                return
            if not hasattr(local, "engine"):
                local.engine = tsls.AlleleProbabilities(idx, model=model)
            engine = local.engine
            t = time.thread_time()
            w = schedule(idx, panels[key][i], panels["centers"], pos, mode, cm)
            pre = time.thread_time()
            p, nf = engine.run(queries[i], r, mu, copying_weights=w)
            dt = time.thread_time() - pre
            np.testing.assert_allclose(p.sum(1), 1, atol=1e-7)
            assert np.all(nf > 0) and p.min() > -1e-7
            tmp = out / f"{i}.partial.npy"
            np.save(tmp, p[:, 1].astype("f4"))
            stats = engine._stats()
            stats.update(
                query=int(i),
                method=method,
                prepare_cpu_s=pre - t,
                run_cpu_s=dt,
                elapsed_s=time.monotonic() - start,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            )
            dest.with_suffix(".json").write_text(json.dumps(stats))
            tmp.replace(dest)
            print(
                method,
                i,
                pre - t,
                dt,
                time.monotonic() - start,
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                flush=True,
            )

        with concurrent.futures.ThreadPoolExecutor(workers) as pool:
            list(pool.map(impute, np.unique(inv[: 2 * limit])))
        y = data["truth"][:limit]
        mse = []
        for j, (a, b) in enumerate(inv[: 2 * limit].reshape(-1, 2)):
            pred = np.load(out / f"{a}.npy") + np.load(out / f"{b}.npy")
            mse.append(np.mean((pred - y[j])[~data["typed"]] ** 2, dtype=float))
        print(method, "RMSE", np.sqrt(np.mean(mse)), flush=True)

    for method in methods:
        run_method(method)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("methods", nargs="+")
    parser.add_argument("--arm", default=pilot)
    parser.add_argument("--limit", type=int, default=50)
    parser.add_argument("--rematch", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.arm, args.methods, args.limit, args.rematch, args.workers)
