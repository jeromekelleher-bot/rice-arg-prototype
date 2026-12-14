"""Prepare and screen compact ARG panels on the existing pilot."""

import argparse
import csv
import multiprocessing as mp
import resource
import time
from pathlib import Path

import copying_gap as pilot
import numpy as np
import tskit
import tsls
from subtree_panels import build, marker_states, windows, with_votes

out = Path("work/subtrees")
results = Path("results/pilot-100k/subtrees")
data = pilot.data
sites = np.flatnonzero(data["typed"])
queries = pilot.haps[:, sites]
inverse = pilot.inverse.ravel()
screen = np.arange(10)
train = np.unique(inverse.reshape(-1, 2)[screen])


def save(file, rows):
    with (results / file).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prepare():
    ts = tskit.load(pilot.ts_path)
    start = time.process_time()
    states = marker_states(ts, sites, data["alleles"])
    index = np.load(pilot.out / "index.npz")
    ids = np.memmap(pilot.out / "carriers.bin", mode="r", dtype="i4")
    offsets = index["offsets"]
    flip = index["flip"]
    reference = np.empty((len(sites), ts.num_samples), dtype="i1")
    for i, (row, j) in enumerate(zip(states, sites, strict=True)):
        g = np.full(ts.num_samples, flip[j], dtype="i1")
        g[ids[offsets[j] : offsets[j + 1]]] ^= 1
        reference[i] = g
        np.testing.assert_array_equal(g, row[ts.samples()])
    print("verified", time.process_time() - start, flush=True)
    starts, _ = windows(pilot.pos[sites], 64, 16)
    expected = np.empty((len(queries), len(starts), ts.num_samples), dtype="u1")
    rng = np.random.default_rng(42)
    seeds = np.empty((len(queries), len(starts), 12), dtype="i4")
    for i, q in enumerate(queries):
        cum = np.cumsum(reference != q[:, None], axis=0, dtype="i2")
        expected[i, 0] = cum[63]
        expected[i, 1:] = cum[starts[1:] + 63] - cum[starts[1:] - 1]
        for j, cost in enumerate(expected[i]):
            seeds[i, j] = np.argpartition(cost + rng.random(ts.num_samples), 12)[:12]
    check = time.process_time()
    centers, panels, info, stats = build(
        ts,
        sites,
        states,
        queries,
        64,
        16,
        12,
        [8, 32, 128],
        diagnose=True,
        reference_cost=expected,
    )
    np.testing.assert_array_equal(panels["ibs"], seeds)
    for k, p in panels.items():
        assert (np.diff(np.sort(p), axis=-1) > 0).all()
        print(k, np.mean([len(np.unique(h)) for h in p]), stats[k], flush=True)
    np.savez(out / "panels.npz", centers=centers, **panels)
    rows = []
    for kind in ["ibs", "random"]:
        for cap in [0, 8, 32, 128]:
            values = np.array([row[2:] for row in info if row[:2] == (kind, cap)])
            rows.append(
                dict(
                    group=kind,
                    cap=cap,
                    windows=len(values),
                    **dict(
                        zip(
                            ["roots", "donors", "purity", "endpoint_jaccard"],
                            values.mean(0),
                        )
                    ),
                )
            )
    save("cover.csv", rows)
    rows = []
    for key, p in panels.items():
        seconds, roots, missing, exact = stats[key]
        rows.append(
            {
                "method": key,
                "ranking_cpu_s": seconds,
                "source_roots": roots / np.prod(p.shape[:2]),
                "fallback": missing / np.prod(p.shape[:2]),
                "exact_roots": exact / np.prod(p.shape[:2]),
                "union_size": np.mean([len(np.unique(h)) for h in p]),
            }
        )
    save("selectors.csv", rows)
    save(
        "preparation.csv",
        [
            {
                "verify_cpu_s": check - start,
                "build_cpu_s": time.process_time() - check,
                "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            }
        ],
    )


def errors(p, indices):
    dosage = p[inverse].reshape(data["queries"].shape).sum(1)[indices]
    mask = ~data["typed"]
    y = data["truth"]
    squared = (dosage - y[indices]) ** 2
    return np.stack(
        [squared[:, m].mean(1) for m in (mask, mask & (np.ptp(y, axis=0) > 0))], axis=1
    )


def native(task):
    key, stage = task
    start = time.process_time()
    ts = tskit.load(pilot.ts_path)
    r = -np.expm1(-np.diff(pilot.matched, prepend=0))
    panels = np.load(out / "panels.npz")[key]
    path = out / f"native-{key}.npy"
    if stage == "votes":
        p = np.empty(pilot.haps.shape, dtype="f4")
        todo = np.arange(len(p))
        path = out / f"votes-{key}.npy"
    elif stage == "screen":
        p = np.full(pilot.haps.shape, np.nan, dtype="f4")
        todo = train
    else:
        p = np.load(path)
        todo = np.setdiff1d(np.arange(len(p)), train)
    for i in todo:
        chosen, counts = np.unique(panels[i], return_counts=True)
        sub = ts.simplify(ts.samples()[chosen], filter_sites=False)
        if stage == "votes":
            sub = with_votes(sub, counts)
        idx = tsls.Index(sub, alleles=data["alleles"])
        engine = tsls.AlleleProbabilities(idx, model="tree_nodes")
        p[i] = engine.run(pilot.haps[i], r, 0.08)[0][:, 1]
    assert np.isfinite(p[todo]).all()
    np.save(path, p)
    seconds = time.process_time() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    mse = errors(p, screen if stage == "screen" else np.arange(50))
    row = {
        "method": key,
        "rmse": np.sqrt(mse[:, 0].mean()),
        "variable_rmse": np.sqrt(mse[:, 1].mean()),
        "cpu_s": seconds,
        "peak_kib": peak,
    }
    print(row, flush=True)
    return row


def evaluate():
    keys = list(np.load(out / "panels.npz").files)[2:]
    with mp.Pool(3, maxtasksperchild=1) as pool:
        rows = pool.map(native, [(k, "screen") for k in keys])
        save("screen.csv", rows)
        winners = [
            min(
                (r for r in rows if r["method"].startswith(m)), key=lambda a: a["rmse"]
            )["method"]
            for m in ["seed", "mean", "ancestor"]
        ]
        save("native.csv", pool.map(native, [(k, "full") for k in winners]))


def weighted(task):
    import leaf_ls
    import weighted_ls as ls

    key, mode = task
    start = time.process_time()
    arr = np.load(out / "panels.npz")
    window = ls.regions(pilot.pos, arr["centers"])
    panels = arr[key]
    index = dict(np.load(pilot.out / "index.npz"))
    ids = np.memmap(pilot.out / "carriers.bin", mode="r", dtype="i4")
    p = np.empty(pilot.haps.shape, dtype="f4")
    for i, (query, panel) in enumerate(zip(pilot.haps, panels, strict=True)):
        n = 37870
        flip = index["flip"]
        carriers, offsets = ids, index["offsets"]
        bg = float(mode) if mode.startswith("0.") else 0
        if not bg:
            chosen = np.unique(panel)
            lookup = np.full(n, -1, dtype="i4")
            n = len(chosen)
            lookup[chosen] = np.arange(n)
            carriers, offsets = leaf_ls.subset(lookup, ids, offsets)
            panel = lookup[panel]
        if mode.startswith("pool"):
            width = int(mode[4:])
            starts = np.clip(np.arange(len(panel)) - width // 2, 0, len(panel) - width)
            panel = panel[starts[:, None] + np.arange(width)].reshape(len(panel), -1)
        if mode == "union":
            p[i] = leaf_ls.posterior(
                n,
                data["typed"],
                carriers,
                offsets,
                flip,
                query[None, :],
                pilot.matched,
                0.08,
            )[0]
        else:
            p[i] = ls.posterior(
                n,
                carriers,
                offsets,
                flip,
                query,
                pilot.matched,
                0.08,
                window,
                panel,
                bg,
                mode == "hard",
            )
        if i % 20 == 0:
            print(key, mode, i, time.process_time() - start, flush=True)
    label = key + "-" + mode
    np.save(out / (label + ".npy"), p)
    mse = errors(p, np.arange(50))
    row = {
        "method": label,
        "rmse": np.sqrt(mse[:, 0].mean()),
        "variable_rmse": np.sqrt(mse[:, 1].mean()),
        "cpu_s": time.process_time() - start,
        "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    print(row, flush=True)
    return row


def run_weighted(pool_windows=False):
    with (results / "screen.csv").open() as f:
        best = min(csv.DictReader(f), key=lambda r: float(r["rmse"]))["method"]
    modes = (
        ["pool5", "pool21", "pool110"]
        if pool_windows
        else ["0.01", "0.1", "0.5", "union", "refresh", "hard"]
    )
    tasks = [(key, mode) for mode in modes for key in ["ibs", best]]
    with mp.Pool(3, maxtasksperchild=1) as pool:
        save(
            "pooled.csv" if pool_windows else "weighted.csv",
            pool.map(weighted, tasks, chunksize=1),
        )


def votes():
    with (results / "native.csv").open() as f:
        keys = ["ibs"] + [row["method"] for row in csv.DictReader(f)]
    with mp.Pool(4, maxtasksperchild=1) as pool:
        save("votes.csv", pool.map(native, [(k, "votes") for k in keys]))


if __name__ == "__main__":
    commands = {
        "prepare": prepare,
        "native": evaluate,
        "weighted": run_weighted,
        "pool": lambda: run_weighted(True),
        "votes": votes,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=commands)
    args = parser.parse_args()
    out.mkdir(exist_ok=True, parents=True)
    results.mkdir(exist_ok=True, parents=True)
    commands[args.stage]()
