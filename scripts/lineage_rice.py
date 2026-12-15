"""Rice inputs, cached ARG cuts and threaded sweeps."""

import argparse
import concurrent.futures
import csv
import json
import resource
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import tskit
from lineage import Panel, levels, partitions, root, schedule
from weights_run import base, inputs, pilot
from weights_tune import dev_arm

results = root.parents[1] / "results/lineage"
distal = "distal"
hier = "nested"


def write(name, rows):
    with (results / (name + ".csv")).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


@dataclass
class Rice:
    name: str
    job: Path
    panel: Panel
    pos: np.ndarray
    queries: np.ndarray
    inv: np.ndarray
    truth: np.ndarray

    @property
    def path(self):
        return root / self.name


def load(name):
    arm = name.split("-rematch")[0] if name != distal else dev_arm
    job = (base / "tuning/a2/arms/uniform" if name.endswith("-rematch") else base) / arm
    if name.endswith("-rematch"):
        np.testing.assert_array_equal(
            np.load(job / "site_to_vcz.npy"), np.load(base / arm / "site_to_vcz.npy")
        )
        assert (job / "samples.tsv").read_bytes() == (
            base / arm / "samples.tsv"
        ).read_bytes()
    data, _, cm, first, inv = inputs(arm)
    folder = root.parent / "gap" if arm == pilot else root.parent / "weights" / arm
    idx = np.load(folder / "index.npz")
    ids = np.memmap(
        folder / ("carriers.bin" if arm == pilot else "ids.bin"), mode="r", dtype="i4"
    )
    size = 100000 if name == distal else len(cm)
    offsets = idx["offsets"][-size - 1 :]
    panel = Panel(
        37870,
        ids[offsets[0] :],
        offsets - offsets[0],
        cm[-size:] * 0.04 * 3e6 / 37870,
        data["typed"][-size:],
        idx["flip"][-size:],
    )
    queries = data["queries"].reshape(-1, len(cm))[first, -size:]
    (root / name).mkdir(exist_ok=True, parents=True)
    return Rice(
        name, job, panel, data["pos"][-size:], queries, inv, data["truth"][:, -size:]
    )


def prepare(data, caps):
    pos = data.pos[data.panel.typed]
    start = time.monotonic()
    ts = tskit.load(data.job / "result.trees")
    np.testing.assert_array_equal(ts.sites_position[-len(data.pos) :], data.pos)
    assert ts.num_samples == data.panel.n
    files = [
        np.lib.format.open_memmap(
            data.path / f"{cap}.tmp",
            mode="w+",
            dtype="u2",
            shape=(len(pos), 1, ts.num_samples),
        )
        for cap in caps
    ]
    tree = ts.first()
    for j in range(0, len(pos), 256):
        a = partitions(ts, pos[j : j + 256], caps, tree)
        for k, f in enumerate(files):
            f[j : j + len(a), 0] = a[:, k]
    elapsed = time.monotonic() - start
    stats = []
    for cap, f in zip(caps, files):
        f.flush()
        (data.path / f"{cap}.tmp").replace(data.path / f"{cap}.npy")
        # Compare actual clade memberships via smallest sample in each clade.
        prev = None
        changed = 0
        for row in f[:, 0]:
            first = np.full(ts.num_samples, ts.num_samples, dtype="i4")
            np.minimum.at(first, row, np.arange(len(row), dtype="i4"))
            rep = first[row]
            if prev is not None:
                changed += np.count_nonzero(prev != rep)
            prev = rep
        stats.append(
            {
                "arm": data.name,
                "cap": cap,
                "markers": len(pos),
                "mean_groups": np.mean(f.max(axis=2) + 1),
                "representative_change": changed / ((len(pos) - 1) * ts.num_samples),
                "batch_seconds": elapsed,
                "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            }
        )
    write("cuts-" + data.name, stats)
    print(stats, flush=True)


def groups_for(data, cap, shuffle=False):
    if cap == 0:
        return None
    caps = levels if cap == hier else [cap]
    arrays = [np.load(data.path / f"{k}.npy", mmap_mode="r") for k in caps]
    groups = arrays[0] if len(arrays) == 1 else np.concatenate(arrays, axis=1)
    if shuffle:
        return np.ascontiguousarray(
            groups[:, :, np.random.default_rng(42).permutation(data.panel.n)]
        )
    return groups


@dataclass(frozen=True)
class Model:
    cap: int | str
    g: float
    l: float
    mu: float = 0.08
    shuffle: bool = False

    @property
    def label(self):
        return f"{self.cap}-{self.g:g}-{self.l:g}-{self.mu:g}" + (
            "-random" if self.shuffle else ""
        )


def run(data, models, limit, workers=4):
    p = data.panel
    plan = schedule(p.x, p.typed)
    selected = np.unique(data.inv[: limit * 2])
    for cap, shuffle in dict.fromkeys((m.cap, m.shuffle) for m in models):
        group = [m for m in models if (m.cap, m.shuffle) == (cap, shuffle)]
        for m in group:
            (data.path / m.label).mkdir(exist_ok=True)
        tasks = [
            (m, int(i))
            for m in group
            for i in selected
            if not (data.path / m.label / f"{i}.npy").exists()
        ]
        if not tasks:
            continue
        groups = groups_for(data, cap, shuffle)
        start = time.monotonic()

        def compute(task, groups=groups):
            model, i = task
            path = data.path / model.label
            t = time.thread_time()
            out = p.posterior(data.queries[i], plan, groups, model.g, model.l, model.mu)
            cpu = time.thread_time() - t
            np.save(path / f"{i}.tmp.npy", out.astype("f4"))
            stats = {
                "cpu_s": cpu,
                "peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            }
            (path / f"{i}.json").write_text(json.dumps(stats))
            (path / f"{i}.tmp.npy").replace(path / f"{i}.npy")

        with concurrent.futures.ThreadPoolExecutor(workers) as pool:
            for j, _ in enumerate(pool.map(compute, tasks)):
                if j % len(selected) == 0 or j + 1 == len(tasks):
                    print(
                        data.name,
                        tasks[j][0].label,
                        j + 1,
                        len(tasks),
                        time.monotonic() - start,
                        flush=True,
                    )
        del groups


def score(data, m, limit):
    y = data.truth[:limit]
    folder = data.path / m.label
    delta = (
        np.stack(
            [
                np.load(folder / f"{a}.npy") + np.load(folder / f"{b}.npy")
                for a, b in data.inv[: 2 * limit].reshape(-1, 2)
            ]
        )
        - y
    )
    return np.mean(np.square(delta[:, ~data.panel.typed], dtype=float), axis=1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    parser.add_argument("--caps", nargs="+", type=int, default=levels)
    args = parser.parse_args()
    prepare(load(args.name), args.caps)
