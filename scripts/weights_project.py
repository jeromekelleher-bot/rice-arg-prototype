"""Independent sample-only Li-Stephens evaluation with checkpointed marker bridges."""

import argparse
import concurrent.futures
import ctypes
import hashlib
import time

import numpy as np
from leaf_ls import check_index
from weighted_ls import regions
from weights_run import inputs, pilot, root


def rows(panel, mode, centers, cm, pos):
    if mode == "fixed":
        return [panel.ravel()]
    if mode.startswith("cm"):
        g = np.interp(centers, pos, cm)
        d = float(mode[2:]) / 2
        return [panel[abs(g - c) <= d].ravel() for c in g]
    width = min(len(panel), int(mode[4:]))
    start = np.clip(np.arange(len(panel)) - width // 2, 0, len(panel) - width)
    return [panel[a : a + width].ravel() for a in start]


def bridge(n, ids, offsets, q, x, region, blocks, mu, bg=0):
    bounds = np.cumsum([0] + [len(b) for b in blocks], dtype="i4")
    panel = np.ascontiguousarray(np.concatenate(blocks), dtype="i4")
    breaks = np.flatnonzero(np.diff(region))
    knots = np.unique(
        np.r_[0, len(q) - 1, breaks, breaks + 1, np.flatnonzero(q >= 0)]
    ).astype("i4")
    out = np.empty(len(q))
    assert np.all(np.diff(bounds) > 0) and panel.min() >= 0 and panel.max() < n
    assert region.max() < len(blocks) and region.min() >= 0
    assert len(offsets) == len(q) + 1 and len(x) == len(region) == len(q)
    assert q.dtype == np.int8 and region.dtype == np.int32 and x.dtype == np.float64
    arrays = [knots, region, panel, ids, offsets, q, x]
    assert all(a.flags.c_contiguous for a in arrays)
    fn = ctypes.CDLL(str(root / "weighted.so")).weighted_rows
    ptr = ctypes.c_void_p
    fn.argtypes = (
        [ctypes.c_int] * 4
        + [ptr] * 7
        + [ctypes.c_double] * 2
        + [ctypes.c_int, ptr, ptr]
    )
    ret = fn(
        n,
        len(q),
        len(knots),
        0,
        *(a.ctypes.data for a in arrays),
        mu,
        bg,
        0,
        out.ctypes.data,
        bounds.ctypes.data,
    )
    assert not ret and out.min() > -1e-7 and out.max() < 1.0000001
    return out


def project(lookup, ids, offsets):
    fn = ctypes.CDLL(str(root / "leaf.so")).subset
    fn.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 5
    fn.restype = None
    out = np.empty_like(ids, subok=False)
    ends = np.empty_like(offsets)
    fn(len(offsets) - 1, *(a.ctypes.data for a in [lookup, ids, offsets, out, ends]))
    return out[: ends[-1]], ends


def run(arm, methods, limit, dev=False, workers=1):
    data, panels, cm, first, inv = inputs(arm)
    path = root / arm
    folder = path if arm != pilot else root.parent / "gap"
    idx = np.load(folder / "index.npz")
    flip = idx["flip"]
    offsets = idx["offsets"]
    ids = np.memmap(
        folder / ("ids.bin" if arm != pilot else "carriers.bin"), mode="r", dtype="i4"
    )
    n = 37870
    check_index(n, ids, offsets)
    pos = data["pos"]
    centers = panels["centers"]
    queries = data["queries"].reshape(-1, len(pos))[first]
    if dev:
        # Last 100k retained sites of chr2 left, outside the original pilot.
        assert arm == "chr2-left-t24" and pos[-100000] > inputs(pilot)[0]["pos"][-1]
        pos = pos[-100000:]
        cm = cm[-len(pos) :]
        queries = queries[:, -len(pos) :]
        flip = flip[-len(pos) :]
        offsets = offsets[-len(pos) - 1 :]
        ids = ids[offsets[0] :]
        offsets = offsets - offsets[0]
        keep = centers >= pos[0]
        centers = centers[keep]
        for key in ["ibs", "seed"]:
            panels[key] = panels[key][:, keep]
    x = cm * 0.04 * 3e6 / n
    region = regions(pos, centers)
    fingerprint = hashlib.sha256()
    for a in (pos, queries, x, centers, offsets, flip, panels["ibs"], panels["seed"]):
        fingerprint.update(a.tobytes())
    for method in methods:
        folder = path / (("dev-" if dev else "projection-") + method)
        folder.mkdir(exist_ok=True)
        check = folder / "fingerprint"
        if check.exists():
            assert check.read_text() == fingerprint.hexdigest()
        else:
            check.write_text(fingerprint.hexdigest())

    def process(task):
        key, i = task
        dest = {
            m: path / (("dev-" if dev else "projection-") + m) / f"{i}.npy"
            for m in methods
            if m.startswith(key + "-")
        }
        todo = [m for m, f in dest.items() if not f.exists()]
        if not todo:
            return
        t = time.monotonic()
        panel = panels[key][i]
        chosen = np.unique(panel)
        lookup = np.full(n, -1, dtype="i4")
        lookup[chosen] = np.arange(len(chosen))
        sub, ends = project(lookup, ids, offsets)
        q = np.ascontiguousarray(
            np.where(queries[i] < 0, -1, queries[i] ^ flip), dtype="i1"
        )
        dt = time.monotonic() - t
        for method in todo:
            start = time.monotonic()
            parts = method.split("-")
            rate, mu, bg = map(float, parts[2:] if len(parts) > 2 else (1, 0.08, 0))
            blocks = rows(lookup[panel], parts[1], centers, cm, pos)
            area = region if len(blocks) > 1 else np.zeros_like(region)
            if bg > 0:
                full = rows(panel, parts[1], centers, cm, pos)
                p = bridge(n, ids, offsets, q, x * rate, area, full, mu, bg)
            else:
                p = bridge(len(chosen), sub, ends, q, x * rate, area, blocks, mu, bg)
            p[flip] = 1 - p[flip]
            file = dest[method]
            file.parent.mkdir(exist_ok=True)
            tmp = file.with_suffix(".partial.npy")
            np.save(tmp, p.astype("f4"))
            tmp.replace(file)
            print(arm, method, i, len(chosen), dt, time.monotonic() - start, flush=True)
        del sub

    keys = sorted({m.split("-")[0] for m in methods})
    tasks = [(key, i) for key in keys for i in np.unique(inv[: 2 * limit])]
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(process, tasks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("methods", nargs="+")
    parser.add_argument("--arm", default=pilot)
    parser.add_argument("--limit", type=int, default=50)
    parser.add_argument("--dev", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.arm, args.methods, args.limit, args.dev, args.workers)
