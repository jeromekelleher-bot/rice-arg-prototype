"""Diploid smoothing on piecewise tree partitions with donor multiplicities."""

import argparse
import json
import resource
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from affine import smooth_affine
from diploid_model import Factors, Result, allele
from prepare import ARM
from smooth import Sparse, kernel, packed


@dataclass
class Panel:
    groups: np.ndarray
    markers: list
    sizes: list
    width: int
    offsets: np.ndarray
    flip: np.ndarray
    counts: np.ndarray | None

    @classmethod
    def load(cls, path, affine=False):
        with np.load(path / "panel.npz") as data:
            groups = data["groups"]
            assert groups.dtype == np.uint16
            assert groups.flags.c_contiguous
            sizes = [np.bincount(g).astype(float) for g in groups]
            width = int(data["width"])
            markers = []
            values = data["markers"]
            k = 0
            for s in sizes:
                end = k + len(s) * width
                markers.append(values[k:end].reshape(-1, len(s)))
                k = end
            offsets = data["offsets"]
            assert offsets.dtype == np.int64
            assert offsets[0] == 0
            assert np.all(np.diff(offsets) >= 0)
            if affine:
                return cls(groups, markers, sizes, width, offsets, data["flip"], None)
            pairs = np.fromfile(path / "counts.bin", dtype="u2").reshape(-1, 2)
            assert offsets[-1] == len(pairs)
            return cls(groups, markers, sizes, width, offsets, data["flip"], pairs)

    @property
    def n(self):
        return self.groups.shape[1]

    def uniform(self, j, cap):
        state = Factors.start(len(self.sizes[j]), cap, True)
        state.u.fill(1 / self.n)
        state.v.fill(1 / self.n)
        return state

    def project(self, state, source, target):
        """Conditional mean of each per-donor value in the receiving partition."""
        old = self.groups[source]
        new = self.groups[target]

        def average(factor):
            sums = np.stack([np.bincount(new, weights=row[old]) for row in factor])
            return sums / self.sizes[target]

        return Factors(state.w, average(state.u), average(state.v), state.cap, True)


def smooth_tree(panel, x, typed, calls, error, cap):
    sites = np.flatnonzero(typed)
    m = len(sites)
    x = np.ascontiguousarray(x, dtype=float)
    assert len(calls) == m == sum(len(rows) for rows in panel.markers)
    assert len(x) == len(panel.flip) == len(typed)
    stay = np.exp(-np.diff(x[sites], prepend=x[sites[0]]))
    gp = np.zeros((len(x), 3))
    gp[typed] = np.eye(3)[calls]
    fn = kernel("bridge")

    def gap(a, b, left, right, sizes):
        if right <= left + 1:
            return
        t = left + 1
        u = packed(a)
        v = packed(b)
        fn(
            panel.n,
            len(a.w),
            len(b.w),
            u.ctypes.data,
            v.ctypes.data,
            a.w.ctypes.data,
            b.w.ctypes.data,
            x[max(0, left)],
            x[min(len(x) - 1, right)],
            right - t,
            x[t:].ctypes.data,
            panel.offsets[t:].ctypes.data,
            panel.counts.ctypes.data,
            panel.flip[t:].ctypes.data,
            gp[t:].ctypes.data,
            len(sizes),
            sizes.ctypes.data,
        )

    def advance(state, i, p, sizes):
        return state.move(stay[i], panel.n).observe(calls[i], p, sizes)

    checkpoints = []
    log_z = 0.0
    state = panel.uniform(0, cap)
    for j, rows in enumerate(panel.markers):
        if j > 0:
            state = panel.project(state, j - 1, j)
        checkpoints.append(state)
        for i, row in enumerate(rows, j * panel.width):
            state, z = advance(state, i, allele(row, error), panel.sizes[j])
            log_z += np.log(z)

    right = panel.uniform(-1, cap)
    same = []
    for j in reversed(range(len(checkpoints))):
        sizes = panel.sizes[j]
        if j + 1 < len(panel.markers):
            right = panel.project(right, j + 1, j)
        state = checkpoints.pop()
        forward = []
        start = j * panel.width
        for i, row in enumerate(panel.markers[j], start):
            p = allele(row, error)
            state, _ = advance(state, i, p, sizes)
            forward.append((state, p))
        for i in reversed(range(start, start + len(forward))):
            left, p = forward.pop()
            gap(left, right, sites[i], sites[i + 1] if i + 1 < m else len(x), sizes)
            if i + 1 < m:
                right = right.move(stay[i + 1], panel.n)
            if calls[i] == 1:
                mass = left.overlap(right, sizes)
                same.append(mass[0] / mass.sum())
            right, _ = right.observe(calls[i], p, sizes)
    gap(panel.uniform(0, cap), right, -1, sites[0], panel.sizes[0])
    np.testing.assert_allclose(gp.sum(axis=1), 1, atol=1e-7)
    assert gp.min() > -1e-7
    return Result(log_z, gp, np.array(same[:0:-1]))


def benchmark(folder, name, targets, cap, affine):
    path = folder / name
    t = time.monotonic()
    panel = Panel.load(path, affine)
    if affine:
        root = Path("../work/weights") / ARM
        data = np.load(root / "index.npz")
        carrier = Sparse(
            data["offsets"],
            np.memmap(root / "ids.bin", mode="r", dtype="i4"),
            data["flip"],
        )
        carrier.validate(len(panel.flip), panel.n)
    load = time.monotonic() - t
    data = np.load(folder / "rice.npz")
    typed = data["typed"]
    x = data["x"]
    truth = data["truth"]
    phases = data["phase"]
    for i in targets:
        calls = truth[i, typed]
        t = time.monotonic()
        if affine:
            result = smooth_affine(panel, x, typed, calls, 0.08, cap, carrier)
        else:
            result = smooth_tree(panel, x, typed, calls, 0.08, cap)
        seconds = time.monotonic() - t
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
        gp = result.gp[~typed]
        dose = gp[:, 1] + 2 * gp[:, 2]
        same = np.diff(phases[i, calls == 1]) == 0
        ref = np.load(folder / f"rice-{i}-37870-{cap}-merge.npz")
        row = dict(
            affine=affine,
            panel=name,
            target=i,
            cap=cap,
            load=load,
            seconds=seconds,
            rss_mib=peak,
            log_z=result.log_likelihood,
            rmse=np.sqrt(np.mean((truth[i, ~typed] - dose) ** 2)),
            delta=np.sqrt(np.mean((ref["dose"] - dose) ** 2)),
            gp_tv=np.abs(gp - ref["gp"]).sum(axis=1).mean() / 2,
            phase_mae=np.abs(result.same - ref["same"]).mean(),
            switches=int(((result.same >= 0.5) != same).sum()),
            links=len(same),
        )
        prefix = "affine-" if affine else ""
        np.savez(path / f"{prefix}{i}-{cap}.npz", gp=gp, same=result.same, dose=dose)
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("name")
    parser.add_argument("targets", type=int, nargs="+")
    parser.add_argument("--cap", type=int, default=2)
    parser.add_argument("--affine", action="store_true")
    args = parser.parse_args()
    benchmark(args.folder, args.name, args.targets, args.cap, args.affine)
