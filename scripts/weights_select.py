"""Generate IBS and seeded clade schedules without a sites-by-nodes matrix."""

import json
import resource
import time

import numpy as np
import tskit
from beagle_trials import dosage
from subtree_panels import Clades, windows
from weights_inputs import arms, base, root


def select(ts, data):
    sites = np.flatnonzero(data["typed"])
    samples = ts.samples()
    lookup = np.full(ts.num_nodes, -1, dtype="i4")
    lookup[samples] = np.arange(len(samples))
    starts, centers = windows(data["pos"][sites], 64, 16)
    variant = tskit.Variant(ts)
    q, inverse = np.unique(
        data["queries"][:, :, sites].reshape(-1, len(sites)),
        axis=0,
        return_inverse=True,
    )
    rng = np.random.default_rng(42)
    streams = []
    for _ in q:
        stream = np.random.default_rng()
        stream.bit_generator.state = rng.bit_generator.state
        streams.append(stream)
        rng.bit_generator.advance(len(samples) * len(starts))
    rng = np.random.default_rng(10042)
    ibs = np.empty((len(q), len(starts), 12), dtype="i4")
    seed = np.empty_like(ibs)
    tree = ts.first()
    rows = np.empty((64, len(samples)), dtype="u1")
    cursor = 0
    for j, (a, x) in enumerate(zip(starts, centers, strict=True)):
        overlap = cursor - a
        rows[:overlap] = rows[-overlap:] if overlap else rows[:0]
        for k in range(overlap, 64):
            site = sites[a + k]
            variant.decode(site)
            assert not variant.has_missing_data
            alt = data["alleles"][site, 1]
            rows[k] = (
                variant.genotypes == variant.alleles.index(alt)
                if alt in variant.alleles
                else 0
            )
        cursor = a + 64
        tree.seek(x)
        clades = Clades(tree, lookup)
        ref = np.packbits(rows.T.copy(), axis=1).view("u8").ravel()
        obs = np.packbits(q[:, a:cursor], axis=1).view("u8").ravel()
        for i, bits in enumerate(obs):
            cost = np.bitwise_count(ref ^ bits) + streams[i].random(len(samples))
            top = np.argpartition(cost, 12)[:12]
            ibs[i, j] = top
            roots = clades.cover(top[np.argsort(cost[top])], samples, 8)
            rank = [clades.index[u] for u in roots if lookup[u] < 0]
            seed[i, j] = clades.choose(rank, 12, top, rng)[0]
    return {"ibs": ibs, "seed": seed, "centers": centers, "inverse": inverse.ravel()}


if __name__ == "__main__":
    for arm in arms:
        data = dict(np.load(root / (arm + ".npz")))
        out = root / arm
        out.mkdir(exist_ok=True)
        start = time.process_time()
        if not (out / "panels.npz").exists():
            ts = tskit.load(base / arm / "result.trees")
            np.testing.assert_array_equal(ts.sites_position, data["pos"])
            panels = select(ts, data)
            np.savez(out / "panels.npz", **panels)
            print(
                arm,
                ts,
                panels["ibs"].shape,
                time.process_time() - start,
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                flush=True,
            )
            del ts
        if not (out / "beagle.npy").exists():
            ids = json.loads((base / "panel.json").read_text())["masked"]
            path = next((base / "tuning/beagle" / arm).glob("phased-nam-1-*.vcf.gz"))
            p = dosage(path, ids, data["pos"], data["alleles"], int(arm[3]))
            np.save(out / "beagle.npy", p.astype("f4"))
            del p
