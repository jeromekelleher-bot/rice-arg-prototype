"""Restrict copying to donors selected by short windows of typed alleles."""

import json
import sys

import numpy as np
import tskit
import tsls
from copying_gap import data, haps, matched, out, pos, run, ts_path


def select(markers, query, rng, width=64, stride=16, count=12):
    # Randomly break ties, independently in each window.
    mismatch = np.cumsum(markers != query[:, None], axis=0, dtype=np.int16)
    starts = np.unique(
        np.r_[np.arange(0, len(query) - width, stride), len(query) - width]
    )
    chosen = []
    for start in starts:
        score = mismatch[start + width - 1]
        if start:
            score = score - mismatch[start - 1]
        chosen.append(np.argpartition(score + rng.random(len(score)), count)[:count])
    return np.unique(chosen)


def predict(settings, seed=42):
    ts = tskit.load(ts_path)
    typed = data["typed"]
    marker = np.empty((typed.sum(), ts.num_samples), dtype="i1")
    index = np.load(out / "index.npz")
    ids = np.memmap(out / "carriers.bin", mode="r", dtype="i4")
    offsets = index["offsets"]
    for row, j in zip(marker, np.flatnonzero(typed)):
        row.fill(index["flip"][j])
        row[ids[offsets[j] : offsets[j + 1]]] ^= 1
    rng = np.random.default_rng(seed)
    rates = [(-np.expm1(-np.diff(x, prepend=0)), e) for x, e in settings.values()]
    p = [[] for _ in rates]
    for i, h in enumerate(haps):
        chosen = select(marker, h[typed], rng)
        sub = ts.simplify(ts.samples()[chosen], filter_sites=False)
        idx = tsls.Index(sub, alleles=data["alleles"])
        engine = tsls.AlleleProbabilities(idx, model="tree_nodes")
        print(i, len(chosen), flush=True)
        for a, (r, e) in zip(p, rates):
            a.append(engine.run(h, r, e)[0][:, 1].copy())
    for name, pred in zip(settings, p):
        run(name, lambda pred=pred: np.array(pred))


def transfer(leaf):
    """Match the Beagle fixed IBS pools to ARG samples and run native tsls."""
    panels = {}
    for line in (out / "union.stdout").read_text().splitlines():
        if line.startswith("Panel "):
            _, key, ids = line.split(" ", 2)
            panels[int(key)] = np.array(json.loads(ids))
    assert set(panels) == set(range(100))
    for panel in panels.values():
        assert 0 < len(panel) <= 1600 and len(panel) == len(np.unique(panel))
        assert panel.min() >= 0 and panel.max() < 37870
    ts = tskit.load(ts_path)
    # Beagle exporter writes VCZ columns in increasing order and phase 0 then 1.
    columns, nodes, phase = np.loadtxt(
        ts_path.with_name("samples.tsv"), skiprows=1, usecols=(1, 3, 4), dtype=int
    ).T
    np.testing.assert_array_equal(nodes, ts.samples())
    order = np.argsort(2 * columns + phase)
    assert len(np.unique(2 * columns + phase)) == 37870
    if leaf:
        import leaf_ls

        index = dict(np.load(out / "index.npz"))
        ids = np.memmap(out / "carriers.bin", mode="r", dtype="i4")
    p = [[], []]
    params = [(pos * 1e-5, 0.001), (matched, 0.08)]
    for i, h in enumerate(data["queries"].reshape(-1, len(pos))):
        chosen = np.sort(order[panels[i]])
        if leaf:
            lookup = np.full(len(order), -1, dtype="i4")
            lookup[chosen] = np.arange(len(chosen))
            carriers, offsets = leaf_ls.subset(lookup, ids, index["offsets"])
            for a, (x, e) in zip(p, params):
                a.append(
                    leaf_ls.posterior(
                        len(chosen),
                        data["typed"],
                        carriers,
                        offsets,
                        index["flip"],
                        h[None, :],
                        x,
                        e,
                    )[0]
                )
            continue
        sub = ts.simplify(nodes[chosen], filter_sites=False)
        idx = tsls.Index(sub, alleles=data["alleles"])
        engine = tsls.AlleleProbabilities(idx, model="tree_nodes")
        for a, (x, e) in zip(p, params):
            r = -np.expm1(-np.diff(x, prepend=0))
            a.append(engine.run(h, r, e)[0][:, 1])
        print(i, flush=True)
    for label, a in zip(["original", "matched"], p):
        dosage = np.array(a).reshape(data["queries"].shape).sum(axis=1)
        assert np.isfinite(dosage).all()
        prefix = "leaf" if leaf else "tree"
        np.save(out / (prefix + "-ibs-" + label + ".npy"), dosage)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        settings = {
            "tree-local": (pos * 1e-5, 0.001),
            "tree-local-matched": (matched, 0.08),
            "tree-local-error": (pos * 1e-5, 0.08),
            "tree-local-rate": (matched, 0.001),
            "tree-local-flat": (pos * (np.ptp(matched) / np.ptp(pos)), 0.08),
        }
        missing = {
            name: params
            for name, params in settings.items()
            if not (out / (name + ".npy")).exists()
        }
        if missing:
            predict(missing)
    elif sys.argv[1] == "repeat":
        for seed in [43, 44]:
            predict({f"tree-local-matched-{seed}": (matched, 0.08)}, seed)
    else:
        assert sys.argv[1] in ["transfer", "leaf"]
        transfer(sys.argv[1] == "leaf")
