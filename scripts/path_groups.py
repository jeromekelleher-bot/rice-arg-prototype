"""Cross-chromosome proxies for population structure, using only WGS donors."""

import csv
from pathlib import Path

import numpy as np
from scipy.cluster.vq import kmeans2
from weights_inputs import arms, base, root

cache = Path("work/paths")
results = Path("results/paths")
counts = (2, 5, 8)


def write(name, rows):
    with (results / (name + ".csv")).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sample_ids(arm):
    with (base / arm / "samples.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [int(r["node"]) for r in rows] == list(range(len(rows)))
    ids = [r["sample_id"] for r in rows]
    assert ids[::2] == ids[1::2]
    return np.array(ids[::2])


def markers(arm):
    idx = np.load(root / arm / "index.npz")
    offsets = idx["offsets"]
    n = int(idx["n"])
    pos = np.load(root / (arm + ".npz"))["pos"]
    ids = np.memmap(root / arm / "ids.bin", mode="r", dtype="i4")
    common = np.flatnonzero(np.diff(offsets) >= 0.1 * n)
    # First common SNP in each occupied physical bin, one vote per bin.
    bins = np.linspace(pos[0], pos[-1], 513)
    i = np.unique(np.searchsorted(pos[common], bins[:-1]))
    sites = common[i[i < len(common)]]
    x = np.zeros((n // 2, len(sites)), dtype="f8")
    for j, s in enumerate(sites):
        v = ids[offsets[s] : offsets[s + 1]]
        x[:, j] = np.bincount(v // 2, minlength=n // 2)
    target = np.load(root / (arm + ".npz"))["truth"][:, sites].astype(float)
    other = idx["flip"][sites]
    target[:, other] = 2 - target[:, other]
    target = (target - x.mean(0)) / x.std(0)
    x -= x.mean(0)
    x /= x.std(0)
    return x, target


def classify(chrom):
    selected = [a for a in arms if a.startswith(f"chr{chrom}")]
    ids = sample_ids(selected[0])
    np.testing.assert_array_equal(ids, sample_ids(selected[1]))
    x, target = [
        np.column_stack(parts) for parts in zip(*(markers(a) for a in selected))
    ]
    variance, axes = np.linalg.eigh(x.T @ x)
    pcs = x @ axes[:, -10:]
    project = target @ axes[:, -10:]
    rows = []
    out = {}
    for k in counts:
        # Keep the lowest within-cluster sum of squares over fixed starts.
        best = np.inf
        for seed in range(10):
            centers, labels = kmeans2(pcs, k, iter=50, minit="++", seed=seed)
            loss = np.square(pcs - centers[labels]).sum()
            if loss < best:
                best = loss
                out[str(k)] = labels
                out["target" + str(k)] = (
                    np.square(project[:, None] - centers).sum(2).argmin(1)
                )
        for j, c in enumerate(np.bincount(out[str(k)])):
            rows.append(
                {
                    "chrom": chrom,
                    "markers": x.shape[1],
                    "fraction": variance[-10:].sum() / variance.sum(),
                    "k": k,
                    "group": j,
                    "diploids": c,
                }
            )
    np.savez(cache / f"groups{chrom}.npz", ids=ids, **out)
    return rows


def labels_for(arm):
    opposite = 3 if arm.startswith("chr2") else 2
    data = np.load(cache / f"groups{opposite}.npz")
    index = {s: i for i, s in enumerate(data["ids"])}
    order = [index[s] for s in sample_ids(arm)]
    return (
        np.stack([data[str(k)][order] for k in counts]).repeat(2, axis=1).astype("i4")
    )


if __name__ == "__main__":
    cache.mkdir(exist_ok=True, parents=True)
    results.mkdir(exist_ok=True, parents=True)
    write("groups", classify(2) + classify(3))
    agreement = []
    for k, a, b in zip(counts, labels_for(arms[0]), labels_for(arms[2])):
        np.testing.assert_array_equal(sample_ids(arms[0]), sample_ids(arms[2]))
        table = np.bincount(a[::2] * k + b[::2], minlength=k * k).reshape(k, k)

        # Adjusted Rand index for the two independent labelings.
        def pairs(x):
            return (x * (x - 1)).sum() / 2

        u, v = pairs(table.sum(0)), pairs(table.sum(1))
        expected = u * v / pairs(table.sum())
        agreement.append(
            {
                "k": k,
                "adjusted_rand": (pairs(table) - expected) / ((u + v) / 2 - expected),
            }
        )
    write("agreement", agreement)
