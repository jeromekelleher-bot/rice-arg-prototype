"""Remove unary nodes without changing the donor sample panel or any query."""

import csv

import numpy as np
import tsls
from an_data import cache, dev, load, out
from an_native import rates


def compare(name):
    a = load(name)
    ts = a.ts
    pruned = ts.simplify(keep_unary=False, filter_sites=False)
    np.testing.assert_array_equal(ts.sites_position, pruned.sites_position)
    assert ts.num_samples == pruned.num_samples
    # Compare every donor at every site without holding a dense genotype matrix.
    # Ancestral coding is preserved by simplify with the default root policy.
    for left, right in zip(ts.variants(), pruned.variants(), strict=True):
        if left.alleles != right.alleles:
            x = np.array(left.alleles)[left.genotypes]
            y = np.array(right.alleles)[right.genotypes]
        else:
            x, y = left.genotypes, right.genotypes
        assert np.array_equal(x, y)
    print(
        name,
        "verified",
        ts.num_sites,
        ts.num_samples,
        ts.num_edges,
        pruned.num_edges,
        flush=True,
    )
    records = []
    hidden = ~a.typed
    for label, tree in [("original", ts), ("simplified", pruned)]:
        idx = tsls.Index(tree, alleles=a.alleles)
        for model in ["conserving", "tree_nodes"]:
            engine = tsls.AlleleProbabilities(idx, model=model)
            r = rates(a, idx, model, "nam", 3)
            path = cache / f"prune-{name}-{model}-{label}.npy"
            if path.exists():
                loss = np.load(path)
            else:
                pred = np.stack(
                    [engine.run(h, r, 0.04)[0][:, 1].copy() for h in a.q[:20]]
                )
                loss = ((pred[::2] + pred[1::2] - a.truth[:10])[:, hidden] ** 2).sum(
                    axis=1
                )
                np.save(path, loss)
            records.append(
                (
                    name,
                    label,
                    model,
                    tree.num_edges,
                    idx.num_tree_nodes.mean(),
                    int(hidden.sum()),
                    loss,
                )
            )
            print(name, label, model, np.sqrt(loss.mean() / hidden.sum()), flush=True)
    return records


if __name__ == "__main__":
    data = []
    for name in dev:
        data.extend(compare(name))
    boot = np.random.default_rng(42).integers(10, size=(10000, 10))
    with (out / "rice-unary.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "interval",
                "model",
                "original_active",
                "simplified_active",
                "calls",
                "original_rmse",
                "simplified_rmse",
                "ratio",
                "lower95",
                "upper95",
            ]
        )
        for name in (*dev, "pooled"):
            for model in ("conserving", "tree_nodes"):
                selected = [
                    r
                    for r in data
                    if (name == "pooled" or r[0] == name) and r[2] == model
                ]
                loss = []
                active = []
                for label in ("original", "simplified"):
                    rows = [r for r in selected if r[1] == label]
                    n = sum(r[5] for r in rows)
                    active.append(np.mean([r[4] for r in rows]))
                    loss.append(sum(r[6] for r in rows))
                x, y = loss
                ci = np.quantile(
                    np.sqrt(y[boot].sum(1) / x[boot].sum(1)), [0.025, 0.975]
                )
                w.writerow(
                    [
                        name,
                        model,
                        *active,
                        n * 10,
                        np.sqrt(x.mean() / n),
                        np.sqrt(y.mean() / n),
                        np.sqrt(y.sum() / x.sum()),
                        *ci,
                    ]
                )
