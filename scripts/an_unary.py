"""Sensitivity to equivalent representations of the same reference genotypes."""

import csv

import numpy as np
import tskit
from an_pair_report import out
from an_pairs import Kernel, base, designs

operators = ["global", "parent", "grand", "hierarchy", "diffusion"]


def augment(ts):
    # Split the terminal branches of a fixed quarter of the sample IDs
    # at a positive time below all their parents. Keep mutations below
    # each inserted node on the original sample branch.
    t = ts.dump_tables()
    t.mutations.time = np.full(ts.num_mutations, tskit.UNKNOWN_TIME)
    t.edges.clear()
    which = np.full(ts.num_nodes, -1, dtype=int)
    for u in ts.samples()[::4]:
        upper = ts.nodes_time[ts.edges_parent[ts.edges_child == u]].min()
        which[u] = t.nodes.add_row(time=upper / 2)
    for e in ts.edges():
        mid = which[e.child]
        if mid < 0:
            t.edges.add_row(e.left, e.right, e.parent, e.child)
        else:
            t.edges.add_row(e.left, e.right, e.parent, mid)
            t.edges.add_row(e.left, e.right, mid, e.child)
    t.sort()
    result = t.tree_sequence()
    np.testing.assert_array_equal(result.genotype_matrix(), ts.genotype_matrix())
    return result


def run(design, i):
    folder = base / design / str(i)
    dest = folder / "unary.csv"
    if dest.exists():
        return
    data = np.load(folder / "queries.npz")
    ts = tskit.load(folder / "inferred.trees")
    modified = augment(ts)
    pruned = modified.simplify(keep_unary=False, filter_sites=False)
    np.testing.assert_array_equal(pruned.genotype_matrix(), ts.genotype_matrix())
    y = data["truth"]
    h = np.full_like(y, -1)
    typed = data["markers"]
    h[:, typed] = y[:, typed]
    with dest.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for label, tree in [("inferred", ts), ("insert", modified), ("remove", pruned)]:
            k = Kernel(tree, lambda x: x * 4e-4 / 128)
            for model in operators:
                g = 1 if model == "global" else 0.5
                p = np.vstack(
                    [
                        k.run(batch, model, "global", g, 1 - g, 0.01).prediction
                        for batch in np.split(h, 6)
                    ]
                )
                err = (p - y)[:, h[0] < 0]
                loss = (err[::2] + err[1::2]) ** 2
                w.writerow([label, model, loss.size, loss.sum()])
    dest.with_suffix(".tmp").replace(dest)
    print(design, i, flush=True)


def report():
    boot = np.random.default_rng(42).integers(30, size=(10000, 30))
    with (out / "unary.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "design",
                "model",
                "change",
                "original_rmse",
                "changed_rmse",
                "ratio",
                "lower95",
                "upper95",
            ]
        )
        for design in designs:
            table = {}
            for i in range(10, 40):
                with (base / design / str(i) / "unary.csv").open() as f:
                    for label, m, n, sse in csv.reader(f):
                        table.setdefault((m, label), []).append([int(n), float(sse)])
            for m in operators:
                n, ref = np.array(table[m, "inferred"]).T
                for label in ["insert", "remove"]:
                    n2, changed = np.array(table[m, label]).T
                    np.testing.assert_array_equal(n, n2)
                    a, b = np.sqrt([ref.sum() / n.sum(), changed.sum() / n.sum()])
                    ci = np.quantile(
                        np.sqrt(changed[boot].sum(1) / ref[boot].sum(1)), [0.025, 0.975]
                    )
                    w.writerow([design, m, label, a, b, b / a, *ci])


if __name__ == "__main__":
    for design in designs:
        for i in range(10, 40):
            run(design, i)
    report()
