"""Paired pilot errors, independent-region comparisons and donor turnover."""

import csv

import numpy as np
from gap_summary import compare
from subtree_rice import data, errors, out, pilot, results, save


def read(name):
    with (results / name).open() as f:
        return list(csv.DictReader(f))


def rice():
    y = data["truth"]
    mask = ~data["typed"]
    losses = {}
    for name, file in [
        ("full-tree", "tree-nam,1.7534549252825783e-5,0.08"),
        ("full-leaf", "exact-matched"),
        ("ibs-tree", "tree-local-matched"),
        ("beagle", "beagle"),
    ]:
        squared = (np.load(pilot.out / (file + ".npy")) - y) ** 2
        losses[name] = np.stack(
            [squared[:, m].mean(1) for m in [mask, mask & (np.ptp(y, axis=0) > 0)]],
            axis=1,
        )
    for path in ["native.csv", "weighted.csv", "pooled.csv", "votes.csv"]:
        for row in read(path):
            label = {"native.csv": "native-", "votes.csv": "votes-"}.get(
                path, ""
            ) + row["method"]
            loss = errors(np.load(out / (label + ".npy")), np.arange(len(y)))
            np.testing.assert_allclose(
                np.sqrt(loss.mean(0)), [float(row["rmse"]), float(row["variable_rmse"])]
            )
            losses[label] = loss
    rows = []
    for group, ids in [
        ("all", np.arange(50)),
        ("remaining", np.arange(10, 50)),
        ("screen", np.arange(10)),
    ]:
        for label, loss in losses.items():
            a = loss[ids, 0]
            rows.append(
                dict(
                    group=group,
                    method=label,
                    rmse=np.sqrt(a.mean()),
                    variable_rmse=np.sqrt(loss[ids, 1].mean()),
                    **{
                        ref + "_" + k: v
                        for ref in ["ibs-tree", "ibs-union", "beagle", "full-tree"]
                        for k, v in compare(a, losses[ref][ids, 0]).items()
                    },
                )
            )
    save("accuracy.csv", rows)
    save(
        "accessions.csv",
        [
            dict(row=i, **{label: loss[i, 0] for label, loss in losses.items()})
            for i in range(len(y))
        ],
    )
    panels = np.load(out / "panels.npz")
    ibs = panels["ibs"]
    rows = []
    for name in panels.files[1:]:
        p = panels[name]
        old = p[:, :-1, ..., None]
        shared = (old == p[:, 1:, None, :]).any(-1).sum(-1)
        recall = (p[:, :, :, None] == ibs[:, :, None, :]).any(-1).mean()
        rows.append(
            {
                "method": name,
                "ibs_recall": recall,
                "adjacent_shared": shared.mean(),
                "disjoint": np.mean(shared == 0),
            }
        )
    save("turnover.csv", rows)


def simulation():
    source = read("simulation.csv")
    rows = []
    for count in ["25", "100"]:
        for method in sorted({r["model"] for r in source}):
            pairs = {}
            record = {"markers": count, "method": method}
            for tree in ["true", "inferred"]:
                sub = [
                    r
                    for r in source
                    if r["markers"] == count
                    and r["tree"] == tree
                    and r["model"] == method
                ]
                assert [int(r["seed"]) for r in sub] == list(range(1, 21))
                pairs[tree] = np.array([float(r["mse"]) for r in sub])
                record[tree + "_rmse"] = np.sqrt(pairs[tree].mean())
                for key in ["roots", "ibs_recall", "nearest_hit", "fallback"]:
                    record[tree + "_" + key] = np.mean([float(r[key]) for r in sub])
            if method.startswith("ibs-"):
                np.testing.assert_allclose(pairs["true"], pairs["inferred"])
            rows.append(dict(**record, **compare(pairs["inferred"], pairs["true"])))
    save("simulation-summary.csv", rows)


if __name__ == "__main__":
    simulation()
    rice()
