"""Mechanism checks using the original pilot ARG and its simplified subgraphs."""

import csv
import time

import numpy as np
import tskit
import tsls
from weights_run import base, inputs, pilot, root, schedule
from weights_tune import results


def path_votes(ts, centers, panel):
    samples = ts.samples()
    tree = ts.first()
    weights = np.zeros(ts.num_nodes)
    for x, seeds in zip(centers, panel, strict=True):
        tree.seek(x)
        for u in samples[seeds]:
            path = []
            parent = tree.parent(u)
            while parent != -1:
                path.append(parent)
                parent = tree.parent(parent)
            assert path and u not in path
            weights[path] += 1 / len(path)
    return weights / weights.sum()


def run(limit, settings):
    data, panels, cm, first, inv = inputs(pilot)
    ts = tskit.load(base / pilot / "result.trees")
    idx = tsls.Index(ts, alleles=data["alleles"])
    x = cm * 0.04 * 3e6 / ts.num_samples
    rho = -np.expm1(-np.diff(x, prepend=0))
    queries = data["queries"].reshape(-1, len(x))[first]
    samples = ts.samples()
    scale = np.median(ts.nodes_time[ts.nodes_time > 0])
    positions = data["pos"]
    rows = []
    for method in settings:
        model = "tree_nodes" if method.startswith("simplify") else "conserving"
        engine = tsls.AlleleProbabilities(idx, model=model)
        out = root / pilot / ("screen-" + method)
        out.mkdir(exist_ok=True)
        for i in np.unique(inv[: 2 * limit]):
            dest = out / f"{i}.npy"
            if dest.exists():
                continue
            t = time.process_time()
            key = "seed" if method.endswith("seed") else "ibs"
            panel = panels[key][i]
            nodes, counts = np.unique(panel, return_counts=True)
            if method.startswith("simplify"):
                sub = ts.simplify(samples[nodes], filter_sites=False)
                ix = tsls.Index(sub, alleles=data["alleles"])
                engine = tsls.AlleleProbabilities(ix, model=model)
                w = np.ones(sub.num_nodes)
                w[sub.samples()] = counts
            elif method.startswith("path"):
                share = float(method[4:])
                w = share * path_votes(ts, panels["centers"], panel)
                w[samples[nodes]] = (1 - share) * counts / counts.sum()
            elif method.startswith("age"):
                w = np.exp(-ts.nodes_time / (scale * float(method[3:])))
            else:
                mode = method.split("-")[0]
                w = schedule(idx, panel, panels["centers"], positions, mode, cm)
            pre = time.process_time()
            p, nf = engine.run(queries[i], rho, 0.08, copying_weights=w)
            np.testing.assert_allclose(p.sum(1), 1, atol=1e-7)
            assert p.min() > -1e-7 and np.all(nf > 0)
            np.save(dest, p[:, 1].astype("f4"))
            print(method, i, pre - t, time.process_time() - pre, flush=True)
        pred = np.stack([np.load(out / f"{i}.npy") for i in inv[: limit * 2]])
        y = data["truth"][:limit]
        diff = (pred.reshape(limit, 2, -1).sum(1) - y)[:, ~data["typed"]]
        row = {
            "method": method,
            "model": model,
            "n": limit,
            "rmse": np.sqrt(np.mean(diff**2)),
            "max_difference": "",
        }
        if method.startswith("simplify") or method in ["fixed", "fixed-seed", "pool1"]:
            label = {
                "fixed": "ibs-pool110",
                "fixed-seed": "seed-8-pool110",
                "pool1": "ibs-refresh",
                "simplify": "votes-ibs",
                "simplify-seed": "votes-seed-8",
            }[method]
            ref = np.load(root.parent / "subtrees" / (label + ".npy"))[inv[: limit * 2]]
            row["max_difference"] = np.max(np.abs(pred - ref))
            assert row["max_difference"] < 1e-6
        rows.append(row)
        with (results / "mechanisms.csv").open("w") as f:
            writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    run(
        10,
        [
            "simplify",
            "simplify-seed",
            "uniform",
            "samples",
            "fixed",
            "fixed-seed",
            "union",
            "pool1",
            "path0.1",
            "path0.25",
            "path0.5",
            "age0.1",
            "age1",
            "age10",
        ],
    )
