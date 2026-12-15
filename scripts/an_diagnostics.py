"""Measure donor posterior and transition flux under the original tsls models."""

import argparse
import csv
from pathlib import Path

import numpy as np
import tsls
from an_data import cache, dev, load, out
from an_kernel import Kernel
from an_native import rates


def generate(a, name, size):
    solver = Kernel(
        a.ts,
        lambda p: np.interp(p, a.bp, a.hazard),
        a.alleles,
        "work/allnodes/flow.so",
        compact=True,
    )
    index = tsls.Index(a.ts, alleles=a.alleles)
    for model, policy in [("conserving", "global"), ("tree_nodes", "loss")]:
        engine = tsls.AlleleProbabilities(index, model=model)
        path = cache / f"diagnostics-{name}-{model}-{size}.npz"
        if not path.exists():
            result = solver.run(
                a.q[:4], "global", policy, 3, 0, 0.04, statistics=True, discrete=True
            )
            r = rates(a, index, model, "nam", 3)
            expected = np.stack([engine.run(h, r, 0.04)[0][:, 1] for h in a.q[:4]])
            err = np.max(abs(expected - result.prediction))
            print(name, size, model, err, flush=True)
            assert err < 1e-8
            np.testing.assert_allclose(
                result.stats[:, 0] + result.stats[:, 7] + result.stats[:, 8],
                1,
                atol=1e-10,
            )
            np.testing.assert_allclose(
                result.stats[:, 5] + result.stats[:, 6], expected, atol=1e-8
            )
            tmp = path.with_suffix(".tmp.npz")
            np.savez(
                tmp,
                pred=result.prediction,
                stats=result.stats,
                flow=result.flow,
                error=err,
            )
            tmp.replace(path)
        with np.load(path) as data:
            yield from summarise(name, model, a, data, index.num_tree_nodes)


def summarise(name, model, a, data, nodes):
    stat = data["stats"]
    flow = data["flow"]
    sm = stat[:, 0]

    def mse(p):
        return (p[::2] + p[1::2] - a.truth[:2]) ** 2

    loss = mse(data["pred"])
    sample_loss = mse(stat[:, 5] / sm)
    internal_loss = mse(stat[:, 6] / (stat[:, 7] + stat[:, 8]))
    ids = np.load("work/paths/groups3.npz")["target5"][:2]
    path = Path(
        "work/gap/index.npz"
        if name == "pilot"
        else "work/weights/chr2-left-t24/index.npz"
    )
    f = np.diff(np.load(path)["offsets"]) / a.ts.num_samples
    f = f[: len(nodes)] if name == "pilot" else f[-100000:][: len(nodes)]
    maf = np.minimum(f, 1 - f)
    x = a.x[a.typed]
    pos = x.searchsorted(a.x)
    d = np.minimum(
        abs(x[np.maximum(0, pos - 1)] - a.x), abs(x[np.minimum(len(x) - 1, pos)] - a.x)
    )
    masks = {
        "all": True,
        "maf_lt_1pct": maf < 0.01,
        "maf_1_to_5pct": (maf >= 0.01) & (maf < 0.05),
        "maf_ge_5pct": maf >= 0.05,
        "near": d <= np.median(d),
        "far": d > np.median(d),
        "few_nodes": nodes <= np.median(nodes),
        "many_nodes": nodes > np.median(nodes),
    }
    for pop in np.unique(ids):
        masks[f"chr3_group_{pop}"] = ids[:, None] == pop
    for label, mask in masks.items():
        calls = np.broadcast_to(mask, loss.shape) & ~a.typed
        if not calls.any():
            continue
        h = calls.repeat(2, axis=0)

        def mean(v, h=h):
            return v[h].mean()

        row = {
            "interval": name,
            "model": model,
            "group": label,
            "calls": calls.sum(),
            "max_difference": float(data["error"]),
            "rmse": np.sqrt(loss[calls].mean()),
            "conditional_sample_rmse": np.sqrt(sample_loss[calls].mean()),
            "conditional_internal_rmse": np.sqrt(internal_loss[calls].mean()),
            "sample": mean(sm),
            "short_internal": mean(stat[:, 7]),
            "persistent_internal": mean(stat[:, 8]),
            "time": mean(stat[:, 1]),
            "depth": mean(stat[:, 2]),
            "descendants": mean(stat[:, 3]),
            "ess": mean(1 / stat[:, 4]),
        }
        for j, key in enumerate(
            [
                "departure",
                "redraw_from_departure",
                "redraw",
                "id_change",
                "lost_or_rescued",
            ]
        ):
            row[key] = mean(flow[:, j])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--size", type=int)
    args = parser.parse_args()
    rows = []
    for name in dev:
        rows.extend(generate(load(name, args.size), name, args.size))
    with (out / ("diagnostics" + (str(args.size) if args.size else "") + ".csv")).open(
        "w"
    ) as file:
        w = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
