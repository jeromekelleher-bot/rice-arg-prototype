"""Mechanism checks at the fixed two-scale development choice."""

import csv
import itertools

import numpy as np
import tskit
from lineage import Panel, partitions, root, schedule
from lineage_rice import (
    Model,
    distal,
    groups_for,
    load,
    pilot,
    results,
    run,
    score,
    write,
)
from scipy.optimize import brentq


def selected():
    with (results / "refine.csv").open() as f:
        best = min(csv.DictReader(f), key=lambda row: float(row["train"]))
    k, g, l, mu = best["model"].split("-")
    return Model(int(k), float(g), float(l), float(mu))


def uniform_equivalent(data, m):
    """Match mean probability of a different endpoint donor over marker gaps.

    Trace of the product of successive clade projections equals the sum of
    squared intersection sizes divided by the product of the two group sizes.
    """
    p = data.panel
    cuts = groups_for(data, m.cap)[:, 0]
    n = p.n
    dt = np.diff(p.x[p.typed])
    trace = []
    sizes = np.bincount(cuts[0])
    for a, b in itertools.pairwise(cuts):
        new = np.bincount(b)
        pair, count = np.unique(a.astype("i8") * n + b, return_counts=True)
        cross = np.sum(count**2 / (sizes[pair // n] * new[pair % n]))
        trace.append((len(sizes) + len(new), cross))
        sizes = new
    ranks, cross = np.array(trace).T
    t = np.exp(-m.l * dt / 2)
    local = n * t**2 + t * (1 - t) * ranks + (1 - t) ** 2 * cross
    same = np.mean((1 + np.exp(-m.g * dt) * (local - 1)) / n)

    def residual(rate):
        return np.mean((1 + (n - 1) * np.exp(-rate * dt)) / n) - same

    rate = brentq(residual, 0, m.g + m.l + 1)
    return rate, 1 - same


def short_interval(data, m):
    p = data.panel
    start = 0
    end = 2000
    pos = data.pos[start:end]
    ts = tskit.load(data.job / "result.trees")
    x = p.x[:end]
    panel = Panel(
        p.n,
        p.ids[: p.offsets[end]],
        p.offsets[: end + 1],
        x,
        p.typed[:end],
        p.flip[:end],
    )
    bp = ts.breakpoints(as_array=True)
    bp = bp[(pos[0] < bp) & (bp < pos[-1])]
    map_bp, cm = np.loadtxt(
        data.job.parent / "tuning/nam-1.map", skiprows=1, usecols=(1, 3)
    ).T
    distances = np.interp(bp, map_bp, cm) * 0.04 * 3e6 / p.n
    exact = schedule(x, panel.typed, (np.searchsorted(pos, bp), distances))
    marker = schedule(x, panel.typed)
    all_cuts = partitions(ts, np.r_[pos[0], bp], [m.cap])
    sparse = partitions(ts, pos[panel.typed], [m.cap])
    rows = []
    for j in range(10):
        pred = []
        for plan, cuts in [(marker, sparse), (exact, all_cuts)]:
            pred.append(
                sum(
                    panel.posterior(data.queries[i, :end], plan, cuts, m.g, m.l, m.mu)
                    for i in data.inv[2 * j : 2 * j + 2]
                )
            )
        a, b = (v[~panel.typed] for v in pred)
        y = data.truth[j, :end][~panel.typed]
        rows.append(
            {
                "accession": j,
                "trees": len(all_cuts),
                "markers": int(panel.typed.sum()),
                "hidden": len(a),
                "rms_difference": np.sqrt(np.mean((a - b) ** 2)),
                "max_difference": np.max(abs(a - b)),
                "marker_rmse": np.sqrt(np.mean((a - y) ** 2)),
                "every_tree_rmse": np.sqrt(np.mean((b - y) ** 2)),
            }
        )
    write("marginal", rows)


def benchmark(data, m):
    rate, prob = uniform_equivalent(data, m)
    control = Model(0, rate, 0, m.mu)
    run(data, [control], 50)
    out = []
    for name, model in [("two_scale", m), ("matched_switch", control)]:
        losses = score(data, model, 50)
        out.append(
            {
                "panel": data.name,
                "method": name,
                "g": model.g,
                "l": model.l,
                "switch_probability": prob,
                "train": np.sqrt(losses[:10].mean()),
                "remaining": np.sqrt(losses[10:].mean()),
                "all": np.sqrt(losses.mean()),
            }
        )
    return out


if __name__ == "__main__":
    m = selected()
    data = load(pilot)
    short_interval(data, m)
    rows = benchmark(data, m) + benchmark(load(distal), m)
    write("matched", rows)
    # Independent uniform sample bridge from the prior rice pilot.
    folder = data.path / Model(0, 1, 0).label
    dosage = np.stack(
        [
            np.load(folder / f"{a}.npy") + np.load(folder / f"{b}.npy")
            for a, b in data.inv.reshape(-1, 2)
        ]
    )
    delta = abs(dosage - np.load(root.parent / "gap/exact-matched.npy"))
    assert delta.max() < 1e-6
    write(
        "uniform_check",
        [
            {
                "sites": delta.shape[1],
                "people": len(delta),
                "max_difference": delta.max(),
            }
        ],
    )
