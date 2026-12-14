"""Aggregate paired evidence and record runtime from cached results."""

import collections
import csv
import json

import numpy as np
from lineage_rice import Model, distal, load, pilot, results, score, write


def paired(a, b, seed=42):
    i = np.random.default_rng(seed).integers(len(a), size=(10000, len(a)))
    delta = np.sqrt(a[i].mean(1)) - np.sqrt(b[i].mean(1))
    lo, hi = np.quantile(delta, [0.025, 0.975])
    return {
        "rmse": np.sqrt(a.mean()),
        "reference_rmse": np.sqrt(b.mean()),
        "difference": np.sqrt(a.mean()) - np.sqrt(b.mean()),
        "lower": lo,
        "upper": hi,
        "wins": int((a < b).sum()),
    }


def simulation():
    group = collections.defaultdict(list)
    with (results / "simulation.csv").open() as f:
        for row in csv.DictReader(f):
            key = tuple(row[k] for k in ["population", "tree", "cap", "g", "l"])
            group[key].append(float(row["rmse"]) ** 2)
    rows = []
    for key, v in group.items():
        pop, tree, k, g, l = key
        ref = group[pop, "uniform", "0", "1", "0"]
        assert len(ref) == len(v) == 10
        rows.append(
            dict(
                population=pop,
                tree=tree,
                cap=k,
                g=g,
                l=l,
                **paired(np.array(v), np.array(ref)),
            )
        )
    write("simulation_summary", rows)


def parse(label):
    k, g, l, mu, *rest = label.split("-")
    return Model(
        int(k) if k.isnumeric() else k, float(g), float(l), float(mu), bool(rest)
    )


def costs(data, models):
    rows = []
    for m in models:
        folder = data.path / m.label
        values = [json.loads(path.read_text()) for path in folder.glob("*.json")]
        rows.append(
            {
                "arm": data.name,
                "model": m.label,
                "haplotypes": len(values),
                "cpu_seconds": sum(v["cpu_s"] for v in values),
                "median_cpu": np.median([v["cpu_s"] for v in values]),
                "peak_kib": max(v["peak_kib"] for v in values),
            }
        )
    return rows


def validation():
    time = []
    with (results / "validation.csv").open() as f:
        models = [parse(row["model"]) for row in csv.DictReader(f)]
    if (results / "nested_validation.csv").exists():
        with (results / "nested_validation.csv").open() as f:
            models.extend(parse(row["model"]) for row in csv.DictReader(f))
    rows = []
    for arm in [pilot, distal]:
        data = load(arm)
        time.extend(costs(data, models))
        losses = {m.label: score(data, m, 50) for m in models}
        if arm == pilot:
            y = data.truth
            mask = ~data.panel.typed
            for key, filename in [
                ("beagle", "gap/beagle.npy"),
                ("weighted", "subtrees/ibs-pool110.npy"),
            ]:
                p = np.load(data.path.parents[1] / filename)
                if key == "weighted":
                    p = p[data.inv].reshape(50, 2, -1).sum(1)
                losses[key] = np.mean(np.square((p - y)[:, mask], dtype=float), axis=1)
        for key, a in losses.items():
            for ref, b in losses.items():
                if key == ref:
                    continue
                for split, s in [("all", slice(None)), ("remaining", slice(10, None))]:
                    rows.append(
                        dict(
                            panel=arm,
                            method=key,
                            reference=ref,
                            split=split,
                            **paired(a[s], b[s]),
                        )
                    )
    write("development_pairs", rows)
    write("development_costs", time)


if __name__ == "__main__":
    simulation()
    validation()
