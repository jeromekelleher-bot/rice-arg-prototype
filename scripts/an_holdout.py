"""Pair all frozen development settings by held-out accession across both intervals."""

import csv

import numpy as np
from an_data import cache, dev, out
from an_decision import decision, interval
from an_develop import Setting, combine


def losses(name, settings):
    values = np.array(
        [np.load(cache / "validate" / name / f"{i}.npy") for i in range(10, 50)]
    )
    data = {"beagle": values[:, 1], "conserving": values[:, 0]}
    counts = set()
    for s in settings:
        stats, pair = combine(s, None, 10, 50, [name])
        counts.add(stats["calls"])
        np.testing.assert_allclose(pair[:, 1], data["beagle"], rtol=1e-12)
        data[s.model] = pair[:, 0]
    assert len(counts) == 1
    return counts.pop(), data


def contrasts(values, n, draws):
    for ref in ("beagle", "conserving", "global"):
        methods = [
            m
            for m in values
            if m != ref and m != "beagle" and (ref == "beagle" or m != "conserving")
        ]
        for m in methods:
            a, b = values[m], values[ref]
            ratio = np.sqrt(a.sum() / b.sum())
            pointwise = interval(a, b, draws, 1)
            family = interval(a, b, draws, len(methods))
            leave_out = np.sqrt((a.sum() - a) / (b.sum() - b))
            yield [
                m,
                ref,
                n,
                np.sqrt(a.sum() / n),
                np.sqrt(b.sum() / n),
                ratio,
                *pointwise,
                *family,
                decision(*family) if ref == "beagle" else "",
                int(np.sum(a < b)),
                leave_out.min(),
                leave_out.max(),
            ]


def pilot_report():
    """Publish only completed, fully paired settings at the stopping point."""
    settings = [Setting(m, 0.1, 30, 0.04) for m in ("parent", "gnn")]
    n, data = losses("pilot", settings)
    with (out / "pilot-losses.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["accession_index", "calls", *data])
        for i in range(40):
            w.writerow([i + 10, n // 40, *[v[i] for v in data.values()]])


def report():
    with (out / "local-train.csv").open() as file:
        settings = [
            Setting(
                row["model"],
                float(row["g"]),
                float(row["local"]),
                float(row["mu"]),
                row["policy"],
            )
            for row in csv.DictReader(file)
        ]
    draws = np.random.default_rng(42).integers(40, size=(10000, 40))
    panels = {name: losses(name, settings) for name in dev}
    methods = list(panels[dev[0]][1])
    with (out / "holdout-losses.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["interval", "accession_index", "calls", *methods])
        for name, (n, data) in panels.items():
            for i in range(40):
                w.writerow([name, i + 10, n // 40, *[data[m][i] for m in methods]])
    panels["pooled"] = (
        sum(p[0] for p in panels.values()),
        {m: sum(p[1][m] for p in panels.values()) for m in methods},
    )
    with (out / "holdout.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "interval",
                "model",
                "reference",
                "calls",
                "rmse",
                "reference_rmse",
                "ratio",
                "lower95",
                "upper95",
                "family_lower",
                "family_upper",
                "margin",
                "wins",
                "min_leave_one_out",
                "max_leave_one_out",
            ]
        )
        for name, (n, data) in panels.items():
            for row in contrasts(data, n, draws):
                w.writerow([name, *row])


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot-only", action="store_true")
    if parser.parse_args().pilot_only:
        pilot_report()
    else:
        report()
