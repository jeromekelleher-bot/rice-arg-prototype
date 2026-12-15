"""Summarise matched, paired Viterbi controls without counting sites as replicates."""

import csv

import numpy as np
from path_groups import results, write
from path_match import models


def column(rows, key):
    return np.array([float(r[key]) for r in rows])


def read(name):
    with (results / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def comparison(x, baseline):
    # Total per diploid for switch/mutation counts and missed alleles.
    delta = (x - baseline).reshape(-1, 2).sum(1)
    rng = np.random.default_rng(42)
    dist = delta[rng.integers(len(delta), size=(10000, len(delta)))].mean(1)
    lo, hi = np.quantile(dist, [0.025, 0.975])
    return {
        "mean_delta": delta.mean(),
        "lower": lo,
        "upper": hi,
        "lower_count": int((delta < 0).sum()),
        "higher_count": int((delta > 0).sum()),
    }


def summary():
    totals = []
    pairs = []
    # Keep the original sweep reproducible with the released tsls.
    methods = [m for m in models if m != "medoid"]
    for mode in ["full", "masked"]:
        tables = {method: read("paths-" + method + "-" + mode) for method in methods}
        for m, rows in tables.items():
            assert [int(r["hap"]) for r in rows] == list(range(100))
            switches = column(rows, "switches").sum()
            error = column(rows, "errors").sum()
            hidden = column(rows, "hidden").sum()
            totals.append(
                {
                    "mode": mode,
                    "method": m,
                    "switches": int(switches),
                    "same_clade": column(rows, "same").sum() / switches,
                    "departed": int(column(rows, "departed").sum()),
                    "mutations": int(column(rows, "mutations").sum()),
                    "errors": int(error),
                    "hidden": int(hidden),
                    "error_rate": error / hidden if hidden else "",
                    "median_cpu_s": np.median(column(rows, "cpu")),
                }
            )
            for candidate in ["local", "split", "seeded"]:
                if m == candidate:
                    continue
                for metric in ["switches", "mutations"] + (
                    ["errors"] if hidden else []
                ):
                    pairs.append(
                        dict(
                            mode=mode,
                            candidate=candidate,
                            reference=m,
                            metric=metric,
                            **comparison(
                                column(tables[candidate], metric), column(rows, metric)
                            ),
                        )
                    )
        delta = abs(
            column(tables["stock"], "score") - column(tables["uniform"], "score")
        )
        assert delta.max() < 1e-6
        np.testing.assert_allclose(
            column(tables["seeded"], "score"),
            column(tables["stock"], "score"),
            rtol=0,
            atol=1e-6,
        )
        print(mode, "max score difference", delta.max())
    write("viterbi", totals)
    write("paired", pairs)
    write("held_population", [r for m in methods for r in read("held-" + m + "-full")])


def population():
    output = []
    for path in sorted(results.glob("events-*.csv")):
        output.extend(read(path.stem))
    write("population", output)


if __name__ == "__main__":
    summary()
    population()
