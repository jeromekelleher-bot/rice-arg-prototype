"""Pool matched error totals and check repeated predictions across controls."""

import csv
from collections import defaultdict

import numpy as np
from joint_report import out, save


def aggregate(size, files):
    groups = defaultdict(dict)
    for name in files:
        with (out / f"breakpoint-{name}.csv").open() as f:
            for r in csv.DictReader(f):
                key = r["seed"], r["mask"]
                mode = r["mode"]
                if key in groups[mode]:
                    assert r == groups[mode][key]
                groups[mode][key] = r
    for mode, records in groups.items():
        base = "flat" if mode.startswith("flat-") else "map"
        assert len(records) == 12
        for mask in ["sparse", "dense", "both"]:
            selected = [k for k in records if k[1] == mask or mask == "both"]

            def total(field):
                return sum(float(records[k][field]) for k in selected)

            delta = defaultdict(float)
            for k in selected:
                ref = groups[base][k]
                r = records[k]
                assert (r["hidden"], r["links"]) == (ref["hidden"], ref["links"])
                delta[k[0]] += float(r["sse"]) - float(ref["sse"])
            yield [
                size,
                mode,
                mask,
                np.sqrt(total("sse") / total("hidden")),
                total("switches"),
                total("links"),
                total("hidden"),
                base,
                sum(v < 0 for v in delta.values()),
                total("trees") / len(selected),
                total("extra_mutations") / len(selected),
                total("departures") / len(selected),
                total("mean_active") / len(selected),
                total("matched_clades") / total("true_clades"),
                total("matched_clades") / total("inferred_clades"),
            ]


if __name__ == "__main__":
    rows = list(
        aggregate(
            128,
            [
                "base",
                "controls",
                "resolved",
                "diagnostics",
                "refined",
                "oracle",
                "combined",
            ],
        )
    )
    rows.extend(aggregate(2048, ["large", "large-controls"]))
    save(
        "breakpoint-summary.csv",
        "donors mode mask rmse switches links hidden reference wins trees extra_mutations departures mean_active recall precision",
        rows,
    )
