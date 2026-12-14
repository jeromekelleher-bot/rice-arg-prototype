"""Paired tie-policy summaries. Each mask uses the same diploids."""

import json
from pathlib import Path

import numpy as np
from lineage_rice import write as write_lineage
from path_groups import results, write
from path_summary import column, comparison, read


def summarize():
    rows = []
    contrasts = []
    for stem in ("probe", "central", "residual", "validate"):
        for path in sorted(results.glob(stem + "-*.csv")):
            raw = read(path.stem)
            baseline = [row for row in raw if row["policy"] == "stock"]
            for method in dict.fromkeys(row["policy"] for row in raw):
                data = [row for row in raw if row["policy"] == method]
                assert [int(r["hap"]) for r in data] == list(range(100))
                np.testing.assert_allclose(
                    column(data, "score"), column(baseline, "score"), atol=1e-8, rtol=0
                )
                rows.append(
                    {
                        "experiment": path.stem,
                        "policy": method,
                        **{
                            k: int(column(data, k).sum())
                            for k in ("errors", "fn", "fp", "switches", "observed")
                        },
                        "age": np.mean(column(data, "age")),
                        "median_cpu_s": np.median(column(data, "cpu")),
                        **comparison(
                            column(data, "errors"), column(baseline, "errors")
                        ),
                    }
                )
            if stem == "validate":
                for reference in ("stock", "random"):
                    medoid = [r for r in raw if r["policy"] == "medoid"]
                    other = [r for r in raw if r["policy"] == reference]
                    contrasts.append(
                        {
                            "experiment": path.stem,
                            "reference": reference,
                            **comparison(
                                column(medoid, "errors"), column(other, "errors")
                            ),
                        }
                    )
    write("medoid_comparisons", contrasts)
    write("tie_summary", rows)


if __name__ == "__main__":
    summarize()
    write_lineage(
        "native",
        [
            json.loads(p.read_text())
            for p in sorted(Path("work/native").glob("*/metrics.json"))
        ],
    )
