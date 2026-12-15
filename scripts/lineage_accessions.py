"""Check whether aggregate changes are concentrated in a few accessions."""

import csv

import numpy as np
from lineage_controls import selected
from lineage_rice import load, results, score, write
from weights_inputs import arms


def compare(subset):
    with (results.parent / "weights/accessions.csv").open() as f:
        baseline = list(csv.DictReader(f))
    loss = {}
    counts = {}
    for arm in subset:
        data = load(arm)
        loss[arm] = score(data, selected(), 50)
        counts[arm] = (~data.panel.typed).sum()
        del data
    if subset == arms:
        for name, group in [("transfer", arms[1:]), ("all", arms)]:
            counts[name] = sum(counts[a] for a in group)
            loss[name] = sum(loss[a] * counts[a] for a in group) / counts[name]
    rows = []
    summary = []
    for arm, e in loss.items():
        ref = [row for row in baseline if row["arm"] == arm]
        assert [int(r["index"]) for r in ref] == list(range(50))
        b = np.square([float(r["beagle"]) for r in ref])
        delta = np.sqrt(e) - np.sqrt(b)
        loo = np.sqrt((e.sum() - e) / 49) - np.sqrt((b.sum() - b) / 49)
        for i in range(len(b)):
            rows.append(
                {
                    "arm": arm,
                    "index": i,
                    "two_scale": np.sqrt(e[i]),
                    "beagle": np.sqrt(b[i]),
                    "difference": delta[i],
                    "difference_excluding_accession": loo[i],
                }
            )
        summary.append(
            {
                "arm": arm,
                "median_difference": np.median(delta),
                "wins": int((delta < 0).sum()),
                "pooled_difference": np.sqrt(e.mean()) - np.sqrt(b.mean()),
                "exclude_one_min": loo.min(),
                "exclude_one_max": loo.max(),
            }
        )
    return rows, summary


if __name__ == "__main__":
    accessions, influence = compare(arms)
    write("accessions", accessions)
    write("influence", influence)
