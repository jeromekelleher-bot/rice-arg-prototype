"""Score cached unphased Beagle calls on the exact hidden and typed sets."""

import csv
import gzip
import json
from pathlib import Path
import numpy as np
from an_data import base
from weights_run import inputs, pilot
from joint_report import save


def stock(name, targets):
    arm = {"distal": "chr2-left-t24", "pilot": pilot}.get(name, name)
    a = inputs(arm)[0]
    folder = base / "tuning/beagle"
    if name != "pilot":
        folder = folder / arm
    path = folder / "unphased-nam-1-3000000-0.08-1600-0.0005-73.vcf.gz"
    start = len(a["pos"]) - 100000 if name == "distal" else 0
    names = json.loads((base / "panel.json").read_text())["masked"]
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                assert line.split()[9:] == names
                break
        phase = []
        dose = []
        for j, line in enumerate(f):
            if j < start:
                continue
            fields = line.split("\t", 10 + max(targets))
            assert int(fields[1]) == a["pos"][j] and fields[8] == "GT:DS"
            phase.append([int(fields[9 + t][0]) for t in targets])
            dose.append([float(fields[9 + t].split(":")[1]) for t in targets])
    assert j + 1 == len(a["pos"])
    for t, doses, phases in zip(
        targets, np.array(dose).T, np.array(phase).T, strict=True
    ):
        lengths = [len(doses)] if name == "chr3-right-t30" else [10000]
        if t in (3, 5) and name != "chr3-right-t30":
            lengths.append(len(doses))
            if name == "distal":
                lengths.append(2000)
        for length in lengths:
            window = slice(start, start + length)
            typed = a["typed"][window]
            p = doses[:length]
            h = phases[:length]
            truth = a["truth"][t, window]
            np.testing.assert_allclose(p[typed], truth[typed], atol=0.001)
            het = typed & (truth == 1)
            same = np.diff(a["queries"][t, 0, window][het]) == 0
            err = np.sqrt(np.mean((truth[~typed] - p[~typed]) ** 2))
            yield [
                name,
                len(truth),
                0,
                "beagle",
                t,
                (~typed).sum(),
                err,
                len(same),
                np.count_nonzero(same != (np.diff(h[het]) == 0)),
                "",
                "",
                "",
            ]


if __name__ == "__main__":
    rows = []
    for name, ids in [
        ("pilot", range(8)),
        ("distal", range(8)),
        ("chr3-right-t30", [3]),
    ]:
        rows.extend(stock(name, ids))
    for file in sorted(Path("work/joint").glob("rice-*.csv")):
        with file.open() as f:
            rows.extend(csv.reader(f))
    save(
        "rice.csv",
        "panel sites rank method target hidden rmse links switches solve_s elapsed_s peak_mib",
        rows,
    )
