"""Audit full-arm donor IDs, edge coordinates and matched Beagle caches."""

import csv
import json
import tempfile
from pathlib import Path
import kastore
import numpy as np
from inheritance_panel import arms, root, base, weights
import inheritance_beagle


def check(arm):
    folder = base / arm
    src = np.load(weights / (arm + ".npz"))
    pos = src["pos"]
    with (folder / "samples.tsv").open() as stream:
        samples = list(csv.DictReader(stream, delimiter="\t"))
    masked = json.loads((base / "panel.json").read_text())["masked"]
    assert len(samples) == 37870
    assert not set(masked).intersection(row["sample_id"] for row in samples)
    with kastore.load(folder / "result.trees") as store:
        np.testing.assert_array_equal(pos, store["sites/position"])
        np.testing.assert_array_equal(
            [int(row["node"]) for row in samples],
            np.flatnonzero(store["nodes/flags"] & 1),
        )
        changes = []
        for side in ["left", "right"]:
            points = np.unique(store["edges/" + side])
            changes.append(points[(points > pos[0]) & (points <= pos[-1])])
        bp = np.union1d(*changes)
        offsite = np.setdiff1d(bp, pos)
    x, g = np.loadtxt(
        base / "tuning/beagle" / arm / "nam-1.hapmap", skiprows=1, usecols=(1, 3)
    ).T
    assert (
        x[0] <= pos[0] <= pos[-1] <= x[-1]
        and np.all(np.diff(x) > 0)
        and np.all(np.diff(g) >= 0)
    )
    with tempfile.TemporaryDirectory() as tmp:
        inheritance_beagle.root = Path(tmp)
        inheritance_beagle.cache(arm)
        for name in ["beagle-phase.npy", "beagle-dosage.npy"]:
            np.testing.assert_array_equal(
                np.load(Path(tmp) / arm / name, mmap_mode="r"),
                np.load(root / arm / name, mmap_mode="r"),
            )
    print(
        arm,
        len(samples),
        len(masked),
        len(pos),
        len(bp),
        len(offsite),
        np.ptp(np.interp(pos, x, g)),
        flush=True,
    )


if __name__ == "__main__":
    for arm in arms:
        check(arm)
