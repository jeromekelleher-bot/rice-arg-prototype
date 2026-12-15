"""Descriptive error contrasts classified using the unmodified matched ARG."""

import csv
from itertools import product

import known
import numpy as np
import tskit
from joint_beagle import out
from joint_breakpoint_scores import cache


def rows(seed):
    a = known.simulate(128, seed, "growth-dense")
    ts = tskit.load(cache / f"{seed}-map.trees")
    pos = ts.sites_position
    hit = np.isin(pos, ts.breakpoints(as_array=True)[1:-1])
    counts = a.donors.sum(axis=1)
    mac = np.minimum(counts, 128 - counts)
    bins = np.digitize(mac, [2, 7, 26])
    pars = tskit.load(cache / f"{seed}-pars.trees")
    multiple = np.bincount(pars.mutations_site, minlength=len(pos)) > 1
    truth = a.targets.sum(axis=1)
    for mask, stride in [("sparse", 3), ("dense", 1)]:
        hidden = np.ones(len(pos), dtype=bool)
        hidden[np.flatnonzero(a.typed)[::stride]] = False
        loss = []
        for mode in ["true", "map", "map-shared", "pars", "root"]:
            predictions = np.load(cache / f"{seed}-{mode}-{mask}.npy")
            loss.append(np.sum((truth - predictions) ** 2, axis=0))
        for band, changed, repeated in product(range(4), range(2), range(2)):
            selected = (
                hidden & (bins == band) & (hit == changed) & (multiple == repeated)
            )
            yield [
                seed,
                mask,
                ["1", "2-6", "7-25", "26-64"][band],
                changed,
                repeated,
                8 * selected.sum(),
                *[np.sum(e[selected]) for e in loss],
            ]


if __name__ == "__main__":
    with (out / "breakpoint-strata.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "seed mask mac switch_site multiple hidden true map shared pars root".split()
        )
        for seed in range(201, 207):
            writer.writerows(rows(seed))
