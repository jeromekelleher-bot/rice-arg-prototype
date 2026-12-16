"""One conserving HMM per arm and unphased target on locally selected subtrees."""

import sys
import resource
import time
import csv
import numpy as np
import tsls
import tskit
from inheritance_panel import arms, root, base, weights


def states(values):
    return dict(
        ancestral_state=(values + 48).astype("i1"),
        ancestral_state_offset=np.arange(len(values) + 1, dtype="u8"),
    )


def subtree(folder, target, times, ancestral, typed):
    left, right, parent, child = (
        np.fromfile(folder / f"{target}.edges", dtype="i4").reshape(-1, 4).T
    )
    site, node, derived = (
        np.fromfile(folder / f"{target}.mut", dtype="i4").reshape(-1, 3).T
    )
    # Invariant hidden sites with no intervening boundary can be integrated
    # out exactly in the conserving model. Retain both sides of each change.
    keep = typed.copy()
    keep[site] = True
    keep[left] = True
    keep[right - 1] = True
    j = np.flatnonzero(keep)
    idx = np.cumsum(keep, dtype="i4") - 1
    used = np.zeros(len(times), bool)
    used[parent] = True
    used[child] = True
    ids = np.flatnonzero(used)
    key = np.cumsum(used, dtype="i4") - 1
    assert used[node].all()
    tables = tskit.TableCollection(len(typed))
    tables.nodes.set_columns(flags=(times[ids] == 0).astype("u4"), time=times[ids])
    tables.edges.set_columns(
        left=left.astype(float),
        right=right.astype(float),
        parent=key[parent],
        child=key[child],
    )
    tables.sites.set_columns(position=j.astype(float), **states(ancestral[j]))
    tables.mutations.set_columns(
        site=idx[site],
        node=key[node],
        derived_state=(derived + 48).astype("i1"),
        derived_state_offset=np.arange(len(site) + 1, dtype="u8"),
    )
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence(), j, ids


def compare(arm, targets, directory=root):
    folder = directory / arm
    src = np.load(weights / (arm + ".npz"))
    typed = src["typed"]
    pos = src["pos"]
    truth = src["truth"]
    observed = src["queries"][:, :, typed]
    raw = np.load(folder / "tree.npz")
    ancestral = raw["ancestral"]
    times = raw["times"]
    info = np.load(weights / arm / "index.npz")
    minor = np.diff(info["offsets"])
    singleton = minor == 1
    bp, g = np.loadtxt(
        base / "tuning/beagle" / arm / "nam-1.hapmap", skiprows=1, usecols=(1, 3)
    ).T
    hazard = np.interp(pos, bp, g) * (0.04 * 3e6 / 37870) * 3
    beagle = np.load(root / arm / "beagle-dosage.npy", mmap_mode="r")
    phase = np.load(root / arm / "beagle-phase.npy")
    for t in targets:
        start = time.monotonic()
        ts, j, ids = subtree(folder, t, times, ancestral, typed)
        alg = tsls.Diploid(tsls.Index(ts), model="conserving")
        # Work in the original REF/ALT encoding. The default tskit index
        # assigns allele 0 to the ancestral state, which may be ALT.
        flip = ancestral[j].astype(bool)
        rho = -np.expm1(-np.diff(hazard[j], prepend=hazard[j[0]]))
        y = truth[t]
        het = observed[t].sum(axis=0) == 1
        same = np.diff(observed[t, 0, het]) == 0
        calls = np.full(len(j), -1, dtype="i1")
        calls[typed[j]] = observed[t].sum(axis=0)
        assert np.array_equal(calls[typed[j]], y[typed])
        calls[flip & typed[j]] = 2 - calls[flip & typed[j]]
        flip_link = np.diff(ancestral[typed][het]) != 0
        rows = []

        def record(model, dose, pred, elapsed):
            loss = np.square(dose.astype(float) - y)
            loss[typed] = 0
            rows.append(
                [
                    arm,
                    t,
                    model,
                    len(y),
                    len(j),
                    ts.num_edges,
                    int((~typed).sum()),
                    loss.sum(),
                    loss[singleton].sum(),
                    len(same),
                    np.sum(pred != same),
                    elapsed,
                    time.monotonic() - start,
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                ]
            )

        record("beagle", beagle[t], np.diff(phase[t, het]) == 0, 0.0)
        print(arm, t, len(j), ts.num_edges, flush=True)
        for label, prob in [
            ("copy", None),
            ("singleton", np.where(singleton[j], 0.5, 1.0)),
            ("terminal", 0.5),
        ]:
            tic = time.monotonic()
            p = alg.run(calls, rho, 0.04, rank=4, terminal_inheritance=prob)
            d = p.dosage
            d[flip] = 2 - d[flip]
            dose = 2.0 * ancestral
            dose[j] = d
            pred = np.where(flip_link, 1 - p.same_phase, p.same_phase) >= 0.5
            record(label, dose, pred, time.monotonic() - tic)
            print(rows[-1], flush=True)
        with (folder / f"{t}.csv").open("w") as f:
            csv.writer(f, lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    compare(arms[int(sys.argv[1])], range(*map(int, sys.argv[2:])))
