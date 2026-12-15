"""Diagnose held-out errors using the simulated target branches after prediction."""

import dataclasses
import numpy as np
import tskit

from joint_loss import cache
from joint_projection import masks


@dataclasses.dataclass
class Attachments:
    # First ancestor meeting donor material, and whether its donor clade
    # is a singleton, an internal clade in the match, or missing in the match.
    nodes: np.ndarray
    category: np.ndarray


def attachments(full, inferred, positions):
    n = inferred.num_samples
    donors = full.samples()[-n:]
    count = full.num_samples - n
    nodes = np.empty((len(positions), count), dtype=np.int32)
    cat = np.zeros_like(nodes)
    called = inferred.first()
    previous = -1
    tree = full.first(tracked_samples=donors)
    for j, x in enumerate(positions):
        tree.seek(x)
        called.seek(x)
        if called.index != previous:
            recovered = set(masks(called).values())
            previous = called.index
        for u in range(count):
            a = u
            while tree.num_tracked_samples(a) == 0:
                a = tree.parent(a)
            nodes[j, u] = a
            if tree.num_tracked_samples(a) > 1:
                group = sum(
                    1 << (int(v) - count) for v in tree.samples(a) if v >= count
                )
                cat[j, u] = 1 if group in recovered else 2
    shape = (len(positions), count // 2, 2)
    return Attachments(nodes.reshape(shape), cat.reshape(shape))


def phase_groups(target, typed, nodes, pos):
    same = []
    changes = []
    gaps = []
    for i, pair in enumerate(target):
        het = typed & (pair.sum(axis=0) == 1)
        same.extend(np.diff(pair[0, het]) == 0)
        changes.extend(np.any(np.diff(nodes[het, i], axis=0) != 0, axis=1))
        gaps.extend(np.diff(pos[het]))
    return np.array(same), np.array(changes), np.digitize(gaps, [10000, 30000, 60000])


def phase_rows(seed, records, mask, truth, changed, bins):
    def get(label):
        prefix = f"{seed}-{label}"
        if mask != "thin":
            prefix += f"-{mask}"
        return np.load(cache / f"{prefix}-phase.npy")

    baseline = (get("true") >= 0.5) != truth
    for i, m, mode in sorted(records):
        if i != seed or m != mask or (mask != "thin" and mode not in ("true", "map")):
            continue
        p = get(mode)
        wrong = (p >= 0.5) != truth
        assert wrong.sum() == int(records[i, mask, mode]["switches"])
        assert len(wrong) == int(records[i, mask, mode]["links"])
        for state in [0, 1]:
            for gap in range(4):
                sel = (changed == state) & (bins == gap)
                yield [
                    seed,
                    mask,
                    mode,
                    state,
                    gap,
                    sel.sum(),
                    np.sum(sel & wrong),
                    np.sum(sel & wrong & ~baseline),
                    np.sum(sel & ~wrong & baseline),
                    np.sum((p[sel] - truth[sel]) ** 2),
                ]


def diagnose(records, save):
    phase = []
    dosage = []
    for seed in [*range(501, 525), *range(601, 625)]:
        ref = tskit.load(cache / f"{seed}-true.trees")
        full = tskit.load(cache / f"{seed}-full.trees")
        inferred = tskit.load(cache / f"{seed}-map.trees")
        target = np.load(cache / f"{seed}.npy")
        ac = ref.genotype_matrix().sum(axis=1)
        common = np.minimum(ac, ref.num_samples - ac) >= 0.05 * ref.num_samples
        a = attachments(full, inferred, ref.sites_position)
        category = a.category.max(axis=2).T
        for mask, stride in (
            [("thin", 20)] if seed >= 600 else [("dense", 4), ("sparse", 12)]
        ):
            typed = np.zeros(len(ac), bool)
            typed[np.flatnonzero(common)[::stride]] = True
            phase.extend(
                phase_rows(
                    seed,
                    records,
                    mask,
                    *phase_groups(target, typed, a.nodes, ref.sites_position),
                )
            )
            if seed >= 600:
                continue
            losses = []
            for mode in ["true", "map"]:
                loss = np.load(cache / f"{seed}-{mode}-{mask}-loss.npy")
                np.testing.assert_allclose(
                    loss.sum(), float(records[seed, mask, mode]["sse"])
                )
                losses.append(loss)
            for k, label in enumerate(["single", "recovered", "missing"]):
                for freq in [0, 1]:
                    selected = (category == k) & ~typed & (common == freq)
                    dosage.append(
                        [
                            seed,
                            mask,
                            label,
                            freq,
                            selected.sum(),
                            *[loss[selected].sum() for loss in losses],
                        ]
                    )
    save("phase", "seed mask mode changed gap_bin links errors new fixed brier", phase)
    save("dosage", "seed mask attachment common hidden true_sse map_sse", dosage)
