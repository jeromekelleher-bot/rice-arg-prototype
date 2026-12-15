"""Estimate terminal sharing from donors, then assess prediction and ancestry separately."""

import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
import tskit
from joint_terminal import cache, out

results = Path("diploid/results/joint")


def scale(ac, n):
    """Leave-one-out sharing rate relative to copying a random retained haplotype."""
    f1 = np.sum(ac == 1)
    f2 = np.sum(ac == 2)
    if f1 == 0:
        return 1.0
    return min(1.0, (n - 1) * 2 * f2 / ((n - 1) * f1 + 2 * f2))


def cohort(seed):
    if seed >= 901:
        return "new-growth" if seed <= 904 else "new-constant"
    if seed >= 801:
        return "long-growth"
    return "short-growth" if seed <= 706 else "short-constant"


def calibration(prediction, truth, selected):
    q = prediction[selected]
    y = truth[selected]
    return [len(y), q.sum(), y.sum(), np.sum((q - y) ** 2), q @ q, q @ y]


def evaluate(seed, scores, audit, groups):
    ts = tskit.load(cache / f"{seed}-map.trees")
    ac = ts.genotype_matrix().sum(axis=1)
    n = ts.num_samples
    common = np.flatnonzero(np.minimum(ac, n - ac) >= 0.05 * n)
    sites = np.flatnonzero(ac == 1)
    factor = scale(ac, n)
    targets = np.load(cache / f"{seed}.npy")
    y = targets.sum(axis=1)
    single = y[:, sites]
    data = np.load(out / f"{seed}-audit.npz")
    np.testing.assert_array_equal(sites, data["sites"])
    attached = data["times"] < data["length"]
    # With one mutation, conditional on the branch and its attachment, the
    # mutation is uniform in time. This uses full target ancestry for diagnosis.
    expected = np.maximum(0, 1 - data["times"] / data["length"])
    good = data["unique"]
    age = data["age"] / data["length"]

    def pair(values):
        return values.reshape(len(y), 2, -1).sum(axis=1)

    h = pair(attached)
    u = pair(expected)

    def loss(q):
        return np.sum((q[:, good] - single[:, good]) ** 2)

    audit.append(
        [
            seed,
            cohort(seed),
            len(sites),
            np.sum(ac == 2),
            factor,
            data["map"].sum(),
            data["true"].sum(),
            good.sum(),
            h[:, good].sum(),
            single[:, good].sum(),
            u[:, good].sum(),
            loss(h),
            loss(h / 2),
            loss(u),
        ]
    )
    for mask, stride in [("dense", 4), ("sparse", 12)]:
        typed = np.zeros(len(ac), bool)
        typed[common[::stride]] = True
        truth = np.concatenate(
            [
                np.diff(t[0, typed & (z == 1)]) == 0
                for t, z in zip(targets, y, strict=True)
            ]
        )
        models = (
            ["map", "true", "terminal"]
            if seed >= 901
            else ["map", "true", "terminal", "omit"]
        )
        for model in models:
            with np.load(out / f"{seed}-{model}-{mask}.npz") as f:
                p = f["dosage"]
                phase = f["phase"]
            assert phase.shape == truth.shape
            q = p[:, sites]
            if model == "map":
                baseline = p
                base_phase = phase
            if model == "terminal":
                # Changing emissions only on hidden sites cannot move phase
                # or change other predicted dosages.
                np.testing.assert_allclose(phase, base_phase, atol=1e-10)
                np.testing.assert_allclose(
                    p[:, ac != 1], baseline[:, ac != 1], atol=1e-10
                )
            other = np.sum((p - y)[:, (~typed) & (ac != 1)] ** 2)
            for method, mult in [("copy", 1.0), ("half", 0.5), ("spectrum", factor)]:
                if method == "half" and model in ("omit", "terminal"):
                    continue
                sse = np.sum((q * mult - single) ** 2)
                scores.append(
                    [
                        seed,
                        cohort(seed),
                        mask,
                        model,
                        method,
                        len(y) * (~typed).sum(),
                        other,
                        sse,
                        len(truth),
                        np.sum((phase >= 0.5) != truth),
                        np.sum((phase - truth) ** 2),
                    ]
                )
            for name, sel in [
                ("off-branch", h == 0),
                ("joined-without-allele", (h > 0) & (single == 0)),
                ("inherited", single > 0),
                ("nonterminal", np.broadcast_to(~data["map"], q.shape)),
                ("high", q >= 0.5),
                ("low", q < 0.5),
            ]:
                groups.append(
                    [
                        seed,
                        cohort(seed),
                        mask,
                        model,
                        name,
                        *calibration(q, single, sel & good),
                    ]
                )
            groups.append(
                [
                    seed,
                    cohort(seed),
                    mask,
                    model,
                    "age-fraction",
                    *calibration(q * age, single, np.broadcast_to(good, q.shape)),
                ]
            )


def aggregate(scores):
    by = defaultdict(list)
    for seed, design, mask, model, method, *values in scores:
        by[design, mask, model, method].append(values)
    for key, rows in sorted(by.items()):
        design, mask, model, method = key
        ref = by[design, mask, model if method != "copy" else "map", "copy"]
        rows = np.array(rows)
        ref = np.array(ref)
        np.testing.assert_array_equal(rows[:, [0, 3]], ref[:, [0, 3]])
        h, other, s, links, sw, brier = rows.sum(axis=0)
        e = rows[:, 1:3].sum(axis=1)
        baseline = ref[:, 1:3].sum(axis=1)
        yield [
            *key,
            len(e),
            int(h),
            np.sqrt(e.sum() / h),
            np.sqrt(e.sum() / baseline.sum()) - 1,
            int((e < baseline).sum()),
            s,
            other,
            int(links),
            int(sw),
            brier / links,
        ]


def save(name, header, rows):
    with (results / f"terminal-{name}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    scores = []
    audit = []
    groups = []
    for seed in [*range(701, 713), *range(801, 805), *range(901, 909)]:
        evaluate(seed, scores, audit, groups)
    save(
        "audit",
        "seed cohort singletons doubletons scale tip_inferred tip_true single_event attached inherited expected full_copy_sse half_sse time_sse",
        audit,
    )
    save(
        "groups",
        "seed cohort mask model group count predicted observed sse sum_q2 sum_qy",
        groups,
    )
    save(
        "panels",
        "seed cohort mask model method hidden other_sse singleton_sse links switches brier",
        scores,
    )
    save(
        "summary",
        "cohort mask model method panels hidden rmse relative_change wins singleton_sse other_sse links switches brier_rate",
        aggregate(scores),
    )
