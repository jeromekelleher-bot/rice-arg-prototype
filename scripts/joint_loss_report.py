"""Paired panel intervals and phase discordance on the same simulated links."""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import tskit

from joint_loss import age_groups, cache
from joint_loss_strata import diagnose

out = Path("diploid/results/joint")
fields = "seed donors mode mask nodes trees mutations hidden sse rare_sse links switches brier".split()


def save(name, header, rows):
    with (out / f"loss-{name}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def read():
    records = {}
    for name in [
        "main",
        "large",
        "even",
        "transfer",
        "check",
        "long",
        "phase",
        "unaries",
        "mechanism",
        "identity",
        "project",
        "rotations",
    ]:
        with (cache / f"{name}.csv").open() as f:
            for r in csv.DictReader(f, fieldnames=fields):
                key = int(r["seed"]), r["mask"], r["mode"]
                assert key not in records
                records[key] = r
    return records


def design(seed):
    if seed >= 801:
        return "long-growth"
    if seed >= 701:
        return "short-growth" if seed <= 706 else "short-constant"
    if seed < 300:
        return "transfer"
    if seed < 500:
        return "large"
    return "growth" if seed % 100 <= 12 else "constant"


def summaries(records):
    groups = defaultdict(list)
    for seed, mask, mode in records:
        n = int(records[seed, mask, mode]["donors"])
        for group in [design(seed), "pooled"] if n < 2048 else [design(seed)]:
            groups[n, group, mask, mode].append(seed)
    for (n, group, mask, mode), seeds in sorted(groups.items()):
        seeds = sorted(seeds)
        base = "map" if n == 2048 else "true"
        if mode in ["raw", "extend-map", "split-map", "tip-map", "clone-map"]:
            base = "map"
        if mode == "common-map":
            base = "common-true"
        if mode in ["bottom", "top"]:
            base = "keep-donor"

        def values(label):
            cols = ["hidden", "sse", "rare_sse", "links", "switches", "brier"]
            return np.array(
                [[float(records[i, mask, label][c]) for c in cols] for i in seeds]
            )

        treatment = values(mode)
        ref = values(base)
        np.testing.assert_array_equal(treatment[:, [0, 3]], ref[:, [0, 3]])
        h, s, _rare, links, w, b = treatment.sum(axis=0)
        delta = treatment - ref
        rng = np.random.default_rng(814)
        # Resample whole panels within demography. Both arms share the draw.
        draws = []
        for d in sorted(set(map(design, seeds))):
            ix = [i for i, x in enumerate(seeds) if design(x) == d]
            draws.append(rng.choice(ix, (10000, len(ix))))
        idx = np.hstack(draws)
        ratio = np.sqrt(treatment[idx, 1].sum(axis=1) / ref[idx, 1].sum(axis=1))
        phase = delta[idx, 4].sum(axis=1) / treatment[idx, 3].sum(axis=1)
        yield [
            n,
            group,
            mask,
            mode,
            base,
            len(seeds),
            int(h),
            np.sqrt(s / h),
            np.sqrt(s / ref[:, 1].sum()) - 1,
            *np.quantile(ratio - 1, [0.025, 0.975]),
            sum(delta[:, 1] < 0),
            delta[:, 1].sum(),
            delta[:, 2].sum(),
            int(links),
            int(w),
            b / links,
            delta[:, 4].sum() / links,
            *np.quantile(phase, [0.025, 0.975]),
        ]


def clade_rows():
    for seed in [*range(501, 525, 2), *range(601, 625)]:
        ref = tskit.load(cache / f"{seed}-true.trees")
        counts = np.load(cache / f"{seed}-counts.npy")
        for label, row in zip(["ancient", "recent"], counts, strict=True):
            yield [
                seed,
                ref.num_samples,
                design(seed),
                age_groups(ref),
                label,
                row.sum(),
                row[1],
                row[1] / row.sum(),
            ]


def validate(records):
    """Require each prespecified panel and mask exactly once per intervention."""
    common = "true map raw"
    main = (
        common
        + " recent ancient random pars unary keep-donor keep-target keep-young keep-old split-recent split-ancient split-map silent extend-true extend-map tip-map clone-map"
    )
    subset = "bottom top tip-true common-true common-map rotate-recent rotate-ancient"
    phase = (
        common
        + " recent ancient keep-donor extend-map split-recent split-ancient common-true common-map"
    )
    expected = set()
    for seeds, n, modes in [
        (range(201, 207), 2048, "map tip-map half"),
        (range(401, 405), 20000, common),
        (range(501, 525), 512, main),
        (range(501, 525, 2), 512, subset),
        (range(601, 625), 128, phase),
        (range(701, 713), 2048, "true map tip-map clone-map half"),
        (range(801, 805), 2048, "map tip-map half true true-half"),
    ]:
        for i in seeds:
            for mask in ["thin"] if n == 128 else ["dense", "sparse"]:
                for mode in modes.split():
                    key = (i, mask, mode)
                    assert int(records[key]["donors"]) == n
                    expected.add(key)
    assert records.keys() == expected


def singleton_rows(records):
    for (seed, mask, mode), r in sorted(records.items()):
        if seed < 701:
            continue
        source = {"half": "map", "true-half": "true"}.get(mode, mode)
        original = records[seed, mask, source]
        other = float(original["sse"]) - float(
            np.load(cache / f"{seed}-{source}-{mask}-single.npy")
        )
        yield [seed, design(seed), mask, mode, float(r["sse"]) - other, other]


if __name__ == "__main__":
    records = read()
    validate(records)
    save("panels", " ".join(fields), (records[k].values() for k in sorted(records)))
    save(
        "summary",
        "donors design mask mode reference panels hidden rmse relative_change lo hi wins delta_sse delta_rare_sse links switches brier_rate delta_switch_rate switch_lo switch_hi",
        summaries(records),
    )
    save(
        "singleton",
        "seed design mask mode singleton_sse other_sse",
        singleton_rows(records),
    )
    diagnose(records, save)
    save(
        "clades",
        "seed donors design cutoff age total_span matched_span recall",
        clade_rows(),
    )
