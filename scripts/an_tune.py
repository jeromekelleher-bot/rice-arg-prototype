"""Successive upstream screens with selection confined to ten diploids."""

import itertools
import json

import numpy as np
from an_data import cache, dev
from an_native import run


def scores(tag, group):
    loss = {}
    for name in dev:
        for path in (cache / tag / name).glob("*.json"):
            d = json.loads(path.read_text())
            m = tuple(d["model"])
            if m[: len(group)] == group:
                loss.setdefault(m, []).append(np.mean(d["mse"]))
    return sorted(
        (float(np.sqrt(np.mean(v))), m) for m, v in loss.items() if len(v) == 2
    )


def run_both(tag, settings, size, n):
    print(tag, len(settings), flush=True)
    for name in dev:
        run(name, size, settings, n, 3, tag)


if __name__ == "__main__":
    groups = list(
        itertools.product(
            ["tree_nodes", "conserving", "all_nodes"], ["nam", "physical"]
        )
    )
    shortlist = set()
    for group in groups:
        top = scores("screen", group)
        print(group, top[:3], flush=True)
        for _, m in top[:2]:
            shortlist.add(m)
        for g, mu in [(1, 0.08), (3, 0.04), (0.1, 0.12), (10, 0.12), (0.3, 0.02)]:
            shortlist.add((*group, g, mu))
        _, _, g, mu = top[0][1]
        if g in (0.03, 30):
            shortlist.add((*group, g / 3 if g < 1 else g * 3, mu))
        if mu in (0.001, 0.2):
            shortlist.add((*group, g, 0.0003 if mu < 0.01 else 0.3))
    run_both("balanced", sorted(shortlist), 10000, 10)
    fine = set()
    for group in groups:
        _, _, g, mu = scores("balanced", group)[0][1]
        for rate, error in [
            (g, mu),
            (g / 2, mu),
            (g * 2, mu),
            (g, mu / 2),
            (g, min(0.4, mu * 1.5)),
        ]:
            fine.add((*group, rate, error))
    run_both("refine", sorted(fine), 10000, 10)
    candidates = set()
    for group in groups:
        candidates.add(scores("refine", group)[0][1])
    for group in [("tree_nodes", "nam"), ("conserving", "nam")]:
        for g, mu in [(1, 0.08), (3, 0.04), (0.3, 0.12)]:
            candidates.add((*group, g, mu))
    run_both("train", sorted(candidates), None, 10)
