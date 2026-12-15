"""Summarise complete simulation designs with paired replicate uncertainty."""

import csv
import itertools
from pathlib import Path

import numpy as np
from an_pairs import base, designs, models

out = Path("results/allnodes")


def read(design, tag="fixed"):
    groups = {}
    for i in range(10, 40):
        path = base / design / str(i) / f"{tag}.csv"
        if not path.exists():
            return {}
        with path.open() as file:
            for d, rep, source, typed, model, samples, *metrics in csv.reader(file):
                assert d == design and int(rep) == i
                key = (source, int(typed), model, int(samples))
                groups.setdefault(key, []).append(list(map(float, metrics)))
    assert len(groups) == len(models) * 8
    assert all(len(v) == 30 for v in groups.values())
    return {k: np.array(v) for k, v in groups.items()}


def estimate(x, boot):
    counts, sse, hap_sse, time = x.T
    point = np.sqrt(sse.sum() / counts.sum())
    draws = np.sqrt(sse[boot].sum(axis=1) / counts[boot].sum(axis=1))
    return point, draws, np.sqrt(hap_sse.sum() / (counts.sum() * 2)), time.mean()


def report(design, groups, tag="fixed"):
    boot = np.random.default_rng(42).integers(30, size=(10000, 30))
    scores = {key: estimate(v, boot) for key, v in groups.items()}
    with (out / f"{tag}-{design}.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "markers",
                "model",
                "contrast",
                "numerator_rmse",
                "denominator_rmse",
                "ratio",
                "lower95",
                "upper95",
                "numerator_hap_rmse",
                "denominator_hap_rmse",
                "numerator_tmrca",
                "denominator_tmrca",
            ]
        )
        for typed, model in itertools.product((25, 100), models):

            def compare(label, num, den, typed=typed, model=model):
                x, a, h, t = scores[num]
                y, b, k, u = scores[den]
                ci = np.quantile(a / b, [0.025, 0.975])
                w.writerow(
                    [
                        typed,
                        model,
                        label,
                        *(f"{v:.8f}" for v in (x, y, x / y, *ci, h, k, t, u)),
                    ]
                )

            for s in (0, 1):
                compare(
                    "inferred_over_true_" + ("samples" if s else "all"),
                    ("inferred", typed, model, s),
                    ("true", typed, model, s),
                )
            for source in ("true", "inferred"):
                if model != "global":
                    for s in (0, 1):
                        compare(
                            "local_over_global_"
                            + source
                            + ("_samples" if s else "_all"),
                            (source, typed, model, s),
                            (source, typed, "global", s),
                        )
                compare(
                    "all_over_samples_" + source,
                    (source, typed, model, 0),
                    (source, typed, model, 1),
                )


if __name__ == "__main__":
    for design in designs:
        if groups := read(design):
            report(design, groups)
