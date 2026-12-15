"""Prespecified two-interval development screen."""

import numpy as np
from lineage_rice import Model, distal, levels, load, pilot, run, score, write

uniform = [
    Model(0, g, 0, mu) for g in [0.1, 0.3, 1, 2, 3, 5, 10] for mu in [0.04, 0.08, 0.12]
]


def grid(caps):
    return [
        Model(k, g, l) for k in caps for g in [0.1, 0.3, 1] for l in [1, 3, 10, 0.3]
    ]


def evaluate(panels, models, limit, name):
    rows = []
    for data in panels:
        run(data, models, limit)
    for m in models:
        a, b = [score(data, m, limit) for data in panels]
        combined = (a + b) / 2
        rows.append(
            {
                "model": m.label,
                "pilot": np.sqrt(a[:10].mean()),
                "distal": np.sqrt(b[:10].mean()),
                "train": np.sqrt(combined[:10].mean()),
                "remaining": np.sqrt(combined[10:].mean()) if limit > 10 else "",
                "pilot_remaining": np.sqrt(a[10:].mean()) if limit > 10 else "",
                "distal_remaining": np.sqrt(b[10:].mean()) if limit > 10 else "",
            }
        )
    write(name, rows)
    return sorted(models, key=lambda m: rows[models.index(m)]["train"])


if __name__ == "__main__":
    panels = [load(a) for a in [pilot, distal]]
    rank = evaluate(panels, uniform + grid(levels), 10, "screen")
    candidates = [m for m in rank if m.l][:3]
    control = next(m for m in rank if not m.l)
    refine = [
        Model(m.cap, m.g, m.l, mu) for m in candidates for mu in [0.04, 0.08, 0.12]
    ]
    best = evaluate(panels, refine, 10, "refine")[0]
    print("selected", best, control, flush=True)
    tests = [
        best,
        Model(best.cap, best.g, best.l, best.mu, True),
        control,
        Model(0, 1, 0),
    ]
    evaluate(panels, list(dict.fromkeys(tests)), 50, "validation")
