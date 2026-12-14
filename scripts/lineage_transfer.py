"""Apply the development choice unchanged to complete rice arms."""

import argparse
import csv
import gc

import numpy as np
from lineage_controls import selected
from lineage_rice import load, prepare, results, root, run, score, write
from lineage_summary import costs, paired, parse
from weights_inputs import arms
from weights_metrics import dosage
from weights_metrics import score as score_arm


def uniform_model():
    with (results / "screen.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["model"].startswith("0-")]
    return parse(min(rows, key=lambda r: float(r["train"]))["model"])


def analyze(name, workers):
    m = selected()
    data = load(name)
    if not (data.path / f"{m.cap}.npy").exists():
        prepare(data, [m.cap])
    models = [m] if name.endswith("-rematch") else [m, uniform_model()]
    run(data, models, 50, workers)
    print(name, [np.sqrt(score(data, item, 50).mean()) for item in models], flush=True)


def predictions(arm, method, inv):
    if method in ("two_scale", "uniform"):
        model = selected() if method == "two_scale" else uniform_model()
        folder = root / arm / model.label
        return np.stack(
            [
                np.load(folder / f"{a}.npy") + np.load(folder / f"{b}.npy")
                for a, b in inv.reshape(-1, 2)
            ]
        )
    return dosage(arm, method, inv)


def report():
    methods = [
        "two_scale",
        "uniform",
        "calibrated",
        "baseline",
        "beagle",
        "ibs-pool110",
    ]
    errors = {}
    sites = {}
    rows = []
    blocks = []
    calibration = []
    runtime = []
    rematches = []
    for arm in arms:
        a, b, c, errors[arm], sites[arm] = score_arm(arm, methods, predictions)
        rows.extend(a)
        blocks.extend(b)
        calibration.extend(c)
        runtime.extend(costs(load(arm), [selected(), uniform_model()]))
        if arm in arms[1:3]:
            data = load(arm + "-rematch")
            runtime.extend(costs(data, [selected()]))
            rematches.append(
                dict(
                    arm=arm,
                    **paired(score(data, selected(), 50), errors[arm]["two_scale"]),
                )
            )
            del data
        gc.collect()
    for name, subset in [("transfer", arms[1:]), ("all", arms)]:
        sites[name] = sum(sites[a] for a in subset)
        errors[name] = {
            key: sum(errors[a][key] * sites[a] for a in subset) / sites[name]
            for key in methods
        }
    scores = []
    pairs = []
    for a, e in errors.items():
        scores.append(
            dict(arm=a, sites=sites[a], **{k: np.sqrt(v.mean()) for k, v in e.items()})
        )
        for ref in methods[1:]:
            p = paired(e["two_scale"], e[ref])
            i = np.random.default_rng(42).integers(50, size=(10000, 50))
            ratio = np.sqrt(e["two_scale"][i].mean(1) / e[ref][i].mean(1))
            lo, hi = np.quantile(ratio, [0.025, 0.975])
            pairs.append(
                dict(
                    arm=a,
                    reference=ref,
                    **p,
                    ratio=p["rmse"] / p["reference_rmse"],
                    ratio_lower=lo,
                    ratio_upper=hi,
                )
            )
    for fn, values in [
        ("scores", scores),
        ("paired", pairs),
        ("strata", rows),
        ("blocks", blocks),
        ("calibration", calibration),
        ("runtime", runtime),
        ("rematched", rematches),
    ]:
        write(fn, values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    if not args.report_only:
        for name in arms + [a + "-rematch" for a in arms[1:3]]:
            analyze(name, args.workers)
    report()
