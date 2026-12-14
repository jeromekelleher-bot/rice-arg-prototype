"""Cross-check native and projected predictions and produce run diagnostics."""

import json
from pathlib import Path

import numpy as np
from weights_inputs import arms
from weights_metrics import comparisons, write
from weights_run import base, inputs, pilot, root
from weights_tune import results


def validate_native(arm, folder, expected):
    files = sorted(folder.glob("*.npy"))
    assert files
    max_error = 0
    for f in files:
        i = int(f.stem)
        ref = np.load(expected / f.name) if isinstance(expected, Path) else expected[i]
        max_error = max(max_error, np.abs(np.load(f) - ref).max())
    assert max_error < 1e-6
    return {
        "arm": arm,
        "method": folder.name,
        "haplotypes": len(files),
        "max_abs_error": max_error,
    }


def verify_pilot():
    data, _, _, _, inv = inputs(pilot)
    rows = []
    for mode, name in [("fixed", "pool110"), ("pool1", "refresh"), ("union", "union")]:
        folder = root / pilot / f"ibs-{mode}-tree_nodes"
        expected = np.load(root.parent / "subtrees" / f"ibs-{name}.npy")
        row = validate_native(pilot, folder, expected)
        assert row["haplotypes"] == len(expected)
        p = np.stack([np.load(folder / f"{i}.npy") for i in inv])
        y = data["truth"]
        diff = p.reshape(len(y), 2, -1).sum(1) - y
        row["rmse"] = np.sqrt((diff[:, ~data["typed"]] ** 2).mean(dtype=float))
        rows.append(row)
    write("native_pilot", rows)


def verify_arms():
    rows = []
    times = []
    controls = []
    sensitivity = []
    errors = {}
    for arm in arms:
        data, _, _, _, inv = inputs(arm)
        for suffix in ["", "-rematch"] if arm in arms[1:3] else [""]:
            job = base / arm if not suffix else base / "tuning/a2/arms/uniform" / arm
            validation = json.loads((job / "validation.json").read_text())
            assert validation["samples"] == 37870
            assert validation["checked"] == validation["samples"] * len(data["pos"])
            for mode in ["pool110", "uniform"]:
                folder = root / arm / f"ibs-{mode}-tree_nodes{suffix}"
                if mode == "pool110":
                    row = validate_native(
                        arm, folder, root / arm / "projection-ibs-pool110"
                    )
                    assert row["haplotypes"] >= len(np.unique(inv[:2]))
                    rows.append(row)
                for f in sorted(folder.glob("*.json")):
                    info = json.loads(f.read_text())
                    times.append(
                        {
                            "arm": arm,
                            "panel": "rematched" if suffix else "original",
                            **info,
                        }
                    )
                if mode == "uniform":
                    all_mse = []
                    for j, (a, b) in enumerate(inv.reshape(-1, 2)):
                        if (
                            not (folder / f"{a}.npy").exists()
                            or not (folder / f"{b}.npy").exists()
                        ):
                            break
                        error = (
                            np.load(folder / f"{a}.npy")
                            + np.load(folder / f"{b}.npy")
                            - data["truth"][j]
                        )
                        all_mse.append((error[~data["typed"]] ** 2).mean(dtype=float))
                    if len(all_mse) == 50:
                        key = "rematched" if suffix else "baseline"
                        errors.setdefault(arm, {})[key] = np.asarray(all_mse)
                        sensitivity.append(
                            {
                                "arm": arm,
                                "panel": "rematched" if suffix else "original",
                                "rmse": np.sqrt(np.mean(all_mse)),
                            }
                        )
                a, b = inv[:2]
                y = data["truth"][0]
                delta = np.load(folder / f"{a}.npy") + np.load(folder / f"{b}.npy") - y
                controls.append(
                    {
                        "arm": arm,
                        "method": folder.name,
                        "rmse_accession_0": np.sqrt(
                            (delta[~data["typed"]] ** 2).mean(dtype=float)
                        ),
                    }
                )
    if sensitivity:
        write("uniform", sensitivity)
    paired = comparisons(errors)
    if paired:
        write("uniform_rematch", paired)
    write("native_arms", rows)
    write("native_costs", times)
    write("rematch", controls)


if __name__ == "__main__":
    results.mkdir(exist_ok=True, parents=True)
    verify_pilot()
    verify_arms()
