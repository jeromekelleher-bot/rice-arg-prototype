"""Check predictions and summarise equal-sized full-arm comparisons."""

import argparse
import json
from pathlib import Path
import numpy as np
from summarize import write

PANELS = ["tree-32-0", "plain-32-0", "tree-32-32", "tree-128-0", "plain-32-48"]


def check(folder, name):
    path = folder / name
    data = np.load(folder / "rice.npz")
    typed = data["typed"]
    truth = data["truth"]
    phases = data["phase"]
    for log in sorted(path.glob("*.jsonl")):
        for line in log.read_text().splitlines():
            row = json.loads(line)
            i = row["target"]
            cap = row["cap"]
            affine = row.pop("affine", False)
            method = "affine" if affine else "project"
            prefix = "affine-" if affine else ""
            pred = np.load(path / f"{prefix}{i}-{cap}.npz")
            ref_name = f"rice-{i}-37870-{cap}-merge"
            ref = np.load(folder / f"{ref_name}.npz")
            stats = json.loads((folder / "log" / ref_name).read_text())
            gp = pred["gp"]
            dose = gp[:, 1] + 2 * gp[:, 2]
            delta = dose - ref["dose"]
            rms = np.sqrt(np.mean((dose - truth[i, ~typed]) ** 2))
            assert abs(row["rmse"] - rms) < 1e-12
            assert abs(row["delta"] - np.sqrt(np.mean(delta**2))) < 1e-12
            h = phases[i, truth[i, typed] == 1]
            assert ((pred["same"] < 0.5) != (h[:-1] != h[1:])).sum() == row["switches"]
            ref_gp = ref["gp"]
            row.update(
                changed_calls=int(np.sum(gp.argmax(axis=1) != ref_gp.argmax(axis=1))),
                large_delta=int(np.sum(abs(delta) > 0.5)),
                method=method,
                max_gp_diff=np.max(abs(gp - ref_gp)),
                max_link_diff=np.max(abs(pred["same"] - ref["same"])),
                log_diff=row["log_z"] - stats["log_z"],
                baseline_seconds=stats["seconds"],
                baseline_rmse=stats["rmse"],
            )
            if affine:
                assert row["max_gp_diff"] < 1e-10
                assert row["max_link_diff"] < 1e-10
                assert abs(row["log_diff"]) < 1e-8
            yield row


def summary(folder, rows):
    for name in PANELS:
        path = folder / name
        data = np.load(path / "panel.npz")
        sizes = data["sizes"][:, 1]
        mib = (
            sum((path / file).stat().st_size for file in ("panel.npz", "counts.bin"))
            / 2**20
        )
        for method, cap in (("project", 2), ("affine", 2), ("affine", 16)):
            sub = [
                r
                for r in rows
                if (r["panel"], r["method"], r["cap"]) == (name, method, cap)
            ]
            if not sub:
                continue

            def values(k, sub=sub):
                return np.array([r[k] for r in sub])

            targets = sorted(values("target"))
            expected = [5] if cap == 16 else list(range(8))
            assert targets == expected
            yield dict(
                panel=name,
                method=method,
                cap=cap,
                targets=len(sub),
                changed_calls=values("changed_calls").sum(),
                large_delta=values("large_delta").sum(),
                mean_groups=sizes.mean(),
                p95_groups=np.percentile(sizes, 95),
                panel_mib=mib,
                seconds=values("seconds").mean(),
                ref_seconds=values("baseline_seconds").mean(),
                max_rss_mib=values("rss_mib").max(),
                rmse=np.sqrt(np.mean(values("rmse") ** 2)),
                ref_rmse=np.sqrt(np.mean(values("baseline_rmse") ** 2)),
                switch_rate=values("switches").sum() / values("links").sum(),
                rms_change=np.sqrt(np.mean(values("delta") ** 2)),
                phase_mae=values("phase_mae").mean(),
                max_gp_diff=values("max_gp_diff").max(),
                max_link_diff=values("max_link_diff").max(),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    rows = [row for name in PANELS for row in check(folder, name)]
    assert len(rows) == 57
    dest = Path("results")
    write(dest / "tree-targets.csv", rows)
    write(dest / "tree-summary.csv", list(summary(folder, rows)))
