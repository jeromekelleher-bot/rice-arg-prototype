"""Apply the pilot's locked Beagle settings to one validated arm."""

import argparse
import json
from pathlib import Path

import arm_scores
import beagle_panel
import beagle_trials
import map_trials


def run(base, job, selected):
    root = base / "tuning/beagle"
    out = root / job.name
    ids = json.loads((base / "panel.json").read_text())["masked"]
    map_trials.check_digest(
        Path("work/beagle.jar"),
        "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70",
    )
    data = arm_scores.queries(base, job)
    beagle_panel.prepare(base, job, out, data)
    chrom = int(job.name[3])
    rows = {}
    for mode in ["phased", "unphased"]:
        settings = beagle_trials.Setting(**selected[mode]["selected"]["settings"])
        assert settings.mode == mode
        rows[mode] = beagle_trials.run_trial(
            out, settings, data, ids, chrom=chrom, heap=28
        )
    (out / "results.json").write_text(json.dumps(rows, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("job", type=Path)
    args = parser.parse_args()
    settings = json.loads((args.base / "tuning/beagle/summary.json").read_text())
    run(args.base.resolve(), args.job.resolve(), settings)
