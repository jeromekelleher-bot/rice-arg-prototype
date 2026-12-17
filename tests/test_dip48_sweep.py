"""Checks for pooled window statistics and resumable benchmark logs."""

import itertools
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import dip48_sweep


class TestSweep:
    @pytest.fixture
    def logs(self, tmp_path):
        header = {"panel": "pilot", "sites": 100, "typed": 10, "rev": "abc"}
        for target in range(8):
            rows = [
                {
                    "target": target,
                    "model": model,
                    "rank": rank,
                    "panel": "pilot",
                    "m": 100,
                    "hidden": 90,
                    "links": target,
                    "switches": int(target == 3),
                    "sse": 90 * (target == 3),
                    "brier": target * 0.25,
                    "cpu": target + rank,
                }
                for model, rank in itertools.product(
                    dip48_sweep.MODELS, dip48_sweep.RANKS
                )
            ]
            path = tmp_path / f"pilot-100-{target}.log"
            path.write_text("\n".join(map(json.dumps, [header, *rows])))
        return tmp_path

    def test_pool(self, logs):
        rows = list(dip48_sweep.summarize(logs, "pilot", 100))
        assert len(rows) == 6
        for row in rows:
            assert row["rmse"] == pytest.approx((1 / 8) ** 0.5)
            assert row["links"] == 28
            assert row["brier"] == 0.25
            assert row["switches"] == 1
            assert row["rmse_3"] == 1
            assert row["cpu_3"] == 3 + row["rank"]
            assert row["median_cpu_others"] == 4 + row["rank"]

    @pytest.mark.parametrize(
        "field,value", [("rev", "def"), ("rank", 4), ("target", 2)]
    )
    def test_reject_inconsistent_logs(self, logs, field, value):
        path = logs / "pilot-100-5.log"
        rows = list(map(json.loads, path.read_text().splitlines()))
        rows[0 if field == "rev" else 1][field] = value
        path.write_text("\n".join(map(json.dumps, rows)))
        with pytest.raises(ValueError, match=path.name):
            list(dip48_sweep.summarize(logs, "pilot", 100))
