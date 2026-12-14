"""Check treatment isolation and paired imputation comparisons."""

import json
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import ancestor_maps
import rematch
import stage_scores


class TestStages:
    @pytest.fixture
    def pilot(self, tmp_path):
        sample = tmp_path / "uniform"
        sample.mkdir()
        (sample / "validation.json").write_text("{}")
        (sample / "run.toml").write_text(f"""
[[source]]
regions = "2:1-1526531"
[match]
output = "{sample}/matched.trees"
workdir = "{sample}/checkpoints"
[match.sources.ancestors]
node_flags = 0
create_individuals = false
[match.sources.rice]
recombination_rate = {1.519 / 35937250}
""")
        return tmp_path

    def test_share_only_mapped_ancestors(self, pilot):
        ancestor_maps.configure(pilot, "uniform")
        stages = pilot / "stages/uniform"
        panel = stages / "panel"
        saved = panel / "checkpoints"
        saved.mkdir()
        for name in ["group_4182.trees", "match-jobs.json"]:
            (saved / name).touch()
        for branch, label in [("ancestors", "default"), ("both", "uniform")]:
            job = stages / branch
            rematch.configure(panel, saved, 4182, job, label, pilot)
            cfg = tomllib.loads((job / "run.toml").read_text())["match"]
            assert cfg["output"] == str(job / "matched.trees")
            assert (job / "checkpoints/group_4182.trees").samefile(
                saved / "group_4182.trees"
            )
            sources = cfg["sources"]
            assert sources["ancestors"]["recombination_rate"] == pytest.approx(
                1.519 / 35937250, abs=1e-16
            )
            assert sources["ancestors"]["node_flags"] == 0
            if branch == "both":
                assert (
                    sources["rice"]["recombination_rate"]
                    == sources["ancestors"]["recombination_rate"]
                )
            else:
                assert sources["rice"] == {}
        assert (
            "recombination_rate"
            not in tomllib.loads((pilot / "uniform/run.toml").read_text())["match"][
                "sources"
            ]["ancestors"]
        )

    def test_paired_effect(self):
        mse = np.array([0.0, 0.25, 1.0])
        same = stage_scores.paired_effect(mse, mse)
        assert same["paired_low"] == same["paired_high"] == 0
        improved = stage_scores.paired_effect(mse, mse / 4)
        assert improved["improved_diploids"] == 2
        assert improved["delta_rmse"] == pytest.approx(-np.sqrt(mse.mean()) / 2)

    def test_same_calibration_required(self, tmp_path):
        (tmp_path / "validation.json").write_text(json.dumps({"sites": 2}))
        scores = tmp_path / "scores"
        scores.mkdir()
        (scores / "fixed.json").write_text(
            json.dumps({"tsls": "0.1.0a2", "label": "other"})
        )
        with pytest.raises(AssertionError):
            stage_scores.errors(tmp_path, np.zeros((2, 2)), {}, "calibrated")
