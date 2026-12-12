"""Fair donor masking, treatment construction and dosage checks."""

import gzip
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import beagle_panel
import beagle_trials
import pilot_crossfit


class TestBeaglePilot:
    @pytest.fixture
    def calls(self):
        return np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=np.int8)

    def test_target_phase(self, calls):
        phased = beagle_panel.record(21, ["G", "A"], calls, True)
        unphased = beagle_panel.record(21, ["G", "A"], calls, False)
        assert phased.split()[9:] == [b"0|0", b"1|0", b"0|1", b"1|1"]
        assert unphased.split()[9:] == [b"0/0", b"0/1", b"0/1", b"1/1"]

    def test_chromosome_three(self, calls):
        header = beagle_panel.header(["a", "b", "c", "d"], chrom=3)
        assert b"##contig=<ID=3,length=36413819>" in header
        row = beagle_panel.record(21, ["G", "A"], calls, True, chrom=3)
        assert row.startswith(b"3\t21\t")

    def test_extended_grid(self):
        settings = list(beagle_trials.higher_errors())
        assert len(settings) == len(set(settings)) == 28
        for mode in ["phased", "unphased"]:
            assert (
                beagle_trials.Setting(mode, "nam-1", 3000000, 0.08, 1600, 0.0005)
                in settings
            )

    def test_output_order(self, tmp_path):
        path = tmp_path / "calls.vcf.gz"
        names = ["left", "right"]
        with gzip.open(path, "wb") as stream:
            stream.write(beagle_panel.header(names))
            stream.write(b"2\t21\t.\tG\tA\t.\tPASS\tIMP\tGT:DS\t0|1:0.7\t0|0:0.1\n")
        read = beagle_trials.dosage
        np.testing.assert_array_equal(
            read(path, names, [21], [["G", "A"]]), [[0.7], [0.1]]
        )
        with pytest.raises(AssertionError):
            read(path, names[::-1], [21], [["G", "A"]])
        with pytest.raises(AssertionError):
            read(path, names, [21], [["A", "G"]])
        with pytest.raises(ValueError):
            read(path, names, [21, 22], [["G", "A"]] * 2)

    def test_fixed_ne_disables_estimation(self, tmp_path):
        for mode, size in [("phased", 25), ("unphased", 30)]:
            candidates = beagle_trials.screen(mode)
            assert len({s.name() for s in candidates}) == size
            for s in candidates:
                assert ("em=false" in s.arguments(tmp_path)) == (s.ne is not None)

    def test_crossfit_excludes_validation_errors(self):
        errors = np.ones((50, 2))
        ref = pilot_crossfit.crossfit({"a": errors, "b": errors * 2})
        assert ref["selected"] == ["a"] * 5
        first = np.random.default_rng(42).permutation(50)[:10]
        errors[first] = 100
        out = pilot_crossfit.crossfit({"a": errors, "b": np.full_like(errors, 2)})
        assert out["selected"] == ["a", "b", "b", "b", "b"]
        assert out["dosage_rmse"] == pytest.approx(np.sqrt((1000 + 80) / 50))
