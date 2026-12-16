import ctypes
import inspect
import subprocess
import sys
from pathlib import Path

import msprime
import numpy as np
import pytest
import tsls

sys.path.insert(0, str(Path("scripts").resolve()))
import inheritance
import inheritance_panel
import inheritance_rice


class TestInheritance:
    def test_density(self):
        for prior in (0.0, 0.2, 0.5, 1.0):
            p = inheritance.edge_probability(prior, np.array([1, 2, 3]), np.ones(3))
            assert p[1] == pytest.approx(prior)
            assert np.all(np.diff(p) >= 0)
        assert inheritance.sharing(0) == 0

    @pytest.mark.parametrize("seed", range(1, 11))
    def test_exact(self, seed):
        if (
            not hasattr(tsls, "Diploid")
            or "terminal_inheritance"
            not in inspect.signature(tsls.Diploid.run).parameters
        ):
            pytest.skip("requires tsls #46")
        ts = msprime.sim_ancestry(
            3, sequence_length=24, recombination_rate=0.1, random_seed=seed
        )
        ts = msprime.sim_mutations(ts, rate=0.4, model="binary", random_seed=seed)
        m = ts.num_sites
        calls = np.full(m, -1, dtype="i1")
        calls[[0, 2, m - 1]] = 1
        calls[3] = 0
        calls[4] = 2
        rho = np.linspace(0, 0.15, m)
        p = np.linspace(0, 1, m)
        alleles = np.tile(["0", "1"], (m, 1))
        gp, links, ll = inheritance.exact(ts, alleles, calls, rho, 0.02, p)
        result = tsls.diploid(
            ts, calls, rho, 0.02, model="conserving", terminal_inheritance=p
        )
        np.testing.assert_allclose(result.genotype_probabilities, gp, atol=1e-12)
        np.testing.assert_allclose(result.same_phase, links, atol=1e-12)
        assert result.log_likelihood == pytest.approx(ll)

    def test_projection(self, tmp_path):
        so = tmp_path / "panel.so"
        subprocess.run(
            [
                "g++",
                "-O2",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "scripts/inheritance_panel.cpp",
                "-o",
                str(so),
            ],
            check=True,
        )
        ts = msprime.sim_ancestry(
            24, sequence_length=120, recombination_rate=0.03, random_seed=13
        )
        ts = msprime.sim_mutations(ts, rate=0.1, model="binary", random_seed=31)
        m = ts.num_sites
        rng = np.random.default_rng(42)
        windows = np.arange(m, dtype="i4") // 10
        selected = rng.integers(
            0, ts.num_samples, size=(windows[-1] + 1, 2, 24), dtype="i4"
        )
        pairs = np.tile(["0", "1"], (m, 1))
        inheritance_panel.project(
            ctypes.CDLL(str(so)), tmp_path, ts, selected, windows, pairs
        )
        for t in range(2):
            sub, j, ids = inheritance_rice.subtree(
                tmp_path, t, ts.nodes_time, np.zeros(m, dtype="i1"), np.zeros(m, bool)
            )
            g = ts.genotype_matrix()
            obs = np.zeros((m, ts.num_samples), dtype="i1")
            obs[np.ix_(j, ids[sub.samples()])] = sub.genotype_matrix(
                isolated_as_missing=False
            )
            x = selected[windows, t]
            rows = np.arange(m)[:, None]
            np.testing.assert_array_equal(obs[rows, x], g[rows, x])
