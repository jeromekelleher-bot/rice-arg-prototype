"""Small labelled-donor oracles for the block smoothers."""

import itertools

import msprime
import numpy as np
import pytest

from affine import smooth_affine
from diploid_model import allele
from smooth import Sparse, smooth
from tree_panel import compile_panel, native, partition
from tree_smooth import Panel, smooth_tree


def enumerate_blocks(panel, donors, x, typed, calls, error):
    """Enumerate both homolog orientations with explicit redraws at boundaries."""
    m, n = donors.shape
    obs = np.flatnonzero(typed)
    cuts = obs[panel.width :: panel.width]
    matrices = []
    for i in range(1, m):
        s = np.exp(x[i - 1] - x[i])
        transition = s * np.eye(n) + (1 - s) / n
        if i in cuts:
            j = np.searchsorted(cuts, i)
            for group in panel.groups[j : j + 2]:
                equal = group[:, None] == group
                transition = transition @ (equal / equal.sum(axis=1, keepdims=True))
        matrices.append(transition)

    def haplotype(h):
        p = allele(donors[typed], error)
        emissions = np.ones((m, n))
        emissions[typed] = np.where(h[:, None] == 1, p, 1 - p)
        forward = np.full(n, 1 / n)
        rows = []
        for i in range(m):
            if i:
                forward = forward @ matrices[i - 1]
            forward *= emissions[i]
            rows.append(forward)
        z = forward.sum()
        right = np.ones(n)
        hidden = np.zeros(m)
        for i in reversed(range(m)):
            hidden[i] = (rows[i] * right) @ donors[i] / z
            if i:
                right = matrices[i - 1] @ (right * emissions[i])
        return hidden, z

    het = calls == 1
    total = 0.0
    gp = np.zeros((m, 3))
    same = np.zeros(het.sum() - 1)
    for bits in itertools.product((0, 1), repeat=het.sum()):
        h = calls // 2
        h[het] = bits
        p, a = haplotype(h)
        q, b = haplotype(calls - h)
        total += a * b
        gp += (
            a
            * b
            * np.column_stack(((1 - p) * (1 - q), p * (1 - q) + q * (1 - p), p * q))
        )
        same += a * b * (np.diff(bits) == 0)
    return np.log(total), gp[~typed] / total, same / total


class TestTree:
    @pytest.fixture
    def example(self):
        rng = np.random.default_rng(108)
        ts = msprime.sim_ancestry(
            12, sequence_length=24, recombination_rate=0.1, random_seed=67
        )
        ts = msprime.sim_mutations(ts, rate=0.8, model="binary", random_seed=29)
        donors = ts.genotype_matrix().astype("i1")
        typed = np.zeros(ts.num_sites, dtype=bool)
        typed[[1, 3, 4, 7, 9, 10, 14, 16, 19]] = True
        calls = np.array([0, 1, 1, 2, 0, 1, 2, 1, 0])
        x = rng.exponential(0.08, len(typed)).cumsum()
        return ts, donors, typed, calls, x

    @pytest.mark.parametrize("width", [2, 4, 9])
    @pytest.mark.parametrize("use_tree", [False, True])
    def test_projected(self, tmp_path, example, width, use_tree):
        ts, donors, typed, calls, x = example
        carrier = Sparse.from_panel(donors)
        compile_panel(
            tmp_path,
            donors[typed],
            typed,
            ts.sites_position,
            carrier,
            width,
            0,
            ts if use_tree else None,
        )
        panel = Panel.load(tmp_path)
        result = smooth_tree(panel, x, typed, calls, 0.04, 8)
        log_z, gp, same = enumerate_blocks(panel, donors, x, typed, calls, 0.04)
        np.testing.assert_allclose(result.gp[~typed], gp, rtol=0, atol=1e-12)
        np.testing.assert_allclose(result.same, same, rtol=0, atol=1e-12)
        assert abs(result.log_likelihood - log_z) < 1e-12

    @pytest.mark.parametrize("cap", [1, 2, 8])
    @pytest.mark.parametrize("flank", [0, 2])
    def test_affine(self, tmp_path, example, cap, flank):
        ts, donors, typed, calls, x = example
        carrier = Sparse.from_panel(donors)
        compile_panel(
            tmp_path, donors[typed], typed, ts.sites_position, carrier, 4, flank, ts
        )
        panel = Panel.load(tmp_path, True)
        actual = smooth_affine(panel, x, typed, calls, 0.04, cap, carrier)
        ref = smooth(donors[typed], x, typed, calls, 0.04, cap, carrier, merge=True)
        for k in vars(ref):
            np.testing.assert_allclose(
                getattr(ref, k), getattr(actual, k), rtol=0, atol=1e-12
            )

    def test_minimum_changes(self, example):
        ts, _, _, _, _ = example
        tree = ts.first()
        states = np.arange(ts.num_samples, dtype="i4") % 3
        groups = partition(native(), tree, ts.samples(), states)
        ancestral, mutations = tree.map_mutations(states, alleles=["A", "C", "G"])
        assert ancestral in ("A", "C", "G")
        assert len(np.unique(groups)) == len(mutations) + 1
