from experiment import simulated
from adaptive import Mixture, Adaptive, merge, costs
import numpy as np
import pytest

from general import Chain, Matrix, Site, enumerate_paths, smooth
from diploid_model import infer


def compare(actual, expected):
    for k in vars(expected):
        np.testing.assert_allclose(
            getattr(actual, k), getattr(expected, k), rtol=0, atol=1e-12
        )


class TestGeneral:
    @pytest.fixture
    def changing(self):
        rng = np.random.default_rng(413)
        dims = [2, 3, 2, 2, 3]
        gl = [[0, 1, 0], [0.1, 1, 0.4], [1, 1, 1], [0, 0.7, 0], [0, 1, 0]]
        sites = [
            Site(rng.uniform(0.02, 0.98, n), np.array(gl_row))
            for n, gl_row in zip(dims, gl)
        ]
        steps = [
            Matrix(np.array(t))
            for t in (
                [[0.25, 0.25, 0.5], [0.9, 0.05, 0.05]],
                [[1, 0], [0, 0], [0.3, 0.4]],
                np.eye(2),
                [[0.2, 0.7, 0.1], [0, 0.5, 0.5]],
            )
        ]
        return Chain(np.array([0.3, 0.6]), sites, steps)

    def test_changing(self, changing):
        compare(smooth(changing), enumerate_paths(changing))

    def test_fixed(self):
        rng = np.random.default_rng(31)
        panel = rng.integers(2, size=(12, 5))
        g = np.array([1, 0, 1, -1, 2, 1, -1, -1, 1, 1, 0, 2])
        x = rng.random(12).cumsum()
        steps = [Matrix(s * np.eye(5) + (1 - s) / 5) for s in np.exp(-np.diff(x))]
        gl = np.eye(3)[g]
        gl[g < 0] = 1
        sites = [Site(0.03 + 0.94 * a, b) for a, b in zip(panel, gl)]
        compare(smooth(Chain(np.ones(5) / 5, sites, steps)), infer(panel, x, g, 0.03))

    def test_missing_and_loss(self, changing):
        for site in changing.sites:
            site.likelihood = np.ones(3)
        compare(smooth(changing), enumerate_paths(changing))

    def test_impossible(self, changing):
        changing.steps[0].t.fill(0)
        with pytest.raises(ValueError, match="compatible path"):
            smooth(changing)

    def test_exact_factors(self, changing):
        compare(smooth(changing, Mixture.start), enumerate_paths(changing))

    def test_zero_components(self, changing):
        changing.sites[0] = Site(np.array([0.0, 1.0]), np.array([1.0, 0.0, 0.0]))
        changing.sites[1] = Site(np.zeros(3), np.array([1.0, 0.2, 0.3]))
        compare(smooth(changing, Mixture.start), enumerate_paths(changing))

    def test_operator(self, changing):
        expected = smooth(changing)

        class Operator:
            def __init__(self, t):
                self.forward = lambda v: v @ t
                self.backward = lambda v: v @ t.T

        changing.steps = [Operator(s.t) for s in changing.steps]
        compare(smooth(changing, Mixture.start, Adaptive(0)), expected)


class TestAdaptive:
    @pytest.fixture
    def state(self):
        rng = np.random.default_rng(42)
        return Mixture(
            rng.dirichlet(np.ones(7)),
            rng.dirichlet(np.ones(8), 7),
            rng.dirichlet(np.ones(8), 7),
        )

    def test_identity(self, state):
        i, j, d = costs(state)
        for a, b, delta in zip(i, j, d):
            new = merge(state, a, b)
            assert abs(np.abs(new.dense() - state.dense()).sum() - delta) < 1e-14
            for axis in (0, 1):
                np.testing.assert_allclose(
                    new.dense().sum(axis), state.dense().sum(axis)
                )

    def test_budget(self, state):
        for budget in (0, 0.05, 0.3, 2):
            reducer = Adaptive(budget)
            s = reducer(state, 0, False)
            diff = np.abs(s.dense() - state.dense()).sum()
            assert diff <= reducer.history[0].bound + 1e-14
            assert reducer.history[0].bound <= budget

    def test_forced(self, state):
        reducer = Adaptive(0, 2)
        assert len(reducer(state, 0, False).w) == 2
        assert reducer.history[0].forced == 5

    def test_exact_reduction(self, state):
        state.u[1] = state.u[0]
        s = Adaptive(0)(state, 0, False)
        assert len(s.w) == 6
        np.testing.assert_allclose(s.dense(), state.dense())


class TestARG:
    @pytest.mark.parametrize(
        "mode", ["uniform", "weighted", "random", "hierarchical", "loss"]
    )
    def test_operator(self, mode):
        chain = simulated(11, mode).chain
        sums = np.concatenate([t.t.sum(axis=1) for t in chain.steps])
        if mode == "loss":
            assert sums.min() < 1 - 1e-6
        else:
            np.testing.assert_allclose(sums, 1, rtol=0, atol=1e-12)
        ref = smooth(chain)
        approx = smooth(chain, Mixture.start, Adaptive(0.001, 16))
        np.testing.assert_allclose(approx.gp.sum(axis=1), 1)
        assert np.isfinite(ref.log_likelihood)
        assert np.isfinite(approx.log_likelihood)
