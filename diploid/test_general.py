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
            Site(rng.uniform(0.02, 0.98, n), np.array(l)) for n, l in zip(dims, gl)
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
