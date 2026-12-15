import numpy as np
import pytest

import known
import known_arg
import known_summary
import smooth


class TestKnown:
    @pytest.fixture
    def panel(self):
        return known.simulate(16, 105, "growth")

    def test_mask(self, panel):
        assert panel.ref.num_samples == 16
        assert panel.targets.shape == (8, 2, len(panel.pos))
        count = panel.donors.sum(axis=1)
        assert np.all((count > 0) & (count < 16))
        common = np.minimum(count, 16 - count) >= 0.05 * 16
        np.testing.assert_array_equal(
            np.flatnonzero(panel.typed), np.flatnonzero(common)[::12]
        )

    def test_matched_density(self, panel):
        dense = known.simulate(16, 105, "growth-dense")
        np.testing.assert_array_equal(panel.donors, dense.donors)
        np.testing.assert_array_equal(panel.targets, dense.targets)
        np.testing.assert_array_equal(
            np.flatnonzero(panel.typed), np.flatnonzero(dense.typed)[::3]
        )

    def test_orientation(self):
        pair = np.array([[0, 1, 1, 0, 0], [1, 1, 0, 0, 1]])
        typed = np.array([1, 0, 1, 0, 1], bool)
        for h in (pair, pair[::-1]):
            r = known.score(h, typed, pair.sum(axis=0), np.array([0, 1]))
            assert r["links"] == 2
            assert r["switches"] == 1
            assert r["rmse"] == 0

    @pytest.mark.parametrize("mode", ["samples", "uniform", "weighted"])
    def test_inference(self, panel, mode):
        # Two anchors fit exactly. Include all the intervening tree changes.
        panel.typed[:] = False
        y = panel.targets[0].sum(axis=0)
        stop = 50
        panel.ref = panel.ref.keep_intervals([[0, panel.pos[stop - 1]]], simplify=False)
        panel.typed = panel.typed[:stop]
        panel.typed[np.flatnonzero(y[:stop] == 1)[[0, -1]]] = True
        panel.donors = panel.donors[:stop]
        model = known_arg.template(panel, mode)
        calls = y[:stop][panel.typed]
        dose, same = model.infer(calls)
        assert dose.shape == (stop,)
        assert same.shape == (1,)
        assert np.all((dose >= 0) & (dose <= 2 + 1e-12))
        if mode == "samples":
            x = (panel.pos[:stop] - panel.pos[0]) * 4e-4 / 16
            ref = smooth.smooth(
                panel.donors[panel.typed],
                x,
                panel.typed,
                calls,
                0.01,
                4,
                smooth.Sparse.from_panel(panel.donors),
                merge=True,
            )
            np.testing.assert_allclose(
                dose[~panel.typed], (ref.gp @ np.arange(3))[~panel.typed], atol=1e-11
            )
            np.testing.assert_allclose(same, ref.same)

    def test_adjoint(self):
        p = np.array([0.6, 0.1, 0.3])
        for op in [
            known_arg.Refresh(0.7, p),
            known_arg.Boundary([1, 2, 4, 5], [2, 1, 3], p),
        ]:
            n = getattr(op, "n", 3)
            t = op.forward(np.eye(n))
            np.testing.assert_allclose(t.sum(axis=1), 1)
            np.testing.assert_allclose(op.backward(np.eye(3)), t.T)

    def test_pooling(self):
        rows = [
            dict(hidden=3, links=2, switches=1, rmse=0, r2=1),
            dict(hidden=1, links=3, switches=0, rmse=1, r2=0),
        ]
        result = known_summary.summarize(rows)
        assert result["rmse"] == 0.5
        assert result["switch_rate"] == 0.2
