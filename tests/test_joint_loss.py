import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path("scripts").resolve()))
import joint_loss as loss
import joint_projection as projection
import joint_rotations as rotations
import joint_loss_strata as strata


class TestInterventions:
    @pytest.fixture
    def panel(self, monkeypatch, tmp_path):
        monkeypatch.setattr(loss, "cache", tmp_path)
        loss.simulate(128, 50000, 91, full=True, targets=4)
        return tskit.load(tmp_path / "91-true.trees")

    @pytest.mark.parametrize(
        "mode",
        [
            "recent",
            "ancient",
            "silent",
            "random",
            "keep-donor",
            "keep-target",
            "keep-young",
            "keep-old",
            "unary",
            "bottom",
            "top",
            "clone-true",
            "tip-true",
            "extend-true",
        ],
    )
    def test_invariant(self, panel, mode):
        donors = panel.genotype_matrix()
        ts = loss.transform(panel, 91, mode, donors)
        np.testing.assert_array_equal(ts.genotype_matrix(), donors)
        np.testing.assert_array_equal(ts.sites_position, panel.sites_position)
        for t in ts.trees():
            assert t.num_roots == 1

    def test_collapse(self, panel):
        remove = (panel.nodes_time > 0) & (panel.nodes_time <= loss.age_groups(panel))
        ts = loss.collapse(panel, remove, panel.genotype_matrix())
        for _, a, b in panel.coiterate(ts):
            assert set(b.nodes()) == {
                u for u in a.nodes() if not remove[u] or u == a.root
            }
            for u in b.nodes():
                p = a.parent(u)
                while p != -1 and p != a.root and remove[p]:
                    p = a.parent(p)
                assert p == b.parent(u)

    def test_break_identity(self, panel):
        ts = loss.fragment(panel, panel.nodes_time > 0, 10000)
        assert ts.num_nodes > panel.num_nodes
        np.testing.assert_array_equal(ts.genotype_matrix(), panel.genotype_matrix())
        for _, a, b in panel.coiterate(ts):
            assert set(projection.masks(a).values()) == set(
                projection.masks(b).values()
            )

    def test_common(self, panel):
        donors = panel.genotype_matrix()
        reduced = loss.transform(panel, 91, "recent", donors)
        other = loss.fragment(reduced, reduced.nodes_time > 0, 10000)
        results, counts = projection.projection(panel, other, donors)
        assert counts[1, 0] > 0
        assert counts[0, 0] == 0
        for ts in results:
            np.testing.assert_array_equal(ts.genotype_matrix(), donors)
            for interval, a, b in ts.coiterate(other):
                if a.num_edges:
                    assert set(projection.masks(a).values()) == set(
                        projection.masks(b).values()
                    )

    @pytest.mark.parametrize("recent", [True, False])
    def test_swap(self, panel, recent):
        rotated = rotations.rotate(panel, 91, recent, count=2)
        np.testing.assert_array_equal(
            rotated.genotype_matrix(), panel.genotype_matrix()
        )
        np.testing.assert_array_equal(rotated.mutations_node, panel.mutations_node)
        for _, a, b in panel.coiterate(rotated):
            assert set(a.nodes()) == set(b.nodes())
            assert np.sum(a.parent_array != b.parent_array) == 4
            assert (
                len(
                    set(projection.masks(a).values())
                    - set(projection.masks(b).values())
                )
                == 2
            )

    def test_attachment(self, panel):
        full = tskit.load(loss.cache / "91-full.trees")
        a = strata.attachments(full, panel, panel.sites_position)
        assert a.nodes.shape == (panel.num_sites, 4, 2)
        assert np.all(a.category < 2)


class TestCalibration:
    def test_minor_orientation(self):
        dosage = np.array([[0.6, 1.4], [2.0, 0.0]])
        result = loss.halve_minor_dosage(dosage, np.array([1, 127]), 128)
        np.testing.assert_allclose(result, [[0.3, 1.7], [1.0, 1.0]])
