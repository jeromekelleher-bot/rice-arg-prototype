import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path("scripts").resolve()))
import joint_terminal as terminal
import joint_terminal_truth as truth
import joint_terminal_report as report


class TestTerminal:
    @pytest.fixture
    def panel(self):
        tables = tskit.TableCollection(10)
        for _ in range(4):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        pair = tables.nodes.add_row(time=1)
        root = tables.nodes.add_row(time=2)
        for child in (0, 1):
            tables.edges.add_row(0, 10, pair, child)
        for child in (pair, 2, 3):
            tables.edges.add_row(0, 10, root, child)
        site = tables.sites.add_row(1, "0")
        mut = tables.mutations.add_row(site, pair, "1")
        tables.mutations.add_row(site, 1, "0", parent=mut)
        other = tables.sites.add_row(3, "0")
        mut = tables.mutations.add_row(other, pair, "1")
        tables.mutations.add_row(other, 0, "0", parent=mut)
        tables.sort()
        return tables.tree_sequence()

    def test_move(self, panel):
        ts = terminal.terminal(panel, [0], [0])
        np.testing.assert_array_equal(ts.genotype_matrix(), panel.genotype_matrix())
        assert len(ts.site(0).mutations) == 1
        assert ts.site(0).mutations[0].node == 0
        assert ts.site(1).mutations[1].parent == ts.site(1).mutations[0].id
        assert ts.tables.edges == panel.tables.edges

    def test_attachment(self, panel):
        tables = panel.dump_tables()
        tables.mutations.clear()
        # Target 0 joins donor 1 at time 1, before the next donor at 2.
        tables.mutations.add_row(0, 4, "1", time=1.5)
        tables.mutations.add_row(1, 1, "1", time=0.5)
        full = tables.tree_sequence()
        ref = full.simplify([1, 2, 3])
        data = truth.trace(ref, full, np.array([0, 1]), np.array([0, 0]))
        np.testing.assert_array_equal(data["length"], [2, 2])
        np.testing.assert_array_equal(data["times"], [[1, 1]])
        np.testing.assert_array_equal(data["times"] < data["age"], [[True, False]])

    def test_scale(self):
        # A singleton contributes n-1 possible folds, a doubleton two.
        assert report.scale(np.array([1, 1, 1, 2, 5]), 10) == pytest.approx(18 / 29)
        assert report.scale(np.array([1, 2, 2, 2]), 10) == 1
        assert report.scale(np.array([1, 1, 1]), 10) == 0
        assert report.scale(np.array([2, 4, 5]), 10) == 1
