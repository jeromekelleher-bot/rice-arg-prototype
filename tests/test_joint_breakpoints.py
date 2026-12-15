import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path("scripts").resolve()))
sys.path.insert(0, str(Path("diploid").resolve()))
import joint_breakpoint_scores as scores
import joint_refine as refine


class TestBreakpoints:
    @pytest.fixture
    def panel(self):
        tables = tskit.TableCollection(10)
        for _ in range(3):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        pair = tables.nodes.add_row(time=1)
        root = tables.nodes.add_row(time=2)
        tables.edges.add_row(0, 10, root, 2)
        tables.edges.add_row(0, 5, root, pair)
        for child in (0, 1):
            tables.edges.add_row(0, 5, pair, child)
            tables.edges.add_row(5, 10, root, child)
        for pos in (2, 7):
            site = tables.sites.add_row(pos, "0")
            tables.mutations.add_row(site, 0, "1")
        tables.sort()
        return tables.tree_sequence()

    def test_snap(self, panel):
        result = scores.snapped(panel)
        assert list(result.breakpoints()) == [0, 7, 10]
        for x in panel.sites_position:
            np.testing.assert_array_equal(
                result.at(x).parent_array, panel.at(x).parent_array
            )

    def test_extend(self, panel):
        result = refine.extend(panel)
        assert result.num_trees == 1
        assert result.at(7).parent(0) == 3
        assert refine.extend(panel, reverse=True).num_trees == 2
        np.testing.assert_array_equal(result.genotype_matrix(), panel.genotype_matrix())

    def test_oracle(self, panel):
        truth = refine.extend(panel)
        result = refine.extend(panel, ref=truth)
        for x in panel.sites_position:
            assert scores.clades(result.at(x)) == scores.clades(truth.at(x))
        np.testing.assert_array_equal(result.genotype_matrix(), panel.genotype_matrix())
