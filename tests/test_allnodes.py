"""Dense reference, exhaustive path and C++ transition checks."""

import itertools
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import an_beagle
import an_controls
import an_decision
import an_develop
import an_holdout
import an_kernel
import an_pair_report
import an_pairs
import an_reference as ref
import an_sim_report


@pytest.fixture(scope="module")
def lib(tmp_path_factory):
    path = tmp_path_factory.mktemp("an") / "kernel.so"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            "scripts/an_tiles.cpp",
            "-o",
            str(path),
        ],
        check=True,
    )
    return path


@pytest.fixture(scope="module")
def tiny():
    t = tskit.TableCollection(10)
    for i, age in enumerate([0, 2, 0, 0, 1, 3, 4, 0]):
        t.nodes.add_row(flags=int(i in (0, 2, 3, 7)), time=age)
    for left, right, pairs in [
        (0, 3, [(4, 0), (4, 2), (1, 4), (1, 3), (5, 1), (5, 7)]),
        (3, 4, [(5, 0), (5, 2), (6, 3), (6, 7)]),
        (4, 7, [(1, 0), (1, 2), (1, 3), (6, 1), (6, 7)]),
        (7, 10, [(4, 2), (4, 3), (5, 4), (5, 0), (5, 7)]),
    ]:
        for parent, child in pairs:
            t.edges.add_row(left, right, parent, child)
    for pos, u in [(1, 4), (2, 5), (5, 1), (7, 4), (9, 2)]:
        k = t.sites.add_row(pos, "0")
        t.mutations.add_row(k, u, "1")
    t.mutations.add_row(1, 2, "0")
    t.sort()
    t.build_index()
    t.compute_mutation_parents()
    return t.tree_sequence()


def x(pos):
    return np.interp(pos, [0, 3, 5, 10], [0, 0.7, 0.7, 1.3])


class TestAllNodes:
    @pytest.mark.parametrize(
        ("model", "policy", "samples"),
        list(itertools.product(ref.models, ref.policies, [True, False])),
    )
    def test_smoothing(self, tiny, lib, model, policy, samples):
        solver = an_kernel.Kernel(tiny, x, library=lib)
        h = np.array([[0, -1, -1, 1, 0], [-1, 0, 1, -1, -1], [-1] * 5, [0, 1, 1, 0, 1]])
        args = (model, policy, 0.5, 1.3, 0.07, samples)
        expected = np.stack([ref.smooth(tiny, x, q, *args) for q in h])
        for block in (1, 2, 20):
            result = solver.run(h, *args, block=block, statistics=True, sites=[0, 2, 4])
            np.testing.assert_allclose(result.prediction, expected, rtol=0, atol=1e-10)
            np.testing.assert_allclose(result.posterior.sum(1), 1)
            np.testing.assert_allclose(
                result.stats[:, 5] + result.stats[:, 6], expected, atol=1e-10
            )

    def test_enumeration(self, tiny):
        args = (tiny, x, [0, -1, -1, 1, 0], "gnn", "lineage", 0.5, 1.3, 0.07)
        np.testing.assert_allclose(
            ref.smooth(*args), ref.smooth(*args, enumerate_paths=True), atol=1e-10
        )


class TestSimulation:
    def test_descendant_mean(self, tiny):
        # At position 1 donor 3 joins 0 and 2 at time 2, then 7 at time 3.
        values = an_pairs.proximity(tiny, tiny, [0], [3], tiny.samples())
        np.testing.assert_allclose(
            values[0, [0, 2, 3, 7, 4, 1, 5], 0], [2, 2, 0, 3, 2, 4 / 3, 7 / 4]
        )

    def test_pooled_bootstrap(self):
        rows = np.array([[1, 1, 2, 10], [3, 12, 24, 20]])
        point, draws, hap, time = an_pair_report.estimate(
            rows, np.array([[0, 0], [1, 1], [0, 1]])
        )
        np.testing.assert_allclose(
            [point, hap, time], [np.sqrt(13 / 4), np.sqrt(13 / 4), 15]
        )
        np.testing.assert_allclose(draws, [1, 2, point])


class TestCompression:
    @pytest.mark.parametrize(
        ("model", "policy"),
        list(itertools.product(ref.models, ref.policies)),
    )
    def test_tile(self, tiny, lib, model, policy):
        for tree in (tiny, tskit.Tree.generate_balanced(14, arity=3).tree_sequence):
            if tree.num_sites == 0:
                tables = tree.dump_tables()
                for pos, u in zip(
                    np.linspace(0.1, 0.9, 15), [2, 3, 7, 0, 1] * 3, strict=True
                ):
                    site = tables.sites.add_row(pos, "0")
                    tables.mutations.add_row(site, u, "1")
                tree = tables.tree_sequence()
            solver = an_kernel.Kernel(tree, x, library=lib)
            h = np.full((2, tree.num_sites), -1)
            h[:, ::4] = np.array([[1], [0]])
            args = (h, model, policy, 0.3, 1.3, 0.01)
            expected = solver.run(*args).prediction
            for block in (1, 3, 10):
                out = solver.run(*args, block=block, tiled=True)
                np.testing.assert_allclose(out.prediction, expected, rtol=0, atol=1e-10)


@pytest.fixture(scope="module")
def flow_lib(tmp_path_factory):
    path = tmp_path_factory.mktemp("flow") / "flow.so"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            "scripts/an_flow.cpp",
            "-o",
            str(path),
        ],
        check=True,
    )
    return path


class TestSiteTransitions:
    @pytest.mark.parametrize("policy", ["global", "loss"])
    def test_returning_donor(self, tiny, flow_lib, policy):
        # Node 1 disappears at 3 and returns at 4 between sites 2 and 5.
        tables = tiny.dump_tables()
        tables.nodes.add_row(time=7)
        ts = tables.tree_sequence()
        solver = an_kernel.Kernel(ts, x, library=flow_lib, compact=True)
        result = solver.run(
            np.full((1, 5), -1),
            "global",
            policy,
            0.8,
            0,
            0.03,
            statistics=True,
            discrete=True,
            sites=range(5),
            block=2,
        )
        assert np.all(result.posterior[:, -1] == 0)
        np.testing.assert_allclose(result.posterior.sum(axis=1), 1)
        np.testing.assert_allclose(
            result.stats[:, 0] + result.stats[:, 7] + result.stats[:, 8], 1
        )
        a, b = [ts.at(k) for k in (2, 5)]
        left, right = [ref.domain(tree) for tree in (a, b)]
        survived = set(left) & set(right) & set(ref.domain(ts.at(3)))
        assert 1 in left and 1 in right and 1 not in survived
        r = 1 - np.exp(-0.8 * (x(5) - x(2)))
        prior = 1 - len(survived) / len(left)
        redraw = prior * (1 if policy == "global" else r)
        total = 1 - prior + redraw
        expected = (redraw + (1 - prior) * r) / total
        same = sum(
            (r if u in survived or policy == "loss" else 1) for u in left if u in right
        ) / (len(left) * len(right) * total)
        np.testing.assert_allclose(result.flow[0, 0, 2], prior)
        np.testing.assert_allclose(result.flow[0, 4, 2], prior * (1 - r))
        if policy == "global":
            np.testing.assert_allclose(
                result.flow[0, 1:4, 2], [redraw / total, expected, expected - same]
            )


class TestGeometry:
    @pytest.mark.parametrize("model", ref.models[1:])
    def test_operator(self, tiny, model):
        for tree in tiny.trees():
            ids = ref.domain(tree)
            q = an_controls.local_generator(tree, ids, model)
            np.testing.assert_allclose(q, ref.generator(tree, model, 0, 1), atol=1e-12)
            p = an_controls.expm(q * 0.03)
            control = an_controls.matched(p)
            np.testing.assert_allclose(np.trace(control), np.trace(p))
            np.testing.assert_allclose(control.sum(1), 1)

    def test_tiled_conserving(self, tiny, lib, flow_lib):
        h = np.array([[0, -1, -1, 1, 1], [-1, 0, -1, -1, 1]])
        args = h, "global", "global", 1.3, 0, 0.03
        expected = an_kernel.Kernel(tiny, x, library=flow_lib).run(*args, discrete=True)
        for block in (1, 2, 20):
            result = an_kernel.Kernel(tiny, x, library=lib).run(
                *args, tiled=True, discrete=True, block=block
            )
            np.testing.assert_allclose(
                result.prediction, expected.prediction, atol=1e-12, rtol=0
            )


class TestEvaluation:
    @pytest.mark.parametrize(
        ("lo", "hi", "decision"),
        [
            (0.97, 1.009, "meets"),
            (1.011, 1.03, "fails"),
            (0.99, 1.01, "inconclusive"),
            (1.01, 1.02, "inconclusive"),
        ],
    )
    def test_margin(self, lo, hi, decision):
        assert an_decision.decision(lo, hi) == decision

    def test_pairing(self):
        ref = np.arange(1, 51, dtype=float)
        indices = np.random.default_rng(42).integers(50, size=(10000, 50))
        np.testing.assert_allclose(
            an_decision.interval(4 * ref, ref, indices, 3), [2, 2]
        )

    def test_neighbours(self):
        s = an_develop.Setting("grand", 1, 10, 0.04)
        values = an_develop.neighbours(s)
        assert s in values
        assert {v.policy for v in values} == set(ref.policies)
        assert max(v.local for v in values) == 30


class TestPhasedBenchmark:
    def test_mask_and_dosage(self, tiny, tmp_path):
        calls = np.array([[0, 1, 1], [1, 1, 0], [0, 0, 1], [1, 0, 1]], dtype="i1")
        panel = an_beagle.Panel(
            tmp_path, {"true": tiny}, calls, np.array([1, 0, 2]), np.array([2, 4, 7])
        )
        an_beagle.write_vcf(tmp_path / "gt.vcf", "Q", panel.positions, calls, [1])
        variants = [
            s
            for s in (tmp_path / "gt.vcf").read_text().splitlines()
            if not s.startswith("#")
        ]
        assert len(variants) == 1
        cols = variants[0].split("\t")
        assert cols[1] == "4" and cols[9:] == ["1|1", "0|0"]
        score = an_beagle.score(panel, 1, np.zeros((2, 3)))
        assert score == (4, 7)

    def test_replicate_pairing(self):
        boot = an_sim_report.bootstrap(3)
        assert boot.shape == (10000, 90)
        for j in range(3):
            assert (boot[:, 30 * j : 30 * j + 30] // 30 == j).all()
        a = np.column_stack([np.arange(1, 91), np.arange(1, 91) * 0.01])
        b = a.copy()
        b[:, 1] *= 4
        stats = an_sim_report.compare(a, b, boot)
        np.testing.assert_allclose(stats[3:6], 0.5)
        assert stats[-2:] == [90, 90]


def test_reject_wrong_batch_width(tiny, lib):
    with pytest.raises(ValueError, match="batch width"):
        an_kernel.Kernel(tiny, x, library=lib, lanes=8)


@pytest.mark.parametrize("seed", range(6))
def test_random_forest(seed, lib):
    rng = np.random.default_rng(seed)
    tables = tskit.TableCollection(10)
    for u in range(16):
        tables.nodes.add_row(flags=int(u < 8), time=max(0, u - 7))
    # Eight leaves, variable unary ancestors and polytomies, one unused ID.
    for k in range(10):
        for u in range(8):
            tables.edges.add_row(k, k + 1, rng.integers(8, 12), u)
        for u in range(8, 12):
            if rng.random() < 0.7:
                tables.edges.add_row(k, k + 1, rng.integers(12, 15), u)
        if k not in (2, 4, 5):
            for offset in (0, 0.5):
                ancestral = rng.integers(2)
                site = tables.sites.add_row(k + offset, str(ancestral))
                if rng.random() < 0.9:
                    tables.mutations.add_row(site, rng.integers(8), str(1 - ancestral))
    tables.sort()
    ts = tables.tree_sequence()
    solver = an_kernel.Kernel(ts, x, library=lib, compact=True)
    h = rng.choice([-1, 0, 1], size=(3, ts.num_sites), p=[0.8, 0.1, 0.1])
    for model in ref.models:
        args = (model, ref.policies[seed % 3], 0.1, 2.3, 0.08)
        expected = np.stack([ref.smooth(ts, x, q, *args) for q in h])
        for tiled in (False, True):
            prediction = solver.run(h, *args, block=seed + 3, tiled=tiled).prediction
            np.testing.assert_allclose(prediction, expected, rtol=0, atol=1e-9)


def test_holdout_contrasts():
    ref_loss = np.arange(1, 41, dtype=float)
    values = {
        "beagle": ref_loss,
        "conserving": ref_loss * 1.03**2,
        "global": ref_loss,
        "gnn": ref_loss * 0.99**2,
    }
    draws = np.random.default_rng(42).integers(40, size=(1000, 40))
    rows = {(r[0], r[1]): r for r in an_holdout.contrasts(values, 80, draws)}
    assert len(rows) == 6
    row = rows["gnn", "beagle"]
    np.testing.assert_allclose(row[5:10], 0.99)
    assert row[10:12] == ["meets", 40]
    assert rows["conserving", "beagle"][10] == "fails"
    assert rows["gnn", "conserving"][10] == ""
    np.testing.assert_allclose(rows["gnn", "conserving"][-2:], 0.99 / 1.03)
