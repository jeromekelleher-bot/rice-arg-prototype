"""Small-panel probability and subtree invariants."""

import itertools
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "scripts"))
import leaf_ls
from subtree_panels import Clades, marker_states
from weighted_ls import all_nodes, posterior


@pytest.fixture(scope="module")
def libraries(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("Requires g++")
    directory = tmp_path_factory.mktemp("ls")
    for folder, name, target in [
        ("subtrees", "weighted_ls", "weighted"),
        ("gap", "leaf_ls", "leaf"),
    ]:
        path = directory / "work" / folder
        path.mkdir(parents=True)
        subprocess.run(
            [
                "g++",
                "-O3",
                "-ffast-math",
                "-shared",
                "-fPIC",
                root / f"scripts/{name}.cpp",
                "-o",
                path / (target + ".so"),
            ],
            check=True,
        )
    return directory


def exhaustive(active, preferred, g, q, x, bg, hard):
    paths = np.array(list(itertools.product(range(g.shape[1]), repeat=len(g))))
    weights = np.ones(len(paths))
    for j in range(len(g)):
        p = (1 - bg) * preferred[j] / preferred[j].sum() + bg * active[j] / active[
            j
        ].sum()
        to = paths[:, j]
        if j == 0:
            weights *= p[to]
        else:
            prev = paths[:, j - 1]
            stay = np.exp(x[j - 1] - x[j]) * (preferred if hard else active)[j, prev]
            weights *= stay * (to == prev) + (1 - stay) * p[to]
        if q[j] >= 0:
            weights *= np.where(g[j, to] == q[j], 0.92, 0.08)
    return np.average(g[np.arange(len(g)), paths], weights=weights, axis=0)


@pytest.mark.parametrize("bg,hard", [(0, False), (0.1, False), (1, False), (0, True)])
def test_weighted(libraries, monkeypatch, bg, hard):
    monkeypatch.chdir(libraries)
    g = np.array(
        [[0, 1, 1], [1, 1, 0], [1, 0, 1], [0, 0, 1], [1, 1, 1], [0, 1, 0], [1, 0, 0]]
    )
    flip = g.mean(1) > 0.5
    minor = g ^ flip[:, None]
    ids = np.where(minor)[1].astype("i4")
    offsets = np.r_[0, minor.sum(1).cumsum()]
    x = np.array([0, 0.1, 0.13, 0.4, 0.65, 1.3, 1.7])
    panels = np.array([[0, 1], [1, 2], [0, 2]])
    regions = np.array([0, 0, 0, 1, 1, 2, 2])
    preferred = np.zeros_like(g, bool)
    preferred[np.arange(len(g))[:, None], panels[regions]] = True
    a = np.ones_like(preferred)
    for markers in ([], [1, 5], [0, 3, 6], range(len(g))):
        q = np.where(np.isin(np.arange(len(g)), list(markers)), g[:, 1], -1)
        expected = exhaustive(a, preferred, g, q, x, bg, hard)
        actual = posterior(3, ids, offsets, flip, q, x, 0.08, regions, panels, bg, hard)
        np.testing.assert_allclose(actual, expected, atol=1e-12)
        np.testing.assert_allclose(
            all_nodes(a, g, q, x, 0.08, preferred, bg, hard), expected, atol=1e-12
        )
        if bg == 1:
            uniform = leaf_ls.posterior(
                3, q >= 0, ids, offsets, flip, q[None, :], x, 0.08
            )
            np.testing.assert_allclose(actual, uniform[0], atol=1e-12)
        fixed = posterior(3, ids, offsets, flip, q, x, 0.08, regions * 0, panels)
        donors = g[:, :2]
        restricted = leaf_ls.posterior(
            2,
            q >= 0,
            np.where(donors)[1].astype("i4"),
            np.r_[0, donors.sum(1).cumsum()],
            np.zeros(len(g), bool),
            q[None, :],
            x,
            0.08,
        )
        np.testing.assert_allclose(fixed, restricted[0], atol=1e-12)
    a[2:4, 1] = False
    preferred &= a
    np.testing.assert_allclose(
        all_nodes(a, g, q, x, 0.08, preferred, bg, hard),
        exhaustive(a, preferred, g, q, x, bg, hard),
        atol=1e-12,
    )


def test_cover_and_marker_states():
    tables = tskit.TableCollection(2)
    for t in (0, 0, 0, 0, 1, 1, 2):
        tables.nodes.add_row(time=t, flags=int(t == 0))
    for parent, child in [(4, 0), (4, 1), (5, 2), (5, 3), (6, 4), (6, 5)]:
        tables.edges.add_row(0, 2, parent, child)
    tables.sites.add_row(0, "G")
    tables.sites.add_row(1, "A")
    tables.mutations.add_row(0, 4, "A")
    tables.mutations.add_row(0, 1, "G", parent=0)
    ts = tables.tree_sequence()
    c = Clades(ts.first(), np.r_[0, 1, 2, 3, -1, -1, -1])
    assert c.cover([0, 1, 3], ts.samples()) == [4, 3]
    assert c.cover([0, 3], ts.samples(), 2) == [4, 5]
    assert c.cover([0, 1, 2, 3], ts.samples()) == [6]
    np.testing.assert_array_equal(
        marker_states(ts, [0, 1], [("A", "G")] * 2), [[0, 1, 1, 1, 0, 1, 1], [0] * 7]
    )


def test_native_votes():
    import tsls
    from subtree_panels import with_votes

    ts = tskit.Tree.generate_balanced(3).tree_sequence
    tables = ts.dump_tables()
    for i, leaf in enumerate([0, 2, 1, 0]):
        tables.sites.add_row((i + 1) / 5, "0")
        tables.mutations.add_row(i, leaf, "1")
    ts = tables.tree_sequence()
    states = marker_states(ts, np.arange(4), [("0", "1")] * 4)
    counts = np.array([3, 1, 2])
    augmented = with_votes(ts, counts)
    idx = tsls.Index(augmented, alleles=[("0", "1")] * 4)
    expected = np.ones(ts.num_nodes)
    expected[:3] = counts
    assert np.all(idx.num_tree_nodes == expected.sum())
    q = np.array([1, -1, 0, 1], dtype="i1")
    x = ts.sites_position
    p = tsls.AlleleProbabilities(idx, model="tree_nodes").run(
        q, -np.expm1(-np.diff(x, prepend=0)), 0.08
    )[0][:, 1]
    truth = exhaustive(
        states >= 0, np.broadcast_to(expected, states.shape), states, q, x, 0, False
    )
    np.testing.assert_allclose(p, truth, atol=1e-12)


def test_pooled_votes_and_disjoint_panels(libraries, monkeypatch):
    monkeypatch.chdir(libraries)
    g = np.eye(3, dtype=int)[[0, 1, 2, 1, 2, 0]]
    ids = np.where(g)[1].astype("i4")
    offsets = np.arange(7, dtype="i8")
    panel = np.array([[0, 0, 1], [2, 2, 2]])
    regions = np.array([0, 0, 0, 1, 1, 1])
    q = np.array([1, -1, -1, -1, -1, 1])
    x = np.arange(len(g)) * 0.03
    votes = np.array([[2, 1, 0], [0, 0, 3]])[regions]
    actual = posterior(
        3, ids, offsets, np.zeros(len(g), bool), q, x, 0.08, regions, panel
    )
    np.testing.assert_allclose(
        actual, exhaustive(np.ones_like(g, bool), votes, g, q, x, 0, False), atol=1e-12
    )
    hard = posterior(
        3, ids, offsets, np.zeros(len(g), bool), q, x, 0.08, regions, panel, hard=True
    )
    np.testing.assert_allclose(hard[3:], g[3:, 2], atol=1e-12)


class TestCheckpointBridge:
    @pytest.mark.parametrize("m", [255, 256, 257, 258, 512, 513, 514, 1027])
    def test_replay(self, libraries, monkeypatch, m):
        import weights_project as project

        monkeypatch.setattr(project, "root", libraries / "work/subtrees")
        rng = np.random.default_rng(m)
        g = rng.integers(2, size=(m, 4))
        ids = np.nonzero(g)[1].astype("i4")
        offsets = np.r_[0, g.sum(1).cumsum()].astype("i8")
        q = rng.integers(2, size=m, dtype="i1")
        x = np.arange(m) * 0.05
        region = (np.arange(m) // 85).astype("i4")
        blocks = [rng.integers(4, size=2 + i) for i in range(region.max() + 1)]
        p = project.bridge(4, ids, offsets, q, x, region, blocks, 0.08)
        pi = np.array([np.bincount(b, minlength=4) / len(b) for b in blocks])[region]
        e = np.where(q[:, None] == g, 0.92, 0.08)
        stay = np.exp(-0.05)
        f = np.empty_like(pi)
        prior = pi[0]
        for j in range(m):
            row = (stay * prior + (1 - stay) * pi[j]) * e[j]
            prior = f[j] = row / row.sum()
        right = np.ones(4)
        expected = np.empty(m)
        for j in reversed(range(m)):
            post = f[j] * right
            expected[j] = post @ g[j] / post.sum()
            right *= e[j]
            right = stay * right + (1 - stay) * (pi[j] @ right)
            right /= right.sum()
        np.testing.assert_allclose(p, expected, atol=1e-12)


def test_empty_schedule_intervals(monkeypatch):
    from types import SimpleNamespace

    import weights_run as runner

    idx = SimpleNamespace(ts=SimpleNamespace(samples=lambda: np.arange(5) + 10))
    monkeypatch.setattr(runner.tsls, "CopyingWeights", lambda *a: a, raising=False)
    _, starts, offsets, ids, weights = runner.schedule(
        idx,
        np.arange(5)[:, None],
        np.arange(5) * 2,
        np.array([0, 10]),
        "pool3",
        np.array([0.0, 0.1]),
    )
    np.testing.assert_array_equal(starts, [0, 1])
    np.testing.assert_array_equal(offsets, [0, 3, 6])
    np.testing.assert_array_equal(ids, [10, 11, 12, 12, 13, 14])
    np.testing.assert_allclose(weights, 1 / 3)
