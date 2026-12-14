"""Dense and path-enumeration checks for clade transitions."""

import itertools
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import lineage
from lineage import Panel, partitions, schedule


@pytest.fixture(scope="module", autouse=True)
def kernel(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("kernel")
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-march=native",
            "-ffast-math",
            "-shared",
            "-fPIC",
            "scripts/lineage.cpp",
            "-o",
            tmp / "kernel.so",
        ],
        check=True,
    )
    old = lineage.root
    lineage.root = tmp
    yield
    lineage.root = old


def transition(groups, g, l, d):
    expm = pytest.importorskip("scipy.linalg").expm
    n = groups.shape[1]
    eye = np.eye(n)
    Q = g * (1 / n - eye)
    for labels in groups:
        same = labels[:, None] == labels
        Q += l / len(groups) * (same / same.sum(1, keepdims=True) - eye)
    return expm(d * Q)


def dense(panel, q, plan, groups, g, l, mu):
    """Expand all events including untyped sites. Sum all paths for short inputs."""
    n = panel.n
    steps = []
    index = []
    for j, k in enumerate(plan.rows):
        start = plan.edges[j]
        for s in range(plan.starts[j], plan.starts[j + 1]):
            e = np.ones(n)
            if q[s] >= 0:
                a = np.full(n, int(panel.flip[s]))
                a[panel.ids[panel.offsets[s] : panel.offsets[s + 1]]] ^= 1
                e = np.where(a == q[s], 1 - mu, mu)
            steps.append(transition(groups[k], g, l, panel.x[s] - start) * e)
            index.append(len(steps) - 1)
            start = panel.x[s]
        steps.append(transition(groups[k], g, l, plan.edges[j + 1] - start))
    f = np.ones((len(steps) + 1, n)) / n
    b = np.ones_like(f)
    for j, T in enumerate(steps):
        f[j + 1] = f[j] @ T
    for j in reversed(range(len(steps))):
        b[j] = steps[j] @ b[j + 1]
    post = (f * b)[1:] / f[-1].sum()
    if n ** (len(steps) + 1) < 200000:
        brute = np.zeros_like(post)
        for path in itertools.product(range(n), repeat=len(steps) + 1):
            prob = np.prod([T[path[i], path[i + 1]] for i, T in enumerate(steps)])
            brute[np.arange(len(steps)), path[1:]] += prob
        np.testing.assert_allclose(
            post, brute / brute.sum(1, keepdims=True), atol=1e-12
        )
    out = []
    for s, j in enumerate(index):
        p = post[j, panel.ids[panel.offsets[s] : panel.offsets[s + 1]]].sum()
        out.append(1 - p if panel.flip[s] else p)
    return np.array(out)


class TestPartition:
    def test_forest(self):
        tables = tskit.TableCollection(1)
        for _ in range(7):
            tables.nodes.add_row(flags=1)
        for i, kids in enumerate([[0, 1, 2], [3, 4], [7, 8]]):
            u = tables.nodes.add_row(time=i + 1)
            for v in kids:
                tables.edges.add_row(0, 1, u, v)
        tables.sort()
        ts = tables.tree_sequence()
        actual = partitions(ts, [0.5], [1, 2, 3, 7])[0]
        for labels, want in zip(
            actual,
            [
                [0, 1, 2, 3, 4, 5, 6],
                [0, 1, 2, 3, 3, 4, 5],
                [0, 0, 0, 1, 1, 2, 3],
                [0, 0, 0, 0, 0, 1, 2],
            ],
        ):
            np.testing.assert_array_equal(
                labels[:, None] == labels, np.equal.outer(want, want)
            )

    def test_semigroup(self):
        groups = np.array([[0, 0, 1, 2, 3], [0, 0, 0, 1, 1]])
        a, b, c = [transition(groups, 0.3, 2, d) for d in [0.1, 0.2, 0.3]]
        assert a.min() >= 0
        np.testing.assert_allclose(a, a.T, atol=1e-13)
        np.testing.assert_allclose(a.sum(0), 1)
        np.testing.assert_allclose(a @ b, c, atol=1e-13)


class TestBridge:
    @pytest.mark.parametrize("block", [1, 2, 3, 4, 96])
    @pytest.mark.parametrize("rates", [(0, 0), (0, 1), (0.2, 0), (0.1, 10)])
    @pytest.mark.parametrize("layers", [1, 2])
    def test_dense(self, block, rates, layers):
        q = np.array([-1, 1, -1, 0, 1, -1, -1])
        x = np.array([0.0, 0.04, 0.04, 0.04, 0.08, 4.0, 100.0])
        groups = np.array(
            [
                [[0, 0, 1, 2], [0, 0, 1, 1]],
                [[0, 1, 1, 2], [0, 1, 1, 1]],
                [[0, 1, 2, 2], [0, 0, 1, 1]],
            ],
            dtype="u2",
        )
        groups = np.ascontiguousarray(groups[:, :layers])
        panel = Panel(
            4,
            np.array([1, 3, 2, 1, 3, 0, 1, 2], dtype="i4"),
            np.array([0, 2, 3, 3, 4, 5, 6, 8]),
            x,
            q >= 0,
            q == 1,
        )
        plan = schedule(x, q >= 0)
        expected = dense(panel, q, plan, groups, *rates, 0.08)
        np.testing.assert_allclose(
            panel.posterior(q, plan, groups, *rates, 0.08, block),
            expected,
            atol=1e-11,
            rtol=0,
        )

    def test_paths(self):
        x = np.array([0.0, 0.1, 0.15, 0.4])
        q = np.array([1, -1, -1, 0])
        panel = Panel(
            2, np.array([0, 1, 0, 1], dtype="i4"), np.arange(5), x, q >= 0, q < 0
        )
        groups = np.array([[[0, 0]], [[0, 1]], [[0, 0]]], dtype="u2")
        plan = schedule(x, q >= 0, ([1, 2], [0.02, 0.12]))
        expected = dense(panel, q, plan, groups, 0.1, 3, 0.04)
        np.testing.assert_allclose(
            panel.posterior(q, plan, groups, 0.1, 3, 0.04), expected, atol=1e-12
        )


class TestNested:
    def test_five_layers(self):
        rng = np.random.default_rng(42)
        n = 27
        x = np.sort(rng.uniform(size=23))
        q = rng.integers(2, size=len(x))
        q[::3] = -1
        g = rng.integers(2, size=(len(x), n))
        ids = np.nonzero(g)[1].astype("i4")
        offsets = np.r_[0, g.sum(1).cumsum()]
        panel = Panel(n, ids, offsets, x, q >= 0, q < 0)
        plan = schedule(x, q >= 0)
        groups = np.array(
            [
                rng.permutation(n) // (2 ** np.arange(5)[:, None])
                for _ in range((q >= 0).sum())
            ],
            dtype="u2",
        )
        expected = dense(panel, q, plan, groups, 0.3, 3, 0.04)
        np.testing.assert_allclose(
            panel.posterior(q, plan, groups, 0.3, 3, 0.04, 5),
            expected,
            rtol=0,
            atol=1e-11,
        )

    def test_changed_tree_labels(self):
        tables = tskit.TableCollection(2)
        for _ in range(4):
            tables.nodes.add_row(flags=1)
        for v in range(2):
            u = tables.nodes.add_row(time=1)
            for s in [0, v + 1]:
                tables.edges.add_row(v, v + 1, u, s)
        tables.sort()
        ts = tables.tree_sequence()
        labels = partitions(ts, [0.5, 1.5], [2])
        for i in [0, 1]:
            row = labels[i, 0]
            np.testing.assert_array_equal(np.flatnonzero(row == row[0]), [0, i + 1])
