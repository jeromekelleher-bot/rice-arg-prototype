"""Small independent checks on the sample matcher and event accounting."""

import itertools
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import tskit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import ancestor_path
import path_events
from ancestor_path import Index, prepare


@pytest.fixture
def binaries(tmp_path, monkeypatch):
    for source, name in [("ancestor_path", "path"), ("path_groups", "groups")]:
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-shared",
                "-fPIC",
                f"scripts/{source}.cpp",
                "-o",
                tmp_path / f"{name}.so",
            ],
            check=True,
        )
    monkeypatch.setattr(ancestor_path, "libpath", tmp_path / "path.so")
    monkeypatch.setattr(path_events, "cache", tmp_path)
    return tmp_path


def trees():
    tables = tskit.TableCollection(5)
    for t in [5, 4, 3, 2, 1, 1]:
        tables.nodes.add_row(time=t)
    for a, b, u, v in [
        (0, 5, 0, 1),
        (0, 5, 1, 2),
        (0, 5, 1, 3),
        (0, 2, 2, 4),
        (2, 3, 2, 5),
        (3, 5, 3, 4),
    ]:
        tables.edges.add_row(a, b, u, v)
    for j, u in enumerate([4, 3, 5, 4, 3]):
        s = tables.sites.add_row(j, "A")
        tables.mutations.add_row(s, u, "T")
    tables.sort()
    return tables.tree_sequence()


class TestViterbi:
    def test_explicit(self, binaries):
        ts = trees()
        cap = 2
        prepare(ts, cap, binaries)
        idx = Index(binaries)
        groups = []
        donors = []
        alleles = []
        for j, s in enumerate(ts.sites()):
            tree = ts.at(j)
            nodes = list(tree.nodes(0))
            donors.append(nodes)
            clade = {}
            for u in nodes:
                v = u
                while (
                    tree.parent(v) >= 0 and len(list(tree.nodes(tree.parent(v)))) <= cap
                ):
                    v = tree.parent(v)
                clade[u] = v
            groups.append(clade)
            alleles.append(
                {u: int(tree.is_descendant(u, s.mutations[0].node)) for u in nodes}
            )
        r = np.array([0.0, 0.05, 0.1, 0.02, 0.1])
        for g, l in [(1, 0), (0.1, 3), (2, 1)]:
            for q in [np.array([1, 0, 1, 1, 1]), np.array([1, -1, 0, 1, 0])]:
                mu = 0.005

                def score(path, g=g, l=l, q=q, mu=mu):
                    value = 0.0
                    for j, v in enumerate(path):
                        if j:
                            u = path[j - 1]
                            a, b = (1 - r[j]) ** g, (1 - r[j]) ** l
                            p = (1 - a) / ts.num_nodes
                            if groups[j].get(u) == groups[j][v]:
                                p += (
                                    a
                                    * (1 - b)
                                    / list(groups[j].values()).count(groups[j][v])
                                )
                            if u == v:
                                p += a * b
                            value += np.log(p)
                        if q[j] >= 0 and q[j] != alleles[j][v]:
                            value += np.log(mu / (1 - mu))
                    return value

                result = idx.decode(q, r, g, l, mu)
                best = max(score(p) for p in itertools.product(*donors))
                np.testing.assert_allclose(
                    [result.score, score(result.parent)], best, rtol=0, atol=1e-10
                )


class TestPopulation:
    def test_leave_out_diploid(self, binaries):
        tables = tskit.TableCollection(3)
        for t in [3, 2, 2]:
            tables.nodes.add_row(time=t)
        for u in [1, 2]:
            tables.edges.add_row(0, 3, 0, u)
        for j in range(22):
            u = tables.nodes.add_row(flags=1)
            if j < 2:
                for a, p in enumerate([1, 2, 1]):
                    tables.edges.add_row(a, a + 1, p, u)
            else:
                tables.edges.add_row(0, 3, 1 if j < 12 else 2, u)
        tables.sort()
        labels = np.tile(np.array([1, 1] + [0] * 10 + [1] * 10, dtype="i4"), (3, 1))
        samples, pos, sides = path_events.events(tables.tree_sequence(), labels)
        np.testing.assert_array_equal(np.sort(samples), [0, 0, 1, 1])
        np.testing.assert_array_equal(pos, [1, 1, 2, 2])
        np.testing.assert_array_equal(
            sides[:, :, :2],
            np.repeat(np.array([[[0, 1]], [[0, 1]], [[1, 0]], [[1, 0]]]), 3, axis=1),
        )
        np.testing.assert_array_equal(sides[:, :, 2], -1)
