"""Cross-check compressed all-node arithmetic against explicit node identities."""

import numpy as np
import pytest
import tskit
import msprime
from adaptive import Adaptive, Mixture
import tsls
from general import Site, Chain, Joint, Matrix, smooth
from overlay import Forest, Vector, mutation_vector, transfer


def decode(tree, vector):
    explicit = dict(zip(vector.nodes, vector.values))
    values = {}
    for u in tree.nodes():
        if tree.parent(u) >= 0 or tree.num_children(u):
            values[u] = explicit.get(u, values.get(tree.parent(u), vector.default))
    return values


class TestOverlay:
    @pytest.fixture
    def ts(self):
        tables = tskit.TableCollection(4)
        for t in (0, 0, 0, 0, 1, 1, 2, 3):
            tables.nodes.add_row(flags=int(t == 0), time=t)
        for left, right, p, children in [
            (0, 1, 4, [0, 1]),
            (0, 1, 5, [2, 3]),
            (1, 2, 6, [0, 1, 2, 3]),
            (2, 4, 4, [1, 2]),
            (2, 4, 6, [0, 3, 4]),
            (3, 4, 7, [6]),
        ]:
            for c in children:
                tables.edges.add_row(left, right, p, c)
        site = tables.sites.add_row(3.5, "0")
        for u, state, parent in [(7, "1", -1), (4, "0", 0), (2, "1", 1), (3, "0", 0)]:
            tables.mutations.add_row(site, u, state, parent=parent)
        tables.sort()
        return tables.tree_sequence()

    def test_returning_node(self, ts):
        v = Vector(np.array([4, 1, 5]), np.array([0.6, 0.7, 0.1]), 0.5)
        diffs = ts.edge_diffs()
        next(diffs)
        tree = ts.first()
        expected = decode(tree, v)
        with Forest(ts) as forest:
            forest.advance(0)
            for diff in diffs:
                tree.next()
                (v,) = transfer(forest, diff, [v])
                expected = {u: expected.get(u, 0.0) for u in tree.nodes()}
                assert decode(tree, v) == expected
        assert expected[4] == 0

    def test_recurrent(self, ts):
        tree = ts.last()
        with Forest(ts) as forest:
            forest.advance(3.5)
            frame = forest.frame([mutation_vector(ts.site(0), "1")])
            assert frame.sums()[0] == 4
            assert frame.subtree(0, 4) == 1
            assert frame.mass.sum() == len(list(tree.nodes()))

    def test_edge_sweep(self):
        ts = msprime.sim_ancestry(
            16, sequence_length=250, recombination_rate=0.03, random_seed=81
        )
        rng = np.random.default_rng(42)
        with Forest(ts) as forest:
            for tree in ts.trees():
                nodes = np.array(list(tree.nodes()))
                forest.advance(tree.interval.left)
                vectors = [
                    Vector(rng.choice(nodes, 7, replace=False), rng.random(7), 0.1)
                    for _ in range(8)
                ]
                vectors.append(Vector(nodes[:3], np.array([1.0, 0.0, 1.0])))
                frame = forest.frame(vectors)
                a = np.array([list(decode(tree, v).values()) for v in vectors])
                assert np.all(frame.mass > 0)
                assert frame.mass.sum() == len(nodes)
                np.testing.assert_allclose(frame.sums(), a.sum(axis=1))
                assert frame.l1(0, 1) == pytest.approx(abs(a[0] - a[1]).sum())
                assert frame.dot(0, 1) == pytest.approx(a[0] @ a[1])
                np.testing.assert_allclose(
                    list(decode(tree, frame.product(0, 1)).values()), a[0] * a[1]
                )
                w = np.ones(9) / 9
                np.testing.assert_allclose(
                    list(decode(tree, frame.combine(w)).values()), w @ a
                )
                left = np.array([0.3, 0.7])
                right = np.array([0.4, 0.6])
                ref = Mixture(left, a[:2], a[2:4]).posterior(
                    Mixture(right, a[4:6], a[6:8]), Site(a[-1], np.ones(3))
                )
                np.testing.assert_allclose(frame.posterior(left, right), ref)
                normal, z = frame.normalise()
                np.testing.assert_allclose(normal @ frame.mass, 1)
                frame.rows = normal
                short = Adaptive(0, 1)
                short(frame.mixture(left), 0, False)
                full = Adaptive(0, 1)
                dense = a / z[:, None]
                full(Mixture(left, dense[:2], dense[2:4]), 0, False)
                assert short.history[0].bound == pytest.approx(full.history[0].bound)

    def test_explicit_haploid_engine(self, ts):
        # The returning donor 4 must not retain its path from site 0.
        tables = ts.dump_tables()
        for x, u in [(0.2, 4), (0.7, 1), (2.3, 4), (2.8, 0)]:
            j = tables.sites.add_row(x, "0")
            tables.mutations.add_row(j, u, "1")
        tables.sort()
        ts = tables.tree_sequence()
        g = np.array([1, -1, 1, -1, 2], dtype="i1")
        r = np.array([0.0, 0.04, 0.12, 0.17, 0.08])
        mu = np.where(g < 0, 0.0, 0.05)
        engine = tsls.AlleleProbabilities(tsls.Index(ts), model="tree_nodes")
        pairs = []
        weights = []
        for bit in (0, 1):
            h = np.array([0, -1, bit, -1, 1], dtype="i1")
            k = h.copy()
            k[g == 1] = 1 - h[g == 1]
            p, a = engine.run(h, r, mu)
            q, b = engine.run(k, r, mu)
            pairs.append(
                np.column_stack(
                    (
                        p[:, 0] * q[:, 0],
                        p[:, 0] * q[:, 1] + p[:, 1] * q[:, 0],
                        p[:, 1] * q[:, 1],
                    )
                )
            )
            weights.append(np.prod(a * b))
        sites = []
        steps = []
        prev = None
        alive = set()
        for tree in ts.trees():
            nodes = list(tree.nodes())
            alive.intersection_update(nodes)
            for site in tree.sites():
                i = site.id
                if prev is not None:
                    keep = np.equal.outer(prev, nodes) * np.isin(nodes, list(alive))
                    steps.append(Matrix((1 - r[i]) * keep + r[i] / len(nodes)))
                prev = nodes
                alive = set(nodes)
                v = mutation_vector(site, "1")
                p = np.array(list(decode(tree, v).values()))
                gl = np.ones(3) if g[i] < 0 else np.eye(3)[g[i]]
                sites.append(Site(mu[i] + (1 - 2 * mu[i]) * p, gl))
        n = len(sites[0].p)
        chain = Chain(np.full(n, 1 / n), sites, steps)
        for start in (Joint.start, Mixture.start):
            result = smooth(chain, start)
            assert result.log_likelihood == pytest.approx(np.log(2 * sum(weights)))
            assert result.same[0] == pytest.approx(weights[0] / sum(weights))
            expected = np.average(pairs, axis=0, weights=weights)
            np.testing.assert_allclose(
                result.gp[g < 0], expected[g < 0], atol=1e-12, rtol=0
            )
