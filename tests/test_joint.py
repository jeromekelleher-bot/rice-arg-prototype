import sys
import subprocess
from pathlib import Path
import numpy as np
import msprime
import pytest

sys.path.insert(0, str(Path("scripts").resolve()))
sys.path.insert(0, str(Path("diploid").resolve()))
import an_reference as ref
import general
import adaptive
from joint_model import Joint


def exact(ts, y, mode, g, local, mu, reduce=False, samples=False):
    def coord(x):
        return x * 0.003

    it = ref.steps(
        ts,
        coord,
        y,
        "global" if mode == "conserving" else mode,
        "global",
        g,
        local,
        mu,
        samples=samples,
    )
    sites = []
    steps = []
    ids = []
    last = []
    prev = 0.0
    alive = set()
    for e in it:
        if mode == "conserving" and sites:
            alive &= set(e.ids)
            if e.site < 0:
                continue
            stay = np.exp(-g * (coord(ts.sites_position[e.site]) - prev))
            t = np.full((len(last), len(e.ids)), 1 / len(e.ids))
            for i, u in enumerate(last):
                if u in alive:
                    t[i] *= 1 - stay
                    t[i, e.ids == u] += stay
            steps.append(general.Matrix(t))
        elif sites:
            steps.append(general.Matrix(e.matrix))
        if mode == "conserving":
            alive = set(e.ids)
            last = e.ids
            prev = coord(ts.sites_position[e.site])
        if e.site >= 0:
            ids.append(len(sites))
        call = y[e.site] if e.site >= 0 else -1
        p = e.allele if call == -1 else mu + (1 - 2 * mu) * e.allele
        sites.append(general.Site(p, np.ones(3) if call == -1 else np.eye(3)[call]))
    n = len(sites[0].p)
    chain = general.Chain(np.full(n, 1 / n), sites, steps)
    if reduce:
        policy = adaptive.Adaptive(0.001, 2)

        def anchors(state, i, backward):
            return policy(state, i, backward) if sites[i].anchor else state

        a = general.smooth(chain, adaptive.Mixture.start, anchors)
    else:
        a = general.smooth(chain)
    return a.gp[ids], a.same, a.log_likelihood


class TestJoint:
    @pytest.fixture(scope="class")
    @classmethod
    def solver(cls, tmp_path_factory):
        dest = tmp_path_factory.mktemp("joint") / "test.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O2",
                "-shared",
                "-fPIC",
                "scripts/joint.cpp",
                "-o",
                str(dest),
            ],
            check=True,
        )
        ts = msprime.sim_ancestry(
            3,
            sequence_length=300,
            population_size=100,
            recombination_rate=0.0003,
            random_seed=9,
        )
        ts = msprime.sim_mutations(ts, rate=0.0003, model="binary", random_seed=10)
        return ts, Joint(ts, lambda x: x * 0.003, library=dest)

    @pytest.mark.parametrize("model", ["conserving", "global", "hierarchy", "grand"])
    @pytest.mark.parametrize("block", [1, 23, 500])
    def test_exact(self, solver, model, block):
        ts, engine = solver
        y = np.full(ts.num_sites, -1)
        y[[0, 5, 8, 13, -1]] = [1, 0, 2, 1, 0]
        params = (model, 2, 0 if model in ("global", "conserving") else 3, 0.02)
        gp, same, logp = exact(ts, y, *params)
        p = engine.predict(y, *params, block)
        np.testing.assert_allclose(p.gp, gp, atol=1e-10, rtol=0)
        np.testing.assert_allclose(p.same, same, atol=1e-10, rtol=0)
        assert abs(p.logp - logp) < 1e-10

    @pytest.mark.parametrize("samples", [False, True])
    def test_adaptive(self, solver, samples):
        ts, engine = solver
        y = np.full(ts.num_sites, -1)
        y[[0, 5, 8, 13, 16, -1]] = [1, 1, 1, 1, 0, 1]
        params = ("hierarchy", 2, 3, 0.02)
        gp, _, logp = exact(ts, y, *params, reduce=True, samples=samples)
        p = engine.predict(y, *params, adaptive=True, samples=samples)
        np.testing.assert_allclose(p.gp, gp, atol=1e-10, rtol=0)
        assert abs(p.logp - logp) < 1e-10
        assert p.reductions[:, :, 0].max() == 2
        assert p.reductions[:, :, 2].sum() > 0

    def test_posterior_events_without_observations(self, solver):
        ts, engine = solver
        calls = np.full(ts.num_sites, -1)
        p = engine.predict(calls, "hierarchy", 2, 3, 0.02, trace=True)
        assert np.all(p.flow >= -1e-12)
        assert np.all(p.flow <= 1 + 1e-12)
        # With missing calls no downstream evidence reweights global clocks.
        np.testing.assert_allclose(
            p.flow[1:, 2], -np.expm1(-2 * np.diff(engine.x)), atol=1e-12
        )
        tree = ts.at(ts.sites_position[0])
        assert p.flow[0, 0] == pytest.approx(
            1 - ts.num_samples / len(list(tree.nodes()))
        )
        q = engine.predict(calls, "hierarchy", 2, 3, 0.02)
        np.testing.assert_allclose(p.gp, q.gp, atol=1e-11)

    @pytest.mark.parametrize("local", [0, 3])
    def test_sample_subtrees(self, solver, local):
        ts, engine = solver
        y = np.full(ts.num_sites, -1)
        y[[0, 5, 8, 13, -1]] = [1, 0, 2, 1, 0]
        params = ("hierarchy", 2, local, 0.02)
        gp, same, logp = exact(ts, y, *params, samples=True)
        p = engine.predict(y, *params, samples=True)
        np.testing.assert_allclose(p.gp, gp, atol=1e-10, rtol=0)
        np.testing.assert_allclose(p.same, same, atol=1e-10, rtol=0)
        assert abs(p.logp - logp) < 1e-10
