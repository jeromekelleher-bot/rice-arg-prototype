"""Diploid forward/backward over the batched marginal-tree operators."""

import ctypes as ct
from dataclasses import dataclass
import numpy as np
from an_kernel import Input, Kernel, models


@dataclass
class Prediction:
    gp: np.ndarray
    same: np.ndarray
    logp: float
    reductions: np.ndarray | None = None
    flow: np.ndarray | None = None


class Joint(Kernel):
    def __init__(self, ts, coordinates, rank=2, alleles=None, library=None):
        super().__init__(
            ts,
            coordinates,
            alleles,
            library=library or f"work/joint/r{rank}.so",
            lanes=2 * rank,
            compact=True,
        )
        self.lib.joint.argtypes = [ct.POINTER(Input)] + [ct.c_void_p] * 3

    def predict(
        self,
        y,
        model,
        g,
        local,
        mu,
        block=64,
        adaptive=False,
        trace=False,
        samples=False,
    ):
        op = len(models) if model == "conserving" else models.index(model)
        a = Input(self.n, len(self.x), op, 0, samples, block, g, local, mu, 1e-14)
        query = np.ascontiguousarray(y, dtype="i1")
        assert query.shape == (self.m,) and 0 < mu < 1
        for key, dtype in a._fields_:
            if dtype is ct.c_void_p:
                arr = query if key == "query" else getattr(self, key, None)
                if arr is not None:
                    setattr(a, key, arr.ctypes.data)
        reductions = None
        if adaptive:
            reductions = np.zeros((self.m, 2, 3))
            a.stats = reductions.ctypes.data
        flow = None
        if trace:
            flow = np.zeros((len(self.x), 4))
            a.posterior = flow.ctypes.data
        gp = np.full((self.m, 3), np.nan)
        link = np.full(self.m, np.nan)
        logp = np.zeros(1)
        if self.lib.joint(
            ct.byref(a), gp.ctypes.data, link.ctypes.data, logp.ctypes.data
        ):
            raise ValueError("Joint likelihood failed")
        same = link[y == 1][:-1]
        assert (
            np.isfinite(same).all()
            and np.allclose(gp.sum(axis=1), 1)
            and gp.min() > -1e-8
        )
        return Prediction(gp, same, logp[0], reductions, flow)
