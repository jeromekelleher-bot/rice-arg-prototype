"""Experimental, sample-only copying with piecewise refresh probabilities."""

import ctypes

import numpy as np
from leaf_ls import check_index


def regions(pos, centers):
    return np.searchsorted((centers[:-1] + centers[1:]) / 2, pos).astype("i4")


def posterior(
    n,
    carriers,
    offsets,
    flip,
    query,
    x,
    error,
    region,
    panel,
    background=0.0,
    hard=False,
):
    # A row is an empirical distribution. Repeated IDs contribute once per occurrence.
    check_index(n, carriers, offsets)
    m = len(query)
    if hard and background:
        raise ValueError("Hard exit requires zero background")
    panel = np.ascontiguousarray(panel, dtype="i4")
    region = np.ascontiguousarray(region, dtype="i4")
    x = np.ascontiguousarray(x, dtype="f8")
    if not (
        panel.ndim == 2
        and panel.size
        and panel.min() >= 0
        and panel.max() < n
        and region.shape == x.shape == query.shape == flip.shape == (m,)
        and len(offsets) == m + 1
        and region.min() >= 0
        and region.max() < len(panel)
        and 0 <= background <= 1
        and 0 < error < 1
        and np.all(np.diff(x) >= 0)
        and flip.dtype == bool
        and np.isin(query, [-1, 0, 1]).all()
    ):
        raise ValueError("Invalid panel or observation array")
    q = np.ascontiguousarray(np.where(query < 0, -1, query ^ flip), dtype="i1")
    breaks = np.flatnonzero(np.diff(region))
    knots = np.unique(
        np.r_[0, m - 1, breaks, breaks + 1, np.flatnonzero(q >= 0)]
    ).astype("i4")
    result = np.empty(m)
    fn = ctypes.CDLL("work/subtrees/weighted.so").weighted
    ptr = ctypes.c_void_p
    fn.argtypes = (
        [ctypes.c_int] * 4 + [ptr] * 7 + [ctypes.c_double] * 2 + [ctypes.c_int, ptr]
    )
    code = fn(
        n,
        m,
        len(knots),
        panel.shape[1],
        *(a.ctypes.data for a in (knots, region, panel, carriers, offsets, q, x)),
        error,
        background,
        int(hard),
        result.ctypes.data,
    )
    if (
        code
        or not np.isfinite(result).all()
        or result.min() < -1e-7
        or result.max() > 1.0000001
    ):
        raise ArithmeticError("Invalid weighted posterior")
    result[flip] = 1 - result[flip]
    return result


def all_nodes(active, states, query, x, error, preferred, background=0.0, hard=False):
    """Dense small-tree reference, conserving mass as active nodes disappear."""
    if hard and background:
        raise ValueError("Hard exit requires zero background")
    if np.any(preferred & ~active) or np.any(preferred.sum(1) == 0):
        raise ValueError("Expected nonempty active preferred sets")
    pi = (1 - background) * preferred / preferred.sum(1)[
        :, None
    ] + background * active / active.sum(1)[:, None]
    allowed = preferred if hard else active
    stay = np.exp(-np.diff(x, prepend=x[0]))[:, None] * allowed
    emit = np.where(
        query[:, None] < 0, 1, np.where(states == query[:, None], 1 - error, error)
    )
    f = np.empty_like(pi)
    for j in range(len(x)):
        if j == 0:
            f[j] = pi[j]
        else:
            retained = f[j - 1] * stay[j]
            f[j] = retained + (1 - retained.sum()) * pi[j]
        f[j] *= emit[j]
        f[j] /= f[j].sum()
    b = np.ones(pi.shape[1])
    for j in reversed(range(len(x))):
        f[j] *= b
        f[j] /= f[j].sum()
        v = b * emit[j]
        b = stay[j] * v + (1 - stay[j]) * np.dot(pi[j], v)
        b /= b.max()
    return (f * (states == 1)).sum(1)
