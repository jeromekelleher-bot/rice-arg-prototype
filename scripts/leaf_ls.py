"""Call leaf_ls.cpp with minor-allele carrier lists."""

import ctypes

import numpy as np


def check_index(n, carriers, offsets):
    # These are passed to C++ as raw pointers.
    if not (
        n > 0
        and offsets.dtype == np.int64
        and carriers.dtype == np.int32
        and offsets.ndim == carriers.ndim == 1
        and offsets.flags.c_contiguous
        and carriers.flags.c_contiguous
        and len(offsets) > 1
        and offsets[0] == 0
        and offsets[-1] == len(carriers)
        and np.all(np.diff(offsets) >= 0)
        and (not len(carriers) or (carriers.min() >= 0 and carriers.max() < n))
    ):
        raise ValueError("Invalid sparse carrier list")


def posterior(
    n, typed, carriers, offsets, flip, queries, x, error, approximations=False
):
    fn = ctypes.CDLL("work/gap/leaf.so").leaf
    fn.restype = None
    ptr = ctypes.c_void_p
    fn.argtypes = [ctypes.c_int] * 3 + [ptr] * 5 + [ctypes.c_double, ptr, ptr, ptr]
    markers = np.flatnonzero(typed).astype("i4")
    x = np.ascontiguousarray(x, dtype="f8")
    check_index(n, carriers, offsets)
    assert len(x) == len(typed) == len(offsets) - 1 == queries.shape[1]
    assert flip.shape == typed.shape == x.shape and x.ndim == 1 and flip.dtype == bool
    assert queries.ndim == 2 and np.isin(queries[:, markers], [0, 1]).all()
    assert np.isfinite(x).all() and np.all(np.diff(x) > 0) and 0 < error < 1
    q = np.ascontiguousarray(queries ^ flip, dtype="i1")
    out = np.empty(q.shape)
    extra = [np.empty_like(out) for _ in range(2)] if approximations else []
    for i, (h, p) in enumerate(zip(q, out)):
        args = [a[i].ctypes.data for a in extra] or [None, None]
        fn(
            n,
            len(x),
            len(markers),
            *(a.ctypes.data for a in (markers, carriers, offsets, h, x)),
            error,
            p.ctypes.data,
            *args,
        )
    for a in [out, *extra]:
        a[:, flip] = 1 - a[:, flip]
    if extra:
        return out, *extra
    return out


def subset(lookup, carriers, offsets):
    lookup = np.ascontiguousarray(lookup, dtype="i4")
    check_index(len(lookup), carriers, offsets)
    fn = ctypes.CDLL("work/gap/leaf.so").subset
    fn.restype = None
    fn.argtypes = [ctypes.c_int] + [ctypes.c_void_p] * 5
    output = np.empty(len(carriers), dtype="i4")
    ends = np.empty_like(offsets)
    fn(
        len(offsets) - 1,
        *(a.ctypes.data for a in (lookup, carriers, offsets, output, ends)),
    )
    return output[: ends[-1]], ends
