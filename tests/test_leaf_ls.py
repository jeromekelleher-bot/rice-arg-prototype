"""Validate the sparse LS bridge against explicit enumeration of copying paths."""

import itertools
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "scripts"))
from leaf_ls import posterior, subset


@pytest.mark.skipif(not shutil.which("g++"), reason="requires C++ compiler")
def test_bridge(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("work/gap").mkdir(parents=True)
    subprocess.run(
        [
            "g++",
            "-O3",
            "-ffast-math",
            "-shared",
            "-fPIC",
            root / "scripts/leaf_ls.cpp",
            "-o",
            "work/gap/leaf.so",
        ],
        check=True,
    )
    g = np.array([[0, 1, 1], [1, 1, 0], [1, 0, 1], [0, 0, 1], [1, 1, 1], [0, 1, 0]])
    flip = g.mean(axis=1) > 0.5
    minor = g ^ flip[:, None]
    ids = np.where(minor)[1].astype("i4")
    offsets = np.r_[0, minor.sum(axis=1).cumsum()]
    x = np.array([0, 0.1, 0.13, 0.4, 0.65, 1.3])
    paths = np.array(list(itertools.product(range(3), repeat=len(x))))
    stay = np.exp(-np.diff(x))
    prior = np.prod((1 - stay) / 3 + stay * (np.diff(paths, axis=1) == 0), axis=1) / 3
    calls = g[np.arange(len(x)), paths]
    for markers in ([], [2], [1, 3, 4], [0, 5], range(6)):
        typed = np.isin(np.arange(len(x)), list(markers))
        q = np.where(typed, [0, 1, 0, 1, 0, 1], -1)
        weights = prior * np.prod(
            np.where(calls[:, typed] == q[typed], 0.97, 0.03), axis=1
        )
        expected = np.average(calls, axis=0, weights=weights)
        actual = posterior(3, typed, ids, offsets, flip, q[None, :], x, 0.03)
        np.testing.assert_allclose(actual[0], expected, atol=1e-12)
        actual, linear, pruned = posterior(
            3, typed, ids, offsets, flip, q[None, :], x, 0.03, True
        )
        np.testing.assert_allclose(actual[0], expected, atol=1e-12)
        np.testing.assert_allclose(linear[0, typed], expected[typed], atol=1e-12)
        assert np.all((pruned >= 0) & (pruned <= 1))
    keep = np.array([0, 2])
    selected, ends = subset(np.array([0, -1, 1]), ids, offsets)
    np.testing.assert_array_equal(selected, np.where(minor[:, keep])[1])
    np.testing.assert_array_equal(ends[1:], minor[:, keep].sum(axis=1).cumsum())
