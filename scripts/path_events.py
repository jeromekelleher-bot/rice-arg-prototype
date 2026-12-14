"""Measure population consistency on each side of inferred sample switches."""

import argparse
import ctypes

import numpy as np
import tskit
from path_groups import cache, counts, labels_for, sample_ids, write
from weights_inputs import base
from weights_run import pilot


def events(ts, labels, external=False):
    first = int(ts.samples()[0])
    refs = labels.shape[1]
    query = first + refs if external else first
    np.testing.assert_array_equal(ts.samples(), np.arange(first, ts.num_nodes))
    assert 0 < refs <= len(ts.samples()) and refs % 2 == 0 and labels.shape == (3, refs)
    assert np.all(labels >= 0) and all(max(row) < k for row, k in zip(labels, counts))
    assert not np.any(ts.edges_parent >= first)
    capacity = int(np.count_nonzero(ts.edges_child >= query))
    samples = np.empty(capacity, dtype="i4")
    positions = np.empty_like(samples)
    sides = np.empty((capacity, 3, 3), dtype="i1")
    lib = ctypes.CDLL(str(cache / "groups.so")).changes
    lib.argtypes = (
        [ctypes.c_int] * 5
        + [ctypes.c_void_p] * 7
        + [ctypes.c_int]
        + [ctypes.c_void_p] * 3
    )
    arrays = [
        labels,
        ts.edges_left,
        ts.edges_right,
        ts.edges_parent,
        ts.edges_child,
        ts.indexes_edge_insertion_order,
        ts.indexes_edge_removal_order,
    ]
    assert all(
        a.dtype == np.dtype(d) and a.flags.c_contiguous
        for a, d in zip(arrays, ["i4", "f8", "f8"] + ["i4"] * 4)
    )
    n = lib(
        ts.num_nodes,
        ts.num_edges,
        first,
        refs,
        query,
        *(a.ctypes.data for a in arrays),
        capacity,
        samples.ctypes.data,
        positions.ctypes.data,
        sides.ctypes.data,
    )
    assert 0 <= n <= capacity
    return samples[:n], positions[:n], sides[:n]


def expected(a, b, block, k):
    # Exact expected same-group fraction after random pairing within each block.
    left = np.bincount(block * k + a, minlength=(int(block.max()) + 1) * k).reshape(
        -1, k
    )
    right = np.bincount(block * k + b, minlength=left.size).reshape(-1, k)
    return ((left * right).sum(1) / np.maximum(1, left.sum(1))).sum() / len(a)


def summarize(name, samples, positions, sides, labels):
    rows = []
    for i, k in enumerate(counts):
        common = sides[:, i, 2]
        both = (sides[:, i, :2] >= 0).all(1)
        if not both.any():
            continue
        a, b = sides[both, i, :2].T
        a = a.astype("i4")
        b = b.astype("i4")
        focal = labels[i, samples[both]]
        block = positions[both] // 50000
        rows.append(
            {
                "name": name,
                "k": k,
                "total": len(samples),
                "parents_present": int(np.count_nonzero(common != -2)),
                "enclosing_group": int(np.count_nonzero(common >= 0)),
                "enclosing_focal": int(np.count_nonzero(common == labels[i, samples])),
                "assigned": len(a),
                "within": np.mean(a == b),
                "both_focal": np.mean((a == focal) & (b == focal)),
                "null_block": expected(a, b, block, k),
                "null_block_focal": expected(a, b, block * k + focal, k),
            }
        )
    return rows


def analyze(arm, source):
    db = base / arm
    if source == "uniform":
        db = base / "tuning/a2" / ("uniform" if arm == pilot else "arms/uniform/" + arm)
    ts = tskit.load(db / "matched.trees")
    labels = labels_for(arm)
    ids = sample_ids(arm)
    assert ts.num_samples == labels.shape[1]
    for j, u in enumerate(ts.samples()):
        meta = ts.node(u).metadata
        assert meta["sample_id"] == ids[j // 2] and meta["ploidy_index"] == j % 2
    values = events(ts, labels)
    name = arm + "-" + source
    rows = summarize(name, *values, labels)
    print(rows[1], flush=True)
    write("events-" + name, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("arm")
    parser.add_argument("source", choices=["default", "uniform"])
    args = parser.parse_args()
    analyze(args.arm, args.source)
