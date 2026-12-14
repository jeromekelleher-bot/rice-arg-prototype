"""Reinsert held-out sample paths with tsinfer and audit copying errors."""

import argparse
import ctypes

import numpy as np
import tskit
from ancestor_path import Index, allele_table, checkpoint, folder, integer, libpath, ptr
from path_events import events, summarize
from path_groups import cache, counts, labels_for, write
from path_match import models, mu, query_data, recombination
from tsinfer.config import MatchJob
from tsinfer.matching import (
    MatchResult,
    Mutation,
    PathSegment,
    check_ultimate_root,
    extend_ts,
)
from tsinfer.vcz import AlleleMapper
from weights_run import pilot


def describe(index, paths):
    fn = ctypes.CDLL(str(libpath)).describe
    fn.argtypes = [integer] * 3 + [ptr] * 9
    assert paths.dtype == np.int32 and paths.flags.c_contiguous
    assert paths.shape[1] == len(index.pos)
    pred = np.empty(paths.shape, dtype="i1")
    same = np.empty_like(pred)
    size = np.empty(paths.shape, dtype="i2")
    arrays = [
        index.rows,
        index.offset,
        index.count,
        index.left,
        index.right,
        paths,
        pred,
        same,
        size,
    ]
    status = fn(index.n, len(index.pos), len(paths), *(a.ctypes.data for a in arrays))
    assert status == 0
    return pred, same, size


def likelihood(q, r, index, paths, method, pred, same, size):
    g, l = models[method]
    d = np.log1p(-r)
    global_prob = -np.expm1(g * d) / index.n
    local_prob = np.exp(g * d) * -np.expm1(l * d)
    diag = np.exp((g + l) * d)
    switch = np.diff(paths, axis=1) != 0
    value = (
        global_prob[1:]
        + (same[:, 1:] == 1) * local_prob[1:] / size[:, 1:]
        + (~switch) * diag[1:]
    )
    return np.log(value).sum(1) + np.count_nonzero(
        (q >= 0) & (q != pred), axis=1
    ) * np.log(mu / (1 - mu))


def insert(ts, names, query, paths, pred, mapper):
    """Reuse the actual tsinfer group extension and mutation placement."""
    check_ultimate_root(ts)
    pos = ts.sites_position
    paired = []
    for j, (h, path, p) in enumerate(zip(query, paths, pred)):
        job = MatchJob(
            j,
            "rice",
            str(names[j // 2]),
            j % 2,
            0.0,
            int(pos[0]),
            int(pos[-1]) + 1,
            4183,
        )
        cuts = np.r_[0, np.flatnonzero(np.diff(path)) + 1]
        bounds = np.r_[0.0, pos[cuts[1:]], ts.sequence_length]
        parts = [
            PathSegment(float(a), float(b), int(path[i]))
            for a, b, i in zip(bounds, bounds[1:], cuts)
        ]
        mutations = [
            Mutation(float(pos[i]), int(h[i]))
            for i in np.flatnonzero((h >= 0) & (p != h))
        ]
        paired.append((job, MatchResult(parts, mutations)))
    return extend_ts(ts, paired_results=paired, allele_mapper=mapper)


def audit(method, mask, limit):
    name = method + ("-masked" if mask else "-full")
    data = np.load(cache / "targets.npz")
    q, pos = query_data(mask)
    q = q[:limit]
    index = Index()
    r = recombination(pos)
    raw = [dict(np.load(cache / name / f"{j}.npz")) for j in range(limit)]
    paths = np.stack([a["path"] for a in raw])
    pred, same, size = describe(index, paths)
    score = likelihood(q, r, index, paths, method, pred, same, size)
    if method in ["uniform", "local", "split"]:
        np.testing.assert_allclose(
            score, [a["score"] for a in raw], rtol=1e-10, atol=1e-7
        )
    # tsinfer's ultimate root encodes the same alleles as node 1.
    paths[paths == 0] = 1
    change = paths[:, 1:] != paths[:, :-1]
    reference = checkpoint()
    mapper = AlleleMapper(reference.num_sites, allele_table(reference))
    ts = insert(reference, data["names"], q, paths, pred, mapper)
    expected = np.where(q == -1, pred, q)
    # The checkpoint has exactly one mutation per site. Recoded sample
    # mutations back to ancestral 0 preserve this genotype coding.
    np.testing.assert_array_equal(ts.genotype_matrix().T, expected)
    ts.dump(cache / (name + ".trees"))
    truth = data["truth"][:limit]
    rows = []
    for j in range(limit):
        hidden = q[j] < 0
        rows.append(
            {
                "hap": j,
                "cpu": float(raw[j]["cpu"]),
                "links": int(raw[j]["links"]),
                "score": score[j],
                "switches": change[j].sum(),
                "same": (change[j] & (same[j, 1:] == 1)).sum(),
                "departed": (change[j] & (same[j, 1:] < 0)).sum(),
                "mutations": ((q[j] != pred[j]) & ~hidden).sum(),
                "hidden": hidden.sum(),
                "errors": ((truth[j] != pred[j]) & hidden).sum(),
            }
        )
    write("paths-" + name, rows)
    if not mask:
        # Attach identical paths to the full sample panel only for evaluating
        # population composition. Targets never enter the reference counts.
        reference = tskit.load(folder / "uniform/matched.trees")
        augmented = insert(reference, data["names"], q, paths, pred, mapper)
        labels = labels_for(pilot)
        target = np.load(cache / "groups3.npz")
        groups = np.stack([target["target" + str(k)] for k in counts]).repeat(2, axis=1)
        vals = events(augmented, labels, external=True)
        assert len(vals[0]) == change.sum()
        write("held-" + name, summarize(name, *vals, groups))
    print(
        name,
        len(paths),
        change.sum(),
        np.sum([row["mutations"] for row in rows]),
        np.sum([row["errors"] for row in rows]),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("method", choices=models)
    parser.add_argument("--mask", action="store_true")
    parser.add_argument("--limit", type=int, default=100)
    args = parser.parse_args()
    audit(args.method, args.mask, args.limit)
