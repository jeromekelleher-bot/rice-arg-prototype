"""Extract a central 100K inference-site window per chromosome 3 arm."""

import argparse
import json

import numpy as np
import tskit
import zarr
from ancestor_path import allele_table
from path_groups import cache, sample_ids
from weights_run import base, root


def extract(arm):
    job = base / arm
    (path,) = (job / "ancestor-checkpoint").glob("group_*.trees")
    ts = tskit.load(path)
    start = (ts.num_sites - 100000) // 2
    end = start + 100000
    left, right = ts.sites_position[[start, end]]
    # Preserve the full node set and coordinates for all_nodes. Retain
    # only the edges and mutations needed in this matching window.
    tables = tskit.TableCollection(ts.sequence_length)
    tables.nodes.set_columns(flags=ts.nodes_flags, time=ts.nodes_time)
    edges = (ts.edges_left < right) & (ts.edges_right > left)
    tables.edges.set_columns(
        left=np.maximum(ts.edges_left[edges], left),
        right=np.minimum(ts.edges_right[edges], right),
        parent=ts.edges_parent[edges],
        child=ts.edges_child[edges],
    )
    for j in range(start, end):
        s = ts.site(j)
        (u,) = s.mutations
        k = tables.sites.add_row(s.position, s.ancestral_state)
        tables.mutations.add_row(k, u.node, u.derived_state)
    del ts
    tables.sort()
    part = tables.tree_sequence()
    print(path, part.num_sites, part.num_nodes, part.num_edges, left, right, flush=True)
    part.dump(cache / f"{arm}.trees")


def targets(arm):
    ts = tskit.load(cache / f"{arm}.trees")
    data = np.load(root / f"{arm}.npz")
    site = np.searchsorted(data["pos"], ts.sites_position)
    np.testing.assert_array_equal(ts.sites_position, data["pos"][site])
    alleles = data["alleles"][site].astype(str)
    states = np.asarray(allele_table(ts))
    np.testing.assert_array_equal(np.sort(alleles, axis=1), np.sort(states, axis=1))
    flip = states[:, 0] != alleles[:, 0]
    target = json.loads((base / "panel.json").read_text())["masked"]
    assert set(target).isdisjoint(sample_ids(arm))
    z = zarr.open_group(str(base.parents[1] / "chr3.vcz"), mode="r")
    ids = list(z["sample_id"][:])
    columns = [ids.index(s) for s in target]
    rows = np.load(base / arm / "site_to_vcz.npy")[site]
    gt = z["call_genotype"]
    width = gt.chunks[0]
    calls = np.empty((len(target), 2, len(site)), dtype="i1")
    for start in range(rows[0] // width * width, rows[-1] + 1, width):
        i, j = np.searchsorted(rows, [start, start + width])
        if i < j:
            calls[:, :, i:j] = gt[start : start + width][rows[i:j] - start][
                :, columns
            ].transpose(1, 2, 0)
    np.testing.assert_array_equal(calls.sum(1), data["truth"][:, site])
    assert np.isin(calls, [0, 1]).all()
    np.savez(
        cache / f"{arm}.npz",
        truth=calls.reshape(-1, len(site)) ^ flip,
        pos=ts.sites_position,
        hidden=np.zeros(len(site), bool),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("arm", choices=["chr3-left-t34", "chr3-right-t30"])
    arm = parser.parse_args().arm
    extract(arm)
    targets(arm)
