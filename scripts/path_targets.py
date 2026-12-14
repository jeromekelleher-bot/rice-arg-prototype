"""Independent WGS targets that were excluded before ancestor generation."""

import json

import numpy as np
import zarr
from ancestor_path import allele_table, checkpoint
from path_groups import cache, sample_ids
from weights_run import base, inputs, pilot


def setup():
    ts = checkpoint()
    data = inputs(pilot)[0]
    table = np.array(allele_table(ts))
    site = np.searchsorted(data["pos"], ts.sites_position)
    np.testing.assert_array_equal(ts.sites_position, data["pos"][site])
    pos = data["pos"][site]
    alleles = data["alleles"][site].astype(str)
    np.testing.assert_array_equal(np.sort(alleles, axis=1), np.sort(table, axis=1))
    flip = table[:, 0] != alleles[:, 0]
    target = json.loads((base / "panel.json").read_text())["masked"]
    assert set(target).isdisjoint(sample_ids(pilot))
    z = zarr.open_group(str(base.parents[1] / "chr2.vcz"), mode="r")
    cols = [list(z["sample_id"][:]).index(s) for s in target]
    rows = np.load(base / pilot / "site_to_vcz.npy")[site]
    gt = z["call_genotype"]
    calls = np.empty((len(target), 2, len(site)), dtype="i1")
    for start in range(0, rows[-1] + 1, gt.chunks[0]):
        i, j = np.searchsorted(rows, [start, start + gt.chunks[0]])
        if i < j:
            calls[:, :, i:j] = gt[start : start + gt.chunks[0]][rows[i:j] - start][
                :, cols
            ].transpose(1, 2, 0)
    assert np.isin(calls, [0, 1]).all()
    np.testing.assert_array_equal(calls.sum(1), data["truth"][:, site])
    typed = data["typed"][site]
    np.testing.assert_array_equal(
        calls[:, :, typed], data["queries"][:, :, site][:, :, typed]
    )
    truth = calls.reshape(-1, len(site)) ^ flip
    # Hide 10% of inference sites with one shared mask for all methods.
    hidden = np.zeros(len(site), bool)
    hidden[
        np.random.default_rng(42).choice(
            np.arange(1, len(site) - 1), len(site) // 10, replace=False
        )
    ] = True
    np.savez(
        cache / "targets.npz",
        names=target,
        truth=truth,
        pos=pos,
        hidden=hidden,
        flip=flip,
    )


if __name__ == "__main__":
    setup()
