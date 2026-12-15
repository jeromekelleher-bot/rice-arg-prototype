"""Common inputs for the all-node rice experiments."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import tskit
from weights_run import base, inputs, pilot

cache = Path("work/allnodes")
out = Path("results/allnodes")
dev = ("pilot", "distal")


@dataclass
class Panel:
    ts: tskit.TreeSequence
    x: np.ndarray
    physical: np.ndarray
    alleles: np.ndarray
    q: np.ndarray
    typed: np.ndarray
    truth: np.ndarray
    beagle: np.ndarray
    bp: np.ndarray
    hazard: np.ndarray


def window(ts, start, stop):
    # All node IDs must survive to preserve the all_nodes denominator.
    left = ts.sites_position[start]
    right = ts.sites_position[stop] if stop < ts.num_sites else ts.sequence_length
    tab = tskit.TableCollection(ts.sequence_length)
    tab.nodes.set_columns(flags=ts.nodes_flags, time=ts.nodes_time)
    edges = (ts.edges_left < right) & (ts.edges_right > left)
    tab.edges.set_columns(
        left=np.maximum(left, ts.edges_left[edges]),
        right=np.minimum(right, ts.edges_right[edges]),
        parent=ts.edges_parent[edges],
        child=ts.edges_child[edges],
    )
    for j in range(start, stop):
        s = ts.site(j)
        k = tab.sites.add_row(s.position, s.ancestral_state)
        ids = {-1: -1}
        for m in s.mutations:
            ids[m.id] = tab.mutations.add_row(
                k, m.node, m.derived_state, parent=ids[m.parent]
            )
    tab.sort()
    return tab.tree_sequence()


def load(name, size=None):
    raw = name.removesuffix("-rematch")
    arm = {"pilot": pilot, "distal": "chr2-left-t24"}.get(raw, raw)
    data, _, cm, _, _ = inputs(arm)
    job = (base / "tuning/a2/arms/uniform" if raw != name else base) / arm
    if raw != name:
        np.testing.assert_array_equal(
            np.load(job / "site_to_vcz.npy"), np.load(base / arm / "site_to_vcz.npy")
        )
        assert (job / "samples.tsv").read_bytes() == (
            base / arm / "samples.tsv"
        ).read_bytes()
    start = len(cm) - 100000 if name == "distal" else 0
    stop = len(cm) if size is None else min(len(cm), start + size)
    part = slice(start, stop)
    path = cache / f"{name}-{stop - start}.trees"
    if start == 0 and stop == len(cm):
        path = job / "result.trees"
    if not path.exists():
        ts = tskit.load(job / "result.trees")
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        sub = window(ts, start, stop)
        sub.dump(path.with_suffix(".tmp"))
        path.with_suffix(".tmp").replace(path)
        del ts, sub
    ts = tskit.load(path)
    pos = data["pos"][part].astype(float)
    np.testing.assert_array_equal(ts.sites_position, pos)
    assert ts.num_samples == 37870
    if arm == pilot:
        beagle = Path("work/gap/beagle.npy")
        mp = base / "tuning/nam-1.map"
    else:
        beagle = Path("work/weights") / arm / "beagle.npy"
        mp = base / "tuning/beagle" / arm / "nam-1.hapmap"
    bp, g = np.loadtxt(mp, skiprows=1, usecols=(1, 3)).T
    unit = 0.04 * 3e6 / ts.num_samples
    x = cm[part] * unit
    # Match the physical map's total hazard on the entire source arm.
    phys = (pos - pos[0]) * unit * np.ptp(cm) / np.ptp(data["pos"])
    return Panel(
        ts,
        x,
        phys,
        data["alleles"][part].copy(),
        data["queries"].reshape(-1, len(cm))[:, part].copy(),
        data["typed"][part].copy(),
        data["truth"][:, part].copy(),
        np.load(beagle, mmap_mode="r")[:, part],
        bp,
        g * unit,
    )
