"""Ablate singleton input before matching. Restore the calls after simplification."""

import sys
from pathlib import Path
import numpy as np
import tskit
from tsinfer import pipeline, config
from joint_breakpoints import settings


def infer(seed):
    ref = tskit.load(f"work/joint/loss/{seed}-true.trees")
    g = ref.genotype_matrix()
    remove = np.flatnonzero(g.sum(axis=1) == 1)
    cfg = settings(ref.delete_sites(remove), "map")
    ts = pipeline.run(cfg, num_threads=1)
    cfg.post_process = config.PostProcessConfig()
    ts = pipeline.post_process(ts, cfg)
    # Give restored private sites outside the new marker span the closest tree.
    tables = ts.dump_tables()
    left = ts.edges_left.copy()
    right = ts.edges_right.copy()
    left[left == left.min()] = min(left.min(), ref.sites_position[0])
    right[right == right.max()] = max(right.max(), ref.sites_position[-1] + 1)
    tables.edges.left = left
    tables.edges.right = right
    for j in remove:
        site = tables.sites.add_row(ref.sites_position[j], "0")
        tables.mutations.add_row(site, int(np.argmax(g[j])), "1")
    tables.sort()
    result = tables.tree_sequence()
    np.testing.assert_array_equal(result.sites_position, ref.sites_position)
    np.testing.assert_array_equal(result.genotype_matrix(), g)
    print(seed, ts.num_sites, result.num_trees, flush=True)
    result.dump(Path("work/joint/terminal") / f"{seed}-omit.trees")


if __name__ == "__main__":
    for seed in sys.argv[1:]:
        infer(seed)
