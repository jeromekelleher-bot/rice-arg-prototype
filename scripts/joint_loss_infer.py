"""Infer from donor haplotypes only, in the tsinfer development environment."""

import sys
import time
from pathlib import Path
import tskit
import numpy as np
from tsinfer import pipeline, config
from joint_breakpoints import settings

cache = Path("work/joint/loss")
for seed in sys.argv[1:]:
    start = time.monotonic()
    ref = tskit.load(cache / f"{seed}-true.trees")
    cfg = settings(ref, "map")
    raw = pipeline.run(cfg, num_threads=1)
    raw.dump(cache / f"{seed}-raw.trees")
    cfg.post_process = config.PostProcessConfig()
    cfg.augment_sites = config.AugmentSitesConfig(sources=["ref"])
    ts = pipeline.augment_sites(pipeline.post_process(raw, cfg), cfg)
    np.testing.assert_array_equal(ts.genotype_matrix(), ref.genotype_matrix())
    ts.dump(cache / f"{seed}-map.trees")
    print(seed, ts.num_nodes, ts.num_trees, time.monotonic() - start, flush=True)
