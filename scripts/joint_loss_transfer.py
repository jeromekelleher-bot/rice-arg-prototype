"""Transfer the persistent parent intervention to the earlier 2 Mb panels."""

from pathlib import Path
import sys
import numpy as np
import tskit

from joint_loss import metrics, pendant
import known

if __name__ == "__main__":
    for seed in map(int, sys.argv[1:]):
        panel = known.simulate(2048, seed, "growth-dense")
        ts = tskit.load(Path("work/joint/breakpoints/large") / f"{seed}-map.trees")
        np.testing.assert_array_equal(ts.sites_position, panel.ref.sites_position)
        for mode in ["map", "tip-map"]:
            source = ts if mode == "map" else pendant(ts)
            for row in metrics(source, seed, mode, panel.targets, panel.donors):
                print(*row, sep=",", flush=True)
