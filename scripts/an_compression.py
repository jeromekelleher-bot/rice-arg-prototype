"""Compare the full and compressed posterior on the same phased queries."""

import csv
import time

import numpy as np
from an_data import dev, load, out
from an_kernel import Kernel


def benchmark(siblings=False):
    with (out / ("siblings.csv" if siblings else "compression.csv")).open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "interval",
                "model",
                "departure",
                "tile_cpu_s",
                "full_cpu_s",
                "max_abs_error",
            ]
        )
        for name in dev:
            a = load(name, 2000)
            k = Kernel(
                a.ts,
                lambda p, a=a: np.interp(p, a.bp, a.hazard),
                a.alleles,
                "work/allnodes/tiles.so",
                compact=siblings,
            )
            for model, policy in (
                [
                    ("grand", "global"),
                    ("diffusion", "lineage"),
                    ("gnn", "loss"),
                    ("parent", "global"),
                ]
                if siblings
                else [
                    ("hierarchy", "global"),
                    ("raw_hierarchy", "lineage"),
                    ("global", "loss"),
                ]
            ):
                predictions = []
                elapsed = []
                for tiled in [True, False]:
                    start = time.thread_time()
                    result = k.run(
                        a.q[:4], model, policy, 1, 1, 0.08, tiled=tiled, block=40
                    )
                    elapsed.append(time.thread_time() - start)
                    predictions.append(result.prediction)
                diff = np.max(abs(predictions[0] - predictions[1]))
                assert diff < 1e-9
                w.writerow([name, model, policy, *elapsed, diff])


if __name__ == "__main__":
    benchmark()
    benchmark(True)
