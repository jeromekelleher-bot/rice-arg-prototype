"""Cross-check eight-lane replay against saved development batches."""

import csv
import time

import numpy as np
from an_data import dev, load, out
from an_develop import Kernel, Setting, folder


def run():
    rows = []
    for name in dev:
        panel = load(name, 10000)
        solver = Kernel(
            panel.ts,
            lambda p, panel=panel: np.interp(p, panel.bp, panel.hazard),
            panel.alleles,
            "work/allnodes/transfer.so",
            8,
            compact=True,
        )
        with (out / "local-train.csv").open() as file:
            for row in csv.DictReader(file):
                setting = Setting(
                    row["model"],
                    float(row["g"]),
                    float(row["local"]),
                    float(row["mu"]),
                    row["policy"],
                )
                with np.load(folder(name, 10000) / f"{setting.key}-0-4.npz") as prev:
                    baseline = prev["dosage"]
                    sse = prev["sse"]
                start = time.thread_time()
                pred = solver.run(
                    panel.q[:8],
                    setting.model,
                    setting.policy,
                    setting.g,
                    setting.local,
                    setting.mu,
                    block=40,
                    tiled=True,
                ).prediction
                elapsed = time.thread_time() - start
                dosage = pred[::2] + pred[1::2]
                np.testing.assert_array_equal(dosage.astype("f4"), baseline)
                err = ((dosage - panel.truth[:4])[:, ~panel.typed] ** 2).sum(axis=1)
                np.testing.assert_allclose(sse, err, rtol=1e-12, atol=1e-12)
                rows.append([name, setting.key, elapsed, np.max(np.abs(sse - err))])
                print(*rows[-1], flush=True)
    with (out / "replay.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["interval", "setting", "cpu_s", "max_abs_sse_change"])
        w.writerows(rows)


if __name__ == "__main__":
    run()
