"""Evaluate the frozen upstream calibration winner on accessions 11 to 50."""

import concurrent.futures
import csv
import threading

import numpy as np
import tsls
from an_data import cache, dev, load, out
from an_native import rates


def validate(name):
    a = load(name)
    idx = tsls.Index(a.ts, alleles=a.alleles)
    hidden = ~a.typed
    r = rates(a, idx, "conserving", "nam", 3)
    local = threading.local()
    folder = cache / "validate" / name
    folder.mkdir(exist_ok=True, parents=True)

    def score(i):
        path = folder / f"{i}.npy"
        if path.exists():
            return np.load(path)
        if not hasattr(local, "engine"):
            local.engine = tsls.AlleleProbabilities(idx, model="conserving")
        dosage = sum(
            local.engine.run(h, r, 0.04)[0][:, 1].copy() for h in a.q[2 * i : 2 * i + 2]
        )
        loss = np.array(
            [
                np.sum((v[hidden].astype(float) - a.truth[i, hidden]) ** 2)
                for v in (dosage, a.beagle[i])
            ]
        )
        assert np.isfinite(loss).all()
        np.save(path.with_suffix(".tmp.npy"), loss)
        path.with_suffix(".tmp.npy").replace(path)
        return loss

    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        return np.stack(list(pool.map(score, range(10, 50)))), hidden.sum()


if __name__ == "__main__":
    results = [validate(name) for name in dev]
    rng = np.random.default_rng(42)
    boot = rng.integers(40, size=(10000, 40))
    with (out / "validation.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            ["interval", "calls", "conserving", "beagle", "ratio", "lower95", "upper95"]
        )
        for name, (loss, n) in zip(
            [*dev, "pooled"],
            [*results, (sum(v for v, _ in results), sum(k for _, k in results))],
        ):
            scores = np.sqrt(loss.mean(axis=0) / n)
            draws = loss[boot].sum(axis=1)
            ci = np.quantile(np.sqrt(draws[:, 0] / draws[:, 1]), [0.025, 0.975])
            writer.writerow([name, 40 * n, *scores, scores[0] / scores[1], *ci])
