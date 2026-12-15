"""Read the matched unphased Beagle GT and DS for every target."""

import gzip
import json
import numpy as np
from inheritance_panel import arms, base, root, weights


def cache(arm):
    data = np.load(weights / (arm + ".npz"))
    y = data["truth"]
    typed = data["typed"]
    pos = data["pos"]
    pairs = data["alleles"]
    samples = json.loads((base / "panel.json").read_text())["masked"]
    folder = root / arm
    folder.mkdir(exist_ok=True)
    file = (
        base
        / "tuning/beagle"
        / arm
        / "unphased-nam-1-3000000-0.08-1600-0.0005-73.vcf.gz"
    )
    dose = np.empty(y.T.shape, dtype="f4")
    phase = np.empty(y.T.shape, dtype="i1")
    with gzip.open(file, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                assert line.split()[9:] == samples
                break
        for j, line in enumerate(f):
            fields = line.split()
            assert int(fields[1]) == pos[j] and fields[3:5] == pairs[j].tolist()
            assert fields[8] == "GT:DS"
            dose[j] = [float(v[4:]) for v in fields[9:]]
            if typed[j]:
                phase[j] = [int(v[0]) for v in fields[9:]]
    assert j + 1 == len(pos)
    np.testing.assert_allclose(dose[typed].T, y[:, typed], atol=0.001)
    np.save(folder / "beagle-phase.npy", phase[typed].T)
    np.save(folder / "beagle-dosage.npy", np.ascontiguousarray(dose.T))
    print(arm, dose.shape, flush=True)


if __name__ == "__main__":
    for arm in arms:
        cache(arm)
