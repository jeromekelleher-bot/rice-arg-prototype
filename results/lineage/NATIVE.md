# Native imputation validation

**All 90,209,465 haploid predictions agreed with the frozen prototype within 3 × 10⁻⁸.** This includes the pilot, four full-length arms and two rematched references. That discrepancy is consistent with the precision of the saved float32 predictions.

[tsls PR #43](https://github.com/tskit-dev/tsls/pull/43) implements the two-clock model on upstream/main. It reads a tsls index, builds its own clades and allele carriers from the actual tree sequence, and needs no research caches for prediction. The frozen prototype's float32 predictions are used only for validation. The native implementation also handles recurrent mutations, multiallelic observations, internal or isolated samples, forests and panels above the prototype's 65,535-sample limit.

```python
index = tsls.Index(ts, alleles=data["alleles"])
x = cm * 0.04 * 3e6 / ts.num_samples
panel = tsls.CladeImputation(index, x, data["typed"], max_clade_size=128)
p, scales = panel.run(h, global_rate=0.1, local_rate=3, mismatch=0.12)
```

These settings reproduce the [rice model](MODEL.md). All untyped entries of h are missing. Add column 1 across the two phased query haplotypes for the diploid ALT dosage. The genotype encoding is fixed by the supplied allele table. Missing observations contribute unit likelihood.

## What was rerun

The [native checks](native.csv) compare every site including typed markers and chromosome ends. They cover all 50 pilot diploids (95 distinct haplotypes), then the first five diploids on each full arm and both rematched references. We compare haploid probabilities to the saved prototype, check that each probability row sums to one and forward scales are positive, and score the native float64 dosage at hidden sites. The small arm subset checks implementation agreement across long sequences. Use the complete [50-accession study](README.md) for comparison with Beagle. The subset includes unusually difficult accessions and its RMSE is not directly comparable to the full cohort.

The native pilot dosage RMSE was **0.070250**. There were 9,306,105 haploid predictions on the pilot. With four workers, prediction and validation took 36.36 seconds in total after loading, indexing and compiling the panel. The process peaked at 733 MiB. The panel can serve concurrent queries independently of the input index.

## Cost and tradeoffs

On three pilot queries in a single thread, the initial implementation took 1.86 median CPU seconds per haplotype. Skipping full genotype scans at rare single mutations, caching clade means during replay and reusing the backward vector at marker sites brought this to 1.40 seconds. Compiling the pilot panel fell from 7.61 to 4.37 wall seconds on those runs. These are small development timings. The specialised C++ prototype took about 0.91 seconds with precomputed carriers, fast math and machine-specific optimisation.

The production implementation uses ordinary floating-point compilation, including accurate small-gap probabilities, and trades some decoding time for a compact, shareable panel. Each marker stores group labels and donor alleles. Untyped biallelic sites use carrier indices or a bitmap. Building a panel temporarily holds it alongside both the input trees and the tsls index. For example, on chr2 right the process peaked at 12.1 GiB. The CSV records peak resident KiB, elapsed seconds for indexing including loading trees, elapsed seconds for panel compilation, median query thread CPU seconds and four-worker wall seconds including comparisons and saving outputs. Other experiments ran on the same VM, so wall times reflect resource contention.
