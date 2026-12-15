# Joint imputation and phasing against simulated truth

**Marker density matters for the comparison with Beagle.** With recent
growth and 2,048 donor haplotypes, the four-component HMM was close to
Beagle with dense markers. With sparse markers Beagle had lower dosage
error in all six replicates. With 128 donors, every HMM variant had
lower dosage error than Beagle in all six replicates.

[Summary](results/known-summary.csv) · [Per-target scores](results/known-targets.csv)

## Large panel

Each cell gives pooled dosage RMSE and the number of phase switches.
Lower is better for both. The last column counts genealogies where
Merge 4 had lower RMSE than Beagle.

| History | Markers | Phase links | Beagle | Merge 2 | Merge 4 | Wins out of 6 |
|---|---|---:|---:|---:|---:|---:|
| Constant | Dense | 11,087 | 0.02140 / 0 | 0.02096 / 0 | 0.02087 / 0 | 4 |
| Constant | Sparse | 3,597 | 0.03285 / 1 | 0.03307 / 1 | 0.03216 / 1 | 2 |
| Growth | Dense | 10,323 | 0.03710 / 17 | 0.03741 / 20 | 0.03683 / 20 | 3 |
| Growth | Sparse | 3,380 | 0.06137 / 33 | 0.06559 / 35 | 0.06493 / 34 | 0 |

Merge 4 had lower pooled RMSE in three settings, with mixed results
across replicates. Its clearest deficit was 5.8% higher RMSE with
growth and sparse markers. Phasing was close there, with one additional
switch across 3,380 links. The constant population gave too few switches
to discriminate the methods. We checked the paired reference VCFs for
byte equality, the nested marker subsets and the preservation of all
typed target genotypes in Beagle output.

## Small panel with recent growth and sparse markers

All methods were scored on 272,288 hidden genotypes and 3,565 phase links.

| Method | Dosage RMSE | Mean R² | Switches | Switch error |
|---|---:|---:|---:|---:|
| Beagle | 0.18500 | 0.9087 | 188 | 5.27% |
| Merge 2 | 0.17213 | 0.9208 | 163 | 4.57% |
| Merge 4 | 0.17166 | 0.9212 | 159 | 4.46% |
| Adaptive, samples | 0.17131 | 0.9215 | 156 | 4.38% |
| Adaptive, uniform all nodes | 0.16890 | 0.9237 | 153 | 4.29% |
| Adaptive, descendant-weighted all nodes | 0.17429 | 0.9188 | 169 | 4.74% |

The uniform all-node model reduced RMSE by 8.7% relative to Beagle.
Most of that advantage was already present with sample copying.
Holding the adaptive algorithm fixed, adding ancestors improved RMSE
by 1.4% overall and in five of six replicates. The phase difference was
only three switches. Weighting nodes by descendant count gave higher
pooled error on both measures than uniform sample copying.

This provides some evidence for testing ancestral states further.
There are only six independent replicates, and the all-node comparison
uses a true donor ARG on a small panel. Whether the advantage persists
on inferred ARGs or on larger panels is open.

## Design

[Simulation and scoring](known.py) · [All-node implementation](known_arg.py) · [Aggregation](known_summary.py)

Each setting uses six independent 2 Mb genealogies, eight held-out diploids
per genealogy and either 2,048 or 128 donor haplotypes. The two marker
densities reuse the very same haplotypes within each large-panel replicate.
The smaller panel has separate simulations. The unit of replication is
the genealogy. The eight targets on a genealogy share donors.

We used msprime 1.4.5 with the standard coalescent, recombination at
10⁻⁸ per bp per generation and binary mutations at 1.25 × 10⁻⁸.
Ancestry seeds are 101–106 and mutation seeds are 1101–1106. The constant
population has effective size 10,000. In the growth scenario it grows
exponentially from 10,000 to one million over the last 200 generations.
These are simplified human-like settings with perfect genotyping, a
single population and a uniform map. They omit population structure,
genotyping errors and uncertainty about reference phase.

We removed all 16 target haplotypes from the genealogy and kept only
sites segregating among donors. This excludes target-private variants.
The dense mask exposes every fourth site with donor minor allele frequency
at least 5%. The sparse mask takes every twelfth such site. It is a
subset of the dense mask. We added the growth and sparse cases after
seeing zero switch errors in the first constant-size dense runs.

We score dosage against the sum of the simulated alleles at every
untyped site. RMSE pools squared errors across all such genotypes.
Mean R² averages squared correlations across sites within each target.
The hidden sets and their frequency spectra change with masking and
demography, so compare methods within each setting. Switch error counts
incorrect predictions of whether successive typed heterozygotes have
ALT on the same homolog. This is invariant to swapping the two simulated
haplotypes globally. The denominator pools links across targets.

## Methods

* Beagle 5.5 (27Feb25.75f) takes a phased reference VCF and the eight
  unphased targets jointly. We use its default model with seed 73 and
  two threads. The HMM processes each target separately. Neither receives
  target phase or hidden genotypes.
* Merge 2 and Merge 4 use the [sample-copying smoother](README.md) with
  two or four products. The haploid redraw hazard is 4 × 10,000 × 10⁻⁸
  per bp divided by the haplotype panel size. The typed mismatch
  probability is 0.01 and hidden predictions copy alleles directly.
  These parameters are fixed across scenarios, even under growth.
* On the small panel the [adaptive smoother](ADAPTIVE.md) uses the same
  hazard and emissions. It tries a local L1 budget of 0.001 at each
  heterozygote, forcing further merges when necessary to reach rank four.
  It visits every tree boundary, including trees without typed markers.
  We compare uniform sample copying, uniform all-node copying and
  all-node copying weighted by descendant sample count. We use the
  chosen weights for initialisation, redraws and redistribution of
  disappearing states. Continuing nodes retain their mass at a boundary.
  The two all-node controls have the true donor genealogy and ancestral
  alleles. They measure simple transition rules with privileged information.
  This experiment uses explicit haploid vectors and low-rank diploid
  messages. It does not measure tree compression performance.

## Reproduction

From this directory use the [benchmark environment](README.md) with
msprime 1.4.5, tskit 1.0.4 and the Beagle JAR in ../work. No external
genotype data are needed. The script checks the JAR digest and writes
the VCFs and logs under the chosen work directory.

```sh
export UV_PYTHON="$PWD/../work/a2/bin/python"
./known.sh /tmp/known
```
