# Rice chromosome arms · December 2026

**Tuned Beagle had the lowest dosage error on every arm.** The gap between
phased Beagle and tsls was about 3.9% of tsls RMSE. Changing sample matching
reduced tsls RMSE by just 0.008% overall. For the imputation prototype, keep
the original ARGs as the reference and focus on the downstream copying and
emission models. The evidence here gives little reason to repeat inference
with different recombination maps solely to improve imputation.

## What was measured

We excluded the same 100 diploids before generating ancestors and matching
samples on both chromosomes. We exposed phased WGS genotypes at 81,242 sites
matching HDRA position and alleles in 50 masked diploids. Unphased Beagle
received those same genotypes with phase removed. Each method used the
same 18,935 donors. We compared predicted ALT dosage with WGS truth at
5,057,116 other sites. Lower RMSE is better.

These results measure transfer of [chr2 pilot settings](../pilot-100k/)
to larger regions. The pilot overlaps chr2 left and used the same 50
targets. Phased WGS markers may retain information from prior phasing.
The 50 actual HDRA/WGS pairs remain reserved for independent evaluation
in this experiment. When evaluating them, report sensitivity to the nine
with close donor matches on the [fingerprint screen](../../INFERENCE.md#panel-and-data-products).

## Imputation on complete arms

| Region | Original ARG | Rematched ARG | Beagle phased | Beagle unphased |
|---|---:|---:|---:|---:|
| Chr2 left | 0.091999 | 0.091987 | 0.088452 | 0.088475 |
| Chr2 right | 0.088048 | 0.088040 | 0.084039 | 0.083665 |
| Chr3 left | 0.085706 | 0.085703 | 0.082592 | 0.082386 |
| Chr3 right | 0.082247 | 0.082242 | 0.079438 | 0.079332 |
| Pooled | 0.086875 | 0.086867 | 0.083456 | 0.083265 |
| Pooled, target-variable only | 0.228547 | 0.228531 | 0.220908 | 0.220305 |

[Imputation metrics](imputation.csv) include counts and both outcomes per
arm. Pool by taking the square root of the site-count-weighted mean of
squared arm RMSEs. All arms have the same 50 people. Only 706,223 scored
sites vary in dosage among them. Beagle retained its advantage on that
subset. This comparison does not establish accuracy at rare variants or
on real array calls.

Both ARG panels used tsls 0.1.0a2 posterior dosages with the tree-node model,
copying rate 1e-5 per bp and emission error 0.001. Both Beagle 5.5 runs used
the unscaled NAM map, fixed Ne 3 million, err 0.08, cluster 0.0005 cM,
1,600 imputation states and seed 73. The [pilot](../pilot-100k/README.md)
separates the initial five-fold comparison from adaptive tuning and repeats.

## Where the map matters

The chr2 pilot used 13 validated ARGs, a common set of generated ancestors,
tsls 0.1.0a2 matching, mismatch 1e-20 and a fixed downstream tree-node
model (rate 1e-6, error 0.03). Default matching used recombination
probability 0.01 per step. The table shows changes in RMSE **in millionths**.
Negative values favour adding the map. The last column isolates the effect
of changing ancestor matching when sample matching already uses the map.

| Map | Samples only vs default | Ancestors only vs default | Both vs samples only |
|---|---:|---:|---:|
| Uniform | −2.75 | +12.98 | +11.06 |
| NAM ×0.1 | −0.40 | +16.80 | +16.58 |
| NAM ×1 | −0.50 | +13.45 | +10.16 |
| NAM ×10 | +1.19 | +4.17 | +1.01 |

[Paired effects](pilot-map-effects.csv) give unscaled changes and 95%
percentile intervals from 10,000 paired diploid resamples with seed 42.
Rows with either map set to default use double default as the reference.
Every change to ancestor matching increased point-estimate error slightly.
Uniform sample matching ranked first, but only 22 of 50 targets improved
and its interval spanned zero (−9.18 to +2.98 millionths). The intervals
describe sensitivity to targets at one locus, without adjustment for
relatedness or multiple comparisons.

The full-arm rematches reused the original matched ancestors. They changed
sample recombination to a uniform rate derived from the linkage length
of each chromosome and switched tsinfer from 0658483 to 9ac3d2c and tsls
from 0.1.0a1 to 0.1.0a2. These results cannot separate software from map
effects. The map used internally by Beagle is a separate choice.

## Imputation tuning and threading

On both the [original](../pilot-100k/tsls.csv) and [uniform](selected-settings.csv)
pilot panels, the best all-site tsls settings were at the highest rate
and lowest error tested in the tree-node grid. On the uniform panel the
score fell from 0.075196 to 0.073132. This gain was much larger than the
map effect. The variable-site metric favoured a higher error at that rate.
Extending the imputation grid and checking performance by frequency on
held-out data would help choose between these objectives.

| Hard dosage from threaded paths | Original | Uniform |
|---|---:|---:|
| Frozen panel | 0.085199 | 0.084766 |
| Sequential batches | 0.085199 | 0.084766 |
| Posterior-guided batches | 0.083788 | 0.083635 |

[Original](baseline-threading.csv) and [uniform](selected-threading.csv)
runs used one frozen batch or five successive batches of ten. Seeds 42–44
gave identical scores within each sequential method. No path attached to a
previous target and no corrections were made at untyped markers. Guidance
helped hard calls but sequential access alone gave no gain. These scores
evaluate decoded paths separately from the continuous posteriors above.
They do not measure genealogical placement accuracy.

## Inference and validation

The [workflow](../../INFERENCE.md) split chr2 at 13.6 Mb and chr3 at
19.4 Mb using RGAP centromere estimates. All four arms ran concurrently
on 128 logical CPUs. All eight final ARGs passed the donor, interval,
position, ancestral state and genotype checks. Each four-arm set covered
5,138,358 sites and reconstructed 194,589,617,460 called donor alleles.
The two sets used identical VCZ row indices on every arm. Agreement with
donor genotypes establishes consistency. Genealogical accuracy remains untested.

| Arm | CPUs | Sites | Original trees | Rematched trees | Original sample hours | Rematch hours |
|---|---:|---:|---:|---:|---:|---:|
| Chr2 left | 24 | 964,303 | 714,961 | 696,944 | 3.42 | 5.77 |
| Chr2 right | 40 | 1,641,123 | 1,230,196 | 1,216,750 | 3.40 | 5.78 |
| Chr3 left | 34 | 1,310,855 | 973,417 | 955,805 | 3.33 | 5.58 |
| Chr3 right | 30 | 1,222,077 | 911,402 | 891,507 | 3.63 | 6.17 |

[Validation and file sizes](inference.csv) record tree sequence metadata
intervals with exclusive ends. The rematches had fewer trees (3,761,006
vs 3,829,976) but more mutations (6,308,477 vs 5,131,214). The same
donor genotypes can be represented differently with little change to
imputation. [SHA-256 digests](trees.sha256) identify the exact outputs
relative to `../rice-data/run/dev/`. The trees, node mappings, predictions
and raw profiles are on the run VM. The digests cannot recover those files.

## Performance observations

The production queue ran from 13:14 UTC on December 12 to 01:35 UTC on
December 13, about 12 h 21 min through validation. Rematches started as
arms became available and all validated by 08:09 UTC.

- [Group timings and cache counters](matching.csv) separate the last group
  of 37,870 haplotypes from matching ancestors. The original jobs had zero
  chunk-cache misses. Sample rematching took 1.67–1.70 times as long as
  the corresponding original sample group despite near-full CPU use.
  Rematches had one miss per thread. Load and wait counters are cumulative.
  Version, model and concurrent workloads changed, so a controlled benchmark
  is needed to attribute the slowdown.
- In the rematch perf reports, median sample shares per arm for
  `tsls_viterbi_process_site_dense` were 66.17%, 65.98%, 65.24% and
  63.97% in table order. Tree updates accounted for 15.78%, 18.45%,
  17.79% and 16.58%. These are medians across the 34, 34, 33 and 36
  snapshots listing each symbol, respectively. They identify where CPU
  time went during matching, without establishing the cause of the slowdown.
- [GNU time measurements](times.csv) include wall and CPU seconds,
  CPU seconds per wall second, peak RSS and filesystem output blocks.
  Original matching took 7.1–10.5 h per arm including ancestors. Each
  rematch resumed at the final group. The assessment row under rematched
  covers both tsls panels. Beagle rows cover Java imputation only, excluding
  reference construction and scoring. Concurrent runs and different CPU
  allocations preclude a direct speed comparison.

See the [profiling notes and upstream issues](../../INFERENCE.md#throughput-profiles)
for opportunities in ancestor generation, checkpointing and matching.
