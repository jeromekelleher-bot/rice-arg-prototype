# Weighted copying on the rice ARGs

**Pooling votes from nearby marker windows gave lower dosage RMSE than Beagle on all three transfer arms.** On 4,108,075 hidden sites × 50 diploids, RMSE was **0.081057** against **0.082259** for tuned phased Beagle. The transfer test measures generalization to new genomic regions in the same 50 accessions. Chr2 left includes both development intervals and is reported separately. The real array cohort remains reserved.

## What worked

Each query haplotype gets 12 reference haplotypes per 64-marker window, ranked by mismatch count with random tie breaking. Windows start every 16 typed markers with a final right-aligned window. Assign each site to its nearest window midpoint in physical coordinates. For the main model, pool 110 consecutive windows around that center, clipping at arm ends. Give each sample weight proportional to its number of appearances, including repeats. Internal nodes get zero. All these operations use typed markers only.

A **refresh** draws a node using these weights. The initial node is drawn the same way. A path can continue copying a previously selected donor after its last vote. At a missing site all posterior mass contributes to the allele probabilities. The gain is achievable with only selected leaves as destinations. In a separate comparison, expanding IBS hits to small clades at the midpoint and taking 12 donors from them gave slightly higher RMSE. The [pilot experiments](PILOT.md) include age and ancestor weights, simplification and numerical checks.

| Panel | Original tsls | Matched rates, uniform | Phased Beagle | Whole-arm votes | Nearby votes | Nearby clade votes |
|---|---:|---:|---:|---:|---:|---:|
| Chr2 left, development | 0.091999 | 0.092779 | 0.088452 | 0.088297 | 0.087360 | 0.087895 |
| Chr2 right | 0.088048 | 0.088609 | 0.084039 | 0.083530 | 0.082836 | 0.083223 |
| Chr3 left | 0.085706 | 0.086078 | 0.082592 | 0.081647 | 0.081090 | 0.081547 |
| Chr3 right | 0.082247 | 0.082797 | 0.079438 | 0.079288 | 0.078569 | 0.079139 |
| **Transfer arms** | **0.085647** | **0.086145** | **0.082259** | **0.081715** | **0.081057** | **0.081518** |
| All four | 0.086875 | 0.087429 | 0.083456 | 0.082990 | 0.082277 | 0.082752 |

[Full scores](rmse.csv) pool squared errors over hidden calls before taking the square root. Original tsls uses the [prior arm study](../rice-arms/README.md) setting of 1e-5 per bp and mismatch 0.001. The main weighted models retain the NAM map, hazard of 0.04 × 3,000,000 / 37,870 per cM and mismatch 0.08 used for the matched pilot comparison. These rates are held fixed when limiting the donor set. The seed selector first expands ranked IBS hits to clades with at most eight samples, thins the last clade and fills remaining slots from the IBS list.

With uniform weights over active tree nodes, switching to the matched settings raised transfer RMSE by 0.000498. Holding those settings fixed and changing only the copying distribution lowered RMSE by 0.005089 (paired 95% interval 0.004291 to 0.005927), improving 48 of 50 accessions. This recovered 131% of the 0.003886 gap from the matched uniform control to Beagle, exceeding the 90% goal. The gain includes both concentrating weight on samples and favoring locally similar donors. The [pilot controls](../pilot-100k/gap/README.md) help separate these effects.

Compared with Beagle, nearby votes lowered RMSE by 0.001202 (paired 95% bootstrap interval 0.000599 to 0.001867), winning for 34/50 accessions and 60/61 arm-specific 1 Mb blocks. Compared with whole-arm votes the reduction was 0.000658 (0.000402 to 0.000904). Clade expansion increased RMSE by 0.000461 (0.000338 to 0.000578). We resampled accessions 10,000 times with seed 42, keeping both haplotypes and all arms together. These intervals describe variation among the masked accessions conditional on these panels. Neighboring blocks and related accessions may be correlated. See [paired differences](paired.csv), [accessions](accessions.csv) and [blocks](blocks.csv).

In the sensitivity analysis, twice the switching hazard and mismatch 0.12 gave 0.080964 on transfer, a small improvement of 0.000093 over the main model. The paired interval for the difference includes zero, and this variant won for only 17/50 accessions. It also did worse on chr3 right. We would keep the matched parameters as the starting point.

## What the pooled RMSE hides

| Transfer subset | Calls | Phased Beagle | Nearby votes |
|---|---:|---:|---:|
| Variable among targets | 28,152,850 | 0.219773 | 0.216666 |
| Reference MAF below 1% | 179,567,700 | 0.031234 | 0.030803 |
| MAF 1% to below 5% | 8,740,000 | 0.145969 | 0.144909 |
| MAF at least 5% | 17,096,050 | 0.245273 | 0.241325 |
| True dosage 0 | 197,964,102 | 0.056762 | 0.055073 |
| True dosage 1 | 430,903 | 0.610876 | 0.597803 |
| True dosage 2 | 7,008,745 | 0.290446 | 0.291397 |

The result depends on the metric. Nearby votes improved squared correlation after centering dosages within each site on all transfer arms, and reduced RMSE in each genetic-distance band. Beagle retained slightly higher concordance after rounding dosages (99.5910% vs 99.5851%) and lower RMSE at homozygous alternate calls. These are rounded dosages, which can differ from a tool's reported genotype. [Strata](strata.csv) use reference minor-allele frequencies and distance in cM to the nearest typed marker. [Calibration](calibration.csv) reports observed and predicted ALT dosage in bins of width 0.2 with dosage 2 included in the last bin.

## Computation

The [reproduction guide](REPRODUCE.md) explains the separate native and sample-only calculations. All arm scores for the sample-only variants use a checkpointed implementation of the same model on the original ARG sample genotypes. With continuously present samples and structural zero weights on all other nodes, projection onto the union of possible donors is exact. The main comparison therefore measures model accuracy. It does not imply a speedup of the native engine. The full ARG is used for clade selection and in the native checks. Some neighboring window midpoints on chr2 right have no sites between their boundaries. These windows still vote in the pool and their empty intervals cause no transitions.

For the first diploid, [native tsls on the six complete ARGs](native_arms.csv) agreed with the independent calculation to within 5.97 × 10⁻⁸ in every stored haploid probability. [First-accession scores](rematch.csv) include two alternate ARGs inferred by rematching the same reference samples. The weighted scores on each pair of ARGs agree exactly at the reported precision. This is expected for fixed IBS panels. Both ARGs reproduce the same 37,870 sample genotypes at every site and the IBS selector only uses those genotypes. Topology can affect selection when we expand hits into clades, or predictions when we allow copying from ancestors.

For these 12 weighted haplotype checks, native inference took 70–126 CPU seconds per haplotype plus 0.28–0.62 seconds to prepare weights. Peak process memory reached 10.24 GiB with two workers on chr2 right, including the shared index. Slow runs remain a practical limitation. The cohort-wide sample-only calculation avoids walking the full tree at every marker. Native checks use the [checkpoint build](https://github.com/jeromekelleher-bot/tsls/tree/4be6531). The broad pilot and mechanism screen used earlier development builds, with the [precision checks](confirmation.csv) repeated on the checkpoint build.

## Sensitivity to ARG inference

We ran native uniform copying with the same map and mismatch settings for all 50 accessions on each of the four original ARGs and the two alternate ARGs. Each alternate ARG uses the same donors and sites as its corresponding original. The [paired bootstrap](uniform_rematch.csv) uses the same resampling scheme as above. Here the baseline is the original ARG at matched rates.

| Arm | Original | Rematched | Difference (95% interval) | Accessions improved |
|---|---:|---:|---:|---:|
| Chr2 right | 0.0886095 | 0.0886003 | −0.0000092 (−0.0000148 to −0.0000046) | 43/50 |
| Chr3 left | 0.0860778 | 0.0860721 | −0.0000057 (−0.0000123 to +0.0000039) | 42/50 |

Rematching delivered small gains under uniform copying. Changing the copying distribution on the original trees lowered RMSE by 0.005774 and 0.004988 respectively. These comparisons support donor choice as the main explanation for the gap on this panel. They test two inference procedures on the same data and cannot establish how close either ARG is to the true genealogy.

[Uniform scores](uniform.csv) use the saved float32 dosages and agree with the main table to six decimals. [Native diagnostics](native_costs.csv) contain 600 uniform and 12 weighted haplotype runs. Peak RSS is cumulative within a process and elapsed time is measured from the start of the corresponding batch. The first diploid was computed separately and cached for the full control.
