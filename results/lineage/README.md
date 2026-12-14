# Imputation by switching within local ARG clades

See also the [native tsls validation](NATIVE.md) and [implementation PR](https://github.com/tskit-dev/tsls/pull/43).

**Two-scale copying met the prespecified 1% relative RMSE target.** On the three transfer arms its RMSE was **0.081769** versus **0.082259** for tuned phased Beagle. The ratio was **0.9940** with a paired 95% bootstrap interval of **0.9867 to 1.0023**. The upper endpoint is below the 1.01 margin. The interval includes equality, so these results support comparable performance. The conclusion applies to this panel, marker mask and accession mix.

## What changes in the model?

Start uniformly among all 37,870 reference haplotypes. A path has two opportunities to change donors. It can redraw from the current donor's clade, or redraw from the entire panel. Crossing a tree boundary does not itself move the path. Query alleles enter once through the emission likelihood. The reference ARG and marker locations determine all the clades before any query is seen.

At each typed marker group the samples into maximal subtrees of up to 128 leaves. Change cuts halfway between markers in genetic distance. Use a local rate of 3 and a global rate of 0.1 times the original NAM hazard and mismatch probability 0.12. All three are working parameters selected on two chromosome 2 intervals. The [mathematical model](MODEL.md) derives the exact transition and missing-site posterior under this piecewise-constant approximation.

This is a way to retain ancestry information across a recombination. It avoids sliding windows, nearest-neighbour searches, query-specific panels and tie breaking. It does require a clade scale. The [development experiments](DEVELOPMENT.md) show how it was chosen and what happens under shuffled clades, a matched switching rate, nested scales, every marginal tree and simulated true genealogies.

## Full-arm evaluation

We used the same 50 masked diploid accessions on each arm. Chr2 left contains both development intervals. The remaining three arms contribute 4,108,075 hidden sites and 205,403,750 diploid calls. These regions were examined in earlier studies, so this is a retrospective transfer check. The separate real-array cohort remains unused.

| Arm | Original tsls | Tuned uniform samples | Phased Beagle | Two-scale ARG | Pooled IBS votes |
|---|---:|---:|---:|---:|---:|
| Chr2 left, development | 0.091999 | 0.089855 | 0.088452 | 0.087515 | 0.087360 |
| Chr2 right | 0.088048 | 0.085150 | 0.084039 | 0.083698 | 0.082836 |
| Chr3 left | 0.085706 | 0.083511 | 0.082592 | 0.081787 | 0.081090 |
| Chr3 right | 0.082247 | 0.081723 | 0.079438 | 0.079084 | 0.078569 |
| **Transfer** | **0.085647** | **0.083644** | **0.082259** | **0.081769** | **0.081057** |
| All four | 0.086875 | 0.084844 | 0.083456 | 0.082877 | 0.082277 |

[Scores](scores.csv) pool squared errors over hidden calls before taking the square root. The baseline uses the original tsls all-active-node arm settings. The calibrated column in the CSV is the [prior all-active-node control](../weights/README.md) with the NAM map and mismatch 0.08. The tuned uniform comparison is the same sample implementation with the local rate set to zero and the global rate and mismatch optimised separately.

* **Against uniform copying**, two-scale copying lowered RMSE by 0.001875 (paired 95% interval 0.001462 to 0.002279). It won on 46 of 50 accessions and 58 of 61 arm-specific 1 Mb blocks. Tuning ordinary Li–Stephens helped and left a substantial further gain from clade transitions.
* **Against Beagle**, the difference was −0.000490 (−0.001178 to +0.000172). Two-scale copying won on 21 of 50 accessions and 35 of 61 blocks. The point estimate favors the ARG model on every arm, but most individual accessions had lower error with Beagle.
* **Against the prior IBS model**, RMSE was higher by 0.000712 (0.000420 to 0.001018). That is the observed cost of dispensing with query-dependent selection on this panel.
* **Sensitivity to rematching** was small. On the [alternate ARGs](rematched.csv), the differences from the original were +0.000017 on chr2 right and −0.000018 on chr3 left. Both intervals contain zero. This only tests two sample-matching procedures on the same donors.

The median [accession-level](accessions.csv) difference was +0.000268 against Beagle. Larger improvements in a minority of accessions outweigh smaller losses elsewhere. [Leaving out one accession](influence.csv) changed the pooled difference to between −0.000563 and −0.000300. On chr2 right alone one exclusion reverses the sign.

[Paired comparisons](paired.csv) use 10,000 resamples of accessions with both haplotypes and all arms together (seed 42). They describe between-accession variation conditional on the panel. Related accessions and adjacent [blocks](blocks.csv) can be correlated. The uncertainty calculation does not account for the earlier selection of the study regions.

## Where the difference comes from

| Transfer calls | Tuned uniform | Phased Beagle | Two-scale ARG |
|---|---:|---:|---:|
| Variable among targets | 0.223413 | 0.219773 | 0.218860 |
| Reference MAF below 1% | 0.031508 | 0.031234 | 0.031323 |
| MAF 1% to below 5% | 0.151600 | 0.145969 | 0.146025 |
| MAF at least 5% | 0.248760 | 0.245273 | 0.243157 |
| True dosage 0 | 0.056338 | 0.056762 | 0.056339 |
| True dosage 1 | 0.602718 | 0.610876 | 0.615607 |
| True dosage 2 | 0.305047 | 0.290446 | 0.288088 |
| Nearest typed marker at least 0.01 cM away | 0.096886 | 0.093782 | 0.094134 |

The two-scale gains over Beagle came mostly from common variants. [Within-site centred squared correlations](strata.csv) were slightly higher for two-scale copying on all three transfer arms. Concordance from rounding dosage was 99.5935% versus 99.5910% for Beagle. Both methods have [calibration errors](calibration.csv). For predictions between 1.4 and 1.6, average predicted ALT dosage exceeded the observed value by 0.112 for the two-scale model and 0.100 for Beagle.

## Implementation implications

The first implementation is a standalone C++ kernel with a Python driver in the rice repository. It uses two reductions per message, a global sum and within-clade sums. A forward and backward bridge handles missing sites exactly for the chosen cut schedule. The [original run times](runtime.csv) were 12.8–21.5 median CPU seconds per full-arm haplotype, about 2.3 times this kernel's uniform control. This comparison excludes preparing the shared cuts. Cumulative process peak RSS reached 10.3 GiB including tree loading and shared caches. These prototype numbers do not estimate the cost of a native compressed implementation.

The optimised single-cut implementation reuses group counts and forward clade means during replay. In an interleaved comparison on [all 95 pilot haplotypes](benchmark-chr2-100000-t12.csv), median CPU time fell from 1.431 to 0.914 seconds. A [four-haplotype chr2 right check](benchmark-chr2-right-t40.csv) gave 21.01 versus 13.39 seconds. The maximum absolute change in double-precision haploid probabilities across both checks was below 4 × 10⁻¹⁵. The optimisation trades extra memory for time by storing up to one additional vector of group means per replayed segment. Full-arm accuracy tables were computed before this optimisation.

For a native experiment, keep a fixed sample state space and store the clade cuts once per reference index and marker mask. Maintain clade sums in the forward and backward recursions. Reuse them within each marker interval and propagate both messages across the midpoint in the correct order. Keep the unweighted model as an exact limiting case and use these results as a numerical reference. A destination-only weight vector cannot express this transition because the local refresh distribution depends on the donor being left.

[Reproduction commands](REPRODUCE.md) · [Viterbi sample matching](../paths/README.md)
