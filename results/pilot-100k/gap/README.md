# Why Beagle gained accuracy on the 100K rice pilot

**Beagle chooses a different reference panel for each target haplotype. That choice explains most of its advantage here.** Turning off selection inside Beagle brought it almost exactly to the original tsls error. Removing internal nodes from the tsls model barely moved the result. The way the switch rate and mismatch probability work together also changes when the donor set changes.

## Same benchmark throughout

The [pilot](../README.md) starts from 100,000 chr2 records. After filtering, 1,803 phased WGS markers were visible, and 96,156 sites were hidden in 50 diploids. Each score is the square root of the mean squared ALT dosage error across **4,807,800** hidden calls. We kept both the targets and the 50 real HDRA pairs out of reference inference. The donor data consist of 37,870 haplotypes from 18,935 other accessions. No true target alleles at hidden sites entered donor selection.

We used the original donor-only tsinfer ARG and its cached tsls 0.1.0a2 posterior, and phased Beagle 5.5 build 27Feb25.75f at seed 73. A fresh single-thread Beagle run reproduced every archived dosage. Recomputing the first tsls haplotype agreed with the stored float32 probabilities within 3 × 10⁻⁸. The [reader](../../../scripts/beagle_trials.py) checks sample IDs, positions and REF/ALT. This is an explanatory analysis of the adaptively tuned pilot. The [earlier five-fold results](../crossfit.json) answer a different question about smaller initial grids. Neither method has an independent test set here.

## Two interventions on the original comparison

| Copying calculation | Dosage RMSE | Target-variable RMSE |
|---|---:|---:|
| Original tsls, all active tree nodes | 0.073137 | 0.188984 |
| Same settings, exact sample-only Li–Stephens | 0.073082 | 0.188917 |
| Beagle, forced to use every donor as a fixed state | 0.073061 | 0.187791 |
| Standard tuned Beagle | **0.069951** | **0.181855** |

The original gap was 0.003185 (paired accession bootstrap 95% interval 0.001880 to 0.004568). Beagle won on 39 of 50 accessions. Replacing the changing tree states with sample haplotypes reduced RMSE by 0.000054 (interval for sample minus tree −0.000154 to +0.000043). The two predictions differed by only 0.00227 RMS dosage. That intervention removes both internal states and the potential loss of path mass when they disappear. It removes all dependence on inferred topology, given the verified donor genotypes.

In the reverse experiment, keeping all donors in Beagle cost 0.003110 (0.001313 to 0.005244), **98% of the original RMSE difference**. These two contrasts depend on the settings and cannot be added. With clustering disabled the difference remained 0.073181 versus 0.070008. The [Java control](../../../scripts/ImpStates.java) replaces only the state provider via the classpath. The JAR, reference file, queries, map, Ne, err, forward/backward calculation and output code stay fixed. State count also affects Beagle's posterior filtering, so the smaller panels below are important controls.

## Which donors matter?

Beagle finds haplotypes identical by state (IBS) over local stretches of the observed markers. A copying state can represent different reference haplotypes along the chromosome. We intercepted the per-step IBS candidates from the JAR, took their union for each phased query, and randomly trimmed it to the 1,600-state cap if needed. Only seven of 100 queries exceeded the cap. The [resulting panels](panels.csv) had 902–1,600 donors, median 1,412. Each donor in these controls stays fixed for the full interval.

| State provider inside Beagle | RMSE |
|---|---:|
| Uniform random donors, matched count per query | 0.075694 |
| Full reference | 0.073061 |
| Fewest mismatching marker clusters over the whole interval, matched count | 0.071755 |
| Union of local IBS matches | 0.069953 |
| Standard Beagle | 0.069951 |

Simply reducing the number of states made accuracy worse. Whole-interval similarity helped, but local matching was better. The fixed union reproduced nearly all of Beagle's gain on this short interval. On a longer chromosome, the union could exceed the cap much more often.

The Li–Stephens recurrence explains why selection matters. With switch probability r, each of K eligible states gets a refresh contribution r/K. Restricting K from 37,870 to 1,412 concentrates that contribution about 27-fold on retained haplotypes. The selected set uses evidence from multiple markers, so even the distribution after a switch depends on local similarity to the target. An exact calculation with a uniform refresh over the entire panel can therefore be less predictive. This is a data-dependent approximation. Its dosages need separate calibration checks before being used as measures of uncertainty.

## Transferring the intervention to tsls

We tested two ways to choose panels, both restricted to observed markers.

* **IBS union** uses exactly the lists from the fixed-panel Java experiment. We mapped the exported haplotype indices back to ARG samples by VCZ column and phase.
* **Window matches** needs no Beagle output. Slide a 64-marker window by 16 markers, including a final window ending at the last marker. Keep the 12 donor haplotypes with fewest differences in each window and take their union. Resolve ties at random with seed 42. The 100 target haplotypes had 95 distinct marker strings, so we computed these panels once per distinct string.

For each panel, we simplified the original ARG to those samples, retained all sites and ran the same native tsls `tree_nodes` posterior including internal nodes. This changes which ancestors survive as well as which leaves are present. An independent sample-only implementation separates out the latter effect.

| Reference and algorithm | Original parameters | Beagle-derived parameters |
|---|---:|---:|
| Full ARG, tsls | 0.073137 | 0.072908 |
| Full panel, exact samples | 0.073082 | 0.072725 |
| IBS union, tsls | 0.071690 | 0.069907 |
| IBS union, exact samples | 0.071454 | 0.069741 |
| Window matches, tsls | 0.071569 | **0.069677** |

The original parameters use physical distance with hazard 10⁻⁵ per bp and mismatch 0.001. The Beagle-derived column uses NAM distance and mismatch 0.08. From the pilot JAR's `ImpData.pRecomb`, the interval switch probability is 1 − exp(−0.04 Ne ΔcM / N), using Ne = 3 million and **N = 37,870 even after selection**. The resulting average hazard is 1.75345 × 10⁻⁵ per bp. These are working parameters. Beagle scores clusters of typed markers and scales the mismatch probability by cluster size up to 0.5. We kept single-marker emissions for tsls, so the two likelihoods still differ.

At fixed Beagle-derived parameters, window selection alone improved tsls by 0.00323 (0.00153 to 0.00530). The two changes interact. For exact sample copying, moving to the Beagle-derived parameters helped by just 0.00036 with all donors but by 0.00171 with the IBS union. Conversely, selection helped by 0.00163 at the original parameters and by 0.00298 at the Beagle-derived parameters. This explains why the reverse intervention inside tuned Beagle accounts for almost the entire gap while selection alone on original tsls accounts for about half.

**Window matches plus the new parameters improved native tsls on 41 of 50 targets.** The paired RMSE change versus baseline was −0.00346 (−0.00463 to −0.00226). The difference from Beagle was −0.00027 (−0.00105 to +0.00050), with wins on 24 of 50. At target-variable sites the corresponding RMSEs were 0.18102 versus 0.18186. This closes the point-estimate gap on the pilot. The interval includes both an advantage and a disadvantage relative to Beagle.

Repeating the tie breaks at seeds 43 and 44 gave 0.069647 and 0.069668. Holding the seed-42 window panels fixed lets us separate the parameters further.

| Switching model | Mismatch 0.001 | Mismatch 0.08 |
|---|---:|---:|
| Original physical rate | 0.071569 | 0.070430 |
| NAM, Beagle-derived rate | 0.071088 | 0.069677 |

The larger mismatch parameter alone helped more than changing the switching model alone. At mismatch 0.08, flattening the NAM rate to its interval mean gave 0.069725. Most of the switch benefit therefore came from the overall rate. With the full ARG and original physical rate, increasing mismatch to 0.08 actually worsened RMSE to 0.073505. Copying parameters should be tuned together with the donor-selection rule.

### Other checks

* At the same switch rate of 10⁻⁵ and mismatch 0.001, swapping in the normalized NAM map gave 0.073128 versus 0.073137. Raising the physical rate to 3 × 10⁻⁵ gave 0.072733. With mismatch 0.08 at that higher rate, the full ARG reached 0.072160, closing about 31% of the original gap. A physical rate of 10⁻⁴ with mismatch 0.001 overshot at 0.077082. The grid covers a limited set of plausible rates.
* The [sample-only implementation](../../../scripts/leaf_ls.cpp) uses the uniform switching recurrence in both directions. Between typed markers, propagate both messages to the hidden site, multiply and normalize. With all donors at Beagle-derived settings this gave 0.072725. Linear interpolation of endpoint state probabilities gave 0.072725. Discarding states below 0.9999/N at both ends and renormalizing gave 0.073175, close to the unclustered full-state JAR's 0.073181. These output approximations cannot explain the advantage of standard Beagle. [Tests](../../../tests/test_leaf_ls.py) compare exact posteriors to exhaustive path enumeration, including flanking sites, allele reversals and empty marker sets.
* The original ARG index reports 45,192–48,425 active nodes per site, median 47,842, including 37,870 samples. The original `tree_nodes` model can lose weight when a node disappears. Even on selected IBS panels, replacing the tree model with fixed sample states at Beagle-derived settings changed RMSE by only −0.00017 (tree minus samples interval −0.00005 to +0.00040).

**Recommendation.** Keep the donor ARG and test the window selector and calibrated parameters on separate chromosome arms before changing defaults. For a scalable implementation, use indexed local matching and restrict the copying distribution without simplifying the entire ARG for each haplotype. This prototype repeats simplification for experimental control. It does not establish production throughput. Longer regions may need panels that change along the chromosome. Real array errors, unphased targets and other populations also need independent checks.

## What the simulations separate

We simulated 20 independent 250 kb regions with msprime, 64 diploid donors and 12 diploid targets per region, constant population size 10,000, recombination 10⁻⁸ and binary mutation 2 × 10⁻⁸ per bp. Sites had to segregate in donors. We simplified the simulated genealogy to donors, inferred a second sequence from the same donor genotypes with tsinfer 0.5.0, and checked all positions and donor genotypes. Within each replicate we exposed nested random sets of 25 and 100 phased markers with donor MAF above 10%. All three predictors saw the same observations. These simulations use the released tsinfer API and a simple panmictic population. They isolate mechanisms under idealized conditions. The rice population and development inference pipeline differ.

| Markers | Exact samples | tsls on true trees | tsls on inferred trees | Inferred minus true, paired 95% interval |
|---:|---:|---:|---:|---:|
| 25 | 0.17905 | 0.17982 | 0.18047 | +0.00065 (−0.00027 to +0.00168) |
| 100 | 0.09421 | 0.09360 | 0.09447 | +0.00087 (+0.00012 to +0.00161) |

These rows use the middle switch rate 5 × 10⁻⁶ and mismatch 0.001, minimizing mean MSE among the six tested settings for each method and density. Each region has equal weight. At 100 markers true-tree copying beat samples by 0.00061 (0.00022 to 0.00096). At 25 markers its point estimate was worse, and at the highest switch rate the sign reversed again. Inference can cost accuracy and internal copying can help. The difference between true and inferred includes changes to node identity, persistence and topology. The real rice genealogy is unknown. The direct sample-only rice control is the stronger evidence about this particular gap.

[Replicate losses](simulation.csv) · [All simulation settings and paired intervals](simulation-summary.csv) · [Simulation code](../../../scripts/simulate_gap.py)

## Where the pilot errors occur

Among 13,799 sites variable in targets, Beagle reduced the original sum of squared errors by 1,824 of the total 2,191. By donor MAF, variants at or above 5% contributed 1,512 and those from 1% to below 5% contributed 684. Below 1%, Beagle actually lost about 4 squared dosage units. Its advantage appeared in all three distance bins, including within 500 bp of a marker. It came from homozygotes. On the 8,017 true heterozygous calls, tsls RMSE was 0.6196 versus 0.6344 for Beagle. Conditioning on true genotype is descriptive and cannot be used to select a predictor.

[All scores](rice.csv) · [Per-accession MSE](accession-mse.csv) · [Stratified errors and counts](strata.csv) · [Paired comparisons](paired.csv). Intervals use 10,000 paired resamples of entire accessions or simulated regions, seed 42. A win is strictly lower MSE for the first method. Accession rows follow queries.npz, indexed from zero. The two unclustered JAR runs are full0 and stock0. Grid labels give distance, hazard per bp (NAM scaled to the physical span), and mismatch. The rice intervals condition on this one linked interval, the chosen settings and the donor panel. They do not account for selection, related accessions or variation across the genome.

## Short run for the native tsls result

With the existing pilot data and tsls 0.1.0a2 environment, run these two commands from the repository root. They need no Beagle output or C++ compilation. The window-based posterior at seed 42 is saved as `work/gap/tree-local-matched.npy` in the original query and site order.

```bash
work/a2/bin/python scripts/copying_gap.py prepare
work/a2/bin/python scripts/local_panel.py
```

## Full reproduction

From the repository root, use the [validated pilot environment and data products](../../../INFERENCE.md#beagle-55-pilot), including the original ARG and samples.tsv, queries.npz, NAM map, baseline-grid predictions, Beagle donor bref3, phased VCF, seed-73 tuned output and matching JAR. Use Java 21 with javac, g++, and a separate simulation environment because the development tsinfer uses a different API and Zarr version. On the study VM the compiler fallback was Eclipse ECJ 3.39.0 in work/gap/ecj.jar.

```bash
uv venv work/gap/sim --python work/a2/bin/python
uv pip install --python work/gap/sim/bin/python tsinfer==0.5.0 msprime==1.4.5 tsls==0.1.0a2
bash scripts/run-gap.sh
work/a2/bin/python -m pytest -q
```

[Runner](../../../scripts/run-gap.sh) · [Rice controls](../../../scripts/copying_gap.py) · [Beagle runs](../../../scripts/gap-beagle.sh) · [Local panels](../../../scripts/local_panel.py) · [Summary](../../../scripts/gap_summary.py). Use a fresh work/gap directory when changing inputs. The scripts cache large generated predictions there. The Java override runs only on the experimental classpath. The original JAR and pilot artifacts are unchanged.
