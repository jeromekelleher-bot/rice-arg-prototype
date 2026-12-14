# Using subtrees to choose copying donors

**Local allele matches were scattered across the tree. Selecting small clades worked best when we pooled the evidence across windows and let a donor keep copying across boundaries.** The most promising tsls extension is an optional distribution over copying destinations. A hard rule forcing paths to stay inside the current preferred subtrees performed poorly.

This is a prototype on the [same 100K chr2 pilot](../gap/README.md). It uses the original donor-only tsinfer ARG and unmodified tsls 0.1.0a2. All rice comparisons use 37,870 reference haplotypes, 1,803 phased typed markers and 4,807,800 masked diploid calls. Lower dosage RMSE is better. The NAM switch hazard uses the original panel size even after selection, with mismatch probability 0.08. All selection uses only observed alleles and the donor ARG.

## Can one tree represent a window of matches?

At each marker, paint the ancestral allele on the active nodes, then overwrite each mutation's descendant subtree in mutation order. Matching a window combines those constraints across different trees. The ancestral allele can also describe the complement of a clade. Our [implementation](../../../scripts/subtree_panels.py) reproduced all 395,741,500 donor mismatch counts and every selected donor against an independent genotype prefix-sum calculation. It materializes typed states for verification and does not establish a speedup over the genotype implementation.

We used the previous selector's 12 lowest mismatch counts per 64-marker window, breaking ties randomly. “IBS” below refers to these approximate matches. A stride of 16 markers with a final right-aligned window gave 110 windows per distinct query, 10,450 query-window pairs. We calculated the smallest exact cover in the tree at the physical midpoint by taking maximal subtrees whose leaves are all selected. For approximate covers, ascend from every selected tip as far as the descendant cap allows and merge duplicate roots. All 12 matches are retained in these diagnostics.

| Cover | Roots for IBS | Roots for random 12 | Donors covered for IBS | Mean purity | Endpoint Jaccard |
|---|---:|---:|---:|---:|---:|
| Exact | 11.91 | 12.00 | 12 | 100% | 0.993 |
| Up to 8 | 11.67 | 12.00 | 33 | 38.9% | 0.603 |
| Up to 32 | 11.13 | 11.98 | 126 | 10.8% | 0.480 |
| Up to 128 | 10.07 | 11.92 | 437 | 3.5% | 0.443 |

[Cover statistics](cover.csv) average per-window fractions. Jaccard compares the midpoint descendant set to the sets under the same root IDs at each endpoint, counting absent roots as empty. Exact covers persist largely because most roots are individual tips. The random tie breaking can scatter equally good donors, so these numbers measure compression of the **chosen list**, not the existence of other equally good compact lists.

## Can we choose a compact alternative?

We compared three selectors at caps of 8, 32 and 128 descendants, each returning 12 distinct donors per window. Rank eligible clades, skip overlapping clades, randomly thin the last clade to fit, and fill any shortfall from the IBS list. Larger caps can therefore produce fragmented final panels. The final union size varies by selector.

* **Seed** expands IBS tips in order of mismatch score to maximal capped clades, taking multi-tip clades first.
* **Mean** ranks multi-tip clades by their descendants' mean window mismatch count, computed by summing contiguous leaf ranges in tree traversal order.
* **Ancestor** ranks internal nodes by their own mismatch fraction over typed markers where active, requiring presence at half or more of the window's markers.

We [screened the nine settings](screen.csv) on accessions 0–9 before scoring the best cap per selector on the other 40. The best screened selector was Seed 8. For each query, we simplified to the union of selected samples, retained all sites and ran native tsls with internal nodes. The first RMSE column gives each retained active node one state. In an exploratory second run each selected tip gets one state **per window selecting it**. Each retained internal node still gets one state. We emulated integer weights using mutation-free children in disposable in-memory trees. These duplicate states have the same emissions as their parent and their combined refresh probability is proportional to multiplicity. No original tree was changed.

| Selection | Exact roots per window | Mean union size | Equal weights | Window counts | Window counts, remaining 40 |
|---|---:|---:|---:|---:|---:|
| IBS | 11.91 | 1,122 | 0.069677 | **0.069479** | 0.068597 |
| Seed 8 | 4.53 | 1,149 | 0.070043 | **0.069916** | 0.069078 |
| Mean 32 | 5.75 | 1,113 | 0.070257 | 0.070056 | 0.069185 |
| Ancestor 32 | 6.12 | 1,194 | 0.070855 | 0.070855 | 0.069999 |
| Full ARG | | 37,870 | 0.072908 | | |
| Tuned Beagle | | | 0.069951 | | |

The planned 90% recovery threshold was 0.070000, measured from full ARG to equal-weight IBS. Seed 8 recovered 88.7% at equal weights and 92.6% with counts. Its weighted difference from Beagle was −0.000035 (paired 95% interval −0.000638 to +0.000636). The weighted IBS result also overlaps Beagle (−0.000473, interval −0.001179 to +0.000307). Neither establishes superiority. The count experiment followed inspection of the full pilot. The remaining 40 exclude the cap screen, but prior parameter tuning and exploratory choices used this same region and panel.

## What happens if the preferred set moves?

The [experimental sample-only kernel](../../../scripts/weighted_ls.cpp) uses the nearest window centre, ties to the left. It freezes the selected sample IDs from each midpoint for its region. Starting states follow the first distribution. On a refresh at site j, choose from the new local empirical distribution with probability 1 − ε and uniformly from all donors with probability ε. Otherwise the donor continues. In hard mode a donor outside the new set must refresh. We retained the original distance hazard throughout.

Between typed markers the transition is a mixture of staying and refreshing. Within a constant distribution these transitions compose by multiplying stay probabilities. The kernel saves forward messages at typed markers, endpoints and both sides of distribution changes. It computes the backward message using the transposed transition and projects both messages to each intervening hidden site. Zero-background runs can omit all samples never selected.

| Sample-only copying rule | IBS | Seed 8 |
|---|---:|---:|
| Full uniform panel | 0.072725 | 0.072725 |
| Hard exit | 0.076330 | 0.080983 |
| Local refresh only | 0.071963 | 0.073465 |
| 1% global background | 0.071947 | 0.073428 |
| 10% global background | 0.071792 | 0.073144 |
| 50% global background | 0.070907 | 0.071917 |
| Equal-weight fixed union | 0.069475 | 0.069834 |
| Pool 5 windows | 0.071289 | 0.072444 |
| Pool 21 windows | 0.070005 | 0.070800 |
| Pool all 110 windows | **0.069279** | **0.069711** |

[Adjacent lists](turnover.csv) shared zero donors at 79.2% of IBS transitions and 88.3% of Seed 8 transitions. Hard exits therefore force many switches even when the distance hazard is small. The exploratory pooling runs average the empirical distributions of consecutive windows centred on the current one, shifting the whole block inside the available range at the ends. Donors selected repeatedly receive more weight. Pooling improves the point estimates as the block widens here. Pooling a whole chromosome could wash out local structure. The sample-only and native columns involve different state spaces.

[Paired comparisons and variable-site RMSE](accuracy.csv) · [Per-accession MSE](accessions.csv). Deltas subtract the named reference from the row method. Wins count lower MSE. We used 10,000 paired accession resamples, seed 42. Intervals condition on this region and settings and do not adjust for model search.

## Does better genealogy help?

We reused the [20 msprime regions](../gap/README.md#what-the-simulations-separate), 128 donor and 24 target haplotypes per region, with nested sets of 25 and 100 common markers. Each simulation used eight-marker windows at stride two, six donors per window, cap eight, switch rate 5 × 10⁻⁶ per bp and mismatch 0.001. The true donor tree sequence and the inferred one encode the same donor genotypes. We used the original joint genealogy only to check whether the selected set contained **any** donor tied for most recent coalescence with the target at the midpoint.

| Markers | IBS exact roots, true / inferred | IBS nearest hit | Seed 8 nearest hit, true / inferred | Seed 8 fixed-union RMSE, true / inferred |
|---|---:|---:|---:|---:|
| 25 | 4.75 / 4.94 | 59.2% | 45.0% / 46.1% | 0.18459 / 0.18653 |
| 100 | 5.17 / 5.35 | 45.6% | 35.6% / 36.5% | 0.09473 / 0.09468 |

True trees gave slightly more compact IBS covers. They did not consistently improve the seeded selector's donor recovery or prediction. The paired inferred-minus-true RMSE intervals for Seed 8 were −0.00113 to +0.00539 and −0.00128 to +0.00128. The IBS-only predictions agreed across genealogies. All comparisons weight regions equally. These small panmictic simulations test mechanism and have different LD and marker densities from rice.

The [dense all-node reference](../../../scripts/weighted_ls.py) also tracks the exact midpoint cover roots for Seed 8 through changing trees, including active internal descendants. If all roots vanish it falls back to the selected leaves. It redistributes the mass of disappearing states. This smaller check used the first diploid in each replicate. At 100 markers on true trees, global RMSE was 0.10436, local refresh 0.14532, 10% background 0.12625 and hard exit 0.26057. The simulated all-node comparison has fewer targets than the sample-only runs. The simulation panel diagnostics describe the underlying window lists even for global controls.

[Simulation records](simulation.csv) · [Paired region bootstrap and recovery](simulation-summary.csv) · [Simulation code](../../../scripts/subtree_sim.py)

## Implications for tsls

I would test **fixed, query-specific refresh weights** on independent arms before adding an API. A future optional run argument could carry nonnegative node weights, normalized over active eligible nodes at each site. Apply these to initialization and refresh, retain the existing model's treatment of disappearing nodes, and leave the default uniform. Define zero total eligible mass explicitly. Keep selection outside the shared index. Start with the conserving model and require agreement with the dense reference. The backward pass must use the weighted expectation and the missing-site optimization must account for nonuniform refresh increments. A separate hard-exit policy has little support here.

The experiments support pooling repeated matches. They offer little reason to build a hard moving-subtree constraint. Even Seed 8 uses IBS seeds, and the standalone clade ranking methods lost accuracy. This prototype does not show that the extra selection work accelerates imputation or that the working probabilities are calibrated.

## Cost and reproduction

[Preparation](preparation.csv) took 31 CPU seconds to paint and cross-check genotypes and compute independent reference scores, then 66 seconds for all selectors, comparisons and diagnostics combined, with about 1.48 GiB peak RSS. [Ranking times](selectors.csv) exclude shared score construction. [Native runs](native.csv) took 30–35 CPU seconds per winning method after the 8–10 second screen per setting. [Count-weighted runs](votes.csv) took 56–63 seconds each. [Weighted sample runs](weighted.csv) used about 9–10 seconds per restricted method and 56–57 seconds with global background. [Pooling](pooled.csv) took about 9–10 seconds per method. Times are process CPU seconds on a shared four-core VM. Peak RSS in KiB is per worker. Timing excludes some setup and scoring and is indicative only.

From the repository root, use the [gap study environments and artifacts](../gap/README.md#full-reproduction) including work/gap, the compiled sample kernel, pilot trees and cached controls. Run the following.

```bash
bash scripts/run-subtrees.sh
work/a2/bin/python -m pytest -q
```

The [runner](../../../scripts/run-subtrees.sh) compiles the new kernel and runs [rice experiments](../../../scripts/subtree_rice.py), simulations and [summaries](../../../scripts/subtree_summary.py). Generated panels and predictions stay in work/subtrees. The [tests](../../../tests/test_subtrees.py) check mutation reversals, subtree covers, uniform and restricted equivalence, repeated votes, disjoint panels and exhaustive path enumeration with disappearing states. No tsls source or defaults are changed.
