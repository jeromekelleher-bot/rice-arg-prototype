# Does local copying improve tsinfer sample paths?

The [tie investigation](TIES.md) follows up the seeded result with a deterministic tree medoid and new masks.

**The clade transition changes the inferred paths substantially. We found no improvement in held-out allele prediction from using it in Viterbi.** The same idea [worked well for posterior imputation](../lineage/README.md). These are different inference problems. Viterbi selects one complete path through ancestral nodes. Imputation averages over paths through continuously present reference samples.

## What was tested

We used the original tsinfer chromosome 2 pilot checkpoint with 76,842 ancestral nodes and 97,845 inference sites. The matcher extended it with 100 phased WGS haplotypes from the 50 diploids excluded before inference. The new C++ Viterbi implementation uses subtree maxima in place of clade means. It returns paths to the actual tsinfer sample-group extension. Every reconstructed sample allele was checked, including the distinction between observed sites and sites predicted without inserting corrective mutations.

We held the original sample matching map and mismatch parameter fixed. At each inference site, maximal subtrees of at most 128 active ancestor nodes define local destinations. An ancestor above the cut gets a singleton group. These are topological groups. Population labels are used only for evaluation. See [model and controls](METHODS.md) and [reproduction](REPRODUCE.md).

## Prediction versus path structure

The first four numerical columns come from the complete WGS fits. Errors are from a separate rerun with 9,784 sites masked per haplotype, **978,400 hidden alleles** in total. The same mask was used for every method. A switch within the model's cut is counted if the previous parent belongs to the new parent's clade on entry. The common population clade column uses the independent opposite-chromosome grouping and counts only switches with a common ancestor on the receiving tree.

| Model | Switches | Sample mutations | Within cut | Common population clade | Masked errors |
|---|---:|---:|---:|---:|---:|
| Stock tsls | 6,192 | 253 | 2.79% | 48.56% | 1,818 |
| Stock, seeded ties 1–100 | 6,192 | 253 | 2.62% | 47.91% | 1,692 |
| Uniform, prototype decoder | 6,192 | 253 | 2.57% | 48.09% | 1,742 |
| Uniform, global rate 0.1 | 5,888 | 405 | 2.55% | 47.77% | 1,802 |
| Uniform, total rate 3.1 | 6,540 | 79 | 2.72% | 48.59% | 1,873 |
| Uniform, matched switch count | 6,434 | 132 | 2.74% | 48.82% | 1,860 |
| Local, g = 0.1 and ℓ = 3 | 6,385 | 176 | 22.19% | 53.83% | 1,862 |
| Local, g = 0.1 and ℓ = 0.9 | 6,356 | 179 | 21.40% | 53.57% | 1,848 |

[Per-method results](viterbi.csv) · [Paired accession comparisons](paired.csv) · [Population checks](held_population.csv)

Compared with stock tsls, the transferred model adds 193 parent changes and saves 77 sample mutations. It makes 44 extra errors on the masked rerun, a mean increase of 0.88 alleles per diploid (paired 95% bootstrap interval −0.26 to +2.14). The uniform model with a similar switch count makes almost exactly the same number of errors. Keeping the stock total refresh hazard and making 90% of refreshes local still leaves 30 more errors than stock. None of these comparisons demonstrates improved prediction.

The transferred model more often puts both parents in one broadly population-enriched clade. But among switches with two assignable flanking groups, the same-label fraction falls from 91.18% to 89.91%. The corresponding within-group expectations after conditioning on position and focal group are 89.97% and 88.17%. The model alters which events occur and which ones can be assigned. More local switches are expected by construction and are insufficient evidence of more accurate breakpoints.

## Tie breaking changes the result

Turning off local transitions recovers the stock all_nodes likelihood. Across all 100 haplotypes with and without masking, the largest absolute difference in optimal log scores was below 5 × 10⁻¹³. Both deterministic decoders inferred the same total number of switches and mutations. Their different traversal and tie conventions nevertheless changed the masked error count by 76, larger than the difference between the local model and stock.

[Five runs with random tie choices](ties.csv) in stock Viterbi produced 1,692, 1,666, 1,667, 1,646 and 1,671 errors. Each had exactly 5,713 switches and 223 mismatches at observed sites. These draws share a single mask and cohort. They do not establish that random tie breaking is generally preferable. They do show that selecting a single best path leaves substantial uncertainty about the donor at an unobserved site.

Averaging the five error counts per accession reduced errors by 2.992 per diploid relative to deterministic stock ([paired 95% interval](tie_pairs.csv) for the reduction 1.736 to 4.356). This is an 8.2% reduction in total error count on this mask. We averaged losses, without combining predictions across paths. These intervals resample accessions conditional on the five sets of seeds and are exploratory.

We independently replayed the first set of seeds through tsinfer, checked every reconstructed genotype and compared the optimal scores with deterministic stock. All 100 masked error counts from parent paths agreed with direct stock predictions. The same seeds on complete WGS produced the same total number of switches and mutations as stock, but agreement between assignable broad flanking labels fell from 91.18% to 87.79%. A method can therefore achieve fewer prediction errors while reducing this population metric.

## What to take forward

Keep the clade process as an imputation candidate. For tsinfer, retain stock matching while investigating how much genealogy is identifiable among equally scoring paths. A useful next test would compare inferred parent changes against known local ancestry in simulations, with tie policy held constant. The rice analysis has no true breakpoints and changes only final sample placement on an existing ancestor checkpoint. The [four-arm population audit](POPULATION.md) provides a separate descriptive check on existing matches.

The C++ reference Viterbi decoder took about 9.4 median CPU seconds per pilot haplotype versus 0.57 for stock tsls, excluding shared index construction. It stores a 5.7 GB preorder cache. The prototype was built to check the model before committing to a compressed production implementation. Given the prediction results, performance work focused on the imputation kernel.
