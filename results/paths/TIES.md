# Which optimal donor should Viterbi choose?

**The tree medoid reduced prediction errors on all six follow-up checks.** Across four new pilot masks the reductions relative to default ranged from 9.7% to 12.0%. The reductions were 5.8% and 8.3% on the two chromosome 3 windows. Median paired CPU cost rose 3.8% on the pilot. We recommend an opt-in traceback policy because better masked prediction did not translate into stronger broad population agreement.

The imputation model changes the transition probabilities. This experiment keeps the original all-nodes model and changes only the choice among exactly equal optimal costs. We use 100 haplotypes from the 50 diploids excluded from inference. The pilot has 97,845 inference sites. The shared discovery mask hides 9,784 of them per haplotype. We evaluate donor alleles before adding corrective mutations.

## Localising the difference

| Pilot traceback rule | Hidden errors | Missed derived | Spurious derived |
|---|---:|---:|---:|
| Default | 1,818 | 849 | 969 |
| Reuse recorded winner in expanded traceback | 1,818 | 849 | 969 |
| First expanded candidate | 1,808 | 846 | 962 |
| Random endpoint only | 1,812 | 846 | 966 |
| Random predecessors only | 1,657 | 788 | 869 |
| Random among listed representatives | 1,785 | 815 | 970 |
| Random among all tied nodes | 1,692 | 786 | 906 |
| Youngest | 1,757 | 810 | 947 |
| Oldest | 1,639 | 812 | 827 |
| Smallest ID | 1,636 | 816 | 820 |
| Largest ID | 1,703 | 792 | 911 |
| Most tied descendants including self | 1,616 | 806 | 810 |
| Medoid by branch length | 1,582 | 754 | 828 |
| Medoid by edges, largest ID on equality | 1,591 | 767 | 824 |
| Medoid by edges, smallest ID on equality | **1,575** | **762** | **813** |

All rows have 5,713 switches and 223 mismatches at observed sites. We checked optimal score equality per haplotype to absolute tolerance 1e-8 by summing log switch odds and log mismatch odds. This drops the same constants from all paths. The discovery table combines [traceback controls](probe-42-0.1.csv), [centrality controls](central-42-0.1.csv) and [secondary ID checks](residual-42-0.1.csv). The age rules keep the first candidate on an exact age tie. The other centrality rules use smallest ID unless specified.

Most of the difference arises when choosing a predecessor. The compressed likelihood list represents regions of nodes with a shared score. A large region can get only one entry. Enumerating all tied nodes and sampling gives that region more probability. Choosing uniformly among listed representatives loses much of the gain. This is a distinction between the probability of choosing a score region and the probability of choosing a particular donor within it.

[Classifying donor changes](tie_direction.csv) helps separate the two. For the first seeded run, 440,846 hidden calls changed donor. Only 610 changed predicted allele. Among the 207,378 calls that moved to a descendant, 28 errors were fixed and 17 introduced. Moves to a direct or indirect ancestor broke even. Moves to other branches accounted for 115 of the 126 net corrections. In particular, randomisation greatly reduced mean donor age, yet always taking the youngest was relatively weak. These observations support a role for how ties distribute across branches. They cannot identify a single causal feature of the true genealogy.

## A deterministic rule

At each endpoint or predecessor choice, consider the complete set of tied nodes in that site's tree. The expected number of edges from a candidate to a uniform draw from the set is its sum of distances to the candidates divided by their count. Minimise that quantity among the tied nodes. This is a tree medoid. It needs no fitted parameters, draws or knowledge of the hidden alleles.

For each edge, the candidates on either side vote for their own side. Descending into a subtree with k of C candidates changes the sum by C − 2k. This gives a linear calculation over the union of paths from tied nodes to the virtual root. [tsls PR #44](https://github.com/tskit-dev/tsls/pull/44) implements this with the optional argument `tie_break="medoid"`. It uses the tree at the candidate site before returning to the right of a breakpoint. It joins components through the virtual root and favours smaller IDs on equal sums. Unary nodes and the numbering of residual ties can affect the result.

The rule represents the local uniform draw under tree distance. It does not sample uniformly from complete optimal paths, optimise a chromosome-wide distance or directly minimise allele prediction error. Population structure and historical breakpoint accuracy are separate questions.

## Validation design

The discovery mask was used to develop this rule. We then held the implementation fixed and changed masks and genomic intervals. On chromosome 2 we repeated the exercise at 10%, 5% and 20% missingness. On each chromosome 3 arm we took the central 100,000 inference sites of the last ancestor-only checkpoint and hid 10%. We retained all node IDs, including inactive nodes, to preserve the denominator of the all-nodes model. These are window matches with fresh starts. The left arm uses group 7906 at [9,810,111, 11,412,510) and the right arm group 10601 at [26,520,010, 27,916,479). The same pilot physical recombination rate and mismatch probability were used throughout.

[Paired comparisons](tie_summary.csv) use 10,000 bootstrap resamples of the 50 diploids within each experiment. Intervals describe variation across accessions conditional on the panel, mask and seed schedule. The masks overlap and the windows use the same accessions. Interpret them as sensitivity checks within this cohort. FN and FP refer to the mutation-derived state, which need not be ALT. The age column is the mean inferred donor time over hidden calls.

## Replication

| Window and mask seed | Hidden fraction | Default errors | Seeded errors | Medoid errors | Medoid minus default per diploid, 95% interval |
|---|---:|---:|---:|---:|---:|
| Chr2 pilot, 42 (discovery) | 10% | 1,818 | 1,692 | 1,575 | −4.86 [−6.66, −3.28] |
| Chr2 pilot, 137 | 10% | 1,751 | 1,657 | 1,548 | −4.06 [−5.36, −2.92] |
| Chr2 pilot, 284 | 10% | 1,766 | 1,669 | 1,595 | −3.42 [−5.10, −2.02] |
| Chr2 pilot, 517 | 5% | 999 | 927 | 879 | −2.40 [−3.46, −1.48] |
| Chr2 pilot, 729 | 20% | 3,774 | 3,489 | 3,363 | −8.22 [−11.40, −5.48] |
| Chr3 left, 774 | 10% | 2,012 | 1,935 | 1,895 | −2.34 [−3.68, −1.16] |
| Chr3 right, 774 | 10% | 2,008 | 1,902 | 1,841 | −3.34 [−4.80, −2.08] |

[Comparisons with both alternatives](medoid_comparisons.csv) are paired within mask. For example, on chr3 left the difference relative to a seeded draw was −0.80 [−1.78, 0.08] errors per diploid. This comparison is less conclusive than the one with default traceback. Seeded results in the validation table use one draw per haplotype with seeds 1–100. Each cell counts errors across the entire cohort.

### Runtime

We warmed one native matcher with each policy and [rotated all six orderings](tie_benchmark.csv) over 24 pilot queries in one thread. Median thread CPU was 0.649 s for default, 0.655 s for seeded and 0.660 s for medoid. The median of paired medoid/default time ratios was 1.038. This experiment measures the incremental cost on the rice pilot. Other work ran simultaneously on the VM. Trees with many ties may require substantially more work.

### Repeated ablations

With the same three seed schedules in each control, the full draws made 1,692, 1,666 and 1,667 errors. The [repeated ablations](tie_repeats.csv) gave 1,813, 1,815 and 1,812 when only the endpoint was random, and 1,681, 1,666 and 1,697 when only the predecessors were random. Sampling among listed representatives gave 1,778, 1,766 and 1,781. Although the seed schedules match, the policies can consume different numbers of draws. The repeated differences support the predecessor and region-size explanation.

### What changes in the inferred sample paths?

We passed the medoid paths back through the same tsinfer sample-group extension as the existing controls and verified every reconstructed allele. The [masked run](paths-medoid-masked.csv) gave 1,575 errors, matching native decoding. The [complete WGS run](paths-medoid-full.csv) had 6,192 switches and 253 observed mismatches, the same totals as stock. At the broad population split, [medoid paths](held-medoid-full.csv) had 4,917 assignable switches with 88.45% same-label flanks, compared with [4,841 and 91.18% for stock](held-stock-full.csv) and [4,986 and 87.79% for seeded](held-seeded-full.csv). The position and focal-group conditioned expectation also changed, from 89.97% to 87.25%. Both methods sit about 1.2 percentage points above their respective expectations. The counts and composition of assigned switches change with the policy, limiting interpretation of raw agreement.

These experiments test final sample placement on existing ancestors. Hidden-allele prediction improves, but there is no ground truth here for recombination locations or the inferred ancestral topology. Keep the rule optional.
