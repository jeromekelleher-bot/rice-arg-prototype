# Population structure and Viterbi sample matching

## Population diagnostics

The input has sample identifiers and no supplied population assignments. We estimate genetic groups from the **other chromosome**. Within each arm select the first common variant (minor allele frequency at least 10%) following each of 512 equally spaced bin starts, dropping repeats. Standardise diploid minor-allele counts in 18,935 reference accessions and use their first 10 principal components. Fit k-means with 10 k-means++ starts (seeds 0–9) and 50 iterations per start. Project the excluded accessions onto the same axes and assign the nearest centre. No group labels enter inference. Clusters are empirical proxies and have no assigned botanical names.

Compare the labelings from chromosomes 2 and 3 by adjusted Rand index. Use the best-reproduced broad split for the main diagnostic and the finer splits to check sensitivity. Each chromosome has its own arbitrary cluster numbering.

1. Use direct sample edges in matched.trees before post-processing, path compression or simplification. Count an event when adjacent segments of the same sample haplotype have different copying parents. This identifies a switch inferred by the matcher. There is no observed crossover truth here.
2. On each side of the breakpoint, start at that side's copying parent. Walk upward to the smallest enclosing clade with at least eight reference haplotypes from other accessions. Exclude both phases of the focal accession. In the held-out comparison exclude all 50 targets from the reference counts. Assign the clade to its majority group if it has at least 70% support.
3. Among events assigned on both sides, report the fraction retaining the same population group and the fraction in the focal accession's group on both sides. Report coverage because ambiguous and sparsely represented lineages can be systematically different.
4. Calculate the expected match fraction after randomly pairing the left and right labels within 50 kb bins. Also condition on the focal genetic group within each bin. Use exact expectations from the observed marginal counts. This controls for broad population membership and location. It does not account for individual kinship or correlations among switches.

## Extending the model to ancestral copying states

The [imputation model](../lineage/MODEL.md) has continuously present sample donors. The tsinfer ancestor checkpoint instead has **zero sample nodes** and a varying set of active ancestors. For final sample matching, count active copying nodes in each descendant subtree, including its root. Take maximal subtrees of size at most 128. Each ancestor above the cut gets its own singleton group. These are topological clades defined without population labels, distinct from the evaluation groups.

Use the current inference site's tree on entry. With r from the original uniform physical map, put a = (1 − r)^g and b = (1 − r)^ℓ. For a destination v, the transition weight from u is

$$
T(u,v) = (1-a)/N
+ a(1-b)\,\mathbf{1}[u\in C(v)]/|C(v)|
+ ab\,\mathbf{1}[u=v].
$$

Here N counts **all checkpoint nodes** to recover tsinfer's stock tsls all_nodes convention at g = 1 and ℓ = 0. Only active destinations are allowed. A predecessor which has left the tree can use only the global term. This is a path weight with loss of mass on absent nodes, unlike the stochastic sample-only process. Local groups and identity are evaluated on each tree. The checkpoint has a breakpoint only at an inference site, so a node cannot disappear and reappear unseen in a gap.

The max-product update compares a stay, a jump from the highest-scoring member of the group and a jump from the highest-scoring predecessor anywhere. The diagonal includes all three terms. A local jump includes global and local mass. Maximising over event type would give a different decoder. Preorder traversal makes both groups and the descendants of each site's mutation contiguous. A packed tree cache stores one word per active node per tree. Linked traceback records share the winning predecessor across destinations. The reference implementation is linear in active nodes per inference site and uses double-precision log weights.

## Matched evaluation

Use the existing donor-only chromosome 2 pilot checkpoint from tsinfer before its final sample group. Fit 100 new haplotypes from 50 phased WGS accessions excluded before inference. All comparisons use the same ancestral haplotypes, calibrated physical map from the previous rematch and tsinfer mismatch probability 10⁻²⁰. Transfer the imputation multipliers g = 0.1 and ℓ = 3. The mismatch setting for imputation would permit many genotyping discrepancies inappropriate for matching WGS samples.

Compare with stock tsls at the original rate, global rate alone (0.1) and total rate (3.1), transforming r to 1 − (1 − r)^rate. Also run the new decoder at the original rate with no local component as a score and tie-breaking control. Use the checkpoint's ancestral and derived allele coding and map the ultimate root to its mutation-free child for tsinfer. Insert the actual paths and mutations with tsinfer.matching.extend_ts and verify every reconstructed genotype before scoring. The external targets have separate sample IDs and phases. They are never used as donors for one another.

Measure sample switches, mutations and population diagnostics on complete inference-site haplotypes. In a separate validation pass mask 10% of interior inference sites (shared seed 42). Compare predicted alleles with the held-out WGS calls. Never patch a hidden allele with a mutation. Bootstrap pairs of haplotypes together by accession. All target checks are retrospective because this panel was used in the imputation work. Neither a smaller ARG nor higher population consistency alone proves a more accurate genealogy.

## Do the two parents share one clade?

A second, stricter diagnostic asks whether **one subtree in the receiving tree** contains both copying parents and has a clear population majority. Start at their MRCA in that tree, ascend if necessary to reach the same minimum support of eight other reference haplotypes, and evaluate the same 70% threshold. Record the group at that first supported ancestor. A mixed clade fails this test even if a more distant ancestor would be sufficiently enriched. If the old parent is absent or disconnected, exclude the event from this diagnostic. The columns parents_present, enclosing_group and enclosing_focal give respectively the denominator, the number with a common enriched clade and the number where its group matches the focal accession. Two flanking clades can have the same population label without passing this check.

After inspecting full-data switch counts we added one descriptive control. Interpolate the log global multiplier between stock and 3.1 to match the total of 6,385 switches in the local model. The resulting multiplier is 3.1 raised to (6385 − 6192) / (6540 − 6192). Use it unchanged in the masked comparison. This sensitivity check uses the complete sample paths to choose its rate and is not an independent tuning experiment.

One additional sensitivity test assigns g = 0.1 and ℓ = 0.9. This retains the stock total refresh hazard while moving 90% of it into local transitions. We added this comparison after inspecting the transferred model's prediction errors. The total hazard differs from the effective donor-change rate because self-refresh is possible.

## Tied paths

The new decoder visits active donors in preorder and retains the first maximizing predecessor, preferring a stay on ties. Stock tsls uses its own ordering. Compare their optimal scores under the identical uniform model using the same evaluator on both paths. Scores omit initial and emission factors common to all paths for one input. We also rerun stock Viterbi five times on the masked queries with distinct seeds 1–500. Each traceback draws among optimal final donors and optimal predecessors at ties. These are local tie choices. They do not sample the posterior over paths or imply equal probability for every optimal path.
