# Does weighting the original ARG reproduce donor restriction?

Yes for the sample-only model. On the [100K pilot](../pilot-100k/subtrees/README.md), the weighted engine ran on all original nodes, with a different distribution for each of the 95 distinct query haplotypes. It reproduced three independent sample-only calculations across **all 97,959 sites**. The dosage RMSE uses only the 96,156 hidden sites in the 50 diploids.

| Copying distribution | RMSE | Largest absolute difference in saved haploid probabilities |
|---|---:|---:|
| Original ARG, equal node weights and matched rates | 0.072908 | |
| Current window, 12 donors | 0.071963 | 9.1e-13 |
| Equal weight on every donor selected at least once | 0.069475 | 1.2e-10 |
| Weight proportional to selection count | **0.069279** | 4.7e-10 |
| Phased Beagle | 0.069951 | |

At these matched rates, giving every sample equal weight while excluding internal nodes gave 0.072725 in the [earlier exact sample calculation](../pilot-100k/gap/README.md). Removing internal nodes accounts for 0.000183 of the 0.003629 improvement here. Favoring IBS donors among the samples accounts for the remaining 0.003446, about 95% along this sequence of changes.

The equal-weight and Beagle controls come from the [gap study](../pilot-100k/gap/README.md). [Native checks](native_pilot.csv) compare float32 predictions with the independent marker bridge. The final checkpoint build repeated the comparison at double precision against saved float32 outputs for the first diploid, including a 10% background mixture. The [maximum differences](confirmation.csv) were below 3e-8. Rebuilding the IBS selector with packed genotypes reproduced every pilot donor ID. Clade thinning uses a separate random stream in the full-arm driver, so pilot and arm seed labels refer to the same rule with different random draws.

## What changes in the model?

The prior controls initial copying and the destination of a refresh. It also controls where probability goes when a node disappears in the conserving model. Every node with posterior probability still contributes to its allele. A zero destination weight permits a continuing path. The earlier [forced-exit control](../pilot-100k/subtrees/weighted.csv) scored 0.076330. No simplification or mutation-free duplicates are needed to express selection counts.

The [mechanism screen](mechanisms.csv) uses the first 10 accessions only. Giving each selected sample its vote count and every retained internal node unit weight on a simplified ARG reproduced the explicit duplicate-child experiments within 8e-12. This is a different prior from setting all internal weights to zero on the original ARG.

On the original ARG, sample-only selection counts scored 0.072809 in the screen. Moving 10%, 25% or 50% of each vote to the ancestors of the donor at its window midpoint scored 0.072812, 0.072819 and 0.072841. Each path's share was divided equally among its ancestors before pooling over windows, and only active nodes participate in each refresh. Age-only weights proportional to exp(−time/scale), with scales of 0.1, 1 or 10 times the median positive node age, scored 0.077477 to 0.077574. There was no evidence here that positive ancestor weights help. Equal weights on the union of selected donors won this small screen (0.072425), yet selection counts did better across all 50. That reversal is one reason to treat small differences cautiously.

## Choice of transfer settings

The [development table](development.csv) separates accessions 0–9 and 10–49 on two chr2 intervals. In the pilot, all 110 windows together did better than one, five or 21 windows. In the distal 100,000 retained sites, five windows won on the first 10, and the full interval was slightly better on the remaining 40. The second interval has fewer than 110 windows. These short intervals cannot distinguish whole-arm pooling from a 110-window limit. The arm study therefore includes both, with no background, the original matched rate and mismatch 0.08. The 2× rate and 0.12 mismatch combination is a sensitivity analysis chosen after seeing both development folds. It was strongest on the distal remaining 40. The four background fractions were screened on the first 10 only. Background is uniform over all samples.

## Costs

The [unweighted benchmark](benchmark.csv) reruns three pilot diploids in a fresh process for each build. Median CPU seconds per diploid were 8.73 on a2 and 8.18 with the patch. Peak RSS was 1,121,228 KiB in both processes. This is a small regression check on a shared machine. Wall times include contention. The results do not establish a speedup.

At a missing site, the weighted implementation maintains subtree sums of the forward residual, the weighted backward residual, their unweighted product and the weights. The [final-build diagnostics](confirmation.csv) show zero backward fallback scans and 103 missing-site frame breaks with a schedule of 110 windows. The remaining boundaries were typed. A sample-wide 10% mixture raised the snapshot count from about one million to 72 million entries per query. In that case the engine wrote one tree checkpoint with 45,937 nodes and reconstructed intermediate values during the backward pass. The checkpoint stores a double and two int32s per node, about 735 kB. For the sparse pilot distributions there was no checkpoint I/O.
