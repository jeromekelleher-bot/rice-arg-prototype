# Where do inferred sample switches occur?

**Most assignable switches stay within a broad genetic group. Fewer connect two parents in one identifiable population clade.** Those are different properties. An accession can draw donors from two distant branches of the same population.

We used direct sample edges in four existing tsinfer rice ARGs, before simplification, under the default and uniform physical-map settings. These are inferred parent changes, which can reflect phasing, tie breaking, errors or missing donors as well as biological recombination. We cannot identify true crossovers in these samples. The pilot overlaps chr2 left and is excluded from all totals on this page.

## Independent genetic groupings

The data lack population labels. We clustered the 18,935 diploid reference accessions using common SNPs on the opposite chromosome. Chromosome 3 defined the groups for chromosome 2 and vice versa. The [adjusted Rand index](agreement.csv) between the two independent groupings was 0.914 for two clusters, 0.655 for five and 0.534 for eight. We use two for the main result because it is the most reproducible. These are [data-derived groups](groups.csv) with no assumed varietal identity.

The [methods](METHODS.md) describe the two tests. Both exclude the two haplotypes of the focal accession and require at least eight other reference haplotypes and 70% agreement to label a clade.

* **Flanking labels** measure whether each parent has a similar local genetic background on its own side of the breakpoint. Start at the parent and take the first ancestor with adequate support. Count agreement only where both sides can be labeled. Coverage is the fraction of all switches meeting that requirement.
* **Shared clade** asks if the smallest adequately supported subtree containing both copying parents on the right side is population-enriched. Its denominator includes all switches where the two parents share an ancestor on that side. A mixed clade counts as a failure. The subgroup matching the focal accession is more restrictive still.

## All four arms

| Setting | Groups | Coverage | Same flanking label | Expected given block | Expected given block and focal group | Shared clade | Shared clade matching focal group |
|---|---:|---:|---:|---:|---:|---:|---:|
| Default | 2 | 86.48% | 91.94% | 74.11% | 87.25% | 45.58% | 41.82% |
| Physical map | 2 | 87.87% | 93.17% | 75.09% | 88.18% | 68.63% | 63.34% |
| Default | 5 | 50.11% | 88.33% | 54.36% | 81.35% | 24.34% | 20.34% |
| Physical map | 5 | 52.67% | 89.93% | 54.67% | 82.46% | 42.93% | 36.62% |
| Default | 8 | 14.81% | 86.08% | 27.72% | 76.89% | 5.86% | 5.01% |
| Physical map | 8 | 16.10% | 87.87% | 28.75% | 77.93% | 12.97% | 11.03% |

The [per-arm counts](population.csv) give 19,753,747 switches at default settings and 17,398,290 after rematching. The broad flanking-label test assigned 17,083,114 and 15,287,069 respectively. After matching by 50 kb block and focal group, agreement remained about five percentage points above expectation. The finer partitions leave many events unclassified. Their raw percentages describe a more selected subset.

Of 19,611,129 original switches with a common ancestor on the right, 8,939,570 were enclosed by one broad population-enriched clade. Rematching raised that count to 11,921,475 of 17,370,227, despite reducing the total number of switches. This change occurs on every arm. Changing the recombination model alters which sequences and breakpoints the Viterbi decoder prefers. It may also change how many other samples support the clades. The two sets of reconstructed paths do not isolate map variation from the overall rate and tie breaking.

These millions of events are correlated within samples and shared trees. They should not be treated as independent replicates. The [imputation comparison](../lineage/README.md) found changes under 0.00002 RMSE on the two rematched arms tested. Imputation can be insensitive to substantial changes in path structure. Stronger clustering on its own cannot establish a better reconstructed genealogy.
