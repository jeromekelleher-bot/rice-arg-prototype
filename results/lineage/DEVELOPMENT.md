# Does the genealogy help?

## Rice development intervals

[Screening 60 two-scale and 21 uniform settings](screen.csv) on the first ten accessions initially favored a cap of 32 with frequent local refreshes. [Refining the mismatch rate](refine.csv) moved the best score to **K = 128, g = 0.1, ℓ = 3, μ = 0.12**. The best cap of 32 was only 0.000098 higher in combined RMSE. The chosen global rate is at the bottom of the grid and the mismatch rate at the top. These are working parameters. In particular μ absorbs model error and should not be read as a measured genotyping error.

The [other 40 accessions](validation.csv) favored local transitions on both intervals. For comparison, the tuned uniform model uses g = 3 and μ = 0.04. Each score is hidden-site diploid dosage RMSE.

| Model | Pilot, remaining 40 | Distal chr2 left, remaining 40 |
|---|---:|---:|
| Original uniform sample copying | 0.071496 | 0.088552 |
| Tuned uniform sample copying | 0.071611 | 0.087484 |
| Matched probability of changing donor | 0.071609 | 0.086518 |
| Shuffled sample labels | 0.083615 | 0.088873 |
| Five nested cuts | 0.069818 | 0.084356 |
| Two-scale copying | **0.069283** | **0.084248** |

Two controls help distinguish mechanisms.

* The [matched-switch calculation](matched.csv) retains the selected mismatch rate. It matches the average prior probability of different endpoint donors across typed markers, 3.62% in the pilot and 0.68% in the distal interval. The local model still improves RMSE by about 0.0023 on each interval. Simply changing how often a path switches does not explain the gain.
* One fixed permutation of sample labels across the entire ARG preserves clade sizes and their overlap through time. With this permutation the score deteriorates on both intervals. Forcing frequent switches into unrelated groups can be harmful. The comparison with a separately tuned uniform model measures the gain over dispensing with the groups altogether.

On all 50 pilot accessions the two-scale model scored 0.070250 against 0.069951 for phased Beagle. The point estimate is 0.43% higher. The paired 95% interval for the absolute difference spans −0.001020 to +0.001598, so the pilot alone cannot establish equivalence. Beagle won on 35 of the 50 accessions. Both these accessions and this pilot region have been used in earlier experiments.

## Does changing trees between markers matter?

Over the first 2,000 pilot sites, the [every-tree comparison](marginal.csv) used 992 trees and the marker approximation used 42 cuts. Across the ten development accessions and 1,958 hidden sites, their dosage predictions differed by 0.001261 RMS, with a maximum absolute difference of 0.03273. RMSE was 0.074586 using every tree and 0.074469 using marker partitions. The two processes can give different predictions. This small check supports testing the less expensive marker approximation and leaves open the effect in longer gaps.

The [uniform limit](uniform_check.csv) agreed with the independent sample-only implementation within 1.2 × 10⁻⁷ in saved diploid dosages across all 50 pilot accessions and 97,959 retained sites. Tiny cases compare the C++ implementation to full matrix exponentials and exhaustive path enumeration. Tests include all five nested levels, clade changes, forests, polytomies, singleton groups, tied distances, checkpoint boundaries and long gaps.

## Simulation

[Replicate scores](simulation.csv) and [paired summaries](simulation_summary.csv) use 10 simulated donor panels per demographic design. Below are the lowest aggregate scores in each grid, with the baseline shown separately.

| Design | Base uniform | Tuned uniform | True donor trees | Inferred donor trees |
|---|---:|---:|---:|---:|
| Panmictic | 0.097680 | 0.095584 | 0.095490 | 0.095546 |
| Two populations | 0.110215 | 0.106653 | 0.106762 | 0.106809 |

The true and inferred trees perform similarly here. Faster uniform switching captures nearly all the improvement over the base uniform model in these simulations. They provide no strong evidence for an additional gain from the local transition, even with the true genealogy. This makes the rice controls important and limits how far we would generalise from rice. The simulation table is descriptive, with each column selected on the same replicates used to score it.

## Is more than one scale worthwhile?

With the same total local rate and mismatch, [splitting the local rate over five nested cuts](nested_validation.csv) gave slightly higher RMSE in both intervals. Among the 40 remaining accessions, the [paired differences](development_pairs.csv) for the single cut compared with separately tuned uniform copying were −0.002328 (95% interval −0.004048 to −0.000742) on the pilot and −0.003236 (−0.004663 to −0.001888) on the distal interval. It improved on the uniform model for 32/40 and 33/40 accessions respectively.

Median [pilot CPU seconds per haplotype](development_costs.csv) were 0.55 with uniform copying, 1.36 with one cut and 5.75 with the nested cuts. These are computation times on a shared machine and exclude input preparation. The single cut was both simpler and faster. The nested test did not independently optimise its rates.
