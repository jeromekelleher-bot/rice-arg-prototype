# Rice chr2 imputation pilot

See the [subtree selection and weighted copying prototype](subtrees/README.md) for the follow-up experiments on the same panel.

The [protocol](../../INFERENCE.md#beagle-55-pilot) masks 96,156 of 97,959 sites
for 50 WGS accessions, using 18,935 other diploids as donors. The 50 paired
HDRA/WGS accessions were excluded throughout. Lower dosage RMSE is better.

The [copying model investigation](gap/README.md) tests why tuned Beagle gained accuracy. Selecting locally matching donor haplotypes and adjusting the copying parameters closed the observed gap with native tsls on this pilot.

## Five-fold comparison on the initial grids

| Method | Candidates | All masked sites | 13,799 sites variable in targets |
| --- | ---: | ---: | ---: |
| Beagle 5.5 phased | 25 | 0.07304 | 0.18951 |
| Beagle 5.5 unphased | 30 | 0.07323 | 0.19074 |
| tsls 0.1.0a2 phased | 11 | 0.07403 | 0.19009 |

[Fold selections](crossfit.json) use 40 accessions to choose a model by
all-site error and score the remaining ten. The unphased runs phase observed
markers jointly. The variable-site subset is defined across all 50 targets.
The small differences on one region give little basis for ranking methods
on real array inputs.

## Adaptive Beagle tuning

| Target input | Default | Selected | RMSE reduction |
| --- | ---: | ---: | ---: |
| Phased | 0.07873 | 0.06994 | 11.2% |
| Unphased | 0.07790 | 0.06990 | 10.3% |

These are mean RMSEs over [three seeds](beagle-summary.json). Both modes
selected the unscaled NAM map with `em=false ne=3000000 err=0.08 cluster=0.0005 imp-states=1600`.
Treat Ne and err as model parameters. An err of 0.08 does not imply an 8%
genotyping error rate. The search used all 50 targets at seed 73. Seeds 74
and 75 check stochastic variation on the same data. The adaptive scores
cannot be compared directly with held-out scores above.

[Beagle trials](beagle.csv) include 175 settings and eight seed repeats.
Blank Ne and err fields indicate omitted options. [tsls trials](tsls.csv)
use the baseline ARG. The [sample matching experiment](sample-maps.csv)
varies the tsinfer sample matching map with fixed ancestors and fixed
downstream tsls settings. Uniform lowered RMSE by just 0.00000275 against
default. These rows give no evidence about maps in ancestor matching.

The [four-arm report](../rice-arms/README.md) adds the controlled
ancestor-matching comparisons, both threading experiments and transfer
of the selected imputation settings to chr2 and chr3.
