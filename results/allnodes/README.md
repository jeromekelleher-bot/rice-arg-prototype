# All-node ARG-LS experiments

**Keep ancestral copying.** Existing upstream tsls `conserving` meets
the [simulation goal](PLAN.md#8-additional-success-criterion-agreed-during-execution)
on a fresh set of 90 true reference genealogies. Its advantage over tuned
Beagle is small. Changing only the reference to the tsinfer reconstruction
raises RMSE by 0.83% (paired 95% interval 0.50–1.17%). That penalty is
large enough to erase the gain. The 1% rice margin remains a separate
test of practical performance.

## Recommendation for tsls and tsinfer

Keep upstream `conserving` as the all-node reference for phasing work.
Use its true-to-inferred RMSE change as a diagnostic of reference quality.
For each inference change, hold donor genotypes, query masks, the map and
copying parameters fixed. Compare paired changes on the same simulations.
Check phased accuracy directly in a separate experiment. Dosage accuracy
alone cannot tell us whether phase switches improved.

This study ends with the independent simulation confirmation and the
completed rice comparisons. The [native validation](validation.csv)
covers both 100K intervals. The [paired pilot losses](pilot-losses.csv)
also cover parent and GNN on all 40 held-out accessions. The remaining
local validation, transfer and rematching were stopped or deferred.
There is no final ranking of local models on rice. The inference gap
is useful even though these tests cannot assign it to a particular
feature of the inferred ARG. No production tsls changes are proposed.

## Fresh confirmation

We froze the settings in [f98075e](https://github.com/jeromekelleher-bot/rice-arg-prototype/commit/f98075e) before generating
replicates 40–69 for each design. The [results](confirmation.csv) pool
2,856,912 hidden dosage calls over both masks. The 10,000 paired bootstrap
draws resample panels within designs, keeping both masks and all queries
together. Each interval below compares with stock Beagle 5.5 using its
training-selected short search settings. Only the first row is primary.
The [panel errors](confirmation-pairs.csv) allow independent reanalysis.

| Model | RMSE | Ratio to Beagle | 95% interval | Panels won |
|---|---:|---:|---:|---:|
| Upstream conserving, true | 0.154616 | 0.99522 | 0.99083–0.99985 | 59/90 |
| Upstream conserving, inferred | 0.155900 | 1.00348 | 0.99911–1.00797 | 39/90 |
| Upstream tree_nodes, true | 0.155424 | 1.00042 | 0.99829–1.00248 | 52/90 |
| Sample-only global, matched rates | 0.154704 | 0.99578 | 0.99462–0.99691 | 73/90 |
| Grandparent, true | 0.153582 | 0.98856 | 0.98429–0.99274 | 65/90 |
| Grandparent, inferred | 0.155077 | 0.99819 | 0.99400–1.00229 | 46/90 |
| Hierarchy, true | 0.153853 | 0.99031 | 0.98633–0.99427 | 65/90 |
| Hierarchy, inferred | 0.155475 | 1.00075 | 0.99641–1.00506 | 42/90 |
| Beagle | 0.155359 | 1 | | |

At 100 markers conserving wins in each design and the pooled ratio is
0.98773 (0.98325–0.99236). At 25 markers the estimate is 0.99748
(0.99212–1.00317). The combined interval only narrowly excludes parity.
Rounding conserving dosages to hundredths gives a pooled ratio of 0.99531.

**Where does the gain come from?** At matched rates conserving improves
on tree_nodes by 0.52% (0.11–0.91%). How the transition treats disappearing
donors matters. Conserving versus global sample-only gives 0.99943
(0.99510–1.00403). The data support retaining ancestral states but do
not establish that copying ancestors causes the advantage over Beagle.
The local models also beat Beagle on true trees. Their intervals versus
their own separately calibrated sample controls include parity. These
short, phased, donor-polymorphic binary panels test three demographic
models. They cannot establish a causal explanation for rice.

Run `an_confirm.py` after the simulation generator, calibration and short
search steps below. Keep this cohort separate from the exploratory panels.

### Sensitivity to panels and bootstrap sampling

Run `uv run --no-project --with numpy python scripts/an_robustness.py` from
the repository root using only the published paired errors. An independent
[million-draw bootstrap](robustness.csv) gives a primary interval of
0.99088–0.99982. Dropping each panel in turn yields point estimates from
0.99424 to 0.99583. The small margin survives these checks.

Relative to the frozen upstream conserving model, grandparent moves lower
RMSE by 0.67% on true trees and 0.53% on inferred trees. The corresponding
hierarchy gains are 0.49% and 0.27%. These secondary contrasts compare
complete fitted models, including different rate settings. The inferred
local fits used inferred-tree training data. Their comparison here uses
the upstream setting selected on true trees. The pointwise intervals
do not adjust for model selection across these secondary comparisons.

## Direct comparison with short-panel Beagle tuning

**Upstream conserving beats stock Beagle on true trees in the expanded
comparison.** On 90 paired evaluation panels it wins 59 times. The
[paired ratio](expanded-native.csv) is 0.99353 (95% interval
0.99012–0.99695), with lower RMSE at both marker densities. The
tree_nodes alternative scores 1.00024 (0.99840–1.00205).
These results cover 2,856,408 dosage calls counting both masks. The
[paired data](expanded-replicates.csv) retain the replicate as the
independent unit. The expanded grid was informed by evaluation results,
so we set aside a fresh replication before making a final claim.

| Model | Pooled dosage RMSE | Ratio to expanded Beagle |
|---|---:|---:|
| Stock Beagle, short search | 0.152232 | 1.00000 |
| Conserving, true | 0.151247 | 0.99353 |
| Conserving, inferred, same parameters | 0.152774 | 1.00356 |
| Inferred, separately tuned | 0.152587 | 1.00233 |
| Grandparent, true | 0.150325 | 0.98747 |
| Hierarchical, true | 0.150626 | 0.98945 |

The [short search grid](short-training.csv) selected imp-segment 0.1 cM
at both densities, imp-step 0.001 cM at 25 markers and 0.005 cM at
100 markers. Changing just the two search lengths reduced Beagle's pooled
RMSE by 13.11% from the initial grid. Removing clustering alone changed it
by only 0.09%. Search lengths therefore explain most of the initial gap on
these 0.25 cM regions. The [local models](expanded-local.csv) are research
prototypes. Their inferred-tree estimates for grandparent and hierarchy
both have intervals spanning parity with expanded Beagle.

[Simplifying the rice references](rice-unary.csv) preserved all donor
genotypes, active state counts and RMSE on the ten development accessions.
The direct unary remedy seen in simulations does not help these rice ARGs.

## Direct phased Beagle simulation benchmark

Run `an_compare.py` followed by `an_sim_report.py` with stock Beagle
5.5 (27Feb25.75f) at `work/beagle.jar`. The SHA-256 digest is
`7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70`.
Reference VCFs contain all 128 donor haplotypes. Query VCFs expose only
the nested 25 or 100 typed markers on 24 phased haplotypes. The map is
1 cM/Mb. Check marker and sample order, alleles and typed dosages before
using Beagle's DS field on hidden sites. Simulated positions move from
zero-based to one-based coordinates for both methods.

Select from stock defaults, generating Ne with EM disabled, and the
Cartesian product of Ne multipliers 0.25, 1, 4 and 16, mismatch 0.0005,
0.002, 0.01 and 0.04, and cluster 0.005 or 0.0005 cM with EM disabled.
Use the same Ne multipliers and mismatches for upstream tree_nodes and
conserving, with per-base hazard 4 Ne r / 128. Verify the matched-odds
all_nodes prediction on the first query of each tree_nodes run.

See [the additional success criterion](PLAN.md#8-additional-success-criterion-agreed-during-execution).
The primary row is pooled, both densities, true over beagle. Report
replicate wins as well as a paired, design-stratified bootstrap. Entries
labelled inferred_frozen use the upstream setting learned on true trees.
Other inferred entries use the corresponding inferred training replicates.
The calibrated local models use their earlier, smaller training grid.

The [training table](beagle-training.csv) selects conserving for the
true trees and tree_nodes for inferred trees. Rate multipliers are 1
at 25 markers and 4 at 100 markers. Both select mismatch 0.0005.
Beagle selects generating Ne, error 0.0005 and cluster 0.0005 cM at
both densities. The first 30 evaluation panels showed a large advantage
at 100 markers even for sample-only copying. Since 0.0005 cM is 500 bp
in these simulations, the original grid may disadvantage Beagle.
Treat these results as provisional until checking cluster=0.

Run `an_unclustered.py` to repeat the complete Ne and error grid with
clustering off on training replicates. This sensitivity analysis was
added after inspecting the panmictic results. It retains the original
evaluation scores and also changes clustering alone at the selected
settings. There are no changes to the ARG models for this analysis.

### Original stock grid on 90 paired replicates

Across 2,856,408 hidden dosage calls over both masks, upstream conserving
on true trees scored 0.151247 against 0.176991 for the initial stock grid.
The [ratio](beagle-native.csv) was 0.8545 (0.8427–0.8664). It won 89 of
90 [paired replicates](beagle-replicates.csv). Applying the frozen model
to inferred trees raised RMSE by 1.01% (0.66–1.38%). Refitting the inferred
model reduced this gap to 0.89% (0.60–1.17%). The initial advantage over
Beagle was much larger at 100 markers than 25.

A **short-panel sensitivity** is essential here. The whole region spans
0.25 cM. In one training panel reducing the step size for Beagle's IBS
search helped much more than turning off marker clustering. Run
`an_short.py` for the extra stock Beagle grid, using imp-step 0.005 cM,
imp-segment 0.1 cM and an additional step sweep, without modifying
Beagle. We added this comparison after inspecting the first panmictic
results. Do not attribute the original margin to ancestral copying.

After the two sensitivity runs, `an_sensitivity.py` selects Beagle settings
by training error across the three grids and reports paired contrasts
against that expanded benchmark. Interpret the expanded grid as a
sensitivity check because its scope was informed by evaluation results.

## Paired simulation design

Run `an_pairs.py` and then `an_pair_report.py` with the same environment as
the benchmark. The report includes only complete sets of 30 evaluation
replicates. Each pair shares donor haplotypes, held-out queries and typed
markers. We use 25 or 100 common markers, mismatch probability 0.01 and
distance 4Ne r / 128 per bp with Ne = 10,000 and r = 1e-8. Global copying
uses multiplier 1. Local models use global and local multipliers of 0.5
each. These fixed coefficients yield different effective switch rates.
Departing nodes redistribute globally. Sample-only runs keep the same
trees and restrict the copying states to leaves.

The primary simulation score combines adjacent phased haplotypes into
dosages. Haploid RMSE uses each phase individually. Each ratio divides
pooled dosage RMSE as named in the contrast. Pointwise percentile intervals
resample paired replicates 10,000 times. At ten evenly spaced hidden site
indices per replicate, we also compute posterior mean time to the common
ancestor with the query in the full simulation, in generations. An internal
donor contributes the average over its descendant reference haplotypes.
This diagnostic measures descendant relatedness, not the age of the donor.

### Panmixia

In [30 paired replicates](fixed-pan.csv) with 100 typed markers, global
all-node copying had 2.00% lower dosage RMSE than global sample-only copying
on true trees (ratio 0.9800, 95% interval 0.9699–0.9889). On inferred trees
the ratio was 1.0024 (0.9911–1.0137). Replacing true trees with inferred ones
increased all-node RMSE by 2.28% (1.22–3.41%). With 25 markers the increase
was 1.26% (0.64–1.97%). Global sample-only scores were identical on both
trees at both densities, as expected from the unchanged donor genotypes.

This experiment implicates the inferred representation under fixed rates.
Tree inference changes ancestral alleles, node lifetimes and state counts
along with topology. The comparison cannot isolate those effects individually
or establish which explains the rice gap.

### Split populations

In [30 paired split-population replicates](fixed-split.csv) at 100 markers,
global all-node copying again lost accuracy when the trees were inferred
(ratio 1.0164, 95% interval 1.0055–1.0280). Its advantage over sample-only
copying narrowed from 2.58% on true trees to 0.98% on inferred trees.
The comparison with 25 markers was less decisive (inferred over true
1.0037, 0.9983–1.0095).

We added paired local versus global contrasts to both reports. On inferred
trees with 100 markers the grandparent neighbourhood reduced all-node RMSE
by 0.85% under panmixia and 1.06% under a split. These are exploratory
comparisons across several operators. The nominal coefficients do not
control for differences in effective switch rates.

### Migration and recent admixture

In [30 paired admixture replicates](fixed-mix.csv) with 100 markers, tree
inference increased global all-node RMSE by 1.92% (1.10–2.70%). All-node
copying beat sample-only copying on true trees by 1.60%. On inferred trees
their ratio was 1.0028 (0.9902–1.0163). The grandparent neighbourhood
reduced all-node RMSE on the inferred trees by 0.88% (0.17–1.56%).
With 25 markers tree inference increased global all-node RMSE by 0.96%
(0.32–1.62%).

Across all three designs at 100 markers, all-node copying outperformed
sample-only copying on true trees at these fixed rates. That supports
continuing to investigate ancestral copying. Separate rate calibration,
boundary controls and rice results for the local models are needed
before drawing a conclusion about the rice benchmark.

## Calibration sequence

For simulations, run `an_calibrate_sim.py` after generating panels.
Replicates 0–9 per design supply two training diploids per panel, one
from each half of the sample. Pool across designs and independently
minimise dosage SSE for each marker density, tree source, model and state
space. Then score the other 30 replicates per design on all 12 diploids.

[Simulation calibration settings](simulation-settings.csv) are fixed before
evaluation. Forty-four of 56 comparisons select the smallest tested mismatch
probability (0.002). At 100 typed sites the global models also select the
highest tested rate (4). These are grid choices and need not be continuous
optima.

For the [calibrated split-population panels](calibrated-split.csv) at 100
markers, grandparent moves reduce RMSE relative to global all-node copying
by 1.73% on true trees and 1.74% on inferred trees. For global copying,
the inference penalty is 1.24% (0.55–1.97%). On [calibrated panmictic
panels](calibrated-pan.csv) the corresponding inference penalty is 1.47%
(0.80–2.21%). These comparisons use the continuous global control. They
are distinct from the direct stock Beagle and native upstream comparison.

For the [calibrated admixture panels](calibrated-mix.csv) at 100 markers,
grandparent moves reduced all-node RMSE by 2.23% on true trees and 1.80%
on inferred trees versus global copying. Across all designs and both
densities the [local comparison](beagle-local.csv) gives RMSE 0.150325 for
true-tree grandparent moves and 0.150626 for the normalised hierarchy.
These are exploratory comparisons among multiple models.

## Mechanism controls

Run `an_controls.py` for the middle 64 sites of each inferred evaluation
replicate. Keep the 100-marker mask restricted to that window. Use dense
matrix exponentials to match mean probability of changing donor **within
each marginal-tree interval**, before the identical boundary operation.
For a local transition matrix P on n donors the uniform redraw probability
is (n − trace(P)) / (n − 1). A second control permutes rows and columns
together within sample status using one random order restricted to each
tree's active donors. It preserves the transition matrix up to relabelling
while altering its alignment with the emitted alleles. Stationary bias is
the total variation distance from uniform on a fixed tree.

Run `an_unary.py` to subdivide terminal edges of every fourth sample, then
remove unary nodes by simplification. Original sample genotypes must match
at every site. This changes which ancestral alleles and identities are
available to the HMM. The removal also affects pre-existing unary nodes.

The [short-window controls](mechanism.csv) show substantial stationary
bias on panmictic reference trees for parent, GNN and grandparent moves
(mean total variation 0.168, 0.175 and 0.144). Hierarchical refresh and
diffusion preserve uniform weights on each fixed tree to numerical precision.
The grandparent ratio against matched uniform is 0.9998 (0.9989–1.0010).
This short-window contrast alone cannot explain the gain on full panels.
Unscaled hierarchy improves on both matched and shuffled controls in
these windows, even though its absolute accuracy was poor across full
inferred panels. Comparing like switch rates matters.

Across the [90 unary controls](unary.csv), inserting unary nodes on a
quarter of terminal branches changed global RMSE by at most 0.11% per
design. Removing all unary nodes improved it by 1.47% under panmixia
(95% interval 0.49–2.51%) and by 1.22% with admixture (0.57–1.91%).
For the split design the 0.54% improvement was inconclusive. The two
perturbations are asymmetric. Simplification removes pre-existing nodes
as well as the ones we added, and can change the lifetime of a donor.
The global model therefore depends on how an inferred genealogy is
represented, even with identical sample genotypes. Run `an_rice_unary.py`
for a corresponding ten-accession sensitivity check with unmodified tsls.

The [complete short-window controls](mechanism.csv) show stationary
total variation around 0.14–0.18 for the directional operators across
all three designs. The grandparent RMSE ratio against matched uniform
ranges from 0.99966 to 0.99998 in these short windows. This contrast
uses little flanking information and is distinct from full simulation
imputation. Removing Beagle marker clustering alone gives little change
in [training error](unclustered-training.csv) at either density.

## Calibrating upstream tsls

On the first ten accessions, the best of 12 shortlisted settings was
`conserving` with the NAM map, rate multiplier 3 and mismatch probability
0.04. It gave 0.080140 dosage RMSE versus 0.078561 for phased Beagle
(+2.01%). We froze this setting for validation on the other 40 accessions.
The [calibration table](calibration.csv) pools squared errors over 96,156
hidden pilot sites and 98,758 hidden distal sites per accession before
taking the square root. Selection used these same ten accessions.

For the first query in each interval, matching per-destination switch odds
between `tree_nodes` and `all_nodes` gave maximum absolute differences in
allele probabilities below 2e-13. The grid uses a fixed median node-count
correction for `all_nodes`, so rows with the same multiplier need not coincide.

## Held-out accessions for upstream tsls

On [40 held-out accessions](validation.csv) the frozen conserving setting
gave 0.080165 RMSE versus 0.078771 for Beagle across 7,796,560 calls.
The ratio of 1.0177 (95% interval 1.0005–1.0371) spans 1.01, so the
pooled result is inconclusive. The pilot missed the margin at 1.0396
(1.0260–1.0570). The distal interval was inconclusive at 1.0041
(0.9811–1.0294). These are pointwise intervals for one frozen upstream
model using 10,000 paired accession resamples with both intervals kept
together. The intervals are conditional on these two development regions.


## What is the rice model copying?

On the [full development intervals](diagnostics.csv), conserving puts
87.38% of the posterior on samples in the pilot and 97.69% in the distal
window, for the first two diploids. Ancestral mass on states that disappear
by the next typed site is 0.062% and 0.048% of the total. Yet redraws from
departures account for 1.83% and 12.87% of posterior redraws into hidden
sites. Effects on the copying path could therefore differ from effects
on the final dosage.

For the same fitted conserving posterior, conditioning each phase on
copying a sample changes pilot RMSE from 0.084712 to 0.084616 and distal
from 0.065315 to 0.065254. Restricting to ancestral states alone gives
0.091770 and 0.070432. The small gain from discarding ancestral mass at
the last step does not account for a multi-percent accuracy gap on these
queries. This experiment leaves the earlier transitions unchanged.

Run `an_association.py` after the diagnostics to group hidden calls by
[posterior attributes](posterior-associations.csv). The quartile with the
highest proportion of short-lived ancestors among internal states has
higher absolute RMSE in both windows, but the excess over Beagle changes
sign. The relation between ancestral mass and error reverses between
windows. These are associations on two diploids and can be confounded by
local diversity, marker spacing and ancestry.

## 10K-site rice screen

Run `an_rice_screen.py` followed by `an_screen_report.py` in the benchmark
environment after compiling the tiles library. The [screen table](screen.csv)
includes a family once every grid point has run on both intervals. Rates
use the NAM map, with uniform redistribution at node departures. The first
two diploids are for screening only. Beagle has the surrounding markers of
the original benchmark, whereas the prototype sees a truncated interval.
This and the small query set make the ratios unsuitable for a decision.

All 228 settings completed on both intervals. For these two accessions
the lowest pooled RMSE was 0.066855 for diffusion, followed by 0.067077
for grandparent moves, against 0.067546 for global. All four parent,
GNN, grandparent and diffusion winners used global rate 0.1, local rate
10 and mismatch probability 0.01. These are boundary choices, and the
next stage varies the rates and departure policies.

The global and two hierarchy grids initially favour the lowest tested
global rate and mismatch probability. The normalised hierarchy with local
rate 0.1 is almost indistinguishable from global at that setting. We retain
both for larger calibration because these rankings can change with the
reference interval and the accessions being imputed.

## Ten-accession refinement

The [initial ten-accession pass](early-refine.csv) reverses the two-accession
ranking. On these same 10K-site windows, global rate 3 with mismatch 0.04
beats rate 0.1 with mismatch 0.01 by about 3% in dosage RMSE. The best
normalised hierarchy in this pass is within 0.31% of global. This is
tuning evidence only. Because the preferred rates changed, the full
refinement also revisits loss and lineage redistribution at each new
winner, exchanges global and local rate by factors of two, tests a
mismatch interaction and expands high local rates before 100K validation.

For rice compile a second copy of the tile library with `-DLANES=8`
as `work/allnodes/tiles8.so`. Run `an_develop.py --early` for the
three completed grids or `an_develop.py` for all families after screening.
Refine the leading setting of each family on ten diploids, including
joint rate and mismatch reductions, the upstream rate and mismatch anchor,
and loss and lineage departure alternatives. Retain one per family on
the full development intervals. The planned 40-accession validation
would choose two local models for chromosome transfer. Validation intervals
at this stage are exploratory and pointwise.

The [first full rice calibration](early-train.csv) covers 1,949,140
hidden calls across ten diploids. Continuous global copying gives
0.08014030 RMSE versus 0.08014027 for upstream conserving at matched
rates. Changing transition timing alone makes little difference here.
Both hierarchical variants in this pass score about 0.08039 versus
0.07856 for Beagle. No validation queries entered this comparison.

### All seven families

On [ten development accessions](local-refine.csv) the best setting in
each family used mismatch 0.04. Grandparent moves at global rate 0.1 and
local rate 10 achieved 0.076907 RMSE, versus 0.077183 for global, 0.077196
for diffusion and 0.077409 for Beagle. The ranking changed with the
accession set, and these settings were selected on the same calls.

The [expanded grid](local-neighbours.csv) moves parent and GNN to the
front at local rate 30, global rate 0.1 and mismatch 0.04. Their RMSEs
of 0.076491 and 0.076546 are 0.90% and 0.83% below the global control.
Both still prefer the upper edge of the expanded local rate grid.
Only raw hierarchy preferred losing probability at departures. The
100K experiments use the first row for each family in this table.

## 100K development results

Across [1,949,140 hidden calls](local-train.csv) from the same ten
accessions, GNN gave 0.079651 RMSE, improving on global by 0.61%.
It was 1.39% above Beagle. Parent and diffusion were 1.56% and 1.59%
above Beagle. The advantage over Beagle on the short tuning windows
did not carry to the two longer intervals. The GNN prototype used
2,932 CPU seconds compared with 275 for continuous global copying.
These CPU totals include checkpoint replay and exclude input loading.

## Numerical feasibility

The [timings](feasibility.csv) cover the first two diploids and 2,000 pilot
sites, one run each after setup. We used global redistribution at departures,
global rate 0.1, local rate 1 where applicable and mismatch probability 0.08.
These tiny runs check computational cost. They cannot establish accuracy
relative to Beagle. The solver processes every intervening marginal tree.

## Exact compression for hierarchical clocks

Within each tile we keep all endpoints of changing edges, all mutations and
their ancestors. Every other node stays in a fixed subtree. Group each such
node with its nearest retained ancestor. A group has a common allele at each
site, and any node entering or leaving the active set forms a singleton.
Propagate weighted group means at every site and breakpoint. Stop the tile
at an observation or after 40 events.

For an individual donor, the difference from its group mean evolves in two
ways. Redraws above the fixed branches contract it by their survival factor.
Clocks inside the fixed branches commute and can be applied once using the
integrated local hazard. These operations preserve the zero sum of deviations
within the group. In the smoother, the group contribution is its size times
the product of the two means **plus** the inner product of centred forward
and backward values. The latter is constant inside an emission-free tile by
adjointness. Compute it once at the right boundary after incorporating the
terminal emission in the backward vector. Dropping this term would lose the
association between queries on opposite sides of the tile.

The [four-haplotype checks](compression.csv) compare every predicted allele
probability on 2,000 sites in each interval. Maximum absolute differences
were below 6e-13. Normalised hierarchy used 5.6 and 7.0 times less CPU time
in these single runs. Timing excludes setup and varies with machine load.
The reduction relies on the commuting projections and does not apply
directly to asymmetric parent moves or diffusion.

Build with `g++ -std=c++17 -O3 -march=native -shared -fPIC scripts/an_tiles.cpp -o work/allnodes/tiles.so`
and run `scripts/an_compression.py` in the benchmark environment.

## Compression for parent moves and diffusion

A separate reduction groups leaf siblings only when their parent is
unchanged and they carry no separating mutation throughout the tile.
The group mean follows the multiplicity-weighted jump chain. Centred
differences decay by a scalar because all incoming contributions are
common, apart from the diagonal term for self exclusion or edge diffusion.
Retain that scalar and the same posterior correction as above. Internal
nodes, separating mutations and every topology change remain explicit.
The implementation also compacts IDs absent throughout an interval, with
an inverse mapping for posterior probes.

The [eight additional checks](siblings.csv) cover the remaining models on
the same two 2,000-site intervals. All discrepancies were below 1.2e-13.
Timings here use compact IDs for both implementations. The 10K screen
resumed from cached full-solver results as each reduction was validated.

## Site-to-site diagnostics

Compile `scripts/an_flow.cpp` in the same way as the tile library, writing
`work/allnodes/flow.so`. Run `an_diagnostics.py --size 2000` for the
[small numerical checks](diagnostics2000.csv) or omit the size for the
development intervals. Use the existing cross-chromosome groups generated by
`path_groups.py`. These are structure proxies. The first two diploids are
insufficient for population inference.

The diagnostics independently reproduce the upstream site-to-site
transition. A donor must stay active through **all** intervening trees to
persist. The forward mass on departures times the no-redraw probability
is lost in tree_nodes or rescued by a forced redraw in conserving. The
backward pass computes the posterior joint probabilities of a redraw
from a departing state, any redraw and any change of donor ID. A redraw
to the same ID counts only toward redraws. Rates in the table are means
per transition into a hidden site, averaging the two phases equally.

Conditional RMSE renormalises each haplotype's existing posterior on
samples or internal nodes before summing dosages. This differs from fitting
a sample-only process. Short-lived internal states leave before or at the
next observation, with follow-up ending at the last site. Effective donor
number is the inverse sum of squared posterior weights. Near and far use
the median genetic distance to the closest observation within each interval.

## Reproduce on the benchmark VM

Use the phased inputs and cached Beagle dosages from the weights and pilot
experiments. Point PYTHONPATH at a built tsls checkout of 4c3aed6 and use
the rice environment with SciPy. Run from the repository root.

```sh
mkdir -p work/allnodes
sh scripts/an_build.sh
export PYTHONPATH=../../tskit-dev/tsls-an-base OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in benchmark native tune report validate; do
    uv run --no-project --python work/a2/bin/python --with scipy python scripts/an_${script}.py
done
uv run --no-project --python work/gap/sim/bin/python python scripts/an_simulate.py
```

The simulation generator produced 70 paired true and inferred reference
genealogies for each of three demographic designs. The fixed-rate comparison uses replicates 10 through 39. The independent confirmation uses 40 through 69.

### Deferred transfer protocol

Validation stopped after the first two local pilot comparisons. No transfer
or rematch scores entered this report. The following commands document
how to resume if that separate comparison is needed.

For independent chromosome transfer, compile `an_tiles.cpp` with eight
lanes as `work/allnodes/transfer.so`. The discrete conserving mode holds
departed mass pending until the next site, including across site-free
trees. The [site-to-site diagnostics](diagnostics2000.csv) serve as a
numerical reference. The transfer runner can generate the frozen upstream
model's predictions with `an_transfer.py --baseline` before local model
selection. It does not score predictions. Run without the flag once the
two local models have been frozen. Preserve all batches in
`work/allnodes/transfer` until scoring.

After all predictions are saved, run `an_decision.py`. Use the same
accession bootstrap draws for every model and chromosome. Report
Bonferroni-adjusted percentile intervals for the three comparisons with
Beagle, plus a sensitivity analysis resampling 1 Mb physical blocks.
The primary decision uses original transfer arms together. For rematching
compare just the two corresponding original arms. Scores by population
use the five-cluster projection from the opposite chromosome. Costs are
per-batch CPU totals excluding setup, with process high-water memory.

## Replay memory

For T tiles use the smallest K with K(K+1)/2 ≥ T. Save the forward
message at the start of blocks of K, K−1, … tiles. During backward
replay each block can overwrite every later block's slot. This uses
about √(2T) snapshots instead of 2√T. A snapshot stores only active
nodes. The compressed solver also skips unused full-node scratch arrays.
The statistical model and number of passes stay the same.

The [replay check](replay.csv) compared the first eight haplotypes for
all seven settings in both 10K windows against batches saved before the
memory change. All stored float32 dosages and double-precision sums of
squared errors matched exactly. Run `an_replay.py` with the original
development cache to reproduce the cross-version comparison.

## Deferred full held-out comparison protocol

After `an_develop.py` and `an_validate.py`, run `an_holdout.py`. Sum the
squared errors by accession over the two intervals and keep each accession
paired across all models in 10,000 bootstrap resamples. Report pointwise
95% intervals and Bonferroni intervals for each reference separately.
The primary rice family contains eight comparisons with Beagle, including
upstream conserving. Secondary families compare the seven continuous
fits with conserving and the six local fits with continuous global. Each
family addresses its own reference. The per-interval results are descriptive.
Inference is conditional on these windows and their available flanking data.

## Completed pilot comparison

Run `an_holdout.py --pilot-only` for the published per-accession errors.

The first two completed local settings on the pilot cover all 40 held-out
accessions and 3,846,240 hidden dosages. Parent scored 0.069815 and GNN
0.069975, compared with 0.071718 for conserving and 0.068983 for Beagle.
They each beat conserving on 24 of 40 accessions. The pointwise ratios
to Beagle were 1.0121 (0.9907–1.0361) and 1.0144 (0.9928–1.0393).
Both span the 1% margin. These pilot comparisons use one interval
only. The second local-model interval was deferred.
