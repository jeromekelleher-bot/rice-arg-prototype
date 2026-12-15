# Does sharing tsinfer breakpoints recover the ancestral copying advantage?

See [where inference loses accuracy](INFERENCE.md) for topology, unary ancestry and phase diagnostics.

**Keep the current placement for joint inference.** On six large panels,
sharing allele-compatible breakpoints reduced mean tree count by 14.2%.
Dosage error rose on all six. Few switches had any recorded freedom to
move under the physical map. Two controls suggest that the exact position
within a gap between markers explains little of the loss.

## What was lost?

The [original comparison](FOLLOWUP.md) holds the hierarchical refresh
model fixed and changes which nodes can donate alleles. Below are pooled
hidden dosage RMSEs with 2,048 donor haplotypes, using the original
tsinfer 0.5.0 pipeline and [Beagle comparison](results/joint/growth-summary.csv).

| Typed common sites | True, samples | True, all | Inferred, samples | Inferred, all | Beagle, transferred |
|---|---:|---:|---:|---:|---:|
| Every fourth | .032888 | .031479 | .033464 | .033751 | .034538 |
| Every twelfth | .057328 | .055684 | .057489 | .056402 | .058045 |

On dense panels ancestral copying won six of six times with true trees
and three of six after inference. The relative reduction of 4.29% became
a 0.86% increase. On sparse panels the inferred gain was 1.89%, sensitive
to one seed. The inferred all-node model had 10 vs 11 sample-only phase
switches on 10,532 dense links and 28 vs 32 on 3,485 sparse links.

## Resolving switches

The experiments below use a **separate baseline** from tsinfer main at
bf595b0 with the [prototype](https://github.com/tskit-dev/tsinfer/pull/1234).
All runs here allow ancestral copying. Compare changes within each
matching configuration. A copying switch is a change of parent for one
child in the raw match. A phase switch is a downstream error between
consecutive typed heterozygotes.

The prototype keeps the parent sequence and an anchor marker for each
run. It restricts movement to contiguous intervals where the two parents
are present and agree at crossed markers. By default it also respects the
recorded matching bounds. It groups overlapping intervals with a common
intersection and selects a shared marker near the median original call.
This minimizes the number of distinct coordinates for the allowed
intervals. A shared coordinate alone provides no evidence of a shared
historical recombination.

* With a physical map at 128 donors only 3 of 34,630 switches had
  nonzero recorded width. Strict sharing moved one. At 2,048 donors
  only 10 of 116,575 had nonzero width.
* Allowing wider allele-compatible moves can change the matching
  likelihood. At 2,048 donors, 104,621 of 104,627 moves went outside
  the recorded bounds. Distinct coordinates summed over panels fell
  from 10,891 to 8,418. All donor genotypes were preserved.
* With constant per-marker recombination at 128 donors, 32,420 of
  34,434 switches had nonzero width. Strict sharing moved 26,812 and
  reduced mean tree count by 55%. Dosage worsened on five panels.
  Restricting sharing to identical unordered parent pairs moved 101
  switches here and zero under the wider physical-map rule.

### Downstream effects

Tree counts are means after processing. RMSE pools squared errors over
both masks. Wins count seeds with lower pooled squared error relative to
the corresponding unchanged match. The masks overlap and are paired
within each seed.

| Donors | Match and change | Trees | RMSE | Phase switches | Wins / 6 |
|---:|---|---:|---:|---:|---:|
| 128 | Physical map | 1,063 | .144999 | 277 | — |
| 128 | Strict shared | 1,063 | .144999 | 277 | 0 |
| 128 | Wider shared | 900 | .145427 | 277 | 1 |
| 128 | Wider independent midpoints | 2,889 | .145079 | 285 | 3 |
| 128 | Constant per marker | 2,127 | .144784 | 276 | — |
| 128 | Constant, strict shared | 958 | .145416 | 277 | 1 |
| 128 | Constant, strict parent pairs | 2,122 | .144767 | 276 | 2 |
| 2,048 | Physical map | 1,816 | .046815 | 37 | — |
| 2,048 | Wider shared | 1,559 | .047667 | 41 | 0 |
| 2,048 | Keep ultimate ancestor intact | 1,634 | .046817 | 37 | 3 |
| 2,048 | Remap mutations by parsimony | 1,816 | .046826 | 37 | 2 |
| 2,048 | Both changes | 1,634 | .046829 | 37 | 2 |

Wider sharing raised large-panel RMSE by 1.82%. Sparse RMSE rose from
.056978 to .058244 and switches from 27 to 31. Dense RMSE rose from
.033168 to .033360 with 10 switches in both cases. The smaller number
of trees concealed **more changes of active donor identity**. Mean
departures rose from 5,222 to 5,375, mutations in excess of one per site
from 3,156 to 3,269, and clade recall fell from 18.60% to 18.31%.
Tree count measures one aspect of compression. These experiments did
not measure chromosome-arm runtime or memory for the new pass.

## Where does the remaining loss come from?

Controls on the 128-donor panels separate several explanations.

* **Coordinate precision.** Moving every true breakpoint to the next
  donor site preserves the tree at every marker. Mean tree count fell
  from 4,147 to 2,452, RMSE changed from .143682 to .143687 and switches
  from 260 to 261. This leaves nearly all of the gap to .144999 unexplained.
  Sites exactly at inferred boundaries accounted for 17.8% of hidden calls
  and 13% of excess squared error. This descriptive comparison cannot
  exclude effects extending into adjacent tracts.
* **Root identities and mutations.** Keeping the ultimate ancestor intact
  reduced mean departures from 2,395 to 2,114. Parsimony with fixed
  ancestral allele reduced excess mutations from 1,220 to 888. Together
  these recovered about 7% of the small-panel RMSE gap (.144906, 277
  switches), with no gain on large panels. Sites requiring multiple
  mutations under parsimony accounted for about 17% of excess squared error.
* **Matching and simplification.** Enabling path compression or scaling
  mismatch probability by 0.1 or 10 yielded .144954–.145000. Keeping
  unary nodes without root splitting gave .145436 and 268 switches.
  The phase counts are too small to select a configuration confidently.
* **Missing splits.** Extending a disappearing sibling pair into an
  adjacent polytomy under the same parent yielded .145024 scanning
  forward and .144996 scanning backward. A diagnostic using true donor
  trees at inferred interval midpoints inserted compatible binary splits
  into polytomies. Recall rose from 37.3% to 53.0%, yet RMSE was .144956
  with 280 switches. This diagnostic leaves incompatible clades intact
  and adds identities, raising departures to 3,459. It is not an upper
  bound on accuracy.

The cause of the residual gap remains open. A useful next test would
hold marker trees and ancestral alleles fixed while varying how internal
nodes are identified across trees. Compare the resulting copying mass
on disappearing donors and downstream loss against a control that changes
local parent choice. The current sharing and split experiments change
several of these quantities together.

## Reproduction and data

Use the [simulation environment and compiled tsls](JOINT.md#reproduction)
at 7ce0fff and a separate checkout of the tsinfer prototype at bd4086e
with its test dependencies installed via `uv sync`. The latter uses its
own tsls dependency and VCZ test helper. Starting with an empty
`work/joint/breakpoints` cache, run from the research repository root.

```bash
export TSINFER=/absolute/path/to/tsinfer
export TSLS_JOINT=/absolute/path/to/tsls-joint
export SIM_PYTHON=$PWD/work/gap/sim/bin/python
scripts/joint_breakpoint_run.sh
```

[Simulation](known.py) uses six 2 Mb recent-growth replicates (201–206),
eight held-out diploids each and donor-segregating sites. Common sites
have donor minor allele frequency at least 5%. Targets enter only as
unphased observed calls for prediction and known truth for scoring.
There are 517,440 hidden calls and 13,906 phase links at 128 donors and
1,377,008 calls and 14,017 links at 2,048. The frozen rank-four model
uses the same settings across treatments within each mask.

[Matching](../scripts/joint_breakpoints.py) uses a rate of 1e-8 per base
and a mismatch probability computed from the median spacing of sites
with derived count above one. The constant control sets recombination
to that same probability per marker. Path compression is off except in
the explicit control. [Scoring](../scripts/joint_breakpoint_scores.py)
checks positions and donor genotypes. Recall counts distinct nontrivial
descendant sets recovered at 200 evenly spaced site indices per panel.
Departures count node IDs leaving the active edges at each boundary.

See the [summary by mask](results/joint/breakpoint-summary.csv),
[small](results/joint/breakpoint-moves.csv) and
[large](results/joint/breakpoint-large-moves.csv) movement counts,
[error strata](results/joint/breakpoint-strata.csv) and
[per-seed tables](results/joint/). The original 0.5.0 comparison is
reproduced separately by [the joint workflow](../scripts/joint_run.sh).
