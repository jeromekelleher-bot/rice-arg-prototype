# Does tsinfer put terminal mutations in the wrong place?

**Sometimes. The larger effect is how we predict inheritance on a copied
branch.** This follows the [singleton error study](INFERENCE.md). At 2,048
donors, the inferred trees represented 46,970 of 47,852 derived singleton
sites by a single change on the carrier's sample node. In our simulations
all 47,852 were single events on terminal donor branches.

## What tsinfer can change

In [the matching version tested](https://github.com/jeromekelleher-bot/tsinfer/blob/bd4086e/tsinfer/ancestors.py#L79-L118),
a site with derived count one is eligible for ancestor construction.
A matched ancestral haplotype can carry the variant, with reversions
on other lineages restoring the observed donor genotypes. This changes
the alleles available to an all-node copying model.

We tested two interventions on the donor panel. Neither uses the targets.

1. **Placement only.** Keep every edge and replace the mutation history
   of each derived singleton with one change on its carrier. This improved
   pooled dosage RMSE on each of 24 panels at each density, by 0.007% to
   0.56% across the ten cohort and density comparisons. On the four 2 Mb
   growth panels it changed dense RMSE by just −0.024%. Only 75 of 26,900
   singletons there required repair. The intervention recovered 0.26 of
   23.99 additional singleton squared-error units relative to true trees.
   Other dosages and phase posteriors were unchanged within numerical
   tolerance. These sites were all hidden.
2. **Omit and restore.** Remove derived singletons before constructing
   ancestors and matching. Restore the calls on their tips after
   simplification. Extend the first and last trees over any restored
   flanking markers. Keep the physical rate and mismatch calibration
   unchanged. Across the 16 earlier panels results were mixed. The 2 Mb
   dense RMSE improved by 0.86%, while sparse RMSE rose by 0.21%.
   On the short growth panels sparse RMSE rose by 1.84%.

For high-quality biallelic calls with known polarization and negligible
recurrence, the first is a plausible optional postprocessing rule for
tsinfer. In real data, a singleton pattern alone cannot exclude recurrent
mutation, error or a change on a unary ancestor. The experiment does not
justify a blanket rewrite of those histories. We kept both prototypes
in this research repository.

## What a correct terminal mutation leaves unknown

Measure time backwards. At a derived singleton let L be the time when
its carrier first meets another donor. A target homolog first meets the
carrier at t. For a single event at age m on the branch, the homolog
inherits the allele exactly when t < m. Meeting the carrier before L
does not suffice. Conditional on the tree and a single uniformly placed
mutation, the expected inherited allele is max(0, 1 − t/L).

We checked that inequality against every simulated target allele at the
single-event sites. On four 2 Mb growth panels, 183 target homologs
across the singleton sites joined the relevant branch, but only 68
inherited the mutation. Integrating over mutation age using the true
attachment times predicted 66.86 copies. Always copying the tip, giving
each join half a copy and using the timing formula gave squared errors
of 115, 45.75 and 33.76 respectively. These diagnostics use target
genealogies unavailable during prediction.

There is a second problem. A posterior can give weight to the wrong
donor lineage. Classify each target diploid at each derived singleton
using its two true attachments. The table gives dense singleton squared errors.

| Target relationship at the site | True donor tree | Inferred donor tree | Difference |
|---|---:|---:|---:|
| Neither homolog joins the carrier's terminal branch | 34.84 | 55.53 | +20.69 |
| At least one joins, neither inherits | 30.61 | 33.74 | +3.14 |
| At least one inherits | 32.33 | 32.49 | +0.16 |

The first group accounts for **86% of the extra singleton error** in
this comparison. A similar pattern occurred in fresh 1 Mb growth panels
(12.43 of 13.76 extra units). This localizes an effect of inference to
false support for the carrier. It does not identify which wrong edge or
transition caused that support. Correcting mutation placement alone
leaves this problem almost entirely intact.

## A donor-only check on calibration

If a uniformly chosen donor is left out, a singleton in the remaining
panel can arise in two ways. With n donors and F₁ and F₂ sites of derived
count one and two, there are (n−1)F₁ omissions of a noncarrier and 2F₂
omissions of a carrier. The second group shares the derived allele.
Divide that sharing frequency by 1/(n−1), the frequency under random
copying from the remaining donors. We used the resulting capped factor

```text
s = min(1, (n−1) × 2F₂ / ((n−1) × F₁ + 2F₂))
```

to multiply the smoothed dosage at derived singletons. This is a
panel-wide calibration heuristic. The ratio is a marginal quantity under
exchangeability. It need not be the right multiplier conditional on
flanking markers, ancestry or posterior copying probability. It neither
uses target truth nor changes the fitted HMM or its phase calls. It
requires a representative frequency spectrum. Filtering rare sites can
severely distort it. In particular a panel with singletons and no
doubletons gives zero, a reason to require smoothing before practical use.

| Inferred panel | Dense RMSE, original | Half dosage | Spectrum | Sparse RMSE, original → spectrum |
|---|---:|---:|---:|---:|
| 2 Mb growth, 4 earlier | .03486 | .03301 | .03281 | .05977 → .05859 |
| 250 kb growth, 6 earlier | .04861 | .04834 | .04837 | .10003 → .09991 |
| 250 kb constant, 6 earlier | .03457 | .03563 | .03460 | .06235 → .06238 |
| 1 Mb growth, 4 fresh | .03387 | .03192 | .03166 | .05901 → .05786 |
| 1 Mb constant, 4 fresh | .01797 | .01770 | .01797 | .02509 → .02509 |

The four fresh growth factors were 0.315–0.385. Dense RMSE fell by
6.53% and sparse by 1.95%, with improvement on each panel. In all four
fresh constant panels the factor capped at one. Halving happened to
help in these panels despite hurting in the earlier short constant
panels. At the fresh growth sites, 30 of 94 true joins inherited the
mutation, compared with 8 of just 10 at constant size.

The same scaling improved true-tree dense RMSE from .03246 to .03103
on fresh growth panels. This establishes that even a perfectly recovered
donor genealogy leaves a calibration problem for this copying model.

The next model should distinguish posterior support for a particular
lineage from where along its terminal branch the target attaches. The
first depends on the matched ARG and the copying transition. The second
belongs in the predictive distribution of alleles. A tsinfer output
carrying useful branch-time information could help with this distinction.
A scalar dosage correction cannot phase a typed rare allele.

## Reproduction

Use the [previous environments](BREAKPOINTS.md#reproduction-and-data)
with tsls 7ce0fff and tsinfer bd4086e. From the repository root run
`scripts/joint_terminal_run.sh`. The script rebuilds the earlier donor
inputs from seeds 701–712 and 801–804, plus eight new 1 Mb panels,
901–904 with recent growth and 905–908 with constant population size.
Each has 2,048 donor haplotypes, eight held-out diploids and the same
two common-marker masks as the [inference study](INFERENCE.md).
This analysis concerns **derived** singletons, excluding singleton
ancestral alleles. All predicted donor panels pass site and genotype
checks. The runs used parallel workers and reused the earlier panels
on disk. The script runs them serially. The comparisons are exploratory.

* [Placement and timing audit](results/joint/terminal-audit.csv) records counts and full-tree diagnostics.
* [Error groups](results/joint/terminal-groups.csv) records the three disjoint attachment groups, plus overlapping diagnostic subsets. The age-fraction row multiplies dosage by m/L using known mutation age.
* [Panel scores](results/joint/terminal-panels.csv) and [pooled comparisons](results/joint/terminal-summary.csv) split singleton and other squared error. For unscaled copying the reference is the original inferred tree. Scaling compares with unscaled copying on the same tree. Wins count lower total squared error by panel.
