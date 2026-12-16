# Does local ARG refresh earn its cost?

The [opt-in C solver](https://github.com/tskit-dev/tsls/pull/47) reproduces the research kernel. In the 128-donor replication, local refresh improves dosage modestly over both global controls. On inferred trees its switch advantage is uncertain and tuned sample copying has lower dosage error. I would keep the hierarchy opt-in.

## Frozen confirmation

The [protocol](results/joint/PROTOCOL.md), [fit](results/joint/fit.json) and [Beagle choices](results/joint/beagle.json) are unchanged. Each row pools 2,854,440 hidden observations and 42,919 adjacent typed heterozygote links. RMSE is the square root of summed squared error divided by summed hidden count. Switches use a 0.5 threshold. Brier is mean squared error for the same-phase probability. Beagle provided a hard phase and no probability for that event.

| Source | Transition or method | RMSE | Switches | Switch rate | Link Brier |
|---|---|---:|---:|---:|---:|
| True | Hierarchy | .164904 | 673 | 1.568% | .011466 |
| True | Continuous global | .165846 | 680 | 1.584% | .011704 |
| True | Conserving | .165840 | 680 | 1.584% | .011703 |
| Inferred | Hierarchy | .166544 | 702 | 1.636% | .011838 |
| Inferred | Continuous global | .167220 | 695 | 1.619% | .011929 |
| Inferred | Conserving | .167217 | 693 | 1.615% | .011928 |
| Samples | Tuned copying | .165243 | 686 | 1.598% | .011784 |
| Samples | Tuned Beagle 5.5 | .173736 | 864 | 2.013% | — |
| Samples | Default Beagle 5.5 | .211015 | 840 | 1.957% | — |

The true-ARG RMSE ratio versus tuned Beagle was .94916 (95% interval .94107 to .95700). Excess switch probability was −.004450 (−.005639 to −.003276). The upper limits pass the predeclared 1 and .005 cutoffs. This is replication on previously used seeds.

| Hierarchy minus control | RMSE difference (95% interval) | Switch difference in percentage points (95% interval) |
|---|---:|---:|
| True, global | −.000942 (−.001213, −.000682) | −.0163 (−.0570, +.0256) |
| True, conserving | −.000937 (−.001207, −.000676) | −.0163 (−.0570, +.0256) |
| Inferred, global | −.000676 (−.000922, −.000437) | +.0163 (−.0324, +.0657) |
| Inferred, conserving | −.000673 (−.000918, −.000432) | +.0210 (−.0275, +.0705) |
| Inferred, tuned samples | +.001301 (+.000726, +.001910) | +.0373 (−.0327, +.1097) |

The paired panel bootstrap uses 10,000 multinomial draws with seed 1974, resampling 30 panels within each design and retaining all targets and both masks together. See [per-target results](results/hierarchy/bc84723-frozen/confirm.csv), [design and density tables](results/hierarchy/bc84723-frozen/scores.csv) and [paired intervals](results/hierarchy/bc84723-frozen/contrasts.csv). The inferred improvement over global was .000630 at 25 markers and .000849 at 100. Median inferred solve wall time was 83 ms for hierarchy, 50 ms for continuous global and 41 ms for conserving on a shared machine.

## Correctness and cost

The development check used ID 10 in each design. Confirmation used IDs 70–99, ancestry seeds 50000 + 1000 × design index + ID in pan, split, mix order and mutation seeds 10000 higher. Each panel excluded the 24 target haplotypes before inference. The driver checks sample IDs, positions, binary encoding, donor and held-out genotypes, nested marker draws, unphased input VCFs and cached Beagle dosages. Only unphased typed counts enter the solver. Every other site is −1. Per-homolog hazard is position × 0.0004 / 128 times 1 or 4, local fraction .5 or 0, mismatch .0005, rank four. Conserving uses −expm1 of the negative gap hazard. The samples control retains its separate tuned settings.

Across all 4,320 native hierarchy solves the maximum absolute differences from the research solver were 1.006e−13 for genotype probabilities, 9.693e−14 for links and 4.213e−13 for log likelihood. The research kernel assigns missing observations weight one. Subtracting twice the missing count times log(1 − mismatch) from the tsls log likelihood accounts for that convention. No hard link changed.

The [tile checks](results/hierarchy/bc84723-frozen/tile-check.csv) compare the earlier C++ solver at 7ce0fff with the uncompressed C solver on true and inferred panels. Tile limits 1, 16 and 96 were tested on mix 10 and 96 on growth seed 201 with 2,048 donors. Maximum probability error was 2.45e−13 across all three transitions. On [rice slices](results/hierarchy/bc84723-frozen/tiles.csv) the maximum was 4.83e−14. Historical compression retains multiplicities, residual survival and cross-products. The new production C implementation has no tiled path.

[Instrumented CPU seconds](results/hierarchy/bc84723-frozen/profile.csv) on the first 1,000 pilot sites, target 3, rank four, were 10.58 in hierarchical transport and 3.36 in decoding, observation and posterior calculations. Forward replay including repositioning took 4.04 seconds overlapping those categories. Global transport took 1.82 seconds. Snapshot IDs and vectors occupied 200,592,384 bytes. The [full donor timing curve](results/hierarchy/bc84723-frozen/slices.csv) for rank two at 250, 1,000 and 2,000 sites was 1.55, 6.97 and 14.44 CPU seconds on pilot and 2.30, 13.15 and 25.65 on distal. At 2,000 sites rank four took 42.89 and 48.64 seconds for target 3, versus 1.65 and 2.84 with historical tile 96. These shared-host measurements are indicative.

## Rice transfer

All runs use the NAM map with cumulative hazard $3 × 0.04 × 3,000,000 × \mathrm{cM}/37,870$, mismatch .04, ordinary emissions and local fraction .5 for hierarchy. This is the historical scaling **per cM**. No further division by 100 or rescaling by selected panel size is applied. The audit found zero internal breakpoints off the site grid on each arm. REF/ALT counts at typed sites match the stored WGS calls. Phase disagreements measure agreement with stored WGS phase, which is not independently known truth.

### Donor restriction versus transition

First, the [2,000-site factorial](results/hierarchy/bc84723-frozen/slices-scores.csv) held the pilot and distal boundaries fixed for targets 3 and 5, with no outside flanks. One short unphased window chose compatible and complementary leaves, preserving unary nodes and intervening trees. Hierarchy RMSE was .10967 full, .14470 at 24 and .14735 at 96. This tiny contrast is dominated by target 3, who contributed all 11 links.

The [10,000-site check](results/hierarchy/bc84723-frozen/windows.csv) uses the historical pilot and distal slices, targets 0–7, rank four and verified historical tiles. Each width uses the same donor choices for all transitions. The two adjacent 64-marker conditioning windows select 12 or 48 leaves each from unphased typed counts. The projection retains branching nodes and roots, collapsing unary paths. All sites and boundaries are shared across transitions, without outside flanks. These restrictions change both available donors and their genealogy. All 16 full-panel hierarchy rows reproduce the earlier per-target RMSE and switch counts.

| Maximum leaves | Conserving RMSE | Continuous global RMSE | Hierarchy RMSE | Hierarchy disagreements / 67 |
|---|---:|---:|---:|---:|
| 37,870 | .081148 | .081148 | .080989 | 19 |
| 96 | .082344 | .082344 | .082424 | 24 |
| 24 | .084628 | .084628 | .084656 | 26 |

Over 157,512 hidden calls, restricting hierarchy increased RMSE by .001435 (1.77%) at 96 and .003667 (4.53%) at 24. The full-panel gain from local clocks was .000159. [Separate target summaries](results/hierarchy/bc84723-frozen/windows-scores.csv) show considerable heterogeneity. Target 3 had hierarchy RMSE .14440, .15084 and .15173 in the order above. For the other seven it was .06721, .06719 and .07001. Target 3 accounts for 59 of 67 links, making phase comparisons especially fragile.

### Matched projected arms

The [raw results](results/hierarchy/bc84723-frozen/arms.csv) and [arm summaries](results/hierarchy/bc84723-frozen/arms-scores.csv) cover all four arms and all 50 targets at the existing up-to-24-leaf width, rank four, with the C solver. The same projected trees and genotype masks are used throughout. The original projection integrates out invariant hidden sites between unchanged trees. These sites are restored at ancestral dosage for scoring. The matched unphased Beagle comparison uses the full reference. All 200 Beagle rows reproduce the cached disagreements.

| Method | RMSE all | RMSE target 3 | RMSE excluding 3 | Disagreements all | Target 3 | Excluding 3 |
|---|---:|---:|---:|---:|---:|---:|
| Hierarchy | .094142 | .169464 | .091965 | 10,947 | 4,147 | 6,800 |
| Continuous global | .094123 | .169324 | .091950 | 10,988 | 4,104 | 6,884 |
| Conserving | .094122 | .169322 | .091949 | 10,935 | 4,133 | 6,802 |
| Beagle | .083265 | .159018 | .080984 | 9,405 | 3,383 | 6,022 |
| Denominator | 252,855,800 | 5,057,116 | 247,798,684 | 40,848 | 12,732 | 28,116 |

Local clocks did not recover the loss on these projected panels. Hierarchy took 450 CPU seconds across the 200 solves, continuous global 313 and conserving 230. Peak worker RSS was 854 MiB. The historical projected panel differs from the full model even with identical map settings.

## Reproduction

The tsls base was the landed #45 version 78b95a00192552ad9c0df443f7c997329252a0e7. Changes after the plan's reviewed head included reachable power-of-two rank allocation, checkpoint documentation and C helper naming. The rice experiment branch started at 00f400c453c659233529fe9eaae1d40660065ad6. [Results](results/hierarchy/bc84723-frozen) are keyed to the initial C implementation bc8472309be9328585f880621f0536d0812fa469 with the frozen settings. The map cache and workspace reuse landed on the draft at 746b305. Final tests ran on 4d313b8b820514ccb5ef35cecf9acf1f2f27c882. The separate historical comparison uses 7ce0fff931bbd5ebd7d9238d5d71121bbf3c456a. The research kernel comes from scripts/joint.cpp.

Use a separate rice worktree with access to the existing data layout in [JOINT.md](JOINT.md) and [INHERITANCE.md](INHERITANCE.md). The runner needs the cached simulation panels, Beagle 5.5 files, sample-only confirm.csv rows and joint libraries from the original run. It reads work/joint/breakpoints/2048-{seed}.trees generated by joint_growth_inferred.py. For 128 donors it reruns that script's direct tsinfer procedure because the later breakpoint refinement files have different topologies. The original common-marker rule is every fourth eligible site and every third of those in the sparse mask. The optional rice stage needs ../rice-data/run/dev, work/allnodes, work/weights, work/gap, work/subtrees and the work/inheritance projection and matched Beagle caches. [Input audit](results/hierarchy/bc84723-frozen/inputs.csv) checks the source VCFs in temporary directories. No training runs in this runner.

From the rice worktree, assuming the tsls clone and the VM's existing environments, run

```bash
export TSLS="$PWD/../../tskit-dev/tsls-hier"
export HISTORICAL="$PWD/../../tskit-dev/tsls-oldhier"
repo="$PWD/../../tskit-dev/tsls"
git -C "$repo" worktree add --detach "$TSLS" 4d313b8
git -C "$repo" worktree add --detach "$HISTORICAL" 7ce0fff
for src in "$TSLS" "$HISTORICAL"; do
    git -C "$src" submodule update --init
    (cd "$src" && uv sync --frozen && uv run --frozen python setup.py build_ext --force -i)
done
make -C diploid all
export OUTPUT="work/hierarchy-4d313b8-frozen"
bash scripts/hierarchy_run.sh --rice
```

Omit `--rice` to run the simulations alone. Choose a fresh OUTPUT per run. The two tsls extensions share a module name and must run in separate processes. The historical full-arm rank four run used joint_rice.py with the output redirected to a separate directory. hierarchy_arm.py also records CPU and Brier when repeating the run. The separate profile script instruments a disposable source archive of bc84723. All large files stay local.

Hardware was four logical AMD EPYC 9R14 CPUs, 15 GiB RAM, Linux x86-64, GCC/G++ 13.3.0 with the default setup.py flags including -O2 and -UNDEBUG. The research library uses -O3 -march=native, the selection code -O3, and OPENBLAS_NUM_THREADS=1. The confirmation driver uses three processes, projected and large transfer drivers two each, individual arm and width jobs one each. Several experiments overlapped. Peak MiB is the process high-water mark including earlier targets in a worker. For the shared projected panels preparation and index times are per target. In the 10k table the shared preparation component repeats on each target.

The tsls Python suite went from 2,757 passed and five skips to 2,765 passed and five skips. All 40 C tests passed. ASan with leak checks and UBSan reported one dependency diagnostic in the existing allele encoding test, a zero-length memmove with a null source in tskit 1.3.1 core.c line 1018. The strict run passed with only `nonnull-attribute:tskit/core.c` suppressed. The rice suite passed 229 tests with ten skips. The isolated production changes and tests are in [tsls #47](https://github.com/tskit-dev/tsls/pull/47).
