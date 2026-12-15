# Frozen unphased simulation confirmation

Use hierarchy on the true donor ARG with rank four and the two settings
in fit.json. Compare with the unphased stock Beagle 5.5 choices indexed
in beagle.json, recorded in full in training.csv. The selection rule
in scripts/joint_report.py uses 0–9 in each design. Development panels
10–39 favour hierarchy over conserving and global on pooled RMSE and
switch rate. The estimated 95% switch difference interval has a half
width of about 0.17 percentage points, below the 0.5 point tolerance.

Use 30 new panels per design, IDs 70–99. The generator scripts/joint_sim.py
assigns ancestry seeds 50070–50099, 51070–51099 and 52070–52099 to
pan, split and mix. Mutation seeds add 10000. Use the #19 masks and
map, scoring 12 held-out unphased diploids on both masks together.
The scripts/joint_report.py panel bootstrap (10000 draws stratified
by design) must give upper 95% limits below 1 for the RMSE ratio and
below 0.005 for excess switch probability. All other contrasts are
secondary. Use the frozen native-equivalent research kernel for the
primary analysis. Cross-check tsls against the same panel predictions.
No further parameter selection on these panels or on rice.
