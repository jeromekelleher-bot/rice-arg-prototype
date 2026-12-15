# Inheritance on terminal branches

This study follows [terminal mutation inheritance](TERMINAL.md).
The inference inputs have uncalibrated node times. We will use the
ancestry of a copying state and the alleles at the two ends of its
terminal edge. The inheritance probability is an explicit parameter.
Simulation times and target attachments are reserved for validation.

1. Implement a small exact diploid oracle. Check orientation, transition
   and genotype probabilities with and without observed terminal mutations.
2. Compare donor-only ways of assigning probabilities on simulations.
   Include the earlier spectrum estimate and edge information motivated by
   singleton phasing in tsdate.
3. Check the production extension against the oracle and measure performance
   on all four rice chromosome arms. Compare unphased calls against the
   matching Beagle reference, keeping the validation truth out of selection.
