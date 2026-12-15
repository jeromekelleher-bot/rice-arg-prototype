# A copying process driven by local genealogy

The hidden state is the donor haplotype. Start uniformly over all reference samples. At an observed biallelic marker the likelihood is 1 − μ for a match and μ for a mismatch. Missing sites have unit likelihood. Treat both phased query haplotypes independently and add their posterior ALT probabilities for dosage. This defines a conditional model given the reference ARG, map and marker positions. All query information enters through the emissions.

## What happens at a recombination?

Use genetic distance in units of the original rice hazard, 0.04 × 3,000,000 / 37,870 per cM. Run two independent Poisson clocks along this coordinate. At rate g draw uniformly from the entire panel. At rate ℓ choose a donor uniformly within the current donor's clade. Either event can redraw the same sample. Clade membership alone never forces a switch.

At each typed marker cut its tree into maximal clades of at most K descendant samples, including singleton clades. Equivalently, follow the donor's lineage up as far as the size bound permits. A polytomy can put many samples into small groups. We use descendant counts because the inferred node times have unknown units. Between markers change partition halfway in genetic distance. Outside the typed interval use the closest end partition. At a boundary the donor keeps its identity. This approximation uses one ARG partition per observation and depends on marker placement. The comparison with every marginal tree uses the same genetic map at every actual breakpoint.

Write G for averaging over all samples and L for averaging within the partition. Each is a symmetric stochastic projection, with GL = LG = G. For fixed partition the generator and its exact transition over distance d are

$$
Q=g(G-I)+\ell(L-I),
\qquad
P(d)=abI+a(1-b)L+(1-a)G,
\quad a=e^{-gd},\quad b=e^{-\ell d}.
$$

If any global event occurs, the final donor is uniform. Otherwise the donor is uniform in its original clade if at least one local event occurs, and unchanged if neither clock rings. Uniform sample copying is the special case ℓ = 0. The uniform distribution is stationary under any sequence of partitions. Reversibility applies within each fixed partition. Different tree partitions generally do not commute, so the backward pass uses them in reverse order.

In the nested sensitivity test split ℓ equally across K in 8, 32, 128, 512 and 2048. Within a marker's tree the clades nest. The coarsest refresh that occurred determines the transition. In descending size order give each projection the probability of no coarser event times the probability of at least one event at this level. Put the residual on the identity.

## Inference and cost

Split the sequence at observations and partition changes. For one segment of length d let f contain the left observations including an emission at its start, and b the likelihood of observations from its right boundary onward. For a site at offset t, posterior mass on donor i is

$$
\frac{[P(t)f]_i [P(d-t)b]_i}{f^\top P(d)b}.
$$

The normaliser follows from the semigroup identity within the segment. Forward and backward messages can be scaled independently. Evaluate only the minor-allele carriers and complement when the major allele is ALT. The query never selects or weights the groups.

With n donors, m typed markers and h clade scales, the calculation costs O(hmn + hC + S) per haplotype for S sites and C stored minor-allele carrier occurrences. This includes dense scans at segment boundaries. The shared label cache takes 2hmn bytes on disk with 16-bit labels. The prototype supports at most 65,535 reference samples, all leaves. It checkpoints every 96 segments and replays blocks on the reverse pass. Message memory scales as O(n(96 + m/96 + h)) plus the input and output vectors. It never forms an n by n matrix on rice.

## What the controls measure

The random control uses one fixed permutation of sample identities at all markers (seed 42). This preserves sizes, turnover and overlap between adjacent cuts while breaking the relationship between the clades and the donor genotypes.

For the matched-switch control we match the mean probability that the donor at one typed marker differs from the donor at the previous marker, before observing query alleles. For each adjacent pair this probability is one minus the normalized trace of the two half-gap transitions multiplied in genomic order. For groups A and B from the two partitions, the trace of the product of their projections is the sum of |A ∩ B|² / (|A| |B|) over all group pairs. Solve for a single uniform refresh rate per interval by matching the average across gaps. The control keeps μ fixed. This is separate from selecting a uniform model by prediction error.
