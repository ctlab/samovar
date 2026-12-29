# Series 10 · Prospective majority comparison · 29 December 2026

This is a new, matched six-program study. It does not replace the mean
endpoint of Series 08–09. The four previously reserved blocks, the 600
development species and other Series 08 references may occur in the
background database but cannot supply new evaluation observations.
All four prior-block comparisons remain descriptive. Do not select a
sample size, database, threshold or classifier after inspecting outcomes.

## Fixed design

* Retain all 1,037 original references as background and draw 960 previously
  unused species without replacement from the local screen. Require a
  versioned accession, one sequence digest per species, at least 100 sketch
  anchors and no cross-reference sketch Jaccard above 0.25, including
  against all original catalog entries. Sort by accession before permutation
  (seed 291226). Reserve the first 32 groups of 30 species in that order.
  No sample-level tuning or sharing training rows across communities.
* One independent sample per source group. Balance the four combinations of
  target template identity 0.94 or 0.99 and uniform or inverse rank abundance
  eight times each. Each group has separate random streams. Check the
  realized template identities, hash inputs and retain the fraction of
  callable bases. Apply the same substitution model, pair geometry, fixed
  quality and permutation as in the earlier panel. Generate 20,000 pairs,
  select 2,000 by permutation and withhold source labels until the freeze.
* Build one shared reference collection for all six tools, including
  Prodigal-derived Kaiju proteins. Verify the input contigs and species.
  Use the Series 08 classifier settings and alignment rules. Rank these
  six configurations using the same 12 development profiles on the new
  indexes, exact species sensitivity and bytewise ID ties. Set one fixed
  comparator for all 32 communities. Use the same six inputs for vote
  and RFC2. No native release or subpopulation enters primary testing.
* The baseline, regeneration, vote, output checks, training split and
  eligibility rules follow [Series 09](design09.md). The common budget
  is 100,000 regenerated pairs per community, maximum 200 source labels,
  80 trees and a 2/3 cutoff. Do not drop hard communities. An unavailable
  key blocks inference. Seal individual calls, choices, hashes and failures
  before releasing truth. No early stopping on observed outcomes.

## Primary family and error control

For each of two contrasts, compare RFC2 with the fixed single or with
the abstaining vote. Count a success if RFC2 has **more than 20 extra
correct species assignments out of 2,000 pairs**. Ties at the margin
are failures. The unit is a community. Test the one-sided null that the
mean probability of success over the 32 prespecified community designs
is at most one half, conditional on the fixed sources, reference set and
development choices. The two nulls concern separate probabilities.
Also give the observed count meeting both margins simultaneously.

Use the exact upper binomial tail with n=32, p=1/2 for k>16 and set
the p-value to one otherwise. Under independent heterogeneous Bernoulli
outcomes with mean probability at most one half, this upper-tail test
remains conservative for k-1 >= 16 by Hoeffding's comparison inequality
([Tang and Tang, Theorem 2.1](https://arxiv.org/pdf/1908.10024)).
Apply Holm to the two p-values at familywise 0.05. Require rejection of
both for the paired majority claim. Report exact p-values and adjusted
values. This is not a test of mean sensitivity gain or a claim that a
majority beat both comparators on the same samples. Report the mean,
median, minimum, individual losses and the number of losses of at least
five percentage points by contrast. Also retain erroneous assignments,
vague calls and abstentions. No inferential claims on secondary readouts.

## Cost and design sensitivity

For a planning scenario with 80% success probability on each contrast,
23/32 suffices for the stricter first Holm step. The per-contrast probability
of reaching it is 0.910 under independent equal-probability blocks. A union
bound gives at least 0.820 for both without assuming the two contrasts are
independent. At 24 blocks the corresponding lower bound is 0.622. This
scenario is an assumption, not an expected effect. The 32-block study costs
3.2 million training pairs. Publish the grid, null checks and negative
outcomes. A rare large loss can reverse the mean even with a high win rate.
