# Defaults panel 06 • locked before the transfer runs

This audit on samovar-experiments uses the 0.18 core at ce251e2, not the
0.17.34 reference of #1318. That protocol concerns superiority over external
competitors. This study tests resource choices, with no CAMI observations,
private samples, or claim about native profiler performance. Replay the two
allocation contrasts on historical dc68418 separately. Do not mix the
two software versions in the analysis.

## Blocking and endpoints

Development comprises all earlier revision 05 data and block 0 here.
Transfer uses independent random reference families 1 through 5. All settings
within a family share a random sequence catalog and paired designs. The
independent unit is the catalog block. Neither the number of cells nor the
number of reads is the independent sample size. Keep all transfer outcomes
out of tuning. A later external comparison requires fresh accessions,
independent communities, a frozen release, and new baseline selection under
#1318. No development or transfer block can become a final comparison block.

Use random 12 kb strings with sibling references, opaque shuffled numeric IDs,
and 200 unrelated extra database labels in each index. No biological accession
or clinical sequence enters the benchmark. Use 40 and 140 source labels,
uniform and inverse-rank weights on the same IDs, 94% and 99% expected
genome identity, 65% and 100% reference union coverage, and 20,000
evaluation pairs. Coverage means presence of the parental reference,
not identity of the mutated template. Use full coordinate identity for
these equal-length, substitution-only strings. Record realized identity and
hashes. The two Kraken 2 indexes overlap but are not independent algorithms.
For the developer panel also compare input depths 5,000 and 20,000 using
the same profiles. Use different random draws for source and regeneration.

Use SAMOVAR concat_weighted on the two observed count columns, with zero
calls omitted from the allocation. Regenerate from the selected references
at a fixed 98% expected identity. Reuse an independently drawn prefix of
paired observations per label across arms, rerun Kraken 2 on both indexes,
and fit built-in RFC2 (80 trees, abstention enabled, seed 42). Only the two
caller IDs enter the model. Never include a source label or read name as
a predictor. Record hashes, paired counts, wall, CPU, peak RSS and failures.
Report shared generation and annotation costs separately from per-arm fits.
Use equal weight over the 16 settings per transfer block, then over blocks.
Separate strata are descriptive. No silent deletion of a failed arm.

## Decision rule

Reference K=200, D=1,000,000. It covers the full set of possible calls in
this panel. Compare D=10,000 and 100,000 at full K, K=50 and 100 at full D
and the joint K=100, D=100,000 arm. K counts requested IDs and D counts
paired fragments. For each configuration report the observed quality and
cost frontier. A candidate is eligible only when all three mean paired
deteriorations vs reference meet the owner-approved limits:

* exact fragment accuracy, including abstentions in the denominator, loss <= 0.01
* L1 over union of output and true profile labels including unassigned mass,
  increase <= 0.02
* bottom fifth of source taxa represented by a positive training allocation,
  loss <= 0.05. Break equal-weight ties by a fixed random permutation.

These tolerances are configurable in the analysis, not new software defaults.
Display block ranges. Means are descriptive, not confidence bounds. Prefer a
lower depth only if eligible and cheaper, inspect strata before generalizing.
Reject a universal cap recommendation if a source-rich stratum exposes
substantial losses. The size limit is a separate compressed-download guard.
Use the paired cache/HTTP check and the original ISS controls. Do not treat
it as a limit on RAM. Preserve production settings pending external validation.

Development instrumentation note (before transfer): the first parser in
24166 rejected calls outside the source set. Accept any catalog label,
including off-source calls. Map the uninformative root to zero for both
stages. Keep the stipulated reference at K=200 and report whether it binds.
