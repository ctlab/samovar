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

## Results and recommendations • 2026-12-28

The development check covered 16 settings at two input depths, with six
budgets each. Transfer covered 80 matched conditions in five additional
catalogs and 480 fits. All 672 fits completed. The two indexes used Kraken
2.0.7-beta on generated strings. Identity means the fraction of identical
bases at known homologous coordinates. Mean realized identities were 93.984%
and 98.998%. Shared index membership, reference omissions and clustered
labels make this a test of budget choices within the simulator.

| Cap | Pairs | Correct (%) | L1 | Rare allocated (%) | Fit cycle (s) | Pass |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 200 | 1,000,000 | 71.950 | 0.5512 | 82.32 | 52.26 | Reference |
| 200 | 100,000 | 71.681 | 0.5554 | 82.32 | 4.13 | Yes |
| 200 | 10,000 | 70.922 | 0.5699 | 82.32 | 1.45 | No |
| 100 | 1,000,000 | 67.926 | 0.6282 | 70.94 | 51.22 | No |
| 100 | 100,000 | 67.724 | 0.6324 | 70.94 | 3.79 | No |
| 50 | 1,000,000 | 59.168 | 0.8004 | 54.02 | 44.31 | No |

**Depth.** For these catalogs, prefer a pilot with 100,000 pairs when the
cap retains all candidates. Mean accuracy loss was 0.2694 percentage points
(range over five catalog means 0.185 to 0.323). Mean L1 rose 0.00422,
with no decline in rare-label allocation. At 10,000 pairs the loss reached
1.0286 points. No reduced arm met a post hoc stricter margin set of
0.002, 0.01 and 0.02. Retain the one-million software setting pending
external transfer. For 140 equally abundant labels at 94% identity and full
coverage, 100,000 lost 1.325 points and increased L1 by 0.02132.
Raising depth deserves testing in this stratum.

**Cap.** At one million pairs a limit of 100 lost zero points at 40 sources
and 8.049 points at 140. The largest mean stratum loss was 27.885 points
for 140 uniform sources at 99% identity and full coverage. At 65% coverage
the cap did not bind in the same design. No input had more than 141
distinct calls. Use 200 as a nonbinding comparison here, not a universal
optimum. Report truncation and test a higher cap if the first profile
contains many credible labels. The earlier spurious-label pilot shows why
raising it without checking false positives is unsafe. Keep the existing
100 as a resource setting pending a validated adaptive policy. Keep the
100 MiB compressed file limit as a guard for new downloads only.

**Resources and failures.** The 80 transfer conditions shared 91,079,539
new pairs across arms. Mean simulation and reannotation took 64.39 s per
condition. Fit cycle times include subset selection, training, prediction and
scoring. Whole jobs peaked at 1,002 MiB in Slurm. Their elapsed times sum
to 5 h 3 min 33 s across parallel workers. Exclude the rejected parser
attempt 24166. In the first attempt to package results, 24340 assumed all
RSS values were in KiB. Job 24341 normalized the units. No model or
statistical contrast changed. In a separate allocation replay at dc68418
the requested depth was not enforced in weighted tables. All ten current
table comparisons preserved the requested sum.

**Reproduction.** The protocol was committed at 5f05e72 and the study
code is at d03d8e2. See the [run instructions](README.md). The measured
decision uses the locked limits. The script accepts alternate limits
without refitting. Natural genomes, other algorithms and CAMI remain outside
this controlled comparison.
