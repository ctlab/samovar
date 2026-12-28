# Independent comparison protocol v2 — 2026-12-28

**Question (Vikunja #1318, manuscript plan 03):** on an unseen community,
does the combined prediction improve species sensitivity over **both** a
single configuration selected on development data and a fixed vote?
This document fixes the analysis, not a result or a pipeline default.
The archived `realistic` comparison used different indexes and an older
ensemble with Metax among its inputs. It motivates the question but supplies
neither a test observation nor a baseline estimate. CAMI III and the defaults
audit are separate studies.

Revision 2 changes the decision rule before confirmation. With two blocks,
percentile intervals can exclude the margin far too often. Retain them for
description and use the finite-sample lower bound below for decisions. Record
this revision in the design lock. If confirmation labels have already been
seen, use fresh independent data.

## Candidates and versions

Reference implementation: SAMOVAR 0.17.34, Git
`b3702f31a6df790072194004f70256229d261649`. Use the saved results defined
by [CONSTITUTION §§4–6](../../CONSTITUTION.md) and
[`scores.py`](../../src/samovar/scores.py): `kraken2-rank-v1` for fragment
assignments and `profile-v2` for profiles. `read-quality-v2` diagnostics
are not substitutes for the rank endpoint. Do not mix schema versions.

| Role | Prespecified candidates |
| --- | --- |
| Singles | Metax, Kraken 2, Kaiju, KrakenUniq, BLASTN and Bowtie 2; Centrifuge only if eligible before the lock |
| Fixed vote | Current consensus, `strategy: abstain`, one designated assignment per eligible single; no confidence tie breaking |
| Combined | SAMOVAR RFC2 (`rfc2`), including its abstentions |
| Descriptive only | Priority and lineage rules, archived vote, other ablations and native sample profiles |

Keep the common-reference and native-index panels separate, including
selection, eligibility and reporting. A candidate is a versioned program,
output, database and settings tuple, not just its name. A profile alone is
never a fragment assignment. Only comparable fragment outputs qualify for
the primary analysis. The vote and combined candidate must have the same
frozen set of input sources. Do not count duplicate columns as extra votes.
For the vote, a unique highest count among classified calls wins; no vote
or a tie returns 0. A missing output file is not an abstention.

## Two locks before disclosure

1. **Design lock.** Before selection, save this dated protocol, the eligible
   candidates and exclusions by panel, and the intended units and split.
   Assign entire independent communities to development or confirmation.
   Keep related source groups, derived samples, libraries, visits and all
   repeats on one side. If communities share a source that would violate
   independence, group them as one block before splitting and weighting.
   No row-wise split. Record the overlap audit and reasons for exclusions.
2. **Analysis lock.** Use only development results for all choices. Select
   the eligible single with the largest development mean of the primary
   endpoint, using the weights below on the same complete units. Break exact
   ties by the bytewise sorted configuration ID, recorded before selection.
   Freeze that ID, the vote and RFC2 outputs to compare, panel membership,
   sample and repeat keys, exclusion rules, scoring settings and analysis
   code. There is no confirmatory comparison if development selection lacks
   comparable complete results. Never select the best single separately for
   each test sample or retrospectively substitute the test winner.

For both locks archive dated manifests with software and scorer versions,
immutable configuration IDs, exact tool and index releases and hashes,
taxonomy and input identities, random seeds, panel and split IDs, and the
sample-to-community/block mapping. External tool versions and final index
IDs are inputs from the inventory tasks, **not yet measured**. A missing
version or unresolved eligibility stops the lock; a floating `latest` is
not a version. If the implementation changes, record a new protocol revision
and check compatibility before accessing confirmation labels.

Keep confirmation truth separate from identifiers, features, selection,
preprocessing and failure handling. Release it once, to evaluation only,
after the two locks and an immutable ledger of predictions, hashes, missing
outputs and failures for every planned key. No tuning or dropping candidates
after disclosure. Any subsequent revision is exploratory on these data and
requires fresh independent confirmation.

## Estimand and pairing

* **Primary:** all-fragment species sensitivity, higher is better, on realized
  post-QC fragments including host. Use the scorer's `tp / total`, where
  `total = tp + fp + fn + vp`. A pair of mates is one fragment. Unclassified
  and vague ancestor predictions are not successes and remain in the
  denominator. Unknown or inadequate truth is unscorable for every method;
  report the count. Zero denominator means unavailable, not zero.
* Report PPV, F1, coverage and genus sensitivity separately with counts and
  undefined-value reasons. Host-excluded results are a secondary paired
  restriction of the same predictions using the same truth mask for every
  candidate, never a new fit. Do not let the predicted host label define
  that mask.
* **Profile endpoint (descriptive):** species Bray–Curtis, lower is better.
  Also report L1 (lower), R² and presence precision, recall, F1 and Jaccard
  (higher) where defined. Match taxonomy, rank, unit, basis, normalization
  and truth source. Keep false positives and unclassified mass; no
  renormalization over only the classified taxa. Separate requested from
  realized post-QC composition; use the latter for fragment-derived counts.
  Presence-only truth does not support quantitative comparisons.
* Match panel, independent block, community, repeat, sample, stage/role,
  taxonomy, rank, truth source and evaluated fragment keys. Compare the
  prespecified final output of each role on the same original evaluation
  inputs, not its training scores. Require the same evaluable denominator
  and key set, not just equal row counts. Use unrounded values.
* Subtract each comparator's sample sensitivity from RFC2's. Average paired
  differences equally over samples within repeat, then repeats within
  community, communities within block, then independent blocks. Use these
  same nested means for individual scores. Never weight by read depth or
  treat a technical repeat as another independent community.

## Decision and uncertainty

The minimum gain is **0.01 absolute sensitivity** (one percentage point),
not 1% relative. This is the project's existing [one-point technical
budget](cat_budget.md) for a correct-fragment fraction, used here as a
prospective decision threshold for gain rather than tolerable loss. It is
not an observed effect, a biological cutoff or a margin for profile metrics.

There are four planned contrasts, RFC2 minus the development-selected single
and RFC2 minus vote in each of two panels. Fix the number of independent
confirmation blocks in each panel before disclosure. Do not stop early or add
blocks after inspecting results. Record the sampling frame and justify block
independence conditional on the frozen development choices. Shared fitting,
linked communities or repeated sources must not create dependent blocks.
Merge linked units before locking the split. If independence cannot be
defended, report descriptive results only.

### Confirmatory rule

Let `D_i` be the paired difference for block i after the nested averaging
above. Each lies in [−1, 1]. The estimand is the equal-weight mean of the
block expectations, conditional on development. The four one-sided tests
each use `alpha = 0.05 / 4 = 1/80`. Never recycle unused alpha. Contrasts
and panels may be dependent on one another.

For each contrast with n planned blocks, compute the one-sided 98.75% lower
confidence bound

    L = (product_i (1 + D_i) / 80) ** (1/n) - 1.

A difference of −1 gives L = −1. Report the ordinary arithmetic mean as the
point estimate. For the decision, compare the **unrounded** product strictly
against `80 * 1.01**n` using exact fractions from the fragment counts and
nested weights. Equality fails. The [arithmetic check](independent_validation_check.py)
implements this comparison without floating-point overflow.

**Why this controls false wins.** Under the null that the mean expected
difference is at most m, independence and the arithmetic–geometric mean
inequality give

    E[product_i (1 + D_i)] = product_i (1 + E[D_i]) <= (1 + m)**n.

The product is nonnegative. By Markov's inequality, the probability of
exceeding `80 * (1 + m)**n` is at most 1/80. This also covers m = −1,
where the product is zero almost surely. Inverting the test gives L above.
The union bound limits the chance of any false rejection across the four
planned tests to 5%, without a normality or equal-variance assumption.

**Minimum and power.** Since each factor is at most 2, even the most favorable
six blocks cannot pass (`(2/1.01)**6 < 80`). Seven is the first mathematically
possible count. Below seven, report descriptions only. Seven does not ensure
useful power. The bound is conservative and sensitive to large negative
differences. Even if every block gained two points, 445 blocks would be
needed to cross the product threshold. Before the design lock, document
feasibility and anticipated power for both contrasts together using only
development data or prespecified scenarios. Preserve assumptions, sample
sizes, random seeds and code. If infeasible, designate the panel descriptive
before disclosure. Do not lower the threshold after seeing results.

A panel supports a win only when **both** L values strictly exceed 0.01,
both contrasts have between-block variation and all eligibility, lock and
completeness conditions hold. A zero estimate is a tie, a negative estimate
a loss in point terms. Report every contrast, including null and negative
results. An inconclusive bound does not establish equivalence. Do not
generalize a win across panels or use secondary metrics to rescue a failed
primary comparison. The claim concerns a development-selected single,
not an oracle over all possible tools.

### Descriptive paired intervals and calibration

Within a panel resample independent blocks with replacement, drawing the
original number of blocks 10,000 times. Keep all nested observations and both
contrasts together. Use identical draws for identical block sets across
panels. Sort block IDs bytewise and reset NumPy `Generator(PCG64(42))` per
panel. Record NumPy version and draw indices. Report approximate percentile
95% intervals of the paired arithmetic mean (linear quantiles 0.025 and
0.975). With fewer than two blocks or no between-block variation, omit the
bootstrap interval. Never use a bootstrap interval to declare a win.

Run `python stress/ds/independent_validation_check.py` from the checkout.
The script enumerates the original two-block counterexample with identical
contrasts. Independent equally likely gains of −4, −2, 2 and 4 percentage
points have mean zero. The old rule accepted both orderings of (2, 4)
among 16 ordered pairs, a 12.5% false-win probability. The new rule admits
none. The script also enumerates boundary-null binomial scenarios with
enough blocks to permit rejection. These are calibration checks on the
arithmetic. The general guarantee follows from the inequality above.

## Failures and reporting

Preserve expected, attempted, successful, comparable and paired counts by
candidate and panel. Distinguish technical failures, absent results,
unsupported outputs, incompatible references and unavailable truth. Retain
reasons and logs. A missing planned score or broken pairing in the primary
set makes a confirmatory win unavailable for that panel. Show complete-case
differences descriptively on common keys and compare the retained and omitted
units by prespecified strata; do not replace failed runs by zero, silently
reweight a partial panel or retry based on its score. Preserve the two locks,
per-sample scores and denominators, block contrasts, interval draws, decisions
and limitations for the manuscript and supplement.

**Arithmetic check (illustrative only):** paired differences of 0.02 and
0.04 in one block and −0.01 in another yield `(0.03 − 0.01) / 2 = 0.01`,
not the pooled mean of the three rows. This does not meet the strict win
rule. Missing the second block cannot turn it into a win.
