# Series 07 · method decisions, 2026-12-29

Research only, SAMOVAR 0.18.1 (02fdaca) on samovar-experiments. The settings
audit follows series 06, which is now development evidence. No product defaults
change here. Use Slurm main, sequential arms per cell, one model CPU, no GPU.
Retain timing, software versions, denominators, seeds, peak RSS and failures.

* Table fidelity: four profiles by two calls, no evaluation truth. Compare
  the mean of normalized output columns with the mean of classified input
  fractions by Bray–Curtis and two-sample KS on aligned shares (statistic only).
  Separate the error to the individual inputs and report output cardinality.
  Independent repeat units are six catalog blocks, not columns or seeds.
  dc68418 is a separate historical replay. Check actual library outcome and
  paired identity after QC, including the empty-QC option, on local fixtures.
* Development: random catalogs separate from 06. Vary initial richness,
  identity, coverage, evenness and overlap. Compare upper bounds K=20,50,
  100,200,300 at a common depth. Retain all off-source calls. Split comparisons
  of total depth, CAT rows, and number of separately regenerated communities.
  One concat run has one column. Multiple draws are independent seeded runs,
  never a request to give concat multiple columns. Assess RFC2 and alternatives
  using the same paired fragments. Train without evaluation labels or identity.
  Compare fixed, contextual, bounded search and explicit-input policies. Freeze
  the winner and record costs before evaluating any 07 transfer outcomes.
* Independent transfer: public local accession-derived sequence templates
  from environmental lineages in the processed library, one usable assembly
  per NCBI species. Exclude ambiguous taxids, unversioned, duplicate and
  unavailable sequence. Use all qualifying entries in the common manifest,
  and split disjoint source species before results. First six blocks of
  60,100,140,60,100,140 species for defaults, 10% archaeal by species
  in blocks 1,3,5, remainder bacterial. Another four 60-species blocks
  reserved for later tool comparison. No patient samples, no host, no CAMI.
  Seed 72901. Use two matched shapes per defaults block, uniform and inverse
  rank. Alternate high and low expected identity (99%,94%) across the two
  realizations of each richness. Measure aligned identity on callable sites
  after iid substitutions to each parental template, record callable fraction,
  exact matches, sequence digests and closest shared-sketch reference. Identity
  bands <96%, [96%,100%), exact. Report absent parent separately. An absent
  parent has no measured aligned identity in the index. Do not equate sketch
  similarity with ANI. Native-index evidence limited to accessible manifests.
  Two masked Kraken indexes are stress conditions, distinct from the intact
  matched accession manifest. Hold out blocks by species, shared background
  index, no claim of independent database replications.
* Primary outcome: exact source-ID agreement per PE fragment including
  abstentions. Costs and safeguards: profile L1 on union including zero,
  fraction of the predefined rare fifth with positive regenerated counts
  (fixed random ordering for equal weights). Owner-approved limits on mean
  losses 0.01, 0.02 and 0.05 respectively, configurable as in 06. Weight
  conditions equally within block, blocks equally across study. Paired
  percentile intervals use 10,000 resampled blocks, seed 72901. Descriptive,
  no superiority testing. Report subgroup reversals, unresolved contexts,
  and conditional fit vs total costs separately. Holdout results cannot
  change policy. Native competition remains under the separate #1318 protocol.
