# Single configurations and future comparisons · design 08

Locked 29 December 2026, before running single classifiers on the development
subsample. This addendum uses [protocol v2](../ds/independent_validation.md).
The current checkout supersedes the reference package version for execution.
Preserve the kraken2-rank-v1 and profile-v2 conventions and recheck the
decision arithmetic. Never disclose or score future samples in this step.

* Reproduce the 12 prior transfer profiles and match joint truth and masked
  calls exactly. These six blocks are now development only. Per profile
  take 2,000 of the 20,000 pairs by a label-blind permutation with seed
  [82901, block, shape]. Use both mates as one fragment, no host, no QC,
  no trimming, 126 nt with constant FASTQ quality I. Use opaque IDs within
  d00 through d51. Indexes receive identical sequences. Keep Metax samples
  separate because its read calls can depend on sample-level filtering.
* Reserve blocks 6–9 (240 species, 60 per block, two profiles per block,
  one repeat, no host, no QC, same depth and seed rule). These four blocks
  remain unscored. They can support descriptions only. Even a gain of 1 in
  every block gives a product of 16, below 80 times 1.01 to the fourth.
  The probability of passing either primary test or both together is zero
  for this design. Do not substitute resampled fragments for more blocks.
* The common panel uses all 1,037 versioned local source labels in the
  reserved catalog, one species per assembly and the local NCBI taxonomy.
  Common IDs are common-metax, common-kraken2, common-krakenuniq,
  common-blastn and common-bowtie2. No verified coextensive protein set
  permits common-kaiju. Centrifuge lacks an audited compatible release.
* Native IDs are native-metax (abfph 202509), native-kraken2 (pracken
  2025oct), native-kaiju (RefSeq August 2024), native-krakenuniq
  (femoflor_big) and native-blastn (reference prokaryotes September 2026).
  No microbial native Bowtie 2 index was available. The host index is
  ineligible. Keep six requested slots per panel, including unavailable
  cases. No substitute release if a run fails.
* Accept one taxid per paired read for direct calls. For Bowtie 2 use the
  top concordant alignment only, disallow discordant and mixed mappings,
  request two alignments and abstain on a top score tie between reported
  species. For BLASTN use megablast, up to 20 targets and one HSP per
  target. Sum best bit scores per mate by species, abstain on a top tie.
  For both, keep zero on no hit and record mapping failures separately.
  Decisions concern reported hits only. Normalize the custom KrakenUniq
  IDs using the paired sequence maps. Keep native profile outputs separate.
* Rank all fully eligible singles by unrounded mean species sensitivity
  on the same samples with equal blocks and shapes. Break ties by
  bytewise ID. Unresolved predictions invalidate a full comparison.
  Record technical failures and missing outputs, never score a missing
  run as abstention. Preserve all attempts. Only technical retries under
  unchanged settings. Keep the vote and RFC2 input sets identical within
  panel. Follow [defaults dispositions](decisions08.md) for the explicit
  training budget. Any eligibility change requires a dated amendment before
  evaluation. The results here cannot establish superiority.
