# Single classifiers on two reference panels

29 December 2026 · SAMOVAR 0.18.2 · development only

We selected **Kraken 2** for the common panel and **BLASTN** for the native
panel under the [fixed design](design08.md). These are baselines for a
subsequent ensemble comparison. The four reserved source blocks supplied
no outcomes. No model or vote was evaluated on these data in this step.

## Matched nucleotide references

Each index used the same 1,037 species from the processed local catalog.
All five build maps or indexes matched the 1,778 contig identifiers.
The input had 4,802,915,463 bases. Kraken 2 also reported processing
exactly that many bases and contigs. Kaiju had no verified protein set
for these assemblies. It occupies the sixth slot but has no estimate.

| Single | Correct / 24,000 | Sensitivity | Wrong | Ancestor | No call | Mean BC |
|---|---:|---:|---:|---:|---:|---:|
| Kraken 2 | 23,398 | 97.49% | 30 | 355 | 217 | 0.0250 |
| BLASTN | 23,260 | 96.92% | 10 | 0 | 730 | 0.0308 |
| KrakenUniq | 22,573 | 94.05% | 21 | 393 | 1,013 | 0.0594 |
| Bowtie 2 | 20,563 | 85.68% | 31 | 0 | 3,406 | 0.1428 |
| Metax | 11,311 | 47.13% | 14 | 0 | 12,675 | 0.5287 |

Kraken 2 recovered 336 pairs missed by BLASTN. BLASTN recovered 198 missed
by Kraken 2. At 99% target template identity BLASTN led by 25 correct
pairs. At 94% Kraken 2 led by 163. Metax returned a correct species for
10,749 of 12,000 pairs at 99% and 562 of 12,000 at 94%. At 94% it left
11,438 pairs unassigned. The two identity strata use different sources.
These post-selection summaries do not isolate an identity effect.

## Native releases

| Single | Correct / 24,000 | Sensitivity | Wrong | Ancestor | No call | Mean BC |
|---|---:|---:|---:|---:|---:|---:|
| BLASTN | 16,865 | 70.27% | 3,675 | 0 | 3,460 | 0.2965 |
| Kaiju | 16,283 | 67.85% | 828 | 2,955 | 3,934 | 0.3208 |
| Kraken 2 | 15,149 | 63.12% | 3,503 | 1,441 | 3,907 | 0.3677 |
| Metax | 10,680 | 44.50% | 146 | 0 | 13,174 | 0.5548 |
| KrakenUniq | 0 | 0.00% | 154 | 5 | 23,841 | 1.0000 |

BLASTN and Kaiju were both correct on 12,337 pairs. Only BLASTN was
correct on 4,528 and only Kaiju on 3,946. These are counts of complementary
information. They assume knowledge of truth and do not estimate the gain
of an achievable combination. The available Bowtie 2 index was host-only.
Centrifuge did not pass the release audit and remained outside both panels.

The [inventory](panel07.md) names the releases. Of the 600 development
sources, 552 accession labels were present in Metax ANN, 451 species in
PRACKEN inspection, 456 species in the BLASTN database taxids and zero
species in the original KrakenUniq sequence map. Protein-to-assembly
linkage for Kaiju was unknown. The zero correct count for the specialist
KrakenUniq index is an observed outcome. Its F1 was undefined. It does
not measure KrakenUniq performance on a matched reference collection.

## Scope of the lock

There were 12 profiles and 10 eligible classifiers across the two panels.
All 120 eligible profile-by-configuration outputs passed. The ledger also
retains 24 unavailable combinations. Each pair is counted once. Mean BC
is the mean Bray-Curtis distance of species counts reconstructed from calls,
including unassigned mass. Manufacturer-specific profile formats remain
separate. Runtime is not a controlled throughput benchmark.

[Design lock](panel08/design-lock.json) records the source split, software,
versions, companions, index digests, code and input digests before scoring.
[Analysis lock](panel08/analysis-lock.json) binds the
[development table](panel08/comparison.csv), all output digests and the
two choices. Selection uses exact fractions with equal weight for each
block and shape. Candidate IDs break exact ties in byte order.
The five sources within each panel will be identical for voting and RFC2.
The vote abstains on ties. The model uses 80 trees, threshold 2/3, seed
42, cap 200 and 100,000 regenerated pairs. No product defaults changed.

The reserved blocks 6 through 9 have 60 sources each and no shared source
label, sequence digest or assembly accession with development. They share
the reference catalog. Even the maximum possible product of 16 cannot
clear the [protocol v2](../ds/independent_validation.md) threshold of
80 times 1.01 to the fourth power. Keep the four-block comparison
descriptive. See [replay details](replay08.md).
