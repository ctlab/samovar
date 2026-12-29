# Series 07 · selecting a regeneration budget

Read [the decision record](method-decision.md) and [the portable settings](policy07.json).
All runs used CTLab Slurm main. Package 0.18.1 incorporates the rescaling
repair from main. The files under stress/defaults implement experiments only.
The development and transfer panels test exact fragment agreement. An
unassigned fragment is retained in the denominator and in the profile.
There is no assertion of superiority over an external classifier.

## Table and thread controls

Six existing series 06 catalogs supplied two four-profile input panels each.
In each panel, two index views gave eight classified columns. The 504 runs
crossed seven modes, three seeds and two scaling states. With scaling off,
the mean distance of the normalized output centroid to the mean classified
input was 0.00114 for concat_weighted, 0.27154 for concat, 0.05631 for vae
(the current factor-analysis implementation), 0.34786 for bootstrap, 0.43763
for camisim-table and 0.84664 for glm. Direct retained all eight inputs and
had zero centroid error by construction. The KS statistic was 0.03717 for
weighted pooling and 0.67883 for equal pooling. Mean distance from the
weighted pool to individual inputs was 0.31821. Preserve direct when the
individual columns matter. Keep weighted allocation for a single pooled
community. These are input-fidelity criteria only. At dc68418, 84 runs
on the first catalog yielded four concat columns and variable weighted
totals despite D=10,000. Current pooled output always had one column.

A thin systematic sample of 50,000 test pairs supplied both CPU sweeps.
Remove identifiers containing truth before classification. Across two
sequential passes, the sum of Kaiju and Kraken 2 wall times was 4.38, 1.86
and 1.52 s at 1, 4 and 12 threads respectively. Peak process memory was
about 293 MiB. Individual correct counts were 47,497 and 19,999. Voting
recovered 49,997 at every width, including the historical replay. These are
fixture results. Keep one core as a portable floor and make threads explicit
under Slurm. The generic cap of eight is distinct from caps of 16 for
Kraken 2 and 32 for Kaiju. A measured index allowing only one copy can
change the schedule. The test does not justify a universal default caller
pair or a change to the cap. Inputs were Illumina PE with fragment calls.

## Read length, scaling and QC

The current weighted pool allocates exactly D fragments with or without rescale.
Scaling has a different purpose in direct mode, where classified counts may
need an explicit integer total. Keep it off for pooled regeneration. Model
fit for the optional abundance corrector used regenerated truth, while the
test used a separate realized PE composition. With the unassigned bin retained
and each vector normalized to one, mean single-caller L1 fell from 0.94628 to
0.90764 across 144 caller-cell combinations. Only 122 improved. This is an
export step, not a way to rewrite the first profile using evaluation labels.

With 5,000 requested PE fragments, ISS 2.0.1 HiSeq delivered 5,000 at 126
bases for requests of 100 or 150. The isolated 250-pair replay showed the
same result on dc68418. CAMISIM with ART 2.5.8 delivered 4,993 pairs at
150 bases at either setting. The SE controls gave 126 and 150 respectively.
The manifest recorded the requested length. Report measured post-QC lengths
and library-specific model and seed. Never infer long-read fidelity from
these short-read results. SAMOVAR Stable #1597 tracks the reporting gap.

For the unperturbed ISS PE control, fastp 1.3.3 retained 4,952 pairs and
249 of 250 rare pairs. For ART PE it retained 4,993 and all 244 rare pairs.
The deliberately degraded control replaced all quality characters with the
lowest score on every tenth fragment and all rare fragments. Loss of that
group under filtering illustrates selection bias. The 48 checks spanned
both initial and generated routing, paired and single-end reads, clean
and degraded inputs, identity and fastp. Use realized retained truth.
Keep empty QC as a transparent default, enable filtering per library
when appropriate. ART retries needed serialized Conda setup and pigz.
No clinical QC recommendation follows.

## Development

The 96 earlier joint call tables supplied 384 single-sample depth checks
and six four-sample checks. Keep refusals in the count denominator and
normalize classified shares separately. Observed richness per index rose
from 6.79 at ten pairs to 58.57 at 20,000 pairs. Single-sample variance
across samples is missing. Do not select settings on an unknown index,
an empty classified profile or evidence beyond the modeled range.

Twelve independent random catalogs each supplied six cells (40, 100, 140
source labels crossed with uniform and inverse-rank weights). The first six
used 97% sibling identity and the second six 99%. The fraction missing
from each index also changed between families. The 65% and full union
conditions and 94% and 99% source identities vary by block. The joint
design is incomplete. Input depths were 5,000 and 10,000. Reannotation
used independent 98% templates and two Kraken indexes. Each index also
contained 140 siblings and 220 unrelated labels. Calls of 0 or root were
unassigned. Check allocation.csv for each source and candidate. Neither
a missing reference nor a retained sibling becomes a recovered source.

Each of the 72 cells has 22 fits. Rows with generation_sec missing use
cached paired calls and nested CAT prefixes. Other rows include separate
draws with explicit simulation and annotation times. At D=40,000 with
100 source IDs the mean exact scores for K=20,50,100,200,300 were 25.44%,
39.48%, 54.21%, 65.64%, 65.64%. At K=100 only 57.58 source labels were
retained and 42.42 additional labels occupied the remaining slots. At
K=300 the averages were 82.46 and 67.13. Increasing the cap cannot
restore a missing label. The apparent plateau shifts with richness.

At D=100,000, CAT prefixes of 2k, 10k, 40k and 100k trained on 1.6k, 8k,
32k and 80k rows and gave 66.80%, 68.10%, 68.31% and 68.51% correct.
The smallest prefix missed the accuracy margin. At D=40k split into
one, two or four separately seeded communities, accuracy was 68.26%,
68.30%, 68.28%. No reproducible gain justifies extra runs here.
The separately timed 10k and 100k one-community cycles averaged 1.67
and 8.49 s including generation, annotation, training and prediction.
Do not credit a smaller fitted CAT with the cost of generating fewer reads.

The current RFC2 uses 80 trees, minimum class support one and a two-thirds
threshold. At 40k rows and K=300 the scores with 20, 80 and 160 trees
were 68.26%, 68.24%, 68.26%. Turning off the confidence cutoff raised
agreement to 69.20% but increased the mean number of calls outside the
observed truth from 1,413 to 1,708 per cell. Keep the existing refusal
rule pending an explicit false-call cost. Native feature importance is
a report after fitting (~11 ms at 80 trees). The legacy 100-tree forest
was checked on four paired cells separately. No production change.

In the unseen second catalog family, absolute prediction errors for accuracy
loss were 5.90, 4.92 and 2.85 percentage points for a pooled estimate,
richness with depth, and the full context model respectively. The context
model missed 30 of 41 acceptable efficient reductions and flagged five
unacceptable arms as safe. When trained only on uniform profiles and scored
on inverse-rank profiles it missed two of 42 and flagged 16 unsafe arms.
The simple 99.5%-observed-mass cap search, explicit full input, contextual
choice and fixed budgets remain in policies.csv. Search cost excludes
generation. Explicit input is represented by a declared 300/100k control,
with no estimate of human effort. Select a fixed 300/10k for this transfer
experiment and require explicit input beyond the observed domain.

### Separate timing and fitting checks

See saturation07.py and saturation.csv. Each family has six independent catalog
blocks with six cells per block. At K=300 the separately timed 10k run lost
1.049 percentage points against 100k in the first family and gained 0.248
in the second. Three and six blocks respectively passed all mean margins.
A single 40k draw was the cheapest tested depth satisfying all bounds in all
12 blocks. It took 3.57 and 4.09 s in the two families. Two and four draws
also passed but cost more. The 40k prefix of a 100k CAT passed in all 12
blocks whereas 10k failed in three. A 2k prefix lost 4.91 and 7.84 points
of rare-label representation at fit time even though allocation was unchanged.
Maximum cumulative Python RSS was 532 MiB, excluding child processes. See
Slurm accounting for the enclosing jobs. RSS within one process cannot be
charged to individual arms. These stratified checks do not change the preset
choice for transfer. They use 100k as reference, versus 1M for transfer.

## Reference audit

The local catalog is the maximal one-species-per-row set under the
lineage, version, minimum file size and sequence checks in catalog07.py.
Use the processed assembly accession labels as local provenance only.
There is no independent upstream checksum match. The manifest hashes
uppercase sequence lines after joining each contig, one LF per contig.
Version the local taxdump separately. All 1,037 selected entries are
distinct by species and sequence hash (957 bacteria, 80 archaea). They
have 1,037 local versioned accession labels but only two direct accession
records in the active runtime map. Use the manifest as the frozen input
for nucleotide builders. The flat species taxonomy of the Kraken stress
indexes was intentional. Standard native indexes do not have this topology.

The two masks contain 857 and 857 species after accounting for the shared
background. Check exact counts in catalog.csv. A third, intact index is
reserved for the common-reference comparison. Only the two masks enter
the transfer scores. The matched nucleotide input is the proposed build source for
Kraken 2, KrakenUniq, Metax, BLASTN and Bowtie 2. Require fresh index
membership checks before their comparison. No matching protein file
was found in the local proteome collection for any original taxid.
Kaiju therefore belongs only in the native panel until protein-to-assembly
links are verified. No six-way common result is asserted.

Inventory as of 2026-12-29. Sizes are decimal GB of index payload, excluding
archives and most side files. No shared source files were changed.

| Tool and version | Native configuration | GB | Decision and accessible overlap |
|---|---|---:|---|
| Kraken 2 2.0.7-beta | pracken_2025oct, NCBI reference 2025-10-07 | 489.36 | fragment, 779 species in inspection, no version matches in URL field |
| Kraken 2 2.0.7-beta | standard_8GB_2025oct, 2025-10-15 | 8.00 | fragment, 1,036 species, 1,005 accession flags |
| Metax 0.9.23-beta | abfph_cc-v_ccs-refseq 2025-09 | 162.81 | fragment evidence and separate native profile, 943 accession flags in ANN |
| Kaiju 1.10.1 | refseq_2024aug, 2024-08-15 | 104.58 | fragment, protein release, source assembly coverage unavailable |
| KrakenUniq 1.0.4 | femoflor_big, 2026-10-09 | 18.36 | fragment, custom nucleotide panel, no original-ID match in map |
| BLASTN 2.16.0+ | ref_prok_rep_genomes, 2026-09-14 | 26.68 | alignment, map needed for fragment comparison, coverage unverified |
| Bowtie 2 2.5.2 | GRCh38_noalt_as, 2020-10-29 | 4.17 | host alignment only, exclude from microbial ranking |
| Centrifuge 1.0.4 | p_compressed+h+v, 2016-11 | 7.40 | optional fragment arm, shards present but prior acquisition audit failed, exclude until verified |

Only accession or taxonomy overlap can be inferred from these manifests.
Native genome-wide identity is unavailable. NCBI taxdump hashes differ
between the Kraken releases and Kaiju. The current KrakenUniq nodes file
matches the shared taxdump. Existing main nodes have 64-96 logical CPUs
and approximately 257-1,031 GB reported memory. Use a high-memory node
and one copy for the 489 GB index. The sampled local scratch had 1.7 TB
free and the shared volume about 11 TB at inspection. Recheck each node.
Place additional builds in the experiment output tree, separate from the
shared library. Provision new assembly-matched proteins separately before
considering a Kaiju arm in the common comparison.


## Transfer and disposition

See [replay instructions](replay07.md). Freeze 5f9cbd7 preceded transfer.
The first attempt at replay stopped before scoring because the species
column was consumed as an index. bd8a5ec preserved that column. No threshold
or source changed. CLI, YAML, stage snapshots and Hydra gave identical
candidate settings. The CLI controls ended at initial combination. The
budget comparison ran the allocation and RFC2 stages with a dedicated
simulator. Read lengths were 126 bases per mate on 320-base windows.
Identity here means unchanged callable sites after substitutions.

All 840 templates had unique parental best hits by sketch in the full
catalog. No template equaled its own parent. Only 600 species in six
disjoint blocks entered scoring. Two profiles per block gave 240,000 PE
observations. The two flat Kraken indexes were fixed. Mixed blocks contained
10% archaeal species and used 94% identity. Bacterial blocks used 99%.
Only 100-species blocks had partial union coverage (65%). Masking depends
on rank, which also determines abundance in inverse-rank profiles. These
are joint scenarios. None identifies the independent effects of domain,
identity, masking or richness.

Slurm 24816, 48 fits, 25.32 million regenerated pairs. All 12 profiles
exceeded the guard of 300 distinct nonzero labels (range 330–632). No
automatic recommendation was made. The following are forced inputs.
Seconds are mean simulation, reannotation and model fit through prediction,
excluding staging, original calls, allocation and feature reporting. Peak
Slurm batch RSS was 7.88 GiB. Rare support is the proportion of source
labels in the lowest rank fifth with positive regenerated counts.

| Cap | Pairs | Exact % | L1 | Rare % | Seconds | Profiles within margins |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1M | 83.95 | 0.31611 | 72.26 | 115.54 | 8/12 |
| 200 | 100k | 88.94 | 0.21782 | 88.33 | 29.54 | 11/12 |
| 300 | 10k | 87.89 | 0.23712 | 88.33 | 26.25 | 5/12 |
| 300 | 1M | 89.33 | 0.21120 | 88.33 | 151.98 | Reference |

Against 300/1M, 300/10k lost 1.440 points and added 0.02592 to L1.
Reject this reduction for general use. The earlier 200/100k comparator
lost 0.390 points (paired 95% block interval 0.255 to 0.5775), with L1
up 0.006625 (0.00374 to 0.01068) and rare allocation unchanged. It passed
the mean limits. The uniform 140-species bacterial profile lost 1.055
points and added 0.0209 to L1. Relative to the software control 100/1M,
200/100k gained 4.99 points on average. Its advantage depends on the
community. Preserve this comparator for further testing, with explicit
input outside the modeled range. No automatic choice is validated here.

Post hoc, compare both fixed priority orders on identical evaluation
fragments (baselines07.py, Slurm 25017). The two indexes scored 65.62%
and 70.14%. The first nonzero label scored 86.00% in either order to
two decimal places. At 300/1M, RFC2 exceeded both orders in all profiles,
by a mean 3.33 points against A first. This finding applies to these
two index masks. It does not measure a gain over Metax.

Slurm 24860 ran another 60 fits at 40k, sharing a pool across caps within
profile. In 100-species blocks all 65 available parents were retained
at cap 100. Increasing it to 300 admitted 200 more non-source labels
and no more parents. In 140-species blocks, mean retained parents grew
from 99.75 at 100 to 139.50 at 200. No universal cap-to-richness ratio
emerged. Check labels07.py for the paired status of each label. A label
without positive allocation at any larger tested cap is recorded separately
from a missing parent and a present but uncalled parent. In development
at 100 sources and cap 100, 17.50 were absent, 0.04 uncalled and 24.88
restored by a larger cap. Slurm 24933 checked CAT occupancy conditional
on allocation. The hypergeometric probability of at least one row in
a shuffled 2k prefix predicted 79.67% rare representation vs 79.14%
observed. The subsequent training split retained 77.07%.

Slurm 24927 and 24944 checked pairing, margins, allocations, fragment
totals and source status. The manuscript bundle contains development.zip,
evidence.zip, both label tables, representation.csv, baselines.csv and
paired.csv with 10,000 paired block resamples. Treat the six blocks as
descriptive evidence under a shared catalog. A new deployment or external
comparison needs a fresh test. The 240 future source roles remain unused
as evaluation communities.
