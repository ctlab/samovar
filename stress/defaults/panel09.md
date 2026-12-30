# Series 09 · Held-out combinations and choices

We locked the [design](design09.md) and selected singles before releasing
the labels of source groups 6–9. Each group supplied two profiles of
2,000 pairs each. The 16,000 pairs are identical across panels. No
claim of superiority is possible under the original four-group design.

| Panel | Fixed single | Priority | Vote | Lineage | RFC2 |
|---|---:|---:|---:|---:|---:|
| Shared, five | 15,747 | 15,805 | 15,817 | 15,847 | 13,770 |
| Native, five | 10,550 | 12,203 | 10,845 | 11,221 | 11,478 |
| Shared, six | 15,747 | 15,840 | 15,840 | 15,658 | 13,653 |

On the native panel, SAMOVAR gained 5.80 percentage points over the fixed
BLASTN configuration, 4.26 points over the retrospective leading single
Kaiju and 3.96 points over voting. Priority recovered 725 more pairs than
RFC2 but made 2,458 more errors. On shared references, Kraken 2 led the
singles and RFC2 trailed it by 12.36 and 13.09 points. With six inputs,
2,325 of the 2,336 unassigned RFC2 pairs were below the confidence cutoff.

## Transferring a ranking

[Regenerated choices and outcomes](panel09/ranks.csv) matched the profile
winner in 2/8, 4/8 and 2/8 cases in table order. Global selection picked
Bowtie 2 on both shared panels and Metax on the native panel, losing 12.11
and 22.94 points relative to their retrospective winners. The paired index
comparison used four threads with memory mapping. Both Kraken 2 indexes
processed identical native training pairs. The shared index ranked first
on all eight profiles by both generated and withheld labels. It contained
all 240 sources. The pracken_2025oct index listed 184. Over 16,000 test
pairs, shared and native recovered 15,747 and 9,190 correct, made 19 and
2,573 wrong calls, returned 89 and 1,176 vague calls and left 145 and
3,061 unassigned.

Five observed species-by-profile combinations had no native training
support, and none had 1–4 examples in any full panel. After evaluation,
[sparse09.py](sparse09.py) drew 1,000 pairs per existing training set
(Slurm 27086). The corresponding weak counts were 66, 79 and 65 out
of 480 in table order. No primary ranking was changed.

## Evidence

* Slurm 25665 produced 7,653,503 proteins from 3,519 contigs belonging
  to 1,997 species. The first 1,778 contigs matched the smaller collection
  byte for byte in its manifest. Each assembly was processed separately.
  After the smaller standalone run reached its time limit, job 26181
  verified the source hashes and extracted 4,211,121 proteins for the
  1,037-species index. The larger background never supplied extra calls
  to the smaller index. The [matched index audit](panel10/reference-audit.csv)
  verifies the nucleotide builds. The [hash record](panel10/indexes.json)
  includes the protein index.
* Native KrakenUniq required internal assembly resolution. Job 26586
  checked 218 parent relationships against the original sequence mapping,
  then resolved 31 training calls across 16 assembly IDs. The other
  native outputs were retained. No evaluation labels entered this repair.
* Fits 25682–25684 retained their splits and reprofiled output. Freeze
  26187 preceded scoring 26188. [Per-profile scores](panel09/scores.csv),
  [paired contrasts](panel09/contrasts.csv), [block differences](panel09/blocks.csv)
  and [release hashes](panel09/released.json) accompany this note.
  The portable manuscript data include the predictions, split IDs, raw
  call digests, profile distances, shared resampling draws and support.
  The independent majority study follows [Series 10](design10.md).
