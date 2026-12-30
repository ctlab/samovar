# Series 10 · Do most communities gain more than one point?

**No evidence of a majority under the [fixed design](design10.md).**
RFC2 and the vote received the same six configurations. Kraken 2 led on
the 24,000 development pairs. All 32 independent communities were retained.
Each contributed 2,000 test pairs and one separately trained model.

| RFC2 minus | Wins above 1 pp | At 1 pp | Mean (pp) | Median | Worst | Losses of at least 5 pp | Holm p |
|---|---:|---:|---:|---:|---:|---:|---:|
| Kraken 2 | 6 | 1 | -9.14 | -7.30 | -25.30 | 16 | 1 |
| Vote | 2 | 2 | -9.84 | -7.90 | -26.65 | 16 | 1 |

Only dA3 and dB3 exceeded both margins. The ordinary binomial upper
tails are 0.999943463 and 0.999999992. The prespecified one-sided test
returns one at or below 16 wins. Both give the same Holm adjustment.
The mean and frequency endpoints address different questions. The
[paired summary](panel10/paired.csv) also gives descriptive 95% percentile
intervals for the mean, computed after scoring with 10,000 shared draws
within the four fixed strata. No inference used those intervals.

## What changed across communities?

RFC2 recovered 56,128 of 64,000 fragment pairs, compared with 61,975
for Kraken 2, 62,054 for BLASTN and 62,425 for voting. RFC2 made 45
wrong assignments versus 82 for the vote. The corresponding unassigned
totals were 7,827 and 658. Every large loss occurred at the 94% target.
At 99%, RFC2 recovered 31,814 of 32,000 pairs, versus 31,639 for the vote.
At 94%, the respective counts were 24,314 and 30,786. Different source
groups contributed to each identity stratum. Reference divergence and
community composition cannot be disentangled by this comparison alone.

## Reproduction and limits

The [six indexes](panel10/indexes.json) use a shared catalog of 1,997
species. A [membership audit](panel10/reference-audit.csv) covers the five
nucleotide indexes. The protein index covers the same species with
7,653,503 predicted proteins. The two measured mean template identities
were 0.939993 and 0.990001 on callable bases. All 960 source species were
present, so conclusions are conditional on complete reference coverage.

Slurm jobs 25690–25695 reannotated 3.2 million pairs, 25696 normalized
calls, 25697 fitted and applied the models, 26189 sealed the predictions
and 26190 evaluated them. Job 27088 independently checked the fragment
keys, label scores and losses. Job 27632 calculated the additional
descriptive intervals. Use [the deployment order](panel10/order.json),
[per-profile outcomes](panel10/scores.csv), [paired differences](panel10/blocks.csv),
[tests](panel10/contrasts.csv), [selection outcomes](panel10/ranks.csv),
[release hashes](panel10/released.json) and [job accounting](panel10/accounting.tsv).
No validation group entered model selection. No post-release tuning
was applied. These simulations do not establish external performance.
