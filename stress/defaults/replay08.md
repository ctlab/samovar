# Replaying the two development panels

Use the branch snapshot 7d25829 and the Series 07 catalog, taxdump and
masked indexes. The original Slurm output directory under the experimental
checkout is `tests_outs/panel08`. Keep that directory immutable. For a
replay set `w` to the Series 07 work directory, `u` to a new directory and
`db` to the release root. Export these three variables. Run from the
checkout with the configured SAMOVAR Python environment, the checkout's
src on PYTHONPATH and one numerical library thread. Use a Slurm allocation
for each step. The scripts use the sibling checkout's genomes/taxdump.
Do not modify shared databases.

1. Run independent_validation_check.py under stress/ds. Run inputs08.py
   with the Series 07 and new output directories as arguments. The script
   checks joint calls and truth in all twelve profiles before taking the
   fixed permutation. Retain the dev-truth table outside the input folder.
2. Run references08.py with those same arguments, the absolute taxdump
   directory and action write. Repeat for actions metax, kraken2,
   krakenuniq, blastn and bowtie2. Include Jellyfish v1 for KrakenUniq
   and bowtie2-build on PATH. Require full membership before comparison.
3. Run overlap08.py. Run hash08.py with the candidate IDs from design08.md
   except native-kraken2. Run singles08.py for each of those same IDs.
   Use stage08.py for native-kraken2 to hash, stage to local scratch
   and classify using memory mapping. This job needs over 550 GB free
   scratch. Each Metax profile runs separately. The other tools process
   one batch with distinct sample keys. Keep native profiles and SAM files.
4. Run audit08.py with bowtie2-inspect available. Run lock08.py design
   before any development ranking. Run score08.py on all ten IDs, then
   lock08.py select and bundle08.py. Both locks use exclusive creation.
   Timing, timestamps and execution paths vary on replay. Compare
   assignments and counts before comparing run metadata.
5. The manuscript archive contains the per-profile status ledger, job
   accounting, software and index manifests, calls normalized to fragments,
   original Metax profiles and classified calls, input pairs and checks.
   Each accepted job has a subdirectory named by configuration. Raw
   program outputs, execution commands and Slurm logs remain on CTLab.
   Use the job number in status.csv to look up the batch step in
   accounting.tsv. A batch time repeated on multiple rows counts once.

## Original jobs and rejected attempts

Input 25258, reference 25238, overlap 25289, membership 25434 and final
scoring 25369. Builders for Metax, Kraken 2, KrakenUniq, BLASTN and
Bowtie 2 were 25241, 25302, 25251, 25245 and 25260. The two locks and
the normalized output ledger use only the completed runs listed below.

| Configuration | Common job | Native job |
|---|---:|---:|
| Metax | 25275 | 25276 |
| Kraken 2 | 25303 | 25284 |
| Kaiju | unavailable | 25279 |
| KrakenUniq | 25341 | 25340 |
| BLASTN | 25272 | 25278 |
| Bowtie 2 | 25273 | unavailable |

25243 and 25244 failed during build setup. 25254 built an empty Kraken 2
index because this builder ignored the .fa suffix. Discard its hash 25280
and run 25271. Use the same hard-linked source with the .fna suffix.
KrakenUniq 25277 and 25301 lacked calls after a thread-count error and a
missing OpenMP runtime. 25274 and 25312 were stopped during slow remote
random access. The accepted runs use a single thread, the environment's
OpenMP library and preloading. These technical retries preceded scoring.
25242, 25259 and 25263 were superseded while queued. No failed run
contributes a score.

## Library lengths

Run the six cli07.sh cases 0 through 5 as a Slurm array. Save SHA-256
checks for FASTQs, manifest and plan under run/checks before repeating
exec. Run lengths08.py with the work directory and array ID. The original
array was 25249 with verification 25285 and final mandatory tests 25299.

### Requested and observed read lengths

In a regeneration template, use a positive integer for `read_length`.
The ISS and CAMISIM ART simulator profiles take precedence over a requested
length. A mismatch produces a warning. SAMOVAR does not trim or pad reads
to satisfy this setting.

For template-based regeneration, inspect each library in
`regenerated/.regeneration.json`. The `requested_read_length` value
records the request. The `read_length_counts` object gives the number of
reads at each observed length in bases before QC. Its keys are `R1`
and `R2` for paired reads or `SE` for single reads. An empty histogram
means no reads for that end. Use `realized_fragments` to count pairs
once. Existing plans without histograms retain their original meaning.
Resuming a completed stage reuses its plan and FASTQs.
