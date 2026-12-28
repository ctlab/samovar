# CAT sensitivity protocol (fixed before the stress runs)

Measure a row budget on the original, not resampled, regenerated artifact. Refit on prefixes
of five nested permutations and retain all four samples in each initial panel. Each row is
one paired fragment. Run A is exploratory, B repeats the three-lineage setting. Input
and evaluation seeds differ but the genomes are shared. Do not select a global default.

Additional categorical stress test (a model diagnostic, not regenerated biological data).
Use a synthetic tree with distinct species leaves. Cross 6, 24 and 60 labels with
uniform and inverse-rank frequencies. Generate independent training (one table, 16384
rows) and evaluation (four samples of 1024 fragments) calls from two complementary but
fallible sources. 20% adjacent-label errors and 10% missing on the weaker source,
6% adjacent errors and 6% missing on the stronger one. Reverse which source is
strong on alternate labels. Compare fixed single sources, first nonzero and vote.
Use actual RFC2 (80 trees, seed 42, abstention enabled), no IDs or truth passed to
inference. Nested prefixes 128 through 16384 in powers of two. Count abstentions as
failures. Primary measure is fraction of species labels correct across all fragments.
Record coverage and per-sample F1 separately. Compare against paired full-budget fit.
Discovery seeds 101–104, validation seeds 201–204. Select the smallest prefix where
all discovery seeds at this and every larger budget lose at most one percentage point
versus the full fit, requiring two non-full prefixes including the candidate. Confirm
once at that same threshold across the validation tail. Report failed replication or
unobserved plateau without retuning. No inference to other communities or genomes.

## Reproduction and limits

Run from the checkout with configured Python. For each archived three-taxon
control use `python stress/ds/cat_budget.py RUN NEW_RESULTS NODES_DMP`.
Each of four initial samples has 3,000 paired fragments. The original
regenerated CAT contains 3,000 rows. For this panel the endpoint is mean
species F1 across the four samples. Missing F1 disqualifies a draw.

For the categorical stress test run the following commands.

```bash
for s in 101 102 103 104 201 202 203 204; do
    python stress/ds/stress_rows.py results --seed "$s"
done
python stress/ds/stress_rows.py results
```

32 rows was the smallest tested passing size for both internal controls
(25 fit rows). A simple Kraken 2 first rule reached 12,000/12,000 twice.
Only the six-label uniform stress case confirmed its 4,096-row candidate.
Full RFC2 sensitivity there was 75.68% versus 85.74% for priority. Both
24-label candidates failed validation and the remaining three cases
had no discovery candidate. These thresholds only measure losses against
the same model trained on the full finite table.
