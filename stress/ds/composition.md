# Fragment composition analysis
Locked before feature computation, after inspecting error counts. Analyses are
exploratory. Use only original initial paired observations, species-level correct
calls versus all other outcomes including no-call. No abundance/profile endpoint.
Panels A and B have Kraken 2 and Kaiju predictions. Use A for exploration, B as
holdout. Also analyze the archived four-sample mixed host run with Kraken 2.
Samples 1+3 for exploration, 2+4 for validation. Never pool panels as replicates.
Remove exact paired duplicates (including swapped mates and simultaneous reverse
complements), prioritizing exploration over validation. No access to truth when
computing sequence covariates. Pin nodes.dmp and verify truth IDs from read IDs.
Within each caller/panel condition on sample, truth species and any ambiguous
bases. Report both the naive failure minus success contrast and the weighted
within-stratum difference with weights n_fail*n_pass/n. Exclude invariant strata
from conditional tests. Each mate separately contributes ACGT bases and
overlapping adjacent pairs. No k-mer spans a mate boundary or ambiguous base.
Measure GC, total variation from equiprobable dinucleotides, and all 16 observed
pair frequencies. Run two-sided within-stratum permutation tests (9999 draws,
seed 42) with Holm family correction across 18 covariates within each comparison.
Replication requires same direction and adjusted p <= 0.05 in both splits.
Report host and microbial evidence separately, including unidentifiable contrasts.
This is a fixed simulation diagnostic under conditional exchangeability. Shared
genomes, simulator settings, overlapping loci and index coverage limit inference.
Amendment after run 14146 stopped before results. Exclude and count pairs with zero canonical adjacent pairs, for which TV is undefined, in the joint analysis.
Correction after 14147: give dinucleotides di_ prefixes to separate di_GC from overall GC fraction. Discard all 14147 contrasts. Add post hoc complete ACGT sensitivity analysis.

Run `python stress/ds/composition.py NEW_RESULTS` from the checkout with the
archived inputs specified in the script. It writes the input fingerprints,
stratum denominators and contrasts. The paired A/B microbial validation
panel had no within-stratum variation in outcome under either caller.
Conditional GC differences for simulated host fragments changed sign
(-2.00 and +3.05 percentage points). These data do not establish the
proposed low-GC effect.

## Dinucleotide results

Read the TV and di_* rows of contrasts.csv. The within-stratum difference in
total variation was +0.1350 and +0.1305 for the simulated host (Kraken 2).
Both conditional Holm values were 0.0018. AA, AC, AG, AT, CA, CT, GC, GT, TG
and TT replicated in direction at adjusted p <= 0.05. These directions
describe the same simulated genome, with 16 and 19 failures respectively.
An independent microbial association remains unresolved.
