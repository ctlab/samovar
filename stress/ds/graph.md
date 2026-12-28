# Graph degree and original assignment difficulty

Protocol recorded before computing graph contrasts. Use the same frozen original
panels, exact duplicate exclusions, truth checks, rank, taxonomy and conditional
permutation analysis as composition.md. Build an uncompressed directed graph from
all original discovery fragments in panel A or the odd mixed samples, respectively.
Each observed (k+1)-mer contributes a directed edge between the two adjacent k-mers.
Include reverse complements, respect read boundaries and break at ambiguous bases.
No caller information or truth enters the graph. Use k=21 as the primary diagnostic,
15 and 31 as sensitivity checks. Nodes have at most four distinct incoming and four
distinct outgoing edges. For each pair measure the maximum total degree of its
observed nodes. Also report the mean across covered k-mer occurrences. A pair
without any covered nodes has no score. Always report excluded counts.
Discovery fragments contribute to their own graph, so their results are descriptive.
Freeze that graph before scoring B or even samples. Never use validation fragments
to add a node or edge. For each caller, split and population, test failure minus
success differences among covered pairs, conditioning on sample, species and any
ambiguous base. Report two-sided permutation p with Holm correction across the
two summaries at each k. Require a positive replicated maximum-degree contrast
at k=21 under both microbial callers for a robust positive conclusion. Shared
reference genomes and loci preclude claims of biological generalization.

## Reproduction and limits

Run `python stress/ds/graph.py NEW_RESULTS` from the checkout with the same
inputs as composition.py. Compare coverage.csv and contrasts.csv together.
At k=21, panel B had 8,424 covered pairs out of 11,997. These included
2,164 of 4,000 Kraken 2 failures and all 3,997 Kaiju failures. Maximum
degree depends on how many nodes match. In B there was no variation in
outcome within the covered sample and species strata. The microbial effect
is unidentified. The conditional maximum-degree contrast for simulated host
fragments changed sign (+0.299 to -0.502). No general predictor was established.
