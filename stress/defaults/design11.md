# Follow-up of the released 32-community panel

This is an exploratory reanalysis. The original data and majority decision
remain fixed. The 12 development profiles use disjoint species. No profile
can be counted as an extra replicate when its rule or index changes.

1. Audit raw pair IDs, mapped SAM pairs, direct assignments and filtered
   profiles. Reuse the identical SAM under the installed Metax Illumina
   settings and change only minimum identity to 0.95 and 0.90. Verify the
   default reproduces the original. Audit BLASTN pairing, ambiguous top
   scores and sensitivity to requiring independent support from both mates.
2. Keep the Series 10 indexes and all 32 communities. Drop Metax before
   pooling. Regenerate 100,000 pairs per sample with the same seeds, cap,
   split procedure and classifier. The realized stratified split may change
   with the training labels. Preserve paired test IDs. Exclude Metax from
   training, priority, voting and conflicts. Keep original six-call outputs.
3. At each rank collapse the initial nonzero answers to that rank. A conflict
   requires two distinct resolved labels. Use RFC2 on conflicts and the
   original abstaining vote elsewhere. Also report the explicitly rank-based
   policy (none returns zero, one or unanimous returns that label, conflict
   uses RFC2). Compare all rules with the vote on the same fragments.
4. Evaluate taxon presence and genome equivalents separately. For each
   profile normalize the vector of assigned pair counts divided by reference
   length. Use realized fragment truth and separately the target design.
   Evaluate on the union of species. Use 1 - SSE/SST. No clipping negative
   values. An empty prediction or constant target has undefined R squared.
   Use native Metax column 6 separately and report any unassigned mass on
   the original fragment denominator. Report unfiltered species F1 and a
   separately identified low-support filter. No change to production defaults.
5. For tool selection, compare the released regeneration with calibration
   from the development profiles and with regenerated examples at multiple
   template distances. Restrict query features to observed calls, without
   source labels, designed identity, shape, seed or sample name. Evaluate
   top agreement, regret and sensitivity vs the development winner. Record
   the coverage, error tradeoff and cost. No new superiority claim.
