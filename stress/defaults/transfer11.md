# Prospective transfer check for the exploratory calibration

Thirty-two previously released community groups motivated the analysis.
Test the calibration separately on twelve unused source groups. Use seed
301226 to permute the 197 background species of the first catalog after
sorting accessions. Take the first 180 as twelve consecutive groups of 15.
Use one 2,000-pair sample per group, six shared indexes, no host, substitution
targets 0.955 and 0.980 and uniform or inverse rank abundance. Repeat the
four combinations three times. No sample supplies labels for another sample.
These small simulated groups have complete species coverage.

For each sample, use the initial species calls on all six programs to allocate
a community with the same concat_weighted procedure. Use four equal budgets
of 6,000 pairs on the chosen species at template identities 1, .99, .97 and
.94 with matched source counts and fragment positions. The 1.00 case is
an unmodified regeneration control. All evaluation templates differ from
their reference. No evaluation species list, distance label, simulation
setting or class label enters selection or fitting.

Primary selector: find the regenerated stratum with smallest mean absolute
difference in the six observed species assignment fractions. Estimate
sensitivity for each program as its observed species assignment fraction
times its estimated conditional precision in that stratum, smoothed with
half a success and half a failure. Resolve ties by bytewise name. Compare
with ranking by accuracy on the unmodified regeneration, selecting the
development winner Kraken 2, and choosing by observed resolution alone.
Report top-one matches with and without ties, average regret vs the best
single and regret by profile. Report additional exploratory scores without
adapting this primary rule or selecting on the new labels.

Use the same RFC2 settings across the four regeneration arms. Compare
unmodified, matched and mixed training. Fit isotonic confidence on positions
withheld from all four training strata, and apply the original two-thirds
threshold. Evaluate F1 of species presence and R squared on genome-equivalent
fractions (classified pairs / genome length, then normalized), error counts,
abstention, Brier score and calibration. Keep a separate heuristic removing
species with fewer than two predicted fragments. Preserve the native
Metax estimates separately. Lock the choices, output hashes and calibration
code before scoring. Paired intervals are descriptive. No revised primary
test or universal recommendation from these twelve samples.
