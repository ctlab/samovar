# Series 12. Encoding audit and a blocked transfer experiment

The encoding audit reuses the 32 and 12 released samples separately. Use the
original mixture fit indices, 80 trees, seeds 42, 43 and 44 and input permutations
42, 43 and 44 plus the unchanged input. Keep the output classes unchanged.
Compare numerical taxon features with per-program indicator columns in order
of first training occurrence. Unseen categories give zero indicators. Assert
that the latter design is identical after each bijection. Cross the two factors,
hold validation rows fixed, and reproduce the archived seed-42 decisions first.
Report changed decisions, wrong calls, unresolved calls, presence F1,
predictive R squared, calibration and resource costs. The independent units
are samples, not seeds or renamed copies.

For the transfer check use 12 disjoint blocks of 80 species each, with 40
additional replacements per block. The shared library of 1,997 species is
fixed across the six programs. Reuse covered species from the earlier study
with new groupings, templates, weights and draws. Replacements must be absent
from the catalog and have distinct sequence hashes. Use nested 100%, 75%
and 50% species coverage, retaining the counts of each replaced slot. Hold
one random allocation of 6,000 pairs fixed within a block. Six blocks use
a moderate and six a pronounced abundance gradient. Cross each composition
with substitution targets .93, .97 and .99. Record identity over all
unambiguous sites of the known homologous alignment against the template
source. This is not a nearest-index ANI for missing references.

Pick the leader by the Series 11 rule, observed species resolution times
smoothed precision at the closest of four simulated conditions (1, .99,
.97, .94). Compare with resolution alone, the fixed development leader,
unmodified ranking and matched accuracy. Report exact and tie-inclusive
agreement, mean and worst percentage-point loss against the best single.
Report ordered predictions and uncertainty in the estimated lead.

Use the same observed concat_weighted allocation at every regeneration
condition. Allocate 4,000 pairs per condition with the same positions and
hold out every fifth position across conditions. Compare matched vs
unmodified RFC2 at equal budget, a four-way mixture, voting, and the
order-independent feature representation. Use seed 42. Apply the standard
two-thirds confidence rule. The primary profile contrasts are matched minus
unmodified and matched minus vote. Report both presence F1 and predictive
R squared on normalized assigned pairs per genome length. Include missing
species in truth, and compare with a common support sensitivity analysis.
Never impute an undefined quantitative profile. Compare observed to
regenerated resolution, and show results by actual library membership.

Use the same 12 blocks at every condition. Average differences within
block first. Bootstrap whole blocks within the two abundance strata for
descriptive pointwise intervals (10,000 resamples). No superiority claim.
The query truth and source manifests are sealed before annotation, and
all blind decisions and input hashes frozen before joining the labels.
The new draws do not constitute independent external biological validation.
No change to the package defaults.
