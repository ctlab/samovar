# Prospective extension of Series 08 · 29 December 2026

Use the [development lock](panel08/analysis-lock.json) and protocol v2.
Keep the original common and native five-input comparisons intact. Also
evaluate a new six-input common panel with proteins predicted by Prodigal
in metagenome mode from the same verified 1,037 species. Screen this
additional single on the original development profiles, then freeze the
six-input order before evaluating the four reserved blocks. The added
panel is descriptive. Any larger community study gets its own design and
release. Never count the same communities on two indexes as extra blocks.

## Evaluation units

One pair is one observation. For blocks 6 through 9 take 2,000 pairs each
for shapes 0 and 1 following inputs08.py. Use 94% or 99% template identity
per source manifest, the Series 07 error model and seed rule. No host,
trimming, QC, confidence or export correction. Use the same keys for all
methods. No new development labels come from the reserved profiles.
Disclose their outcomes only after recording hashes of all predictions,
rankings and exclusions. Do not select or exclude methods by their score.
An absent output fails validation. An explicit no-hit has taxid zero.

## Choices

Use the published single and vote from Series 08 in each original panel.
Order singles by decreasing exact species sensitivity on development with
bytewise ID for ties. Priority takes the first nonzero label. For lineage
use the most specific reported label if all nonzero labels are on one
ancestral path. Otherwise abstain. No classified calls means zero for all
three rules. Vote uses resolve_consensus with strategy abstain on the
original taxids after merge resolution. Do not count diagnostic confidence
or the historical order-sensitive vote. The strongest simple rule among
priority, vote and lineage on evaluation is a retrospective comparator.

Use each sample alone for regeneration. Project calls to species, report
and exclude predictions without a source in the complete local catalog
from simulation only. This lookup uses the full reference set, never the
list of species used to create the evaluation sample. Use concat_weighted
with cap 200, depth 100,000, no rescaling. Use the unmodified processed
references as in Series 07 and the same read-error mechanism. Shuffle
regenerated rows with seed 42. Train RFC2 with the locked settings and
record its 80/20 split. Use identical input columns for the simple rules
and the model. The two five-input arms and the six-input arm each receive
their own regeneration. Retain the package reprofiled output.

For #1329 order singles by regenerated correct species fraction on all
generated pairs. Both the individual and global choices use exact count
comparisons with bytewise ID ties. Global means weight both shapes equally
within each equally weighted block. Compare with the fixed development
single and the retrospective winner. Report top agreement, Kendall tau-b
on unbroken scores, sensitivity regret, missing source labels and weak
support (1–4 generated pairs). For #1330 compare the two Kraken 2 indexes,
using identical input pairs for both and the same tool parameters, four
threads and memory mapping. Use the native panel's regenerated pairs for
both indexes. The fixed baseline is the better of these two Kraken 2
configurations on development. Distinguish no call, vague, incorrect and
correct assignments.

Compute both primary differences per panel on matched pairs with equal
block weights. Archive 10,000 shared block bootstrap draws with PCG64(42)
and use the v2 arithmetic and multiplicity rule. The four blocks cannot
support a confirmatory claim. Neither a new index nor a bootstrap draw is
an independent source block.
