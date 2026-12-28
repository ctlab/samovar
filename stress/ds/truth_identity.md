# Regenerated label transfer audit (#654)

**Recommendation:** retain `parse-genome` for runs with verified actual-source
labels in every retained identifier. Use the existing explicit mapping when
those identifiers are opaque or cannot attest the actual source. A requested
ID is not evidence that the same ID was used. Do not recover missing truth
from a prediction, a requested abundance or the nearest numeric label.
These checks give no reason to switch the global default for existing runs.

## Identifier and mapping controls

`truth_identity.py` sends the same synthetic assignment rows to the real batch
combiner from `dc68418` and `b3702f3`. The fixed mapping represents four
pre-filter fragments, two mate keys per fragment. The input report contains
one row for each of the **three surviving fragments**. The fourth must not
appear. The check fails if keys are lost or duplicated. It measures the
transfer boundary *after* filtering, not the filter itself. It does not
assume that two independently submitted mate rows are already collapsed.

The fixture assigns arbitrary IDs. `requested:10|taxid:101` stands for an
approximate match where the requested parent and actual source differ. The
expected labels are 101, 102, 101; the caller always says 999. There are no
sequences, training labels derived from predictions, or live reference data.

Both builds produced the following counts (**correct / wrong / missing**).
Missing labels are not counted as incorrect assignments or successful scores.

| Input to the combiner | Header default | Explicit table |
| --- | ---: | ---: |
| Actual source in headers and table | 3 / 0 / 0 | 3 / 0 / 0 |
| A's header incorrectly carries the requested ID as `taxid` | 2 / 1 / 0 | 3 / 0 / 0 |
| B has an opaque key, mapping intact | 2 / 0 / 1 | 3 / 0 / 0 |
| A absent from mapping, actual header intact | 3 / 0 / 0 | 3 / 0 / 0 |
| B has neither mapping nor header label | 2 / 0 / 1 | 2 / 0 / 1 |

A matching table row wins. A miss can fall back to the header, so complete
combined output alone does not prove complete coverage by the external map.
Neither mode can infer a missing label. The second row is a negative control,
not an assertion that the current generator writes requested IDs as truth.
This comparison cannot estimate how frequently these cases occur in runs.

## Profile boundary

The separate profile check in `tests/test_profiles.py` exercises a **mixed**
`true` column with one positive label and one zero. Before the fix the zero
was counted as a reference category. Regenerated scoring now treats this
source as incomplete, as it already does for blank labels. It can use the
complete post-QC source instead, without mixing rows. When a read-level CAT
exists, every header must match exactly one retained fragment in its sample
and library, using the original read ID for pooled rows. Order is irrelevant.
A terminal mate suffix and a terminal FASTQ truth tag omitted by the caller
are supported. Duplicate, missing, extra or mismatched keys stop scoring.
The complete combined CAT takes precedence over leftover per-sample files
for regenerated profile predictions, truth and the fallback identity check.
Profile-only runs without a CAT still use the read source. If neither source is
complete, the report fails. This applies to truth, not predicted abstentions;
it does not change initial runs without labels or the combiner's file format.

## Reproduction

Run from the checkout root with Git history and a C++17 compiler. Measured on
Linux x86-64 with g++ 13.3.0. The comparison uses the compiled revisions,
not a binary picked from the install path.

```bash
set -e
work=$(mktemp -d)
for rev in dc68418 b3702f3; do
    git show "$rev:src/cpp/combine_annotations.cpp" > "$work/$rev.cpp"
    g++ -std=c++17 -O2 "$work/$rev.cpp" -o "$work/$rev"
    python stress/ds/truth_identity.py "$work/$rev" > "$work/$rev.csv"
done
cmp "$work/dc68418.csv" "$work/b3702f3.csv"
python -m pytest tests/test_profiles.py -k 'regenerated_partial_zero_truth or regenerated_profile_scoring_requires_realized_truth or requested_and_realized_regenerated_truth_remain_distinct'
```
