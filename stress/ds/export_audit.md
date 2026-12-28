# Export correction and CAMI precision (#661)

**Recommendation:** leave the configured logistic default unchanged for
compatibility, not because it always wins. Preserve the identity export as a
comparator. Neither of these two controlled cases justifies changing the
scientific default. Use a fixed, content-checked catalog for comparisons.
An `@TaxonomyID:ncbi` header identifies a system, not a particular release.

## Two checks on the same held-out inputs

The numeric fixture has two arbitrary IDs in a private `audit-v1` taxonomy.
It is not a release of real NCBI records. `metadata.json` records the
exporter version, taxonomy, rank, units, basis, normalization and file hashes.
The scorer checks the metadata and the actual catalog bytes before reading
results. No external taxdump, existing run or evaluation truth is supplied to
the corrector. The synthetic expected counts are only used during `score`.

1. **Correction.** Use the public `run_export` dispatch with identity and
   default logistic settings. Calibration has 40 separate rows, 20 per ID,
   with five first-ID assignments moved to the other ID. Each held-out
   sample has 20 new rows with distinct keys and no truth column. Compare
   the saved CSVs to held-out targets with the same `profile-v2` scorer from
   `b3702f3` for every revision. The score is Bray–Curtis on species-level
   read fractions, all mass, lower is better. These are unit checks with
   known answers, not independent biological replication.
2. **Serialization.** Compare every species percentage in CAMI 0.10.0 to
   100 times the corresponding normalized abundance from that same export.
   Read the emitted values directly: an overfull profile cannot be loaded as
   valid percent data, and renormalizing it would conceal the defect. Allow
   half a unit in the sixth decimal place (plus floating-point tolerance).
   Sum only the selected rank. These two examples have no unclassified mass,
   so their species rows should sum to 100%; this is not a general rule for
   profiles with unknowns or higher-rank assignments.

| Sample | Observed → target | Identity distance | Logistic distance | Logistic CAMI sum before → after (%) | Largest error before → after (percentage points) |
| --- | --- | ---: | ---: | ---: | ---: |
| `exact` | 6:14 → 6:14 | 0 | 0.04061079 | 103.609324 → 100.000000 | 1.976946701 → 0.000000299 |
| `shift` | 9:11 → 12:8 | 0.15 | 0.10348653 | 100.688579 → 100.000000 | 2.184519106 → 0.000000106 |

`dc68418` (0.12.115) and `b3702f3` (0.17.34) gave the same before values.
The logistic correction moved the two distances in opposite directions.
Both original CAMI writers rounded the numerator to whole assignments
while retaining the fractional denominator. The corrected writer keeps
fractional weights through clade aggregation. Identity exports matched in
both cases before and after. Neither abundance CSV changed relative to
`b3702f3`. The separate regression case checks fractional unclassified mass
and contributions to ancestors. Kraken reports still use integer counts.

## Reproduce from the checkout containing the correction

Linux x86-64, Python 3.13.18, pandas 2.3.3, NumPy 2.4.6, scikit-learn 1.10.0.
Use a new output directory for each export. The historical packages are
loaded from local Git archives, not installed over the current checkout.

```bash
set -eo pipefail
work=$(mktemp -d)
for rev in dc68418 b3702f3; do
    mkdir "$work/$rev"
    git archive "$rev" src/samovar pyproject.toml | tar -xf - -C "$work/$rev"
done
for rev in dc68418 b3702f3 current; do
    src="$work/$rev/src"
    if [ "$rev" = current ]; then src="$PWD/src"; fi
    PYTHONPATH="$src" python stress/ds/export_audit.py export "$work/out-$rev"
    PYTHONPATH="$work/b3702f3/src" python stress/ds/export_audit.py score "$work/out-$rev" | tee "$work/$rev.csv"
done
for method in identity logistic; do
    cmp "$work/out-b3702f3/$method/abundance/dummy.csv" "$work/out-current/$method/abundance/dummy.csv"
done
```
