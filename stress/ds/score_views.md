# Cost of the default score view

One saved read-quality table, two rows, one metric. The old visualization
step wrote both a PNG and an HTML bar chart. The current automatic setting
wrote one Altair page. Asking for both HTML styles produced two different
pages even with a repeated style name. Adding the static PNG accounted for
most of the additional cost on this small fixture.

| Export | Files | Wall time (s) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: |
| `bdb4009` original PNG + HTML | 2 | 4.136 | 232.9 |
| `b3702f3` automatic (Altair here) | 1 | 1.512 | 114.3 |
| `b3702f3` Altair, OPAL-style, Altair | 2 | 1.669 | 114.5 |
| `b3702f3` Altair, OPAL-style, cnsplots | 3 | 4.640 | 238.0 |

Medians of three fresh processes per case on Linux x86-64, Python 3.13.18,
pandas 2.3.3, NumPy 2.4.6, Altair 6.4.0, matplotlib 3.11.2, cnsplots 0.8.0.
Time includes renderer imports, loading the CSV and writing the pages;
RSS is the process high-water mark. The old case calls the two original
exporters in order, not a reconstruction of today's default. The renderers
and chart layouts also changed between revisions. The last three cases
isolate style selection on the same revision. Startup dominates this small
example; these are not pipeline, numerical scoring or browser timings.

## Reproduce from the repository root

Use the SAMOVAR environment with all three styles available. The read-only
input below is the `quality_scores.csv` from the saved score example. The
script uses temporary output directories, checks the exact set of nonempty
files and verifies that the scores did not change. Each line is
`case,file_count,wall_seconds,peak_MiB`.

```bash
set -eo pipefail
work=$(mktemp -d)
for rev in bdb4009 b3702f3; do
    mkdir "$work/$rev"
    git archive "$rev" src/samovar pyproject.toml | tar -xf - -C "$work/$rev"
done
cat > "$work/quality_scores.csv" <<'CSV'
schema,annotator,sample,truth_source,accuracy
read-quality-v2,example,01,fixture,0.75
read-quality-v2,example,1,fixture,0
CSV
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for round in 1 2 3; do
    for mode in legacy default double all; do
        rev=b3702f3
        if [ "$mode" = legacy ]; then rev=bdb4009; fi
        PYTHONPATH="$work/$rev/src" python stress/ds/score_views.py "$mode" "$work/quality_scores.csv"
    done
done
```
