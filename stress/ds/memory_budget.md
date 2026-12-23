# Prediction memory budget (#658)

**Provisional recommendation.** Keep the 85% default pending a workflow-level
comparison. These runs set explicit budgets. They cannot establish the optimal
fraction of available memory or validate automatic sizing under changing load.

Preserve all reads, model choices and scores when memory is tight. For a wide probability
matrix and little headroom, try `SAMOVAR_PREDICT_CHUNK=2048` and measure RSS on
the target allocation. This is a starting point, not a new global threshold:
for 32 classes the cap reduced peak RSS by only 18 MiB and cost about 6% in
prediction time on `bc1101b`. For 256 classes the same cap reduced
peak RSS from 417.5 to 217.0 MiB at the same budget.

`SAMOVAR_MEM_MB` sizes work, **not** a hard limit on process RSS. On `bc1101b`
the effective budget is also capped by Slurm and cgroups when available.
`memory.proba_chunk_rows` targets one quarter of that budget (at least 8 MiB)
for the probability and feature block, estimated at eight bytes per element.
The interpreter, model, input copies and forest workers also take memory.
The 358 MiB case reached 379.2 MiB: simply reducing the fraction is not a
reliable way to fit a job. Keep a single allocation across sequential repeats;
this test measures one prediction process, not training, scheduling, external
tools, total workflow memory or model quality.

## Reproduce on Linux

Use the SAMOVAR Python environment from the repository root. The command
creates an isolated copy of the historical package, not a branch switch.

```bash
set -eo pipefail
out=$(mktemp -d)
git archive dc68418 src/samovar pyproject.toml | tar -xf - -C "$out"
PYTHONPATH="$out/src" python stress/ds/memory_budget.py > "$out/dc68418.csv"
PYTHONPATH="$PWD/src" python stress/ds/memory_budget.py > "$out/current.csv"
python stress/ds/memory_budget.py --compare "$out/dc68418.csv" "$out/current.csv"
```

The comparison requires three rounds per class count and budget in each CSV.
It exits with an error on missing or extra runs or a different prediction digest.
Peak RSS and timing can vary between runs and are excluded from this check.
Use the same Python environment for both revisions.

The 85% and 70% cases use explicit budgets of 435 and 358 MiB, respectively,
relative to a fixed 512 MiB reference, not percentages of the benchmark host.
The full case uses 1024 MiB to avoid splitting. The last case adds a 2,048-row
cap at 435 MiB. The script checks the effective budget and the actual batch
sizes. Use a host with at least 1 GiB available to the job.

Each process fits a five-tree, depth-six, single-worker random forest on a
seeded synthetic fixture and predicts 65,536 rows across four sample labels.
The timer covers `predict_taxid` only. RSS is the process high-water mark to
the end of prediction, including imports and training. Three rounds per case,
medians below. Inputs, nonzero row index, output schema, prediction labels and
confidence were identical for all variants of each fixture, including across
both revisions (one output digest per class count). The separate threaded
regression test permits `1e-14` absolute roundoff for confidence only.

Measured on Linux, Ryzen 5 7530U, Python 3.12.3, NumPy 2.5.5, pandas 2.3.3,
scikit-learn 1.10.0. The measurements predate the 0.17 merge. To reproduce the second revision,
use the same `git archive` procedure with `bc1101b` instead of `dc68418`.
Times on a shared machine are indicative, not a throughput guarantee.

| Classes | Budget | Batches × max rows* | dc68418 MiB / s | bc1101b MiB / s |
| ---: | --- | ---: | ---: | ---: |
| 32 | full | 1 × 65,536 | 232.7 / 0.405 | 233.4 / 0.410 |
| 32 | 85% | 1 × 65,536 | 232.5 / 0.415 | 233.4 / 0.411 |
| 32 | 70% | 1 × 65,536 | 232.4 / 0.415 | 233.2 / 0.407 |
| 32 | 85% + cap | 32 × 2,048 | 214.9 / 0.465 | 215.5 / 0.435 |
| 256 | full | 1 × 65,536 | 457.9 / 1.774 | 458.6 / 1.783 |
| 256 | 85% | 2 × 55,080 | 416.6 / 1.569 | 417.5 / 1.620 |
| 256 | 70% | 2 × 45,390 | 378.8 / 1.736 | 379.2 / 1.820 |
| 256 | 85% + cap | 32 × 2,048 | 216.4 / 0.641 | 217.0 / 0.814 |

\* The last batch can be shorter. No rows were discarded.
