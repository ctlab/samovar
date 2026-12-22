---
name: samovar-exec
description: Check, execute or resume a known prepared SAMOVAR run, preserving checkpoints and verifying requested outputs rather than relying on exit status alone.
---

# Execute or resume SAMOVAR

Apply only to SAMOVAR run execution, checkup and resume. Read
[scientific integrity](references/rules/scientific-integrity-samovar.md) and
[code reuse](references/rules/code-usage.md).

A directory with `.log/repeats.json` is a package. `samovar exec` on that root runs each `out_XXXX` one after another with the same core and memory budget. A failed repeat does not stop the others. Resume leaves successful checkpoints and seeds alone. In incremental mode, a missing combined annotation table or one missing `*.ingested` sentinel drops every sentinel for that initial stage so annotation runs again for every sample before combine. `--redo` drops those sentinels too. `--redo` applies inside the selected run only. After the children finish, exec rewrites `summary/profiles_long.csv`, `summary/results_long.csv`, and `summary/statistics.csv` from saved profiles, scores and runtime. The statistics table is the mean, sample SD, and a 95% percentile bootstrap CI over whole repeat ids. A failed repeat adds no rows. `python -m samovar.repeats tables --root RUN` rebuilds those files without rerunning the children. `samovar multiqc` on the package root writes `summary/multiqc` from those tables and does not rebuild the child reports or change their checkpoints or `statistics.csv`. One successful repeat keeps the mean and leaves the SD and CI empty.

Require the run directory from the request or the preceding prepare result.
An unspecified directory is a clarification/error, never the current directory
by assumption. Inspect `samovar checkup --help` and `samovar exec --help` and
the run's configuration, prepared script and `.log/checkpoints/`.

Run `samovar checkup --output_dir RUN` for the intended start/end window before
exec. Inspect the report, not just its exit code. Missing input or a broken tree
must be explained before execution. If the directory contains only generation
configuration, report that state; do not pretend it is a prepared full analysis.

Use the public `samovar exec --output_dir RUN`, adding start/end options only
when requested and supported by the installed help. Default execution resumes
checkpoints. For a paused run, check which stages have completed and which inputs
the next stage needs. Do not delete checkpoints, rewrite provenance, silently
change endpoints or add `--redo` to recover from an error. A redo or changed
analysis needs user authorization; use documented branch facilities when suitable.

Capture the exit status, logs, stage reports and actual requested artifacts.
Verify expected samples/annotators, nonempty outputs where required and any
known-truth/ML/report endpoints. Distinguish a deliberate early endpoint from a
complete analysis and expected empty biology from a failed tool. Report partial
regeneration or missing annotators explicitly even if the command returned zero.

On resume, verify completed stage outputs were reused and requested later stages
were produced. The first `sort_reads` stage can legitimately change FASTQ byte
order/mtime; distinguish that from rerunning a completed generation/annotation.
Check record identities/counts and completed annotation artifacts, and compare
hashes/mtimes on a repeated already-complete run. Return actual paths, coverage, warnings and
unavailable checks, with commands and decisions recorded in the run audit.

For a changed analysis, use `samovar branch --start-point STEP SOURCE DEST`
and prepare the branch. Use its copied input configuration and manifest;
do not reconnect it to the source's FASTQ or evaluation truth. Model/config
lineage changes invalidate reprofiling and its report, not completed read
simulation. A normal `samovar apply` must use new-sample membership; routed
apply requires `reads_manifest.tsv` in the new input directory. Grouped models
without an explicit new-sample assignment are unsupported, not a successful
prediction. Merging invalidates fitted models and resampled training tables;
incompatible fitted feature/reference identities must be resolved explicitly.

For portable reproduction, full `samovar export` bundles include staged inputs,
truth, typed profiles and saved models. `samovar reproduce` keeps those inputs
inside the new run so removing temporary archive extraction cannot break links.
Slim exports still depend on their recorded inputs; report missing files
rather than inventing replacements. Databases and genome libraries retain
their existing install/catalog mechanism.
