# Cache reuse and release identity (#662)

**Recommendation:** retain shared storage and reuse by default. Keep existing
run directories readable. For a reproducible comparison, select an explicit
release in an immutable catalog, record the actual selected files and their
content digests, and check them again before attributing results to that
release. Do not equate an available path, a version label or a format check
with a match. If an input is missing, damaged or changed, report which file
and do not silently substitute another release for that comparison.

This is a measurement, not a change to `prepare`, the installer, an existing
run or the export corrector. It does not choose an NCBI release. An unpack
date (the fallback when `taxdump.version` and `VERSION` are absent) is not
an immutable release identifier. The tests below use explicit labels.

## What the two offline experiments measured

`cache_identity.py` runs the actual library functions in an empty temporary
installation. Each CSV row reports a lookup or a read of an existing view,
not a new experiment on biological data. `match` means byte-identical to the
original, `changed` means a different fixture, `invalid` means the deliberately
broken payload was reachable, and `missing` means no file was returned or the
view was dangling. The case distinguishes rejection of damaged data from a
missing input. SHA-256 covers the bytes on disk, including gzip headers.

### 1. Taxdump selection

Both revisions gave the same results. `usable_taxdump_dir` was called with
and without `version='2024-01-01'` against two local catalog entries. We
compare the selected `nodes.dmp`, the only data file in this fixture.

| State, in order | Default | Explicit version |
| --- | --- | --- |
| Primary 2024-01-01 | match | match |
| Switch primary to 2025-01-01 | changed | match |
| Remove the original nodes file | changed | missing |
| Put different bytes under the original label | changed | changed |

Pinning prevented the primary switch from changing the selection and made
absence observable. It did **not** prevent a same-label replacement. A full
run needs the identity of every file it consumes, not just `nodes.dmp`.
The script measures local resolution only, not download or conversion.

### 2. Shared file versus the already staged run view

Reuse was enabled by default on both revisions. With two tiny synthetic files
in the processed cache, `seed_run_genomes` imported **zero** implicitly.
`stage_into_dir` placed just the one explicitly selected file. We rechecked
`find_library_genome` and read that same view after each operation without
restaging it. No archives or existing run files are used as input.

| State | dc68418 lookup | dc68418 view (hard link) | b3702f3 lookup | b3702f3 view (symlink) |
| --- | --- | --- | --- | --- |
| Warm | match | match | match | match |
| Remove source | missing | match | missing | missing |
| Install invalid bytes | invalid | match | missing | invalid |
| Install valid replacement | changed | match | changed | changed |

The current lookup warns and rejects the corrupt file. Reading a symlink
directly is not a validated lookup. The historical hard link kept its inode
because these operations **replace** directory entries; it would not protect
against writes in place. These observations support immutable shared objects,
not bulk import or a claim that one link type always preserves content.

## Reproduce

From the repository root in the SAMOVAR environment, with local Git history:

```bash
set -eo pipefail
work=$(mktemp -d)
for rev in dc68418 b3702f3; do
    mkdir "$work/$rev"
    git archive "$rev" src/samovar pyproject.toml | tar -xf - -C "$work/$rev"
    for i in 1 2 3; do
        PYTHONPATH="$work/$rev/src" python stress/ds/cache_identity.py > "$work/$rev-$i.csv"
        cmp "$work/$rev-1.csv" "$work/$rev-$i.csv"
    done
done
diff -u "$work/dc68418-1.csv" "$work/b3702f3-1.csv" || test "$?" = 1
```

Linux x86-64, Python 3.13.18, one filesystem supporting both link types.
Three fresh processes per revision produced identical 16-row CSVs within
each revision. These are deterministic checks, not six independent samples.
File hashes can differ across gzip implementations. The script prints the
observed link type; do not assume hard links are available across mounts.
