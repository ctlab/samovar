# Pooling and reversible taxonomic binning

```bash
bash examples/pooling/pipeline.sh
```

Four simulated paired-end samples form two pools (`1,2` and `3,4`) for
Kraken2. Its read assignments are restored to the four biological samples
before CAT, abundance, scoring and reprofiling. Reads with the same original
name in different libraries stay distinct. CAT retains the original `read_id`
and `library_id`; `seq` is the unique scoped fragment key.

The script builds a small Kraken2 index from bundled genomes, generates reads,
then uses the ordinary prepare/exec and MultiQC commands. The configuration
selects pooling only for initial Kraken2. Assembly features run per biological
sample, and regenerated annotation uses the ordinary direct path. Pooling of
regenerated communities needs its own explicit manifest and routing selection.

MEGAHIT is real. As in the assembly example, downstream gene/bin/taxonomy and
mapping slots use baselines; this demonstrates integration and does not validate
MAG quality or biological taxonomy. Empty assemblies are allowed. Native
sample-level profiler results cannot be depooled.

Requirements: installed ISS, Snakemake, Kraken2 (including its builder),
MEGAHIT and MultiQC. Executables come from the SAMOVAR install config.
Outputs default to `examples_outdir/pooling`. To keep a validation run elsewhere:

```bash
SAMOVAR_OUTDIR="$PWD/tests_outs/pooling" SAMOVAR_N_READS=2000 \
  bash examples/pooling/pipeline.sh
```

`initial_reports/pools/kraken2-test/` contains the two native Kraken2 reports.
`initial_annotations/.membership/` keeps the reversible provenance after raw
per-read reports and temporary pooled FASTQ are removed. MultiQC shows profiles
for the original samples.
