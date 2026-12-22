#!/usr/bin/env bash
# Short generate → prepare → exec: one sample, concat regeneration, few reads.
# Toy Kraken2/Kaiju indexes are reused only when the install config already
# names them. Otherwise they are built with the same thread count as prepare.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/../common.sh"
cd "$SAMOVAR"
samovar_setup_env

# Default is 3/4 of the CPUs. install.sh ask sets SAMOVAR_CORES from its prompt.
if [[ -z "${SAMOVAR_CORES:-}" ]]; then
  ncpu="$(nproc 2>/dev/null || echo 1)"
  SAMOVAR_CORES=$(( ncpu * 3 / 4 ))
fi
if (( SAMOVAR_CORES < 1 )); then
  SAMOVAR_CORES=1
fi
export SAMOVAR_CORES

output_dir="$(samovar_example_outdir)"
rm -rf "$output_dir/"

for tool in kraken2 kaiju; do
  samovar build --type "$tool" --config_path "$SAMOVAR/examples/toy/database.yaml" \
    --db_path "$SAMOVAR/examples_outdir/toy/.database/${tool}_db" \
    --index toy --if-missing --example-omit --threads "${SAMOVAR_CORES:-2}"
done

# Two genomes, no host. A host genome starts a second ISS pass, and a third
# genome only adds stitching. ISS itself does not get faster with more CPUs
# at this read count: the error model loads on one thread, and extra workers
# write empty temp FASTQs.
samovar generate \
    --genome_dir "$SAMOVAR/data/test_genomes/meta" \
    --genomes "$SAMOVAR/data/test_genomes/meta/4932.fna" \
    --genomes "$SAMOVAR/data/test_genomes/meta/562.fna" \
    --n_samples 1 \
    --total_reads 100 \
    --cores 1 \
    --output_dir "$output_dir"

# concat merges both annotators into one abundance table, so regeneration
# writes one FASTQ. direct keeps a separate sample per annotator.
samovar prepare \
    --output_dir "$output_dir" \
    --test-genomes \
    --cores "$SAMOVAR_CORES" \
    --max-genomes 2 \
    --table_reads_generator concat \
    --N 1 \
    --N_reads 100 \
    --no-multiqc \
    --no-feature-importance \
    --endpoint reprofile \
    --kraken2-test "kraken2 toy" \
    --kaiju-test "kaiju toy"

samovar_run_exec "$output_dir"
