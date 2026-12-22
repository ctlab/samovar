#!/usr/bin/env bash
# Toy community, identity assembly, stable MAG ids from tetranucleotide homology.
# SAMOVAR_MAG_MODE=map-initial maps regenerated reads onto the initial MAGs instead.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/../common.sh"
cd "$SAMOVAR"
samovar_setup_env

output_dir="$(samovar_example_outdir)"
rm -rf "$output_dir/"

for tool in kraken2 kaiju; do
  samovar build --type "$tool" --config_path "$SAMOVAR/examples/toy/database.yaml" \
    --db_path "$SAMOVAR/examples_outdir/toy/.database/${tool}_db" \
    --index toy --if-missing --example-omit --threads "${SAMOVAR_CORES:-2}"
done

samovar generate \
    --genome_dir "$SAMOVAR/data/test_genomes/meta" \
    --host_genome "$SAMOVAR/data/test_genomes/host/9606.fna" \
    --n_samples "${SAMOVAR_N_SAMPLES:-1}" \
    --total_reads "${SAMOVAR_N_READS:-200}" \
    --output_dir "$output_dir"

samovar prepare \
    --output_dir "$output_dir" \
    --test-genomes \
    --kraken2-test "kraken2 toy" \
    --kaiju-test "kaiju toy" \
    --assembly-test "assembly ." \
    --assembler identity \
    --gene-caller identity \
    --binner identity \
    --binner-qc identity \
    --binner-combine identity \
    --mag-taxonomy identity \
    --aligner identity \
    --mag-quantifier identity \
    --mag-mode "${SAMOVAR_MAG_MODE:-homology}" \
    --cores "${SAMOVAR_CORES:-2}"

export SAMOVAR_MAG_MODE="${SAMOVAR_MAG_MODE:-homology}"
samovar_run_exec "$output_dir"


echo "Done: $output_dir"
