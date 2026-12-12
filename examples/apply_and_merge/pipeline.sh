#!/usr/bin/env bash
# generate train (3) and holdout (1) independently → exec train →
# apply --full holdout → merge initial & regenerated → exec each merge.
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

train="$output_dir/train"
holdout="$output_dir/holdout"
applied="$output_dir/applied"
merged_initial="$output_dir/merged_initial"
merged_regenerated="$output_dir/merged_regenerated"
n_samples="${SAMOVAR_N_SAMPLES:-4}"

if (( n_samples < 2 )); then
    echo "SAMOVAR_N_SAMPLES must be at least 2" >&2
    exit 1
fi

samovar generate \
    --genome_dir "$SAMOVAR/data/test_genomes/meta" \
    --host_genome "$SAMOVAR/data/test_genomes/host/9606.fna" \
    --n_samples "$((n_samples - 1))" \
    --total_reads "${SAMOVAR_N_READS:-400}" \
    --output_dir "$train"
bash "$train/.generate/generate.sh"

samovar generate \
    --genome_dir "$SAMOVAR/data/test_genomes/meta" \
    --host_genome "$SAMOVAR/data/test_genomes/host/9606.fna" \
    --n_samples 1 --seed 43 \
    --total_reads "${SAMOVAR_N_READS:-400}" \
    --output_dir "$holdout"
bash "$holdout/.generate/generate.sh"

samovar prepare \
    --output_dir "$train" \
    --cores "${SAMOVAR_CORES:-1}" \
    --N_reads "${SAMOVAR_N_READS:-400}" \
    --test-genomes \
    --kraken2-test "kraken2 toy" \
    --kaiju-test "kaiju toy"

samovar_run_exec "$train"

samovar apply --full \
    --input_dir "$holdout/initial" \
    --pipeline "$train" \
    --output_dir "$applied" \
    --cores "${SAMOVAR_CORES:-1}"

samovar merge --mode initial \
    --output_dir "$merged_initial" \
    "$train" "$applied"
samovar_run_exec "$merged_initial"

samovar merge --mode regenerated \
    --output_dir "$merged_regenerated" \
    "$train" "$applied"
samovar_run_exec "$merged_regenerated"

echo "train:              $train"
echo "applied:            $applied"
echo "merged initial:     $merged_initial"
echo "merged regenerated: $merged_regenerated"
