#!/usr/bin/env bash
# Annotator choice and comparison: Kraken2 vs Kaiju plus an imported scoring tool.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/../common.sh"
cd "$SAMOVAR"
samovar_setup_env

output_dir="$(samovar_example_outdir)"
rm -rf "$output_dir/"

chmod +x "${SCRIPT_DIR}/count_annotations.py"
samovar tools import -n counts \
  --exec-path "${SCRIPT_DIR}/count_annotations.py" \
  --type scoring \
  --inputs '*annotations' \
  --flags "--min-files 0"

for tool in kraken2 kaiju; do
  samovar build --type "$tool" --config_path "$SAMOVAR/examples/toy/database.yaml" \
    --db_path "$SAMOVAR/examples_outdir/toy/.database/${tool}_db" \
    --index toy --if-missing --example-omit --threads "${SAMOVAR_CORES:-2}"
done

samovar generate \
    --genome_dir "$SAMOVAR/data/test_genomes/meta" \
    --host_genome "$SAMOVAR/data/test_genomes/host/9606.fna" \
    --n_samples "${SAMOVAR_N_SAMPLES:-3}" \
    --total_reads "${SAMOVAR_N_READS:-400}" \
    --output_dir "$output_dir"

samovar prepare --viz-style cnsplots \
    --output_dir "$output_dir" \
    "${samovar_example_prepare_limits[@]}" \
    --test-genomes \
    --kraken2-test "kraken2 toy" \
    --kaiju-test "kaiju toy"

samovar_run_exec "$output_dir"
samovar multiqc --output_dir "$output_dir" -- --export --interactive
samovar_harvest_example "$output_dir" "$SCRIPT_DIR"
