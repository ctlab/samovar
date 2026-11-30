#!/usr/bin/env bash
# Four samples: pooled Kraken2 binning and per-sample assembly features.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common.sh
source "$SCRIPT_DIR/../common.sh"
cd "$SAMOVAR"
samovar_setup_env
output_dir="$(samovar_example_outdir)"
cores="${SAMOVAR_CORES:-4}"
reads="${SAMOVAR_N_READS:-8000}"
database="$output_dir/.database/kraken2"
mkdir -p "$output_dir/.database"

cat > "$output_dir/.database/config.yaml" <<YAML
input_dir:
  - "$SAMOVAR/data/test_genomes/meta"
  - "$SAMOVAR/data/test_genomes/host"
output_dir: "$output_dir/.database/prepared"
mutation_rate: 0.02
include_percent: 70.0
YAML
if [[ ! -f "$database/hash.k2d" ]]; then
  samovar build --type kraken2 --config_path "$output_dir/.database/config.yaml" \
    --db_path "$database" --index pooling_test --threads "$cores" --example-omit
fi
samovar import -n pooling_test --type database --tool kraken2 --exec-path "$database"

samovar generate --genome_dir "$SAMOVAR/data/test_genomes/meta" \
  --host_genome "$SAMOVAR/data/test_genomes/host/9606.fna" \
  --n_samples 4 --total_reads "$reads" --seed 42 --cores "$cores" \
  --output_dir "$output_dir"
samovar prepare --input_config "$SCRIPT_DIR/config.yaml" --output_dir "$output_dir" \
  --kraken2-test 'kraken2 pooling_test' --assembly-test 'assembly .' \
  --assembler megahit --gene-caller identity --binner identity --binner-qc identity \
  --binner-combine identity --mag-taxonomy identity --aligner identity --mag-quantifier identity \
  --test-genomes --max-genomes 4 --N_reads "$reads" --N 1 --no-gpu --cores "$cores"
samovar exec --output_dir "$output_dir"
samovar multiqc --output_dir "$output_dir" -- --interactive
