#!/usr/bin/env bash
# Benchmark package: four phages in the reads, five in every de novo index.
# Kraken2, Kaiju, Centrifuge, and Kraken2+Bracken. MetaX has no samovar build type.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common.sh
source "${SCRIPT_DIR}/../common.sh"
cd "$SAMOVAR"
samovar_setup_env

out="$(samovar_example_outdir)"
db="${SAMOVAR}/examples_outdir/benchmark_db"
total_reads="${TOTAL_READS:-2000}"
threads="${SAMOVAR_CORES:-1}"
community=(GCF_000819615.1 GCF_000840245.1 GCF_000836945.1 GCF_000844825.1)
library=("${community[@]}" GCF_000867865.1)

mkdir -p "$db/src"
ready=1
for tool in kraken2 centrifuge bracken; do
  if ! samovar import --status | grep -Eq "^${tool}"$'\t'"phage_bench(:[^[:space:]]*)?"$'\t'"ok"$'\t'; then
    ready=0
  fi
done
if [[ "$ready" -eq 0 ]]; then
  samovar genome download --link --output-dir "$db/src" "${library[@]}"
  for type in kraken2 centrifuge; do
    cat > "$db/${type}.yaml" << EOF
input_dir:
  - ${db}/src
output_dir: ${db}/${type}_prep
mutation_rate: 0.0
include_percent: 100.0
EOF
    samovar build --type "$type" \
      --config_path "$db/${type}.yaml" \
      --db_path "$db/${type}_db" \
      --threads "$threads" \
      --index phage_bench --flags "" --no-example-omit
    samovar import -n phage_bench --type database --tool "$type" --exec-path "$db/${type}_db"
  done
  cat > "$db/bracken.yaml" << EOF
input_dir:
  - ${db}/src
output_dir: ${db}/bracken_prep
mutation_rate: 0.0
include_percent: 100.0
kmer_len: 35
read_lengths:
  - 150
EOF
  samovar build --type bracken \
    --config_path "$db/bracken.yaml" \
    --db_path "$db/bracken_db" \
    --threads "$threads" \
    --index phage_bench --flags "" --no-example-omit
  samovar import -n phage_bench --type database --tool bracken --exec-path "$db/bracken_db"
fi

# Kaiju's builder translates these same nucleotide genomes into its protein library.
if ! samovar import --ensure --no-download --type database --tool kaiju --name phage_bench; then
  samovar genome download --link --output-dir "$db/src" "${library[@]}"
  cat > "$db/kaiju.yaml" << EOF
input_dir:
  - ${db}/src
output_dir: ${db}/kaiju_prep
mutation_rate: 0.0
include_percent: 100.0
fetch_missing: false
EOF
  samovar build --type kaiju \
    --config_path "$db/kaiju.yaml" \
    --db_path "$db/kaiju_db" \
    --threads "$threads" \
    --index phage_bench --flags "" --no-example-omit
  samovar import -n phage_bench --type database --tool kaiju --exec-path "$db/kaiju_db"
fi

samovar generate \
  --accessions "${community[@]}" \
  --reindex 1 \
  --host_genome "" \
  --host_fraction 0 \
  --output_dir "$out" \
  --n_samples 1 \
  --total_reads "$total_reads" \
  --repeat 3 \
  --cores "${SAMOVAR_GENERATE_CORES:-1}"
samovar prepare --viz-style cnsplots \
  --output_dir "$out" \
  --mode benchmark \
  --cores "$threads" \
  --kraken2 "kraken2 phage_bench" \
  --kaiju "kaiju phage_bench" \
  --centrifuge "centrifuge phage_bench" \
  --bracken "bracken phage_bench"
samovar exec --output_dir "$out"
samovar multiqc --output_dir "$out"
samovar_harvest_example "$out" "$SCRIPT_DIR"
