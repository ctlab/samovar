#!/bin/bash
set -euo pipefail
export SAMOVAR_TAXDUMP="$PWD/tests/data/taxdump"
d=$1/cli-$SLURM_ARRAY_JOB_ID-$SLURM_ARRAY_TASK_ID
mkdir "$d"
i=$SLURM_ARRAY_TASK_ID
if ((i < 6)); then
  layout=(pe pe pe pe se se)
  gen=(iss iss art art iss art)
  length=(100 150 100 150 100 100)
  cat > "$d/arm.yaml" <<YAML
input_dir: $2
read_length: ${length[i]}
regeneration:
  template:
    libraries:
      - {library_id: short, technology: illumina, layout: ${layout[i]}, reads_generator: ${gen[i]}, read_length: ${length[i]}}
YAML
  samovar prepare --input_config "$d/arm.yaml" -o "$d/run" --cores 2 --threads 2 --seed 42 \
    --N_reads 5000 --test-genomes --autoimport 0 --dummy dummy --no-gzip-reads --no-multiqc \
    --scoring none --startpoint regenerate_tables --endpoint regenerate_reads --no-gpu
  mkdir -p "$d/run/initial_abundance"
  printf 'taxid,N_1_full\n562,600\n4932,350\n2886930,50\n' > "$d/run/initial_abundance/constant_taxid.csv"
else
  mkdir "$d/input"
  for m in 1 2; do head -n 40000 "$3"/*_R$m.fastq > "$d/input/A_full_R$m.fastq"; done
  args=(-i "$d/input")
  if ((i==9)); then
    printf 'input_dir: %s\nmax_genomes: 300\nN_reads: 10000\n' "$d/input" > "$d/arm.yaml"
    args=(--input_config "$d/arm.yaml")
  elif ((i==10)); then
    args+=(--max-genomes 300 --N_reads 10000)
  elif ((i==11)); then
    args+=(--max-genomes 300 --N_reads 1000000)
  elif ((i==7)); then
    printf 'input_dir: %s\nmax_genomes: 200\nN_reads: 100000\n' "$d/input" > "$d/arm.yaml"
    args=(--input_config "$d/arm.yaml")
  elif ((i==8)); then
    args+=(--max-genomes 200 --N_reads 100000 --qc-initial fastp)
  fi
  samovar prepare "${args[@]}" -o "$d/run" --kraken2-test "kraken2 toy" --kaiju-test "kaiju toy" --test-genomes \
    --endpoint combine_initial --scoring none --no-multiqc --no-gpu
fi
samovar exec --directory "$d/run"
