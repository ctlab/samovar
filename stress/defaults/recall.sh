#!/bin/bash
set -euo pipefail
dst=$1
shift
mkdir "$dst"
mkdir "$dst/input"
export SAMOVAR_TAXDUMP="$PWD/tests/data/taxdump"
for path in "$@"; do
  name=$(basename "$(dirname "$path")"|tr -d '-')
  for mate in 1 2;do
    f=("$path"/regenerated/*_R"$mate".fastq)
    test -s "${f[0]}"
    ln -s "${f[0]}" "$dst/input/${name}_full_R$mate.fastq"
  done
done
samovar prepare -i "$dst/input" -o "$dst/out" --kraken2-test "kraken2 toy" --kaiju-test "kaiju toy" --test-genomes --cores 2 --threads 2 --seed 42 --endpoint combine_initial --scoring none --no-multiqc --no-feature-importance --no-gpu
samovar exec --directory "$dst/out"
head -2 "$dst/out/initial_annotations/combined_annotation_table.csv"
