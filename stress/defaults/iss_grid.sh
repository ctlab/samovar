#!/bin/bash
# Submit from the experimental checkout with a run-specific SAMOVAR_CONFIG.
set -euo pipefail
: "${SLURM_ARRAY_TASK_ID:?submit an array indexed 0-8}"
: "${SAMOVAR_CONFIG:?select an isolated runtime config pointing to this checkout}"
dest="$1/iss-$SLURM_ARRAY_JOB_ID-$SLURM_ARRAY_TASK_ID"
input=$(realpath "$2")
mkdir "$dest"
run=$dest/run
k=(1 2 3 3 3 3 3 100 100)
n=(10000 10000 10000 1000 100000 10000 1000000 10000 1000000)
mb=(100 100 100 100 100 1 100 100 100)
i=$SLURM_ARRAY_TASK_ID
export PYTHONPATH="$PWD/src"
export PATH="$PWD/bin:$PATH"
python - <<'PY'
import os, json
from pathlib import Path
import samovar
here = Path.cwd()
assert Path(samovar.__file__).resolve().is_relative_to(here / 'src')
assert Path(json.loads(Path(os.environ["SAMOVAR_CONFIG"]).read_text())["root"]).resolve() == here
PY
cat > "$dest/input.yaml" <<YAML
input_dir: $input
regeneration:
  template:
    libraries:
      - {library_id: short, technology: illumina, layout: pe, reads_generator: iss}
YAML
git rev-parse HEAD
samovar prepare --input_config "$dest/input.yaml" -o "$run" --cores 2 --threads 2 --seed 42 \
  --N_reads "${n[$i]}" --max-genomes "${k[$i]}" --max-genome-mb "${mb[$i]}" \
  --test-genomes --autoimport 0 --dummy dummy --no-gzip-reads --no-multiqc \
  --scoring none --no-feature-importance --startpoint regenerate_tables --endpoint regenerate_reads --no-gpu
# Inject the same observed count table in every arm. No initial classification.
mkdir -p "$run/initial_abundance"
printf 'taxid,N_1_full\n562,600\n4932,350\n2886930,50\n' > "$run/initial_abundance/constant_taxid.csv"
samovar exec --directory "$run"
python stress/defaults/verify_iss.py "$run"
