#!/usr/bin/env bash
# Shared helpers for example pipelines. Source after setting SCRIPT_DIR.
#
# Paths are resolved from this file so examples work from any cwd:
#   bash /absolute/path/to/examples/toy/pipeline.sh
#
# Optional environment:
#   SAMOVAR                 repo root (inferred from this file)
#   CONDA_PREFIX            prepended to PATH
#   NCBI_EMAIL / ENTREZ_EMAIL / SAMOVAR_EMAIL
#   SAMOVAR_SLURM=1         wrap `samovar exec` in sbatch (not used inside example
#                           scripts themselves — set this when launching)
#   SAMOVAR_SLURM_CPUS / SAMOVAR_SLURM_MEM / SAMOVAR_SLURM_TIME / SLURM_PARTITION
#   SAMOVAR_SLURM_WAIT=1    sbatch --wait (default when SAMOVAR_SLURM=1)
#   SAMOVAR_CORES           passed to generate/prepare

if [[ -z "${SAMOVAR:-}" || ! -d "${SAMOVAR}/src/samovar" ]]; then
  SAMOVAR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi

samovar_setup_env() {
  local conda_bin=""
  if [[ -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/bin" ]]; then
    conda_bin="${CONDA_PREFIX}/bin"
  fi
  export PATH="${SAMOVAR}/bin${conda_bin:+:${conda_bin}}:${PATH}"
  export PYTHONPATH="${SAMOVAR}/src${PYTHONPATH:+:${PYTHONPATH}}"
  export NCBI_EMAIL="${NCBI_EMAIL:-${ENTREZ_EMAIL:-${SAMOVAR_EMAIL:-anonymous@example.com}}}"
  samovar_example_generate_limits=()
  samovar_example_prepare_limits=()
  if [[ -n "${SAMOVAR_N_SAMPLES:-}" ]]; then
    samovar_example_generate_limits+=(--n_samples "$SAMOVAR_N_SAMPLES")
  fi
  if [[ -n "${SAMOVAR_N_READS:-}" ]]; then
    samovar_example_generate_limits+=(--total_reads "$SAMOVAR_N_READS")
    samovar_example_prepare_limits+=(--N_reads "$SAMOVAR_N_READS")
  fi
}

# Full run trees live under examples_outdir/<name>/, not under examples/<name>/.
# examples/ keeps scripts + harvested figures/multiqc_report.html only.
# Override with SAMOVAR_OUTDIR (absolute path to one run).
samovar_example_outdir() {
  local name="${1:-}"
  if [[ -z "$name" ]]; then
    name="$(basename "${SCRIPT_DIR:-.}")"
  fi
  if [[ -n "${SAMOVAR_OUTDIR:-}" ]]; then
    echo "$SAMOVAR_OUTDIR"
    return 0
  fi
  echo "${SAMOVAR}/examples_outdir/${name}"
}

# Run samovar exec. Examples call this instead of embedding sbatch.
samovar_run_exec() {
  local out="$1"
  shift || true
  if [[ "${SAMOVAR_SLURM:-0}" == "1" ]] && command -v sbatch >/dev/null 2>&1; then
    local cpus="${SAMOVAR_SLURM_CPUS:-${SAMOVAR_CORES:-16}}"
    local mem="${SAMOVAR_SLURM_MEM:-32G}"
    local time="${SAMOVAR_SLURM_TIME:-12:00:00}"
    local part="${SLURM_PARTITION:-main}"
    mkdir -p "${out}/.log"
    local script="${out}/.log/slurm_exec.sh"
    cat > "$script" << EOF
#!/bin/bash
#SBATCH --job-name=samovar_example
#SBATCH --partition=${part}
#SBATCH --cpus-per-task=${cpus}
#SBATCH --ntasks=1
#SBATCH --mem=${mem}
#SBATCH --time=${time}
#SBATCH --output=${out}/.log/slurm_exec_%j.out
#SBATCH --error=${out}/.log/slurm_exec_%j.err
set -euo pipefail
export PATH="${SAMOVAR}/bin:\${CONDA_PREFIX:+\${CONDA_PREFIX}/bin:}\${PATH}"
export PYTHONPATH="${SAMOVAR}/src:\${PYTHONPATH:-}"
export NCBI_EMAIL="${NCBI_EMAIL:-}"
export SAMOVAR_CORES=${cpus}
samovar exec --output_dir "${out}"
EOF
    chmod +x "$script"
    local wait_flag=()
    if [[ "${SAMOVAR_SLURM_WAIT:-1}" == "1" ]]; then
      wait_flag=(--wait)
    fi
    echo "Submitting samovar exec via sbatch (${cpus} CPUs)"
    sbatch "${wait_flag[@]}" --parsable "$script" | tee "${out}/.log/slurm_jobid.txt"
  else
    samovar exec --output_dir "$out" "$@"
  fi
}

# Copy published figures and reports; full run trees stay in the output directory.
samovar_harvest_example() {
  local run="$1" example="${2:-${SCRIPT_DIR}}"
  local stage plots label source candidate
  local -a candidates
  mkdir -p "$example/figures" "$example/multiqc"
  for stage in initial regenerated reprofiled; do
    plots="$run/${stage}_annotations_plots"
    for label in scores F1 roc; do
      source=""
      case "$label" in
        scores) candidates=("$plots/views/cnsplots/quality_scores-1.png" "$plots/scores.png" "$plots/opal_scores.png") ;;
        F1) candidates=("$plots/F1.png" "$plots"/F1_*.png) ;;
        roc) candidates=("$plots/roc_comparison.png") ;;
      esac
      for candidate in "${candidates[@]}"; do
        if [[ -f "$candidate" ]]; then source="$candidate"; break; fi
      done
      if [[ -n "$source" ]]; then
        cp "$source" "$example/figures/${stage}_${label}.png"
      fi
    done
  done
  for source in "$run/regenerated_annotations_plots"/TableScore_*.png; do
    if [[ -f "$source" ]]; then cp "$source" "$example/figures/table_score.png"; break; fi
  done
  for source in "$run/summary/figures"/*.png; do
    if [[ -f "$source" ]]; then cp "$source" "$example/figures/"; fi
  done
  for source in "$run/summary/multiqc/SAMOVAR_multiqc_report.html" \
      "$run/multiqc_samovar/multiqc_report.html" "$run/multiqc/SAMOVAR_multiqc_report.html" \
      "$run/multiqc/multiqc_report.html" "$run/SAMOVAR_multiqc_report.html" "$run/multiqc_report.html"; do
    if [[ -f "$source" ]]; then cp "$source" "$example/multiqc/multiqc_report.html"; break; fi
  done
}
