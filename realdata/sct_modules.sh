#!/usr/bin/env bash
# THREADS=8 sbatch --partition=smp --cpus-per-task=8 --mem=<80G|16G> --time=06:00:00 --job-name=sct_<data> \
#        --output=logs/sct_modules_<data>.out sct_modules.sh <magic3d|visium_b> <mmusculus|drerio> [coordinates]
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/realdata}"
source ./CONFIG.sh
[[ "${SLURM_CPUS_PER_TASK:-}" == "$THREADS" ]] || { echo "--cpus-per-task must equal THREADS"; exit 1; }
set +u; source "$ACTIVATE"; set -u
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/realdata-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
Rscript --vanilla R/sct_modules.R "$PWD" "$1" ${3:+"$3"}
case "$1" in magic3d) b=with_celltype ;; visium_b) b=celltype ;; esac
for s in same hvg; do python3 enrich.py "out/$1_${b}_sct${3:+xyz}_$s" "$2"; done
