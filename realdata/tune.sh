#!/usr/bin/env bash
# THREADS=8 sbatch --partition=smp --cpus-per-task=8 --mem=<32G|16G> --time=04:00:00 --job-name=tune_<data> \
#        --output=logs/tune_<data>.out tune.sh <magic3d|visium_b> <mmusculus|drerio> [power]
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/realdata}"
source ./CONFIG.sh
[[ "${SLURM_CPUS_PER_TASK:-}" == "$THREADS" ]] || { echo "--cpus-per-task must equal THREADS"; exit 1; }
set +u; source "$ACTIVATE"; set -u
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/realdata-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
Rscript --vanilla R/tune.R "$PWD" "$1" ${3:+"$3"}
case "$1" in magic3d) b=with_celltype ;; visium_b) b=celltype ;; esac
python3 enrich.py "tune/$1_$b${3:+_power$3}" "$2"
