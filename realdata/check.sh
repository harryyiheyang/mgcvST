#!/usr/bin/env bash
# THREADS=8 sbatch --partition=smp --cpus-per-task=8 --mem=16G --time=03:00:00 --job-name=<name> --output=logs/<name>.out \
#        check.sh <script.R> [arguments between the root and the threads]
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/realdata}"
source ./CONFIG.sh
[[ "${SLURM_CPUS_PER_TASK:-}" == "$THREADS" ]] || { echo "--cpus-per-task must equal THREADS"; exit 1; }
set +u; source "$ACTIVATE"; set -u
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/realdata-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
script="$1"; shift
Rscript --vanilla "R/$script" "$PWD" "$@" "$THREADS"
