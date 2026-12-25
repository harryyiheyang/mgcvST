#!/usr/bin/env bash
# sbatch -p smp --cpus-per-task=8 --mem=60G --time=02:00:00 --job-name=probe_<out> --output=logs/probe_<out>.out probe.sh <out>
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/realdata}"
export THREADS="$SLURM_CPUS_PER_TASK"; source ./CONFIG.sh
set +u; source "$ACTIVATE"; set -u
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/realdata-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
export OMP_NUM_THREADS="$THREADS" OPENBLAS_NUM_THREADS="$THREADS" MKL_NUM_THREADS="$THREADS"
Rscript --vanilla R/probe.R "$PWD" "$1"
