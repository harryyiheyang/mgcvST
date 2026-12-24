#!/usr/bin/env bash
# sbatch --array=1-10 magic3d.sh        2 replicates per task
#SBATCH --partition=smp
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --job-name=he_magic
#SBATCH --output=logs/magic3d_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/he_sim}"
source ./CONFIG.sh
set +u; source "$ACTIVATE"; set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/hesim-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
PER="${PER:-2}"; T="${SLURM_ARRAY_TASK_ID:-1}"
Rscript --vanilla R/sim_magic3d.R "${OUT:-out}" "$SLURM_CPUS_PER_TASK" $(( (T-1)*PER+1 )) $(( T*PER ))
