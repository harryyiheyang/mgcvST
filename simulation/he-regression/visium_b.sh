#!/usr/bin/env bash
# sbatch --array=1-10 visium_b.sh        20 replicates per task
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --job-name=he_visium
#SBATCH --output=logs/visium_b_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/he_sim}"
source ./CONFIG.sh
set +u; source "$ACTIVATE"; set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/hesim-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
PER="${PER:-20}"; T="${SLURM_ARRAY_TASK_ID:-1}"
Rscript --vanilla R/sim_visium_b.R "${OUT:-out}" "$SLURM_CPUS_PER_TASK" $(( (T-1)*PER+1 )) $(( T*PER ))
