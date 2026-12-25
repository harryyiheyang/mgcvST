#!/usr/bin/env bash
# Visium-B with cell type, the genes selected by BH and the pairs by BY (RD_ADJUST_GENES in R/common.R): the three
# stages, the modules, and the modules of the standard route on the same genes. Works in <root>/new/, a root with the
# same R/ and input/, so that out/ is not touched until the results are checked.
# THREADS=8 sbatch --partition=smp --cpus-per-task=8 --mem=24G --time=05:00:00 --job-name=visium_bh \
#        --output=logs/visium_bh.out visium_bh.sh
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from ~/INLA_Env/realdata}"
source ./CONFIG.sh
[[ "${SLURM_CPUS_PER_TASK:-}" == "$THREADS" ]] || { echo "--cpus-per-task must equal THREADS"; exit 1; }
set +u; source "$ACTIVATE"; set -u
export TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/realdata-XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT
root="$PWD/new"; mkdir -p "$root/out"; ln -sfn "$PWD/R" "$root/R"; ln -sfn "$PWD/input" "$root/input"
Rscript --vanilla R/run.R "$root" visium_b celltype "$THREADS"
Rscript --vanilla R/modules.R "$root" visium_b celltype
python3 enrich.py new/out/visium_b_celltype drerio
Rscript --vanilla R/sct_modules.R "$root" visium_b
for s in same hvg; do python3 enrich.py "new/out/visium_b_celltype_sct_$s" drerio; done
