#!/bin/bash -l
#$ -N PLOTS
#$ -P gly-ukb
#$ -j y
#$ -pe omp 1
#$ -t 1-13
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/04_results"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/04_results"

set -euo pipefail

# Load R module FIRST (before sourcing scc_env.sh).
# Requires login shell (#!/bin/bash -l) for the module command to exist.
module load R/4.4.0

# Load pipeline env (MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML, thread pinning, NWORKERS, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

R_SCRIPT="${MULTIVERSE_CODE_ROOT}/04_results/04B-plot_main_results.R"
if [[ ! -f "$R_SCRIPT" ]]; then
  echo "[FATAL] R script not found: $R_SCRIPT" >&2
  exit 2
fi

echo "[04B] Host=$(hostname)"
echo "[04B] Job=${JOB_ID:-NA} | Task=${SGE_TASK_ID:-NA} | NSLOTS=${NSLOTS:-NA}"
echo "[04B] Code=${R_SCRIPT}"

Rscript --vanilla "$R_SCRIPT"
echo "[04B] DONE"