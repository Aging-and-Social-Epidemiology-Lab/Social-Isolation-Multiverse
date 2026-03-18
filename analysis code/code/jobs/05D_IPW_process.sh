#!/bin/bash -l
#$ -P gly-ukb
#$ -N IPW05D
#$ -j y
#$ -pe omp 8
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_process_results"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_process_results"

# Non-array job: run once after ALL 05C tasks (level + decline) are complete.
set -euo pipefail
module load R/4.4.0

# Load pipeline env (sets MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML,
# thread caps, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/05_sensitivity_analysis/05D-process_IPW_results.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# -----------------------------
# Runtime controls
# -----------------------------
# NWORKERS drives the PSOCK cluster used for parallel chunk reading in 05D.
export NWORKERS="${NWORKERS:-${NSLOTS:-1}}"

echo "[05D-PROCESS] Host=$(hostname)"
echo "[05D-PROCESS] Job=${JOB_ID:-NA} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[05D-PROCESS] Code=${code_file}"

Rscript --vanilla "$code_file"