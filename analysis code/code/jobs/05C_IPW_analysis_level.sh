#!/bin/bash -l
#$ -P gly-ukb
#$ -N IPW05C-LVL
#$ -j y
#$ -pe omp 4
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_analysis_level"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_analysis_level"

set -euo pipefail
module load R/4.4.0

# Load pipeline env (sets MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML,
# thread caps, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/05_sensitivity_analysis/05C-analyze_IPW_weighted.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# -----------------------------
# Array task id (SGE or manual)
# -----------------------------
task_id="${SGE_TASK_ID:-}"
if [[ -z "${task_id}" ]] || [[ "${task_id}" == "undefined" ]]; then
  task_id="${1:-1}"
fi

# -----------------------------
# Runtime controls
# -----------------------------
# ANALYSIS_LABEL selects the level/decline pipeline branch in 05C.
export ANALYSIS_LABEL="level"

# NWORKERS drives the within-task PSOCK cluster in 05C.
export NWORKERS="${NWORKERS:-${NSLOTS:-1}}"

echo "[05C-LEVEL] Host=$(hostname)"
echo "[05C-LEVEL] Job=${JOB_ID:-NA} | Task=${task_id} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[05C-LEVEL] ANALYSIS_LABEL=${ANALYSIS_LABEL}"
echo "[05C-LEVEL] Code=${code_file}"

Rscript --vanilla "$code_file"