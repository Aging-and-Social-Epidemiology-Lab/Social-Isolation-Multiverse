#!/bin/bash -l
#$ -P gly-ukb
#$ -N IPW05A
#$ -j y
#$ -pe omp 4
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_score_gen"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_score_gen"

set -euo pipefail
module load R/4.4.0

# Load pipeline env (sets MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML,
# thread caps, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/05_sensitivity_analysis/05A-compute_IPW_scores.R"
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
# NWORKERS drives the within-task PSOCK cluster in 05A.
# omp 4 → 4 slots per task → 4 workers by default.
export NWORKERS="${NWORKERS:-${NSLOTS:-1}}"

echo "[05A-SCORES] Host=$(hostname)"
echo "[05A-SCORES] Job=${JOB_ID:-NA} | Task=${task_id} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[05A-SCORES] Code=${code_file}"

Rscript --vanilla "$code_file"