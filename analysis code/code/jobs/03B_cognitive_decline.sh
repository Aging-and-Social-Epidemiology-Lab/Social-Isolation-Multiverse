#!/bin/bash -l
#$ -P gly-ukb
#$ -N DCL03B
#$ -j y
#$ -pe omp 4
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/03_main_analysis/decline"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/03_main_analysis/decline"

set -euo pipefail
module load R/4.4.0

# Load pipeline env (MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML, thread pinning, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/03_main_analysis/03B-analyze_cognitive_decline.R"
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
# Runtime controls (optional)
# -----------------------------
# Within-task PSOCK workers used by 03B.
# omp 4 → NWORKERS=4 (4 parallel score fits per task; decline LMMs are heavier).
export NWORKERS="${NWORKERS:-${NSLOTS:-1}}"

# Source filter: "", "full", "lit"
export ONLY_SOURCE="${ONLY_SOURCE:-}"

echo "[03B-DECLINE] Host=$(hostname)"
echo "[03B-DECLINE] Job=${JOB_ID:-NA} | Task=${task_id} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[03B-DECLINE] ONLY_SOURCE=${ONLY_SOURCE:-[both]}"
echo "[03B-DECLINE] Code=${code_file}"

# NOTE: 03B reads task id from SGE_TASK_ID / SLURM_ARRAY_TASK_ID via get_task_id().
# The manual fallback above is only for interactive runs; SGE provides SGE_TASK_ID.
Rscript --vanilla "$code_file"