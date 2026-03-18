#!/bin/bash -l
#$ -P gly-ukb
#$ -N LVL03A
#$ -j y
#$ -pe omp 4
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/03_main_analysis/level"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/03_main_analysis/level"

set -euo pipefail
module load R/4.4.0

# Load pipeline env (MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML, thread pinning, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/03_main_analysis/03A-analyze_cognitive_level.R"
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
# Within-task PSOCK workers used by 03A.
# omp 1 → NWORKERS=1 (sequential within task; each SGE slot runs one score chunk).
export NWORKERS="${NWORKERS:-${NSLOTS:-1}}"

# Source filter: "", "full", "lit"
export ONLY_SOURCE="${ONLY_SOURCE:-}"

echo "[03A-LEVEL] Host=$(hostname)"
echo "[03A-LEVEL] Job=${JOB_ID:-NA} | Task=${task_id} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[03A-LEVEL] ONLY_SOURCE=${ONLY_SOURCE:-[both]}"
echo "[03A-LEVEL] Code=${code_file}"

# NOTE: 03A reads task id from SGE_TASK_ID / SLURM_ARRAY_TASK_ID via get_task_id().
# The manual fallback above is only for interactive runs; SGE provides SGE_TASK_ID.
Rscript --vanilla "$code_file"