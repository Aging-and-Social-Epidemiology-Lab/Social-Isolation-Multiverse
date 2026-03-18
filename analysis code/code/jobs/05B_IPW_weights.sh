#!/bin/bash -l
#$ -P gly-ukb
#$ -N IPW05B
#$ -j y
#$ -pe omp 4
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_weight_estimation"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/IPW_weight_estimation"

set -euo pipefail
module load R/4.4.0

# Load pipeline env (sets MULTIVERSE_CODE_ROOT, PATHS_YML, PARAMS_YML,
# thread caps, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/05_sensitivity_analysis/05B-estimate_IPW_weights.R"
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
# NWORKERS drives the within-task PSOCK cluster in 05B.
export NWORKERS="${NWORKERS:-${NSLOTS:-1}}"

# IPW weight estimation tuning knobs (all optional; 05B has defaults)
export IPW_TRUNC_EPS="${IPW_TRUNC_EPS:-0.05}"
export IPW_BASELINE_YEAR="${IPW_BASELINE_YEAR:-2010}"
export IPW_SAVE_DIAG="${IPW_SAVE_DIAG:-TRUE}"

echo "[05B-WEIGHTS] Host=$(hostname)"
echo "[05B-WEIGHTS] Job=${JOB_ID:-NA} | Task=${task_id} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[05B-WEIGHTS] IPW_TRUNC_EPS=${IPW_TRUNC_EPS} | IPW_BASELINE_YEAR=${IPW_BASELINE_YEAR} | IPW_SAVE_DIAG=${IPW_SAVE_DIAG}"
echo "[05B-WEIGHTS] Code=${code_file}"

Rscript --vanilla "$code_file"