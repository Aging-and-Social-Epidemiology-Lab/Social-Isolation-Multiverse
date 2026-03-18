#!/bin/bash -l
#$ -P gly-ukb
#$ -N SPEC06A
#$ -j y
#$ -pe omp 1
#$ -t 1-8
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/06_specification_analysis"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/06_specification_analysis"

# Array job: tasks 1-4 = level (slots 1-4), tasks 5-8 = decline (slots 1-4).
# PREREQUISITE: both prechunk runs (level + decline) must be complete before
# submitting this array.
#
# Typical submission:
#   qsub 06A_specifications.sh

set -euo pipefail
module load R/4.4.0

source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/06_specification_analysis/06A-analyze_specifications.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# ---------------------------------------------------------
# Array task id (SGE or manual)
# ---------------------------------------------------------
task_id="${SGE_TASK_ID:-}"
if [[ -z "${task_id}" ]] || [[ "${task_id}" == "undefined" ]]; then
  task_id="${1:-1}"
fi

# ---------------------------------------------------------
# Runtime controls (all optional  -- R script has defaults)
# ---------------------------------------------------------
export CF_SCENARIO_06="${CF_SCENARIO_06:-min_obs}"
export MODEL_TYPE_06="${MODEL_TYPE_06:-expanded}"
export SOURCE_TAG_06="${SOURCE_TAG_06:-full}"
export CHUNK_ROWS_06="${CHUNK_ROWS_06:-50000}"
export MIN_EVENTS_06="${MIN_EVENTS_06:-5}"

# Ensure prechunk mode is OFF for array tasks
unset PRECHUNK_ONLY

echo "[06A-RUN] Host=$(hostname)"
echo "[06A-RUN] Job=${JOB_ID:-NA} | Task=${task_id} | NSLOTS=${NSLOTS:-NA}"
echo "[06A-RUN] CF_SCENARIO_06=${CF_SCENARIO_06} | MODEL_TYPE_06=${MODEL_TYPE_06} | SOURCE_TAG_06=${SOURCE_TAG_06}"
echo "[06A-RUN] CHUNK_ROWS_06=${CHUNK_ROWS_06} | MIN_EVENTS_06=${MIN_EVENTS_06}"
echo "[06A-RUN] Code=${code_file}"

Rscript --vanilla "$code_file" "$task_id"