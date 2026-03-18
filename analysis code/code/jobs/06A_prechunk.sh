#!/bin/bash -l
#$ -P gly-ukb
#$ -N SPEC06PRE
#$ -j y
#$ -pe omp 1
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/06_specification_analysis"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/06_specification_analysis"

# Run once per ANALYSIS_LABEL (level, decline) BEFORE submitting 06A_run.sh.
# Example:
#   qsub -v ANALYSIS_LABEL=level   06A_prechunk.sh
#   qsub -v ANALYSIS_LABEL=decline 06A_prechunk.sh

set -euo pipefail
module load R/4.4.0

source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/06_specification_analysis/06A-analyze_specifications.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# ---------------------------------------------------------
# ANALYSIS_LABEL must be set  -- no default (fail loudly)
# ---------------------------------------------------------
if [[ -z "${ANALYSIS_LABEL:-}" ]]; then
  echo "[FATAL] ANALYSIS_LABEL is required for prechunk mode." >&2
  echo "        Example: qsub -v ANALYSIS_LABEL=level 06A_prechunk.sh" >&2
  exit 2
fi

if [[ "${ANALYSIS_LABEL}" != "level" && "${ANALYSIS_LABEL}" != "decline" ]]; then
  echo "[FATAL] ANALYSIS_LABEL must be 'level' or 'decline'; got '${ANALYSIS_LABEL}'." >&2
  exit 2
fi

# ---------------------------------------------------------
# Runtime controls (all optional)
# ---------------------------------------------------------
export PRECHUNK_ONLY="TRUE"
export ANALYSIS_LABEL="${ANALYSIS_LABEL}"
export META_CHUNK_SIZE="${META_CHUNK_SIZE:-2000000}"
export CF_SCENARIO_06="${CF_SCENARIO_06:-min_obs}"
export MODEL_TYPE_06="${MODEL_TYPE_06:-expanded}"
export SOURCE_TAG_06="${SOURCE_TAG_06:-full}"

echo "[06A-PRE] Host=$(hostname)"
echo "[06A-PRE] Job=${JOB_ID:-NA} | NSLOTS=${NSLOTS:-NA}"
echo "[06A-PRE] ANALYSIS_LABEL=${ANALYSIS_LABEL}"
echo "[06A-PRE] META_CHUNK_SIZE=${META_CHUNK_SIZE}"
echo "[06A-PRE] CF_SCENARIO_06=${CF_SCENARIO_06} | MODEL_TYPE_06=${MODEL_TYPE_06} | SOURCE_TAG_06=${SOURCE_TAG_06}"
echo "[06A-PRE] Code=${code_file}"

Rscript --vanilla "$code_file"