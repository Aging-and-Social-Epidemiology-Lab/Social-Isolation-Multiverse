#!/bin/bash -l
#$ -P gly-ukb
#$ -N SCORE-GEN
#$ -j y
#$ -pe omp 1
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/02_score_generation"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/02_score_generation"

set -euo pipefail
module load R/4.4.0

# Load pipeline env
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/02_score_generation/02C-compute_multiverse_scores.R"

export OUTPUT_MODE="${OUTPUT_MODE:-both}"
export CHUNK_SIZE="${CHUNK_SIZE:-1000}"

echo "[SCORE-GEN] Host=$(hostname)"
echo "[SCORE-GEN] Job=${JOB_ID:-NA} | Task=${SGE_TASK_ID:-NA} | NSLOTS=${NSLOTS:-NA}"
echo "[SCORE-GEN] OUTPUT_MODE=${OUTPUT_MODE} | CHUNK_SIZE=${CHUNK_SIZE}"

Rscript --vanilla "$code_file"