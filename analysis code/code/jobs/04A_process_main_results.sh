#!/bin/bash -l
#$ -P gly-ukb
#$ -N PROCESS_MAIN
#$ -j y
#$ -pe omp 8
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/04_results"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/04_results"

set -euo pipefail
module load R/4.4.0

# Load pipeline env (sets MULTIVERSE_CODE_ROOT, MULTIVERSE_OUT_ROOT, PATHS_YML, PARAMS_YML, NWORKERS, thread caps)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="${MULTIVERSE_CODE_ROOT}/04_results/04A-process_results.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# Within-R parallelism for file ingestion
export NWORKERS="${NSLOTS:-1}"

echo "[04A] Host=$(hostname)"
echo "[04A] Job=${JOB_ID:-NA} | NSLOTS=${NSLOTS:-NA} | NWORKERS=${NWORKERS}"
echo "[04A] CODE=${code_file}"
echo "[04A] OUT_ROOT=${MULTIVERSE_OUT_ROOT}"

Rscript --vanilla "$code_file"