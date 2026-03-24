#!/bin/bash -l
#$ -P gly-ukb
#$ -N EXTRACT_MANUSCRIPT
#$ -j y
#$ -pe omp 4
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/04_results"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/04_results"

set -euo pipefail
module load R/4.4.0

# Load pipeline env
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

code_file="/restricted/projectnb/gly-ukb/multiverse/code/04_results/04-extract_manuscript_results.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# Primary counterfactual for extraction script
export CF_SCENARIO="min_obs"

echo "[04-EXTRACT] Host=$(hostname)"
echo "[04-EXTRACT] Job=${JOB_ID:-NA} | NSLOTS=${NSLOTS:-NA}"
echo "[04-EXTRACT] CODE=${code_file}"
echo "[04-EXTRACT] OUT_ROOT=${MULTIVERSE_OUT_ROOT}"
echo "[04-EXTRACT] PATHS_YML=${PATHS_YML}"
echo "[04-EXTRACT] CF_SCENARIO=${CF_SCENARIO}"

Rscript --vanilla "$code_file"
