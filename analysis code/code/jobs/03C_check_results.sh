#!/bin/bash -l
#$ -P gly-ukb
#$ -N STAGE03CHK
#$ -j y
#$ -pe omp 1
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/03_main_analysis_checks"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/03_main_analysis_checks"

# This script is meant to be submitted as follows:
# qsub -hold_jid 123456,123457 03C-check_results.sh
#
# where jobs 123456 & 123457 could be actively running
# level and decline (main) analyses... such that
# the check script will only be run after main analyses
# are completed.

set -euo pipefail
module load R/4.4.0

# Load pipeline env (paths.yml, PARAMS_YML, MULTIVERSE_CODE_ROOT, thread pinning, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

# Where the check script lives
code_file="${MULTIVERSE_CODE_ROOT}/03_main_analysis/03C-check_results.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

# Optional: tell 03C what to print in the resubmission lines
export LEVEL_JOB_SH="${LEVEL_JOB_SH:-03A_cognitive_level.sh}"
export DECLINE_JOB_SH="${DECLINE_JOB_SH:-03B_cognitive_decline.sh}"

# Optional: restrict checks to a source ("", "full", "lit")
export ONLY_SOURCE="${ONLY_SOURCE:-}"

echo "[STAGE03CHK] Host=$(hostname)"
echo "[STAGE03CHK] Job=${JOB_ID:-NA} | NSLOTS=${NSLOTS:-NA}"
echo "[STAGE03CHK] ONLY_SOURCE=${ONLY_SOURCE:-[both]}"
echo "[STAGE03CHK] LEVEL_JOB_SH=${LEVEL_JOB_SH} | DECLINE_JOB_SH=${DECLINE_JOB_SH}"

Rscript --vanilla "$code_file"