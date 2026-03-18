#!/bin/bash -l
#$ -P gly-ukb
#$ -N IPW05E
#$ -j y
#$ -pe omp 1
#$ -t 1-11
#$ -o "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/figures"
#$ -e "/restricted/projectnb/gly-ukb/multiverse/output/logs/05_sensitivity_analysis/figures"

# ------------------------------------------------------------------------------
# 05E_IPW_figures.sh
# SGE task array: tasks 1–11, one figure per task (PNG + PDF).
#
# Task map:
#   1  → Fig A1: Participant-level IPW density by year
#   2  → Fig A2: Per-score mean IPW density 1×2
#   3  → Fig A3: Per-score SD  IPW density 1×2
#   4  → Fig B1: Level  Δ–SE hexbin 2×2, min_obs
#   5  → Fig B2: Level  Δ–SE hexbin 2×2, min_max
#   6  → Fig B3: Decline Δ–SE hexbin 2×2, min_obs
#   7  → Fig B4: Decline Δ–SE hexbin 2×2, min_max
#   8  → Fig B5: Level  Δ  correlation 2×2
#   9  → Fig B6: Level  SE correlation 2×2
#  10  → Fig B7: Decline Δ  correlation 2×2
#  11  → Fig B8: Decline SE correlation 2×2
#
# Prerequisites:
#   • 05B weight chunks complete (or ipw_weight_summary.rds + ipw_weight_by_year.rds
#     already generated via the preprocessing block in 05E; see RUN_PREPROCESSING flag)
#   • 05D preprocessing complete (ipw_preprocessed_level.rds + ipw_preprocessed_decline.rds)
#
# Each task is single-core (no within-task parallelism for figure generation).
# The preprocessing block inside the R script uses NWORKERS if RUN_PREPROCESSING=TRUE,
# but that block should be disabled (FALSE) for normal task-array runs.
# ------------------------------------------------------------------------------

set -euo pipefail

module load R/4.4.0

# Load pipeline env (sets MULTIVERSE_CODE_ROOT, MULTIVERSE_OUT_ROOT,
# thread caps, NWORKERS default, etc.)
source "/restricted/projectnb/gly-ukb/multiverse/config/scc_env.sh"

# Ensure log directory exists
if [[ -n "${MULTIVERSE_OUT_ROOT:-}" ]]; then
  mkdir -p "${MULTIVERSE_OUT_ROOT}/logs/05_sensitivity_analysis" || true
fi

echo "============================================================"
echo "[05E] Host:     $(hostname)"
echo "[05E] Job:      ${JOB_ID:-NA} | Task: ${SGE_TASK_ID:-NA}"
echo "[05E] CODE ROOT: ${MULTIVERSE_CODE_ROOT:-NA}"
echo "[05E] OUT  ROOT: ${MULTIVERSE_OUT_ROOT:-NA}"
echo "============================================================"

# ── Optional runtime toggles (uncomment to override defaults) ─────────────────
# export IPW_SHOW_TITLES="FALSE"   # add ggtitle() to figures (default: FALSE)
# export IPW_USE_LOG_X="TRUE"      # log10 x-axis for weight density plots
# export IPW_YEAR_MIN="2012"       # earliest year in the year-density plot

code_file="${MULTIVERSE_CODE_ROOT}/05_sensitivity_analysis/05E-generate_IPW_figures.R"
if [[ ! -f "$code_file" ]]; then
  echo "[FATAL] R script not found: $code_file" >&2
  exit 2
fi

Rscript --vanilla "$code_file"

echo "[05E] Task ${SGE_TASK_ID:-NA} DONE"