#!/bin/bash
# config/scc_env.sh
# SCC environment configuration for multiverse analysis pipeline
# Source this file in all job submission scripts: source "${MULTIVERSE_CONFIG_DIR}/scc_env.sh"

# ==============
# PROJECT PATHS
# ==============
export MULTIVERSE_CODE_ROOT="/restricted/projectnb/gly-ukb/multiverse/code"
export MULTIVERSE_OUT_ROOT="/restricted/projectnb/gly-ukb/multiverse/output"
export MULTIVERSE_CONFIG_DIR="/restricted/projectnb/gly-ukb/multiverse/config"

# ====================
# CONFIGURATION FILES
# =====================
export PATHS_YML="${MULTIVERSE_CONFIG_DIR}/paths.yml"
export PARAMS_YML="${MULTIVERSE_CONFIG_DIR}/analysis_params.yml"

# Validate config files exist
if [[ ! -f "${PATHS_YML}" ]]; then
  echo "[ERROR] paths.yml not found: ${PATHS_YML}" >&2
  exit 1
fi

if [[ ! -f "${PARAMS_YML}" ]]; then
  echo "[WARNING] analysis_params.yml not found: ${PARAMS_YML}" >&2
fi

# =============================================
# THREAD SAFETY (Prevent CPU Oversubscription)
# =============================================
# Force all libraries to use single-threaded mode
# This is CRITICAL when running array jobs to prevent oversubscription
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export BLAS_NUM_THREADS=1
export LAPACK_NUM_THREADS=1

# ====================
# R-SPECIFIC SETTINGS
# ====================
# Maximum vector size (increase if needed)
export R_MAX_VSIZE=100Gb

# Disable R's own parallelization (we manage it explicitly)
export R_DEFAULT_PACKAGES="datasets,utils,grDevices,graphics,stats,methods"

# =========================
# PARALLELIZATION SETTINGS
# =========================
# Number of workers for R's parallel processing
# This will be used by scripts via Sys.getenv("NWORKERS")
# Defaults to NSLOTS (SGE) or SLURM_CPUS_PER_TASK if available
if [[ -n "${NSLOTS}" ]]; then
  export NWORKERS="${NSLOTS}"
elif [[ -n "${SLURM_CPUS_PER_TASK}" ]]; then
  export NWORKERS="${SLURM_CPUS_PER_TASK}"
else
  export NWORKERS=1
fi

echo "[ENV] NWORKERS set to: ${NWORKERS}"

# =================
# LOGGING SETTINGS
# =================
export LOG_LEVEL="INFO"  # DEBUG, INFO, WARNING, ERROR
export LOG_TIMESTAMP=true

# Log directory (created if doesn't exist)
export LOG_DIR="${MULTIVERSE_OUT_ROOT}/logs"
mkdir -p "${LOG_DIR}" 2>/dev/null || true

# ===========================================================
# STAGE-SPECIFIC SETTINGS (Can be overridden in job scripts)
# ===========================================================

# --- Stage 02: Score Generation ---
export SCORE_CHUNK_SIZE=5000  # Combinations per chunk

# --- Stage 03: Main Analysis ---
export ONLY_SOURCE=""  # "", "full", or "lit" - filter by source

# --- Stage 05: IPW Sensitivity ---
export IPW_BASELINE_YEAR=2010
export IPW_TRUNC_EPS=0.05  # Truncation quantile (5th/95th percentiles)
export IPW_SAVE_DIAG=true  # Save diagnostic outputs

# --- Stage 06: Specification Analysis ---
export CHUNK_ROWS_06=50000  # Rows per chunk for streaming models
export CF_SCENARIO="min_obs"  # Counterfactual scenario filter
export MODEL_TYPE="expanded"  # Model type filter
export SOURCE_TAG="full"      # Source filter (full/lit)

# =================
# HELPER FUNCTIONS
# =================

# Function: Get task ID from SGE or SLURM
get_task_id() {
  local task_id=""
  
  # Try SGE_TASK_ID first
  if [[ -n "${SGE_TASK_ID}" ]] && [[ "${SGE_TASK_ID}" != "undefined" ]]; then
    task_id="${SGE_TASK_ID}"
  # Try SLURM_ARRAY_TASK_ID
  elif [[ -n "${SLURM_ARRAY_TASK_ID}" ]]; then
    task_id="${SLURM_ARRAY_TASK_ID}"
  # Try command line argument
  elif [[ -n "${1}" ]]; then
    task_id="${1}"
  else
    echo "[ERROR] Cannot determine task ID. Set SGE_TASK_ID, SLURM_ARRAY_TASK_ID, or pass as argument." >&2
    return 1
  fi
  
  echo "${task_id}"
}

# Function: Validate required modules are loaded
check_modules() {
  if ! module list 2>&1 | grep -q "R/"; then
    echo "[WARNING] R module not loaded. Load with: module load R/4.4.0" >&2
  fi
}

# Function: Print environment summary
print_env_summary() {
  echo "========================================================"
  echo "MULTIVERSE PIPELINE ENVIRONMENT"
  echo "========================================================"
  echo "Code root:   ${MULTIVERSE_CODE_ROOT}"
  echo "Output root: ${MULTIVERSE_OUT_ROOT}"
  echo "Config dir:  ${MULTIVERSE_CONFIG_DIR}"
  echo "--------------------------------------------------------"
  echo "Workers:     ${NWORKERS}"
  echo "Hostname:    $(hostname)"
  echo "Job ID:      ${JOB_ID:-N/A}"
  echo "Task ID:     ${SGE_TASK_ID:-${SLURM_ARRAY_TASK_ID:-N/A}}"
  echo "========================================================"
}

# ===============
# INITIALIZATION
# ===============

# Check modules (warning only, don't fail)
check_modules

# Print summary if in interactive mode
if [[ -n "${PS1-}" ]] || [[ "${VERBOSE_ENV:-}" == "true" ]]; then
  print_env_summary
fi

# Export helper functions (so they're available in subshells)
export -f get_task_id
export -f check_modules
export -f print_env_summary