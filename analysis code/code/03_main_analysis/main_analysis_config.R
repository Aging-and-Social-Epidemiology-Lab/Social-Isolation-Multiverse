#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/config.R
## DATE    : 13-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   * Centralize Stage 03 configuration for cognitive level/decline analyses by:
##       1) Loading centralized pipeline configs (paths.yml, analysis_params.yml)
##       2) Resolving Stage 02 input paths and Stage 03 output directories
##       3) Defining runtime toggles (ONLY_SOURCE, NWORKERS) and defaults
##       4) Enforcing SCC-safe thread settings for reproducibility
##
## PIPELINE POSITION
##   * Stage 03: Main Analysis (LMM-based coefficient extraction / g-computation core)
##   * Downstream consumers:
##       - 03A-analyze_cognitive_level.R
##       - 03B-analyze_cognitive_decline.R
##
## PIPELINE / CONFIG (NEW STRUCTURE)
##   * Uses centralized pipeline configuration:
##       - config/paths.yml           (raw inputs + stage outputs)
##       - config/analysis_params.yml (analysis defaults + filters)
##       - code/utils/io_helpers.R    (standardized pathing, I/O, logging)
##
## REQUIRED ENVIRONMENT VARIABLES
##   * Typically set by config/scc_env.sh or ~/.Renviron:
##       - MULTIVERSE_CODE_ROOT   (e.g., /restricted/projectnb/gly-ukb/multiverse/code)
##       - MULTIVERSE_OUT_ROOT    (optional override of paths.yml out_root)
##       - PATHS_YML              (optional override of config/paths.yml location)
##       - PARAMS_YML             (optional override of config/analysis_params.yml)
##
## OPTIONAL RUNTIME TOGGLES (ENV VARS)
##   * ONLY_SOURCE:  "", "full", or "lit" (default: "" = both)
##   * NWORKERS:     integer workers for PSOCK cluster (default: NSLOTS/SLURM_CPUS_PER_TASK)
##
## OUTPUT
##   * This file writes no analysis outputs; it constructs an in-memory CONFIG list:
##       - Stage 02 input paths (analytic datasets, manifests, lit scores)
##       - Stage 03 output directories (level/decline results + optional checks)
##
## ASSUMPTIONS
##   * paths.yml keys referenced by Stage 03 exist and are consistent with the pipeline
##   * io_helpers.R provides: load_paths(), load_params(), get_path(), log_*(), etc.
##   * SCC environment variables NSLOTS/SLURM_CPUS_PER_TASK reflect allocated cores
##
#################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(fs)
})

# -----------------------
# Locate & source helpers
# -----------------------
.code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(.code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set. Point it to your code root, e.g.\n",
       "  /restricted/projectnb/gly-ukb/multiverse/code")
}

.io_helpers_path <- fs::path(.code_root, "utils", "io_helpers.R")
if (!fs::file_exists(.io_helpers_path)) {
  stop("[FATAL] io_helpers.R not found at: ", .io_helpers_path)
}
source(.io_helpers_path)

# -----------------------
# Load YAML configurations
# -----------------------
PATHS  <- load_paths()
PARAMS <- load_params()

# -----------------------
# ONLY_SOURCE handling
# -----------------------
.only_source_raw <- tolower(Sys.getenv("ONLY_SOURCE", ""))
.only_source_ok  <- .only_source_raw %in% c("", "full", "lit")
if (!.only_source_ok) {
  log_warn("ONLY_SOURCE must be one of: '', 'full', 'lit'. Got: ", .only_source_raw,
           "  -> defaulting to '' (both).")
  .only_source_raw <- ""
}

# -----------------------
# Workers + compression
# -----------------------
.nworkers <- get_n_workers(default = 1)

.compress <- "xz"
if (!is.null(PARAMS$computation$io$compression) && nzchar(PARAMS$computation$io$compression)) {
  .compress <- PARAMS$computation$io$compression
}

.validate_after_write <- FALSE
if (!is.null(PARAMS$computation$io$validate_after_write)) {
  .validate_after_write <- isTRUE(PARAMS$computation$io$validate_after_write)
}

# -----------------------
# Stage 03 paths
# -----------------------
CONFIG <- list(
  paths  = PATHS,
  params = PARAMS,
  
  # Filters
  only_source = .only_source_raw,
  
  # Compute
  nworkers = .nworkers,
  compress = .compress,
  validate_after_write = .validate_after_write,
  
  # Stage 02 inputs
  hrs_analytic        = get_path("stage_02", "hrs_analytic", paths = PATHS),
  hrs_analytic_lagged = get_path("stage_02", "hrs_analytic_lagged", paths = PATHS),
  scores_literature   = get_path("stage_02", "scores_literature", paths = PATHS),
  manifest_full       = get_path("stage_02", "manifest_full", paths = PATHS),
  
  # Stage 03 outputs
  results_dir_level   = get_path("stage_03", "level_results",   paths = PATHS, create_dir = TRUE),
  results_dir_decline = get_path("stage_03", "decline_results", paths = PATHS, create_dir = TRUE),
  
  # Optional checks dirs (if you want to write diagnostics later)
  checks_dir_level    = get_path("stage_03", "level_checks",    paths = PATHS, create_dir = TRUE),
  checks_dir_decline  = get_path("stage_03", "decline_checks",  paths = PATHS, create_dir = TRUE)
)

# -----------------------
# Thread hygiene (single-thread BLAS etc.)
# -----------------------
setup_thread_safety()

# -----------------------
# Lightweight validation
# -----------------------
if (!file.exists(CONFIG$hrs_analytic)) {
  log_warn("HRS analytic file not found: ", CONFIG$hrs_analytic)
}
if (!file.exists(CONFIG$hrs_analytic_lagged)) {
  log_warn("HRS analytic lagged file not found: ", CONFIG$hrs_analytic_lagged)
}
if (!file.exists(CONFIG$scores_literature)) {
  log_warn("Literature scores file not found: ", CONFIG$scores_literature)
}
if (!file.exists(CONFIG$manifest_full)) {
  log_warn("Manifest full file not found: ", CONFIG$manifest_full)
}