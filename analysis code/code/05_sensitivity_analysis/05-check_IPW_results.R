#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 05_sensitivity_analysis/05-check_IPW_results.R
## DATE    : 21-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • Post-run completeness check for ALL Stage 05 IPW array jobs:
##       - 05A: IPW score chunks
##       - 05B: IPW weight chunks
##       - 05C (level):   level analysis result chunks
##       - 05C (decline): decline analysis result chunks
##   • Loads manifest_ipw.rds to determine the EXACT task → chunk mapping used
##     by the array scripts, then checks which expected output chunks are missing.
##   • Prints paste-ready qsub lines for re-submission of any missing tasks.
##
## KEY RULE
##   • DO NOT treat ipw_chunk_id as task_id.
##     task_id is the row index (task_index) in manifest_ipw.rds.
##     The mapping is: task_index → ipw_chunk_id → output filename.
##
## PIPELINE POSITION
##   • Stage 05: Sensitivity Analysis (IPW) — QC/orchestration helper
##   • Run after any 05A / 05B / 05C job arrays finish.
##
## TOGGLE (ENV VAR)
##   • IPW_CHECK_TARGET : controls which stage(s) to check
##       "scores"   → 05A IPW score chunks only
##       "weights"  → 05B IPW weight chunks only
##       "level"    → 05C level result chunks only
##       "decline"  → 05C decline result chunks only
##       "inputs"   → scores + weights (05A + 05B)
##       "results"  → level + decline (05C level + 05C decline)
##       "all"      → all four stages  [default]
##
## JOB SCRIPT NAMES (ENV VARS, optional)
##   • SCORES_JOB_SH  : 05A bash script  [default: 05A_IPW_scores.sh]
##   • WEIGHTS_JOB_SH : 05B bash script  [default: 05B_IPW_weights.sh]
##   • LEVEL_JOB_SH   : 05C level bash script   [default: 05C_IPW_analysis_level.sh]
##   • DECLINE_JOB_SH : 05C decline bash script [default: 05C_IPW_analysis_decline.sh]
##
## REQUIRED ENV VARS
##   • MULTIVERSE_CODE_ROOT  (set by scc_env.sh)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(fs)
})

# -------------------------
# Locate & source helpers
# -------------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

io_path <- fs::path(code_root, "utils", "io_helpers.R")
if (!fs::file_exists(io_path)) stop("[FATAL] io_helpers.R not found: ", io_path)
source(io_path)

PATHS <- load_paths()

# -------------------------
# Runtime toggles
# -------------------------
VALID_TARGETS <- c("scores", "weights", "level", "decline", "inputs", "results", "all")

IPW_CHECK_TARGET <- tolower(Sys.getenv("IPW_CHECK_TARGET", unset = "all"))
if (!IPW_CHECK_TARGET %in% VALID_TARGETS) {
  stop("[FATAL] IPW_CHECK_TARGET must be one of: ",
       paste(VALID_TARGETS, collapse = ", "),
       ". Got: ", IPW_CHECK_TARGET)
}

SCORES_JOB_SH  <- Sys.getenv("SCORES_JOB_SH",  unset = "05A_IPW_scores.sh")
WEIGHTS_JOB_SH <- Sys.getenv("WEIGHTS_JOB_SH", unset = "05B_IPW_weights.sh")
LEVEL_JOB_SH   <- Sys.getenv("LEVEL_JOB_SH",   unset = "05C_IPW_analysis_level.sh")
DECLINE_JOB_SH <- Sys.getenv("DECLINE_JOB_SH", unset = "05C_IPW_analysis_decline.sh")

host <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")
log_info("Host=", host, " | pid=", Sys.getpid(),
         " | IPW_CHECK_TARGET=", IPW_CHECK_TARGET)
log_info("SCORES_JOB_SH=",  SCORES_JOB_SH,
         " | WEIGHTS_JOB_SH=", WEIGHTS_JOB_SH)
log_info("LEVEL_JOB_SH=",   LEVEL_JOB_SH,
         " | DECLINE_JOB_SH=", DECLINE_JOB_SH)

# -------------------------
# Load manifest
# -------------------------
manifest_path <- get_path("stage_02", "manifest_ipw", paths = PATHS)

if (!fs::file_exists(manifest_path)) {
  stop("[FATAL] manifest_ipw.rds not found: ", manifest_path)
}

log_info("Loading manifest: ", manifest_path)
manifest <- readRDS(manifest_path)
if (!is.data.table(manifest)) setDT(manifest)

required_cols <- c("task_index", "ipw_chunk_id")
missing_cols  <- setdiff(required_cols, names(manifest))
if (length(missing_cols)) {
  stop("[FATAL] manifest_ipw.rds missing required columns: ",
       paste(missing_cols, collapse = ", "))
}

setorder(manifest, task_index)
n_tasks <- nrow(manifest)
log_info("Manifest loaded: ", n_tasks, " tasks | chunk IDs ",
         min(manifest$ipw_chunk_id), "–", max(manifest$ipw_chunk_id))

# ===================================================
# Helper: collapse integer vector into SGE range strings
# e.g. c(1,2,3,7,8,12) → c("1-3", "7-8", "12")
# ===================================================
.collapse_to_ranges <- function(ids) {
  if (!length(ids)) return(character(0))
  ids    <- sort(unique(ids))
  gaps   <- c(TRUE, diff(ids) != 1L)
  grp    <- cumsum(gaps)
  splits <- split(ids, grp)
  vapply(splits, function(x) {
    if (length(x) == 1L) as.character(x)
    else sprintf("%d-%d", x[1L], x[length(x)])
  }, character(1L))
}

# ===================================================
# Core checker function
# ===================================================
check_ipw_stage <- function(stage_label, chunks_dir, file_prefix, job_script,
                            manifest_dt) {
  cat("\n")
  cat("=====================================================================\n")
  cat(sprintf("Stage: %s\n",          stage_label))
  cat(sprintf("Chunks dir: %s\n",     chunks_dir))
  cat(sprintf("Job script: %s\n",     job_script))
  cat(sprintf("Expected tasks: 1..%d\n", nrow(manifest_dt)))
  cat("=====================================================================\n")
  
  if (!fs::dir_exists(chunks_dir)) {
    cat(sprintf("[WARN] Chunks directory does not exist: %s\n\n", chunks_dir))
    return(invisible(NULL))
  }
  
  expected_files <- manifest_dt[,
                                fs::path(chunks_dir,
                                         sprintf("%s_%04d.rds", file_prefix, as.integer(ipw_chunk_id)))
  ]
  
  exists_vec       <- fs::file_exists(expected_files)
  n_complete       <- sum(exists_vec)
  n_missing        <- sum(!exists_vec)
  missing_task_ids <- manifest_dt$task_index[!exists_vec]
  
  cat(sprintf("Completed: %d / %d  (%.1f%%)\n",
              n_complete, n_tasks, 100 * n_complete / n_tasks))
  cat(sprintf("Missing:   %d / %d\n", n_missing, n_tasks))
  
  if (!n_missing) {
    cat("[OK] All chunks present — no resubmission needed.\n\n")
    return(invisible(NULL))
  }
  
  missing_chunk_ids <- manifest_dt$ipw_chunk_id[!exists_vec]
  cat(sprintf("\n[INFO] Missing task IDs (first 20 shown): %s%s\n",
              paste(head(missing_task_ids, 20), collapse = ", "),
              if (n_missing > 20) sprintf(" ... [+%d more]", n_missing - 20) else ""))
  cat(sprintf("[INFO] Corresponding chunk IDs (first 20): %s%s\n",
              paste(head(missing_chunk_ids, 20), collapse = ", "),
              if (n_missing > 20) " ..." else ""))
  
  cat("\n##### Paste-ready qsub lines for re-submission #####\n")
  ranges <- .collapse_to_ranges(missing_task_ids)
  for (r in ranges) {
    cat(sprintf("qsub -t %s %s\n", r, job_script))
  }
  cat("\n")
  
  invisible(missing_task_ids)
}

# ===================================================
# Resolve all stage directories
# ===================================================
SCORES_CHUNKS_DIR  <- get_path("stage_05", "ipw_scores_chunks",      paths = PATHS)
WEIGHTS_CHUNKS_DIR <- get_path("stage_05", "weights_chunks",          paths = PATHS)
LEVEL_CHUNKS_DIR   <- get_path("stage_05", "level_results_chunks",   paths = PATHS)
DECLINE_CHUNKS_DIR <- get_path("stage_05", "decline_results_chunks", paths = PATHS)

# ===================================================
# Decide which stages to run based on toggle
# ===================================================
run_scores  <- IPW_CHECK_TARGET %in% c("scores",  "inputs", "all")
run_weights <- IPW_CHECK_TARGET %in% c("weights", "inputs", "all")
run_level   <- IPW_CHECK_TARGET %in% c("level",   "results", "all")
run_decline <- IPW_CHECK_TARGET %in% c("decline", "results", "all")

if (run_scores) {
  check_ipw_stage(
    stage_label = "05A (IPW scores)",
    chunks_dir  = SCORES_CHUNKS_DIR,
    file_prefix = "ipw_scores_chunk",
    job_script  = SCORES_JOB_SH,
    manifest_dt = manifest
  )
}

if (run_weights) {
  check_ipw_stage(
    stage_label = "05B (IPW weights)",
    chunks_dir  = WEIGHTS_CHUNKS_DIR,
    file_prefix = "ipw_weights_chunk",
    job_script  = WEIGHTS_JOB_SH,
    manifest_dt = manifest
  )
}

if (run_level) {
  check_ipw_stage(
    stage_label = "05C (level results)",
    chunks_dir  = LEVEL_CHUNKS_DIR,
    file_prefix = "level_ipw_full_chunk",
    job_script  = LEVEL_JOB_SH,
    manifest_dt = manifest
  )
}

if (run_decline) {
  check_ipw_stage(
    stage_label = "05C (decline results)",
    chunks_dir  = DECLINE_CHUNKS_DIR,
    file_prefix = "decline_ipw_full_chunk",
    job_script  = DECLINE_JOB_SH,
    manifest_dt = manifest
  )
}

cat("[DONE] 05-check_IPW_results.R completed.\n")