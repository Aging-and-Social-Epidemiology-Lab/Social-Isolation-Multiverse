#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/03C-check_results.R
## DATE    : 15-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • Post-run completeness check for Stage 03 array analyses (03A + 03B):
##       1) Rebuild the EXACT Stage 03 task manifest used by 03A/03B
##          (FULL chunk manifest + optional LIT file; ordering must match)
##       2) For each manifest row (task_id), check whether expected output exists:
##            - level_<cutoff>_<source>_chunk_<####>.rds   (or .rds.xz)
##            - decline_<cutoff>_<source>_chunk_<####>.rds (or .rds.xz)
##       3) Print paste-ready qsub lines for re-submission using task_id
##
## KEY RULE
##   • DO NOT treat chunk_id as task_id.
##     task_id is the row index of the Stage 03 manifest (after ordering).
##
## PIPELINE POSITION
##   • Stage 03: Main Analysis (QC / orchestration helper)
##   • Expected to be run once AFTER 03A/03B job arrays finish.
##
## CONFIG / I-O CONTRACT
##   • Uses:
##       - 03_main_analysis/config.R      (CONFIG paths + env handling)
##       - 03_main_analysis/helpers.R     (build_task_manifest)
##       - code/utils/io_helpers.R        (load_paths/get_path/log_* helpers)
##
## OPTIONAL ENV VARS
##   • ONLY_SOURCE: "", "full", "lit"
##       - If unset, defaults to "" (check BOTH sources).
##       - If set, limits checks to that source and prints resub lines accordingly.
##   • LEVEL_JOB_SH:   job script to resubmit level tasks (default: 03A_level.sh)
##   • DECLINE_JOB_SH: job script to resubmit decline tasks (default: 03B_decline.sh)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(fs)
})

# --------------------
# Locate config/helpers
# --------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

cfg_path <- fs::path(code_root, "03_main_analysis", "main_analysis_config.R")
hlp_path <- fs::path(code_root, "03_main_analysis", "main_analysis_helpers.R")

if (!fs::file_exists(cfg_path) || !fs::file_exists(hlp_path)) {
  stop("[FATAL] Missing Stage 03 files:\n",
       "  config.R exists:  ", fs::file_exists(cfg_path), "\n",
       "  helpers.R exists: ", fs::file_exists(hlp_path), "\n",
       "  Looked in: ", fs::path(code_root, "03_main_analysis"))
}

source(cfg_path)
source(hlp_path)

# ------------------------
# Job script names (for qsub lines)
# ------------------------
LEVEL_JOB_SH   <- Sys.getenv("LEVEL_JOB_SH",   unset = "03A_cognitive_level.sh")
DECLINE_JOB_SH <- Sys.getenv("DECLINE_JOB_SH", unset = "03B_cognitive_decline.sh")

host <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")
log_info("Host=", host, " | pid=", Sys.getpid(),
         " | ONLY_SOURCE=", ifelse(nzchar(CONFIG$only_source), CONFIG$only_source, "[both]"),
         " | LEVEL_JOB_SH=", LEVEL_JOB_SH,
         " | DECLINE_JOB_SH=", DECLINE_JOB_SH)

# ------------------------
# Build SAME Stage 03 task manifest as 03A/03B
# ------------------------
task_manifest <- build_task_manifest(
  manifest_full_path = CONFIG$manifest_full,
  lit_scores_path    = CONFIG$scores_literature,
  only_source        = CONFIG$only_source
)

log_info("N_TASKS=", nrow(task_manifest))
log_info("Task manifest summary:")
print(task_manifest[, .N, by = .(source_tag, cutoff)][order(source_tag, cutoff)])

# ---------------------------------------------------------
# Helper: expected output path (mirrors 03A/03B naming)
# ---------------------------------------------------------
expected_outfile <- function(analysis, results_dir, cutoff, source_tag, chunk_id) {
  stopifnot(analysis %in% c("level", "decline"))
  fs::path(
    results_dir,
    sprintf("%s_%s_%s_chunk_%04d.rds", analysis, cutoff, source_tag, as.integer(chunk_id))
  )
}

# ---------------------------------------------------------
# Helper: check outputs using manifest row index as task_id
# ---------------------------------------------------------
check_analysis <- function(analysis, results_dir, job_script, manifest_dt) {
  stopifnot(analysis %in% c("level", "decline"))
  
  if (!dir.exists(results_dir)) {
    cat(sprintf("[WARN] Results directory not found for %s: %s\n\n", analysis, results_dir))
    return(invisible(NULL))
  }
  
  expected_rds <- manifest_dt[, expected_outfile(
    analysis     = analysis,
    results_dir  = results_dir,
    cutoff       = cutoff,
    source_tag   = source_tag,
    chunk_id     = chunk_id
  )]
  
  expected_xz <- paste0(expected_rds, ".xz")
  
  exists_any <- file.exists(expected_rds) | file.exists(expected_xz)
  missing_task_ids <- which(!exists_any)
  
  cat("=====================================================================\n")
  cat(sprintf("Analysis: %s\n", analysis))
  cat(sprintf("Results dir: %s\n", results_dir))
  cat(sprintf("Expected tasks: 1..%d\n", nrow(manifest_dt)))
  cat(sprintf("Completed tasks: %d\n", sum(exists_any)))
  cat(sprintf("Missing tasks:   %d\n", length(missing_task_ids)))
  cat("=====================================================================\n")
  
  if (!length(missing_task_ids)) {
    cat("[OK] No missing tasks detected.\n\n")
    return(invisible(NULL))
  }
  
  cat("[INFO] Missing task IDs:\n")
  cat(paste(missing_task_ids, collapse = ", "), "\n\n")
  
  cat("##### Pasteable qsub lines for re-submission #####\n")
  for (id in missing_task_ids) {
    cat(sprintf("qsub -t %d %s\n", id, job_script))
  }
  cat("\n\n")
  
  invisible(NULL)
}

# -------------------------------------
# Run checks for both Level and Decline
# -------------------------------------
check_analysis("level",   CONFIG$results_dir_level,   LEVEL_JOB_SH,   task_manifest)
check_analysis("decline", CONFIG$results_dir_decline, DECLINE_JOB_SH, task_manifest)

cat("[DONE] 03C-check_results.R completed.\n")