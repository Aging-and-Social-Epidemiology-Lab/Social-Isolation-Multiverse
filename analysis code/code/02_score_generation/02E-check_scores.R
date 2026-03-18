#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 02E-check_score_generation.R
## DATE    : 03-MAR-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   * Post-run completeness check for Stage 02 score generation:
##
##       FULL (02C -- array):
##         1) Load manifest_full.rds to reconstruct task_index -> {cutoff, chunk_id}
##            (same manifest used by 02C; task ordering must match exactly)
##         2) For each task, check expected chunk outputs in scores_full_chunks/:
##              - {cutoff}_full_chunk_{####}_raw.rds     (if OUTPUT_MODE raw|both)
##              - {cutoff}_full_chunk_{####}_derived.rds (if OUTPUT_MODE derived|both)
##              - {cutoff}_full_chunk_{####}_stats.rds   (always; in stats_chunks/)
##         3) Print paste-ready qsub re-submission lines by task_id
##
##       LIT (02D -- single node):
##         1) Check presence + validity of all 02D singleton outputs:
##              - scores_literature
##              - score_summary_stats
##              - score_index_full_vs_lit (.rds + .csv)
##              - manifest_ipw
##              - ipw_sampled_scores_meta
##              - ipw_sampled_scores_summary
##         2) Print status per file (no task IDs; 02D is not array-based)
##
## KEY RULE
##   * DO NOT treat chunk_id as task_id.
##     task_id is the row index of manifest_full (after ordering), matching 02C.
##
## PIPELINE POSITION
##   * Stage 02: Score Generation (QC / orchestration helper)
##   * Run interactively AFTER 02C array finishes (FULL check) and/or
##     AFTER 02D finishes (LIT check).
##
## CONFIG / I-O CONTRACT
##   * Uses:
##       - config/paths.yml         (all Stage 02 paths via get_path())
##       - code/utils/io_helpers.R  (load_paths, get_path, log_*, is_valid_rds)
##
## OPTIONAL ENV VARS
##   * CHECK_SOURCE : "full", "lit", or "" (default ""; checks both)
##   * OUTPUT_MODE  : "raw", "derived", or "both" (default "both")
##       - Controls which per-chunk file types are expected for FULL check.
##       - Should match the OUTPUT_MODE used when running 02C.
##   * SCORE_GEN_SH : job script name for qsub re-submission lines
##       - Default: "02C_score_generation.sh"
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(fs)
})

# --------------------
# Locate io_helpers
# --------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

io_helpers_path <- fs::path(code_root, "utils", "io_helpers.R")
if (!fs::file_exists(io_helpers_path)) {
  stop("[FATAL] io_helpers.R not found at: ", io_helpers_path)
}
source(io_helpers_path)

PATHS <- load_paths()

# --------------------
# ENV vars
# --------------------
CHECK_SOURCE_RAW <- tolower(Sys.getenv("CHECK_SOURCE", unset = ""))
if (!CHECK_SOURCE_RAW %in% c("", "full", "lit")) {
  log_warn("CHECK_SOURCE must be '', 'full', or 'lit'. Got: '", CHECK_SOURCE_RAW,
           "' -> defaulting to '' (both).")
  CHECK_SOURCE_RAW <- ""
}

OUTPUT_MODE_RAW <- tolower(Sys.getenv("OUTPUT_MODE", unset = "both"))
if (!OUTPUT_MODE_RAW %in% c("raw", "derived", "both")) {
  log_warn("OUTPUT_MODE must be 'raw', 'derived', or 'both'. Got: '", OUTPUT_MODE_RAW,
           "' -> defaulting to 'both'.")
  OUTPUT_MODE_RAW <- "both"
}

CHECK_RAW     <- OUTPUT_MODE_RAW %in% c("raw",     "both")
CHECK_DERIVED <- OUTPUT_MODE_RAW %in% c("derived", "both")

CHECK_FULL <- CHECK_SOURCE_RAW %in% c("", "full")
CHECK_LIT  <- CHECK_SOURCE_RAW %in% c("", "lit")

SCORE_GEN_SH <- Sys.getenv("SCORE_GEN_SH", unset = "02_score_generation.sh")

host <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")
log_info("Host=", host, " | pid=", Sys.getpid())
log_info("CHECK_SOURCE=", ifelse(nzchar(CHECK_SOURCE_RAW), CHECK_SOURCE_RAW, "[both]"),
         " | OUTPUT_MODE=", OUTPUT_MODE_RAW,
         " | SCORE_GEN_SH=", SCORE_GEN_SH)

# --------------------
# Stage 02 paths
# --------------------
manifest_full_path    <- get_path("stage_02", "manifest_full",              paths = PATHS)
scores_chunks_dir     <- get_path("stage_02", "scores_full_chunks",         paths = PATHS)
stats_chunks_dir      <- get_path("stage_02", "scores_full_stats_chunks",   paths = PATHS)

lit_scores_path       <- get_path("stage_02", "scores_literature",          paths = PATHS)
score_summary_path    <- get_path("stage_02", "score_summary_stats",        paths = PATHS)
score_index_rds_path  <- get_path("stage_02", "score_index_full_vs_lit",    paths = PATHS)
score_index_csv_path  <- get_path("stage_02", "score_index_full_vs_lit_csv",paths = PATHS)
manifest_ipw_path     <- get_path("stage_02", "manifest_ipw",               paths = PATHS)
ipw_meta_path         <- get_path("stage_02", "ipw_sampled_scores_meta",    paths = PATHS)
ipw_summary_path      <- get_path("stage_02", "ipw_sampled_scores_summary", paths = PATHS)

# ==============================================================================
# SECTION 1: FULL CHECK (02C array outputs)
# ==============================================================================

check_full_chunks <- function() {
  
  cat("=====================================================================\n")
  cat("FULL SCORE GENERATION CHECK (02C)\n")
  cat(sprintf("OUTPUT_MODE : %s  [raw=%s | derived=%s | stats=always]\n",
              OUTPUT_MODE_RAW, CHECK_RAW, CHECK_DERIVED))
  cat(sprintf("Chunks dir  : %s\n", scores_chunks_dir))
  cat(sprintf("Stats dir   : %s\n", stats_chunks_dir))
  cat("=====================================================================\n")
  
  # ---- Load manifest ----
  if (!file.exists(manifest_full_path)) {
    cat(sprintf("[FATAL] manifest_full not found: %s\n", manifest_full_path))
    cat("  Run 02C for at least one task first to generate the manifest.\n\n")
    return(invisible(NULL))
  }
  
  manifest <- tryCatch(readRDS(manifest_full_path), error = function(e) {
    cat(sprintf("[FATAL] Could not read manifest_full: %s\n", e$message))
    NULL
  })
  if (is.null(manifest)) return(invisible(NULL))
  
  setDT(manifest)
  
  # Normalize: ensure task_index column (may be rowid_to_column output or .I)
  if (!"task_index" %in% names(manifest)) {
    manifest[, task_index := .I]
    log_warn("manifest_full has no task_index column; using row position as task_id.")
  }
  if (!"cutoff"   %in% names(manifest)) stop("[FATAL] manifest_full missing 'cutoff' column.")
  if (!"chunk_id" %in% names(manifest)) stop("[FATAL] manifest_full missing 'chunk_id' column.")
  
  manifest[, cutoff   := as.character(cutoff)]
  manifest[, chunk_id := as.integer(chunk_id)]
  
  n_tasks <- nrow(manifest)
  cat(sprintf("Manifest tasks : %d\n", n_tasks))
  print(manifest[, .N, by = .(cutoff)][order(cutoff)])
  cat("\n")
  
  if (!dir.exists(scores_chunks_dir)) {
    cat(sprintf("[WARN] Chunks directory not found: %s\n\n", scores_chunks_dir))
  }
  if (!dir.exists(stats_chunks_dir)) {
    cat(sprintf("[WARN] Stats directory not found: %s\n\n", stats_chunks_dir))
  }
  
  # ---- Build expected paths per task ----
  # Returns TRUE if ALL required files for that task exist (with .xz fallback)
  file_ok <- function(path) file.exists(path) | file.exists(paste0(path, ".xz"))
  
  task_status <- manifest[, {
    raw_path     <- fs::path(scores_chunks_dir,
                             sprintf("%s_full_chunk_%04d_raw.rds",     cutoff, chunk_id))
    derived_path <- fs::path(scores_chunks_dir,
                             sprintf("%s_full_chunk_%04d_derived.rds", cutoff, chunk_id))
    stats_path   <- fs::path(stats_chunks_dir,
                             sprintf("%s_full_chunk_%04d_stats.rds",   cutoff, chunk_id))
    
    ok_raw     <- if (CHECK_RAW)     file_ok(raw_path)     else TRUE
    ok_derived <- if (CHECK_DERIVED) file_ok(derived_path) else TRUE
    ok_stats   <- file_ok(stats_path)
    
    complete <- ok_raw & ok_derived & ok_stats
    
    .(task_index = task_index,
      cutoff     = cutoff,
      chunk_id   = chunk_id,
      ok_raw     = ok_raw,
      ok_derived = ok_derived,
      ok_stats   = ok_stats,
      complete   = complete)
  }]
  
  # ---- Summary by file type ----
  cat(sprintf("Tasks with raw     present : %d / %d\n",
              if (CHECK_RAW) sum(task_status$ok_raw) else NA_integer_, n_tasks))
  cat(sprintf("Tasks with derived present : %d / %d\n",
              if (CHECK_DERIVED) sum(task_status$ok_derived) else NA_integer_, n_tasks))
  cat(sprintf("Tasks with stats   present : %d / %d\n",
              sum(task_status$ok_stats), n_tasks))
  cat(sprintf("Tasks fully complete       : %d / %d\n",
              sum(task_status$complete), n_tasks))
  cat("\n")
  
  # ---- Missing by cutoff ----
  missing_dt <- task_status[complete == FALSE]
  if (!nrow(missing_dt)) {
    cat("[OK] No missing tasks detected for FULL score generation.\n\n")
    return(invisible(task_status))
  }
  
  cat(sprintf("[INFO] Missing tasks by cutoff:\n"))
  print(missing_dt[, .N, by = cutoff][order(cutoff)])
  cat("\n")
  
  # ---- Detail: which file type is missing per task ----
  if (CHECK_RAW | CHECK_DERIVED) {
    cat("[INFO] Missing file breakdown (first 20 incomplete tasks):\n")
    show_dt <- head(missing_dt, 20L)
    show_dt[, missing_files := paste(
      c(if (CHECK_RAW     && !ok_raw)     "raw"     else NULL,
        if (CHECK_DERIVED && !ok_derived) "derived" else NULL,
        if (!ok_stats) "stats" else NULL),
      collapse = ", "
    ), by = seq_len(nrow(show_dt))]
    print(show_dt[, .(task_index, cutoff, chunk_id, missing_files)])
    cat("\n")
  }
  
  # ---- Pasteable qsub lines ----
  cat("##### Pasteable qsub lines for re-submission #####\n")
  for (tid in missing_dt$task_index) {
    cat(sprintf("qsub -t %d %s\n", tid, SCORE_GEN_SH))
  }
  cat("\n")
  
  invisible(task_status)
}

# ==============================================================================
# SECTION 2: LIT CHECK (02D single-node outputs)
# ==============================================================================

check_lit_outputs <- function() {
  
  cat("=====================================================================\n")
  cat("LITERATURE / SUPPLEMENTAL CHECK (02D)\n")
  cat("  (02D is not array-based; checking single-file outputs only)\n")
  cat("=====================================================================\n")
  
  # Each entry: label, path, required (TRUE = hard fail if missing)
  file_checks <- list(
    list(label = "Literature scores (02D step 1)",     path = lit_scores_path,      rds = TRUE,  required = TRUE),
    list(label = "Combined FULL stats (02D step 2)",   path = score_summary_path,   rds = TRUE,  required = TRUE),
    list(label = "Score index RDS (02D step 3)",       path = score_index_rds_path, rds = TRUE,  required = TRUE),
    list(label = "Score index CSV (02D step 3)",       path = score_index_csv_path, rds = FALSE, required = FALSE),
    list(label = "IPW manifest (02D step 4)",          path = manifest_ipw_path,    rds = TRUE,  required = TRUE),
    list(label = "IPW sampled scores meta (02D step 4)",path = ipw_meta_path,       rds = TRUE,  required = TRUE),
    list(label = "IPW sampled scores summary CSV",     path = ipw_summary_path,     rds = FALSE, required = FALSE)
  )
  
  file_ok   <- function(path) file.exists(path) | file.exists(paste0(path, ".xz"))
  
  n_ok      <- 0L
  n_missing <- 0L
  n_invalid <- 0L
  
  for (chk in file_checks) {
    if (!file_ok(chk$path)) {
      status <- if (chk$required) "[MISSING]" else "[MISSING (optional)]"
      cat(sprintf("  %s %s\n            -> %s\n", status, chk$label, chk$path))
      if (chk$required) n_missing <- n_missing + 1L
    } else if (chk$rds) {
      # Quick validity check for RDS files
      valid <- tryCatch({
        obj <- readRDS(chk$path)
        !is.null(obj) && (is.data.frame(obj) || is.data.table(obj) || is.list(obj))
      }, error = function(e) FALSE)
      
      if (!valid) {
        cat(sprintf("  [INVALID]  %s\n            -> %s\n", chk$label, chk$path))
        n_invalid <- n_invalid + 1L
      } else {
        obj   <- readRDS(chk$path)
        nrows <- if (is.data.frame(obj) || is.data.table(obj)) nrow(obj) else length(obj)
        cat(sprintf("  [OK]       %s  (n=%d)\n", chk$label, nrows))
        n_ok <- n_ok + 1L
      }
    } else {
      # CSV or non-RDS: existence only
      cat(sprintf("  [OK]       %s\n", chk$label))
      n_ok <- n_ok + 1L
    }
  }
  
  cat("\n")
  cat(sprintf("Summary: OK=%d | Missing=%d | Invalid=%d\n\n",
              n_ok, n_missing, n_invalid))
  
  if (n_missing > 0L || n_invalid > 0L) {
    cat("[ACTION] Re-run 02D-compute_literature_scores.R interactively to regenerate missing outputs.\n\n")
  } else {
    cat("[OK] All 02D outputs present and valid.\n\n")
  }
  
  invisible(NULL)
}

# ==============================================================================
# SECTION 3: DISPATCH
# ==============================================================================

if (CHECK_FULL) check_full_chunks()
# if (CHECK_LIT)  check_lit_outputs()

cat("[DONE] 02E-check_score_generation.R completed.\n")