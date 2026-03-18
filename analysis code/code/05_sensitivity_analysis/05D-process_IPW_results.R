#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 05_sensitivity_analysis/05D-process_IPW_results.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • NON-ARRAY SCRIPT. Run once after all 05C array tasks are complete
##     (both ANALYSIS_LABEL="level" and ANALYSIS_LABEL="decline").
##   • Reads all per-chunk result files from 05C in parallel, binds them,
##     constructs wide IPW-vs-unweighted paired datasets, and runs structured
##     QC checks. Produces:
##       (1) Preprocessed wide datasets consumed by 05E figures:
##               ipw_preprocessed_level.rds
##               ipw_preprocessed_decline.rds
##       (2) QC outputs for each analysis:
##               ipw_qc_{level|decline}_full.rds
##               ipw_qc_{level|decline}_summary.csv
##               ipw_qc_{level|decline}_multiplicity.csv
##
## PIPELINE POSITION
##   • Stage 05: Sensitivity Analysis (IPW)
##   • Inputs:
##       - Stage 05C level   chunks → stage_05 / level_results_chunks/
##       - Stage 05C decline chunks → stage_05 / decline_results_chunks/
##   • Downstream consumers:
##       - 05E-generate_IPW_figures.R (reads preprocessed_level/decline + weights)
##
## PIPELINE / CONFIG (CENTRALIZED)
##   • config/paths.yml           (raw inputs + stage outputs)
##   • config/analysis_params.yml (optional; compression settings)
##   • code/utils/io_helpers.R    (standardized pathing, I/O, logging)
##
## REQUIRED ENVIRONMENT VARIABLES
##   • MULTIVERSE_CODE_ROOT
##   • NWORKERS  (optional; number of PSOCK workers; defaults to NSLOTS or 1)
##
## PARALLELISM
##   • Uses future + furrr (PSOCK cluster) for parallel file reading.
##   • Each worker reads a batch of 05C chunk files, binds, and returns.
##   • NWORKERS is resolved from: NWORKERS env var → NSLOTS → detectCores().
##
## QC CHECKS (per analysis, on expanded + min_obs + source_tag=="full" subset)
##   1) Row counts and uniqueness
##   2) Multiplicity per (score_name, score_type, weight_mode)
##   3) Non-finite counts for delta / se_beta / se_theoretical by weight_mode
##   4) Distribution summaries (median, IQR, min, max) by (score_type, weight_mode)
##   5) Extreme value flags: |delta| > 1, se_beta > 1
##
## INPUTS (configured via config/paths.yml)
##   • stage_05 / level_results_chunks   → .../results/level/chunks/
##       - level_ipw_full_chunk_%04d.rds  (produced by 05C)
##   • stage_05 / decline_results_chunks → .../results/decline/chunks/
##       - decline_ipw_full_chunk_%04d.rds (produced by 05C)
##
## OUTPUTS (configured via config/paths.yml)
##   • stage_05 / preprocessed_level     → .../results/ipw_preprocessed_level.rds
##   • stage_05 / preprocessed_decline   → .../results/ipw_preprocessed_decline.rds
##   • stage_05 / qc_level_full          → .../qc/ipw_qc_level_full.rds
##   • stage_05 / qc_decline_full        → .../qc/ipw_qc_decline_full.rds
##   • stage_05 / qc_level_summary       → .../qc/ipw_qc_level_summary.csv
##   • stage_05 / qc_decline_summary     → .../qc/ipw_qc_decline_summary.csv
##   • stage_05 / qc_level_multiplicity  → .../qc/ipw_qc_level_multiplicity.csv
##   • stage_05 / qc_decline_multiplicity→ .../qc/ipw_qc_decline_multiplicity.csv
##
## ASSUMPTIONS
##   • 05C chunk files follow naming: {level|decline}_ipw_full_chunk_%04d.rds
##   • Each chunk file is a data.table with at minimum:
##       analysis_type, task_id, ipw_chunk_id, score_base_id, score_name,
##       exposure_col, cutoff, source_tag, score_type, model_type, weight_mode,
##       cf_scenario, delta, se_beta, se_theoretical, contrast_scalar,
##       n_ids_sample, score_obs, score_cf_min, score_cf_max, n_items, item_vars
##   • Both weight_mode values ("ipw", "unweighted") must be present for a
##     given (score, score_type, model_type, cf_scenario) to appear in the
##     paired preprocessed output
##   • Thread safety is enforced within each worker
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(future)
  library(furrr)
  library(parallel)
  library(dplyr)
  library(fs)
})

data.table::setDTthreads(1)

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")
}

io_path <- fs::path(code_root, "utils", "io_helpers.R")
if (!fs::file_exists(io_path)) stop("[FATAL] io_helpers.R not found: ", io_path)
source(io_path)

# -----------------------
# Load YAML configurations
# -----------------------
PATHS  <- load_paths()
PARAMS <- load_params()

# -----------------------
# Compression
# -----------------------
.compress <- "xz"
if (!is.null(PARAMS$computation$io$compression) && nzchar(PARAMS$computation$io$compression)) {
  .compress <- PARAMS$computation$io$compression
}

# -----------------------
# Resolve paths
# -----------------------
LEVEL_CHUNKS_DIR   <- get_path("stage_05", "level_results_chunks",   paths = PATHS)
DECLINE_CHUNKS_DIR <- get_path("stage_05", "decline_results_chunks", paths = PATHS)

PRE_LEVEL_PATH   <- get_path("stage_05", "preprocessed_level",   paths = PATHS,
                             create_dir = TRUE)
PRE_DECLINE_PATH <- get_path("stage_05", "preprocessed_decline", paths = PATHS,
                             create_dir = TRUE)

QC_DIR            <- get_path("stage_05", "qc_dir",               paths = PATHS,
                              create_dir = TRUE)
QC_LEVEL_FULL     <- get_path("stage_05", "qc_level_full",        paths = PATHS)
QC_DECLINE_FULL   <- get_path("stage_05", "qc_decline_full",      paths = PATHS)
QC_LEVEL_SUMM     <- get_path("stage_05", "qc_level_summary",     paths = PATHS)
QC_DECLINE_SUMM   <- get_path("stage_05", "qc_decline_summary",   paths = PATHS)
QC_LEVEL_MULT     <- get_path("stage_05", "qc_level_multiplicity",  paths = PATHS)
QC_DECLINE_MULT   <- get_path("stage_05", "qc_decline_multiplicity",paths = PATHS)

log_info("Stage 05D starting.")
log_info("level_results_chunks:   ", LEVEL_CHUNKS_DIR)
log_info("decline_results_chunks: ", DECLINE_CHUNKS_DIR)
log_info("preprocessed_level:     ", PRE_LEVEL_PATH)
log_info("preprocessed_decline:   ", PRE_DECLINE_PATH)
log_info("qc_dir:                 ", QC_DIR)

# ==============================================================================
# SECTION 1: PARALLEL SETUP
# ==============================================================================

NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NWORKERS", "")))
if (is.na(NWORKERS) || NWORKERS < 1L) {
  NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", "")))
}
if (is.na(NWORKERS) || NWORKERS < 1L) {
  NWORKERS <- max(1L, parallel::detectCores(logical = FALSE))
}

log_info("Parallelism: NWORKERS=", NWORKERS)

Sys.setenv(
  OMP_NUM_THREADS        = "1",
  OPENBLAS_NUM_THREADS   = "1",
  MKL_NUM_THREADS        = "1",
  BLIS_NUM_THREADS       = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS    = "1"
)

cl <- parallel::makeCluster(NWORKERS)
future::plan(future::cluster, workers = cl)

options(
  future.globals.maxSize     = 1000L * 1024L^2,
  future.globals.onReference = "ignore",
  future.rng.onMisuse        = "ignore"
)

on.exit({
  log_info("Stopping PSOCK cluster...")
  try(future::plan(future::sequential), silent = TRUE)
  try(parallel::stopCluster(cl),        silent = TRUE)
}, add = TRUE)

# ==============================================================================
# SECTION 2: SHARED HELPERS
# ==============================================================================

# Canonical score type normalization
.normalize_score_type <- function(x) {
  dplyr::case_when(
    grepl("cont",     x, ignore.case = TRUE) ~ "continuous",
    grepl("tertile",  x, ignore.case = TRUE) ~ "tertile",
    grepl("quartile", x, ignore.case = TRUE) ~ "quartile",
    grepl("quintile", x, ignore.case = TRUE) ~ "quintile",
    grepl("median",   x, ignore.case = TRUE) ~ "median",
    TRUE                                      ~ x
  )
}

# Canonical expected columns from 05C output
.KEEP_COLS <- c(
  "analysis_type", "task_id", "ipw_chunk_id",
  "score_base_id", "score_name", "exposure_col",
  "cutoff", "source_tag", "score_type", "model_type", "weight_mode",
  "cf_scenario", "delta", "se_beta", "se_theoretical", "contrast_scalar",
  "n_ids_sample", "score_obs", "score_cf_min", "score_cf_max",
  "n_items", "item_vars"
)

.NUMERIC_COLS <- c(
  "delta", "se_beta", "se_theoretical", "contrast_scalar",
  "n_ids_sample", "score_obs", "score_cf_min", "score_cf_max",
  "ipw_chunk_id", "score_base_id", "n_items"
)

# Read and standardize a single 05C chunk file
.read_05c_chunk <- function(path, expected_analysis) {
  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(obj)) return(NULL)
  
  df <- tryCatch(as.data.frame(obj), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(NULL)
  
  # Fill analysis_type if absent
  if (!"analysis_type" %in% names(df)) df$analysis_type <- expected_analysis
  
  # Normalize categoricals
  df$analysis_type <- tolower(df$analysis_type)
  df$weight_mode   <- tolower(df$weight_mode)
  df$model_type    <- tolower(df$model_type)
  df$cf_scenario   <- tolower(df$cf_scenario)
  df$score_type    <- .normalize_score_type(tolower(df$score_type))
  
  # Numeric coercion
  for (cc in intersect(.NUMERIC_COLS, names(df))) {
    df[[cc]] <- suppressWarnings(as.numeric(df[[cc]]))
  }
  if ("item_vars" %in% names(df)) df$item_vars <- as.character(df$item_vars)
  
  # exposure_col fallback
  if (!"exposure_col" %in% names(df) && "score_name" %in% names(df)) {
    df$exposure_col <- df$score_name
  }
  
  # Guard: keep only valid category values
  df <- df[
    df$weight_mode %in% c("ipw", "unweighted") &
      df$score_type  %in% c("continuous", "tertile", "quartile", "quintile", "median") &
      df$model_type  %in% c("basic", "expanded") &
      df$cf_scenario %in% c("min_obs", "min_max"),
  ]
  if (!nrow(df)) return(NULL)
  
  # Keep only rows with at least one usable estimate
  df <- df[is.finite(df$delta) | is.finite(df$se_theoretical), ]
  if (!nrow(df)) return(NULL)
  
  df[, intersect(.KEEP_COLS, names(df)), drop = FALSE]
}

# Parallel batch reader
.read_chunks_parallel <- function(paths, expected_analysis,
                                  batch_size = 300L) {
  if (!length(paths)) return(data.frame())
  
  idx_batches <- split(seq_along(paths),
                       ceiling(seq_along(paths) / batch_size))
  
  parts <- furrr::future_map(
    idx_batches,
    function(ix) {
      slice <- paths[ix]
      out   <- lapply(slice, .read_05c_chunk,
                      expected_analysis = expected_analysis)
      out   <- Filter(Negate(is.null), out)
      if (!length(out)) return(NULL)
      dplyr::bind_rows(out)
    },
    .options = furrr::furrr_options(
      seed     = TRUE,
      packages = c("dplyr"),           # ADD
      globals  = c(".read_05c_chunk",
                   ".KEEP_COLS",
                   ".NUMERIC_COLS",
                   ".normalize_score_type")
    )
  )
  
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(data.frame())
  
  ans <- dplyr::bind_rows(parts)
  
  # De-duplicate: if any tasks were resubmitted
  ans <- dplyr::distinct(
    ans,
    analysis_type, ipw_chunk_id, score_base_id, score_name,
    score_type, model_type, weight_mode, cf_scenario,
    delta, se_theoretical,
    .keep_all = TRUE
  )
  
  ans
}

# ==============================================================================
# SECTION 3: WIDE PAIRING (IPW vs UNWEIGHTED)
# ==============================================================================

.pair_ipw_unweighted <- function(df, label) {
  if (!nrow(df)) {
    log_warn("[", label, "] Empty input to .pair_ipw_unweighted(); returning empty.")
    return(data.frame())
  }
  
  key_cols <- c(
    "analysis_type", "ipw_chunk_id",
    "score_base_id", "score_name", "exposure_col",
    "cutoff", "source_tag", "score_type", "model_type", "cf_scenario"
  )
  
  df_ipw <- df |>
    dplyr::filter(weight_mode == "ipw") |>
    dplyr::select(
      dplyr::all_of(key_cols),
      n_items, item_vars,
      n_ids_sample, score_obs, score_cf_min, score_cf_max,
      delta_ipw    = delta,
      se_ipw       = se_theoretical
    )
  
  df_unw <- df |>
    dplyr::filter(weight_mode == "unweighted") |>
    dplyr::select(
      dplyr::all_of(key_cols),
      delta_unweighted = delta,
      se_unweighted    = se_theoretical
    )
  
  if (!nrow(df_ipw)) {
    log_warn("[", label, "] No IPW rows; returning empty.")
    return(data.frame())
  }
  if (!nrow(df_unw)) {
    log_warn("[", label, "] No unweighted rows; returning empty.")
    return(data.frame())
  }
  
  out <- dplyr::inner_join(df_ipw, df_unw, by = key_cols)
  
  if (!nrow(out)) {
    log_warn("[", label, "] No overlapping IPW/unweighted rows after join; returning empty.")
    return(data.frame())
  }
  
  log_info("[", label, "] Paired rows: ", nrow(out))
  out
}

# ==============================================================================
# SECTION 4: QC CHECKS
# ==============================================================================

.run_qc <- function(dt_all, label,
                    qc_full_path, qc_summary_path, qc_mult_path) {
  
  log_info("[QC][", label, "] Starting QC checks...")
  log_info("[QC][", label, "] Total rows (all models): ", nrow(dt_all))
  log_info("[QC][", label, "] Unique score_name:   ", data.table::uniqueN(dt_all$score_name))
  log_info("[QC][", label, "] Unique score_type:   ",
           paste(sort(unique(dt_all$score_type)), collapse = ", "))
  log_info("[QC][", label, "] Unique weight_mode:  ",
           paste(sort(unique(dt_all$weight_mode)), collapse = ", "))
  log_info("[QC][", label, "] Unique cf_scenario:  ",
           paste(sort(unique(dt_all$cf_scenario)), collapse = ", "))
  
  dt <- data.table::as.data.table(dt_all)
  
  # Subset for QC: expanded + min_obs + full (the most informative slice)
  dt_exp <- dt[
    model_type  == "expanded" &
      cf_scenario == "min_obs"  &
      source_tag  == "full"
  ]
  
  if (!nrow(dt_exp)) {
    log_warn("[QC][", label, "] No rows after filtering to expanded+min_obs+full — skipping.")
    return(invisible(NULL))
  }
  
  log_info("[QC][", label, "] Rows (expanded + min_obs + full): ", nrow(dt_exp))
  
  # Numeric coercion for QC columns
  num_cols <- c("delta", "se_beta", "se_theoretical", "contrast_scalar", "n_ids_sample")
  for (cc in num_cols) {
    if (cc %in% names(dt_exp)) dt_exp[[cc]] <- as.numeric(dt_exp[[cc]])
  }
  
  # --- QC 1: Non-finite counts by weight_mode ---
  log_info("[QC][", label, "] Non-finite counts by weight_mode:")
  na_by_mode <- dt_exp[,
                       lapply(.SD, function(x) sum(!is.finite(x))),
                       .SDcols = intersect(num_cols, names(dt_exp)),
                       by = .(weight_mode)
  ]
  print(na_by_mode)
  
  # --- QC 2: Multiplicity per (score_name, score_type, weight_mode) ---
  by_score <- dt_exp[,
                     .(
                       n_rows   = .N,
                       n_chunks = data.table::uniqueN(ipw_chunk_id),
                       n_tasks  = data.table::uniqueN(task_id)
                     ),
                     by = .(score_name, score_type, weight_mode)
  ]
  
  log_info("[QC][", label, "] n_rows per (score_name, score_type, weight_mode):")
  print(summary(by_score$n_rows))
  
  data.table::fwrite(by_score, qc_mult_path)
  log_info("[QC][", label, "] Saved multiplicity table: ", basename(qc_mult_path))
  
  # --- QC 3: Distribution summaries by (score_type, weight_mode) ---
  summ <- dt_exp[,
                 .(
                   n_models           = .N,
                   n_nonfinite_delta  = sum(!is.finite(delta)),
                   n_nonfinite_sebeta = sum(!is.finite(se_beta)),
                   n_nonfinite_seth   = sum(!is.finite(se_theoretical)),
                   delta_median       = as.numeric(median(delta, na.rm = TRUE)),
                   delta_p25          = as.numeric(quantile(delta, 0.25, na.rm = TRUE)),
                   delta_p75          = as.numeric(quantile(delta, 0.75, na.rm = TRUE)),
                   delta_min          = as.numeric(suppressWarnings(min(delta, na.rm = TRUE))),
                   delta_max          = as.numeric(suppressWarnings(max(delta, na.rm = TRUE))),
                   se_beta_median     = as.numeric(median(se_beta, na.rm = TRUE)),
                   se_beta_p25        = as.numeric(quantile(se_beta, 0.25, na.rm = TRUE)),
                   se_beta_p75        = as.numeric(quantile(se_beta, 0.75, na.rm = TRUE)),
                   se_beta_min        = as.numeric(suppressWarnings(min(se_beta, na.rm = TRUE))),
                   se_beta_max        = as.numeric(suppressWarnings(max(se_beta, na.rm = TRUE))),
                   se_theo_median     = as.numeric(median(se_theoretical, na.rm = TRUE)),
                   se_theo_p25        = as.numeric(quantile(se_theoretical, 0.25, na.rm = TRUE)),
                   se_theo_p75        = as.numeric(quantile(se_theoretical, 0.75, na.rm = TRUE)),
                   se_theo_min        = as.numeric(suppressWarnings(min(se_theoretical, na.rm = TRUE))),
                   se_theo_max        = as.numeric(suppressWarnings(max(se_theoretical, na.rm = TRUE))),
                   n_ids_min          = as.numeric(suppressWarnings(min(n_ids_sample, na.rm = TRUE))),
                   n_ids_max          = as.numeric(suppressWarnings(max(n_ids_sample, na.rm = TRUE))),
                   n_ids_median       = as.numeric(median(n_ids_sample, na.rm = TRUE))
                 ),
                 by = .(score_type, weight_mode)
  ]
  
  log_info("[QC][", label, "] Distribution summary (score_type × weight_mode):")
  print(summ)
  
  data.table::fwrite(summ, qc_summary_path)
  log_info("[QC][", label, "] Saved summary: ", basename(qc_summary_path))
  
  # --- QC 4: Extreme value flags ---
  n_extreme_delta <- dt_exp[is.finite(delta) & abs(delta) > 1, .N]
  n_extreme_se    <- dt_exp[is.finite(se_beta) & se_beta > 1,  .N]
  log_info("[QC][", label, "] Extreme |delta| > 1: ", n_extreme_delta)
  log_info("[QC][", label, "] Extreme se_beta > 1: ", n_extreme_se)
  
  # --- Save full QC dataset ---
  write_rds_safe(
    obj      = dt_exp,
    path     = qc_full_path,
    compress = .compress,
    validate = TRUE,
    verbose  = TRUE
  )
  log_info("[QC][", label, "] Saved full QC dataset: ", basename(qc_full_path))
  
  invisible(NULL)
}

# ==============================================================================
# SECTION 5: PER-ANALYSIS PIPELINE (read → bind → pair → QC → save)
# ==============================================================================

.process_one_analysis <- function(chunks_dir, analysis_label,
                                  file_pattern,
                                  preprocessed_path,
                                  qc_full_path, qc_summary_path, qc_mult_path) {
  
  log_info("=== Processing ", toupper(analysis_label), " ===")
  
  all_files <- fs::dir_ls(
    chunks_dir,
    regexp = file_pattern,
    type   = "file"
  )
  
  if (!length(all_files)) {
    log_warn("[", analysis_label, "] No 05C result files found in: ", chunks_dir)
    return(invisible(NULL))
  }
  
  log_info("[", analysis_label, "] Found ", length(all_files), " chunk files.")
  
  # --- Parallel read + bind ---
  log_info("[", analysis_label, "] Reading chunks in parallel (NWORKERS=", NWORKERS, ")...")
  dt_all <- .read_chunks_parallel(as.character(all_files),
                                  expected_analysis = analysis_label)
  
  if (!is.data.frame(dt_all) || !nrow(dt_all)) {
    log_warn("[", analysis_label, "] No rows after reading chunks; skipping.")
    return(invisible(NULL))
  }
  
  log_info("[", analysis_label, "] Bound rows: ", nrow(dt_all))
  log_info("[", analysis_label, "] By weight_mode:")
  print(table(dt_all$weight_mode))
  log_info("[", analysis_label, "] By cf_scenario:")
  print(table(dt_all$cf_scenario))
  log_info("[", analysis_label, "] By model_type:")
  print(table(dt_all$model_type))
  
  # --- Wide pairing ---
  log_info("[", analysis_label, "] Pairing IPW vs unweighted...")
  dt_wide <- .pair_ipw_unweighted(dt_all, label = analysis_label)
  
  if (!is.data.frame(dt_wide) || !nrow(dt_wide)) {
    log_warn("[", analysis_label, "] Paired dataset empty; skipping save.")
    return(invisible(NULL))
  }
  
  dt_wide$analysis <- tools::toTitleCase(analysis_label)
  
  write_rds_safe(
    obj      = dt_wide,
    path     = preprocessed_path,
    compress = .compress,
    validate = TRUE,
    verbose  = TRUE
  )
  log_info("[", analysis_label, "] Saved preprocessed: ", basename(preprocessed_path),
           " (", nrow(dt_wide), " rows)")
  
  # --- QC ---
  .run_qc(
    dt_all         = dt_all,
    label          = analysis_label,
    qc_full_path   = qc_full_path,
    qc_summary_path = qc_summary_path,
    qc_mult_path   = qc_mult_path
  )
  
  invisible(dt_wide)
}

# ==============================================================================
# SECTION 6: RUN BOTH ANALYSES
# ==============================================================================

tryCatch(
  .process_one_analysis(
    chunks_dir        = LEVEL_CHUNKS_DIR,
    analysis_label    = "level",
    file_pattern      = "level_ipw_full_chunk_\\d{4}\\.rds",
    preprocessed_path = PRE_LEVEL_PATH,
    qc_full_path      = QC_LEVEL_FULL,
    qc_summary_path   = QC_LEVEL_SUMM,
    qc_mult_path      = QC_LEVEL_MULT
  ),
  error = function(e) log_error("[FATAL] Level processing failed: ", e$message)
)

tryCatch(
  .process_one_analysis(
    chunks_dir        = DECLINE_CHUNKS_DIR,
    analysis_label    = "decline",
    file_pattern      = "decline_ipw_full_chunk_\\d{4}\\.rds",
    preprocessed_path = PRE_DECLINE_PATH,
    qc_full_path      = QC_DECLINE_FULL,
    qc_summary_path   = QC_DECLINE_SUMM,
    qc_mult_path      = QC_DECLINE_MULT
  ),
  error = function(e) log_error("[FATAL] Decline processing failed: ", e$message)
)

log_info("Stage 05D complete. Outputs in: ", QC_DIR)