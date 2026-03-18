#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 05_sensitivity_analysis/05B-estimate_IPW_weights.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • ARRAY SCRIPT (SGE qsub -t 1-N).
##   • Estimates time-varying inverse probability weights (IPW) for the sampled
##     FULL score universe, using the IPW score chunks produced by 05A.
##   • Each task:
##       1) Resolves its ipw_chunk_id via manifest_ipw.rds (task_index → chunk)
##       2) Loads the corresponding 05A score chunk (ipw_scores_chunk_%04d.rds)
##       3) Merges baseline IPW scores into the lagged longitudinal panel
##       4) For each derived score column, fits 4 logistic models:
##            - Numerator:   P(survival | baseline covariates)
##            - Denominator: P(survival | baseline + lagged time-varying covariates + score)
##            - Numerator:   P(uncensored | baseline covariates)
##            - Denominator: P(uncensored | baseline + lagged time-varying covariates + score)
##       5) Computes row-level stabilized weights (w_S × w_UC), cumulates by person,
##          normalizes to baseline year, and truncates at [trunc_eps, 1/trunc_eps]
##       6) Writes per-chunk weight output and optional per-chunk diagnostics
##
## PIPELINE POSITION
##   • Stage 05: Sensitivity Analysis (IPW)
##   • Inputs:
##       - Stage 02 lagged analytic panel    (hrs_analytic_lagged.rds)
##       - Stage 02D IPW chunk manifest      (manifest_ipw.rds)
##       - Stage 05A IPW score chunks        (ipw_scores_chunks/)
##   • Downstream consumers:
##       - 05C-analyze_IPW_weighted.R (reads weight chunks for weighted g-computation)
##       - 05D-generate_IPW_figures_and_diagnostics.R (reads diagnostic chunks)
##
## PIPELINE / CONFIG (CENTRALIZED)
##   • config/paths.yml           (raw inputs + stage outputs)
##   • config/analysis_params.yml (optional; compression settings)
##   • code/utils/io_helpers.R    (standardized pathing, I/O, logging)
##
## REQUIRED ENVIRONMENT VARIABLES
##   • Typically set by config/scc_env.sh or ~/.Renviron:
##       - MULTIVERSE_CODE_ROOT   (e.g., /restricted/projectnb/gly-ukb/multiverse/code)
##       - MULTIVERSE_OUT_ROOT    (optional override of paths.yml out_root)
##       - PATHS_YML              (optional override of config/paths.yml location)
##       - PARAMS_YML             (optional override of config/analysis_params.yml)
##
## OPTIONAL RUNTIME TOGGLES (ENV VARS)
##   • IPW_TRUNC_EPS      : truncation quantile in (0, 0.5); default 0.05
##   • IPW_BASELINE_YEAR  : baseline year for weight normalization; default 2010
##   • IPW_SAVE_DIAG      : logical; save per-chunk diagnostics; default TRUE
##
## ARRAY SHAPE (SCC)
##   • Tasks 1..N map to IPW chunks via manifest_ipw.rds
##   • N = nrow(manifest_ipw) = 4,189 chunks
##
## INPUTS (configured via config/paths.yml)
##   • stage_02 / hrs_analytic_lagged   → 02_score_generation/hrs_analytic_lagged.rds
##   • stage_02 / manifest_ipw          → 02_score_generation/ipw_scores/manifest_ipw.rds
##   • stage_05 / ipw_scores_chunks     → 05_sensitivity_analysis/ipw_scores/chunks/
##       - ipw_scores_chunk_%04d.rds    (produced by 05A)
##
## OUTPUT (configured via config/paths.yml)
##   • stage_05 / weights_chunks        → 05_sensitivity_analysis/weights/chunks/
##       - ipw_weights_chunk_%04d.rds
##           $weights_long : data.table (hhidpn × year × ipw_final_* columns)
##           $meta         : data.table (score provenance from 05A)
##   • stage_05 / diagnostics_chunks    → 05_sensitivity_analysis/diagnostics/chunks/
##       - ipw_diag_chunk_%04d.rds      (only written if IPW_SAVE_DIAG=TRUE)
##           $diag_per_score : named list of per-score diagnostic objects
##           $diag_summary   : data.table of quantile summaries across all scores
##
## ASSUMPTIONS
##   • hrs_analytic_lagged.rds contains hhidpn, year, dead01, lost01, base_age,
##     gender, race, educat, base_social_isolation_yr, conde_lag, depress_lag,
##     adl_score_lag, hlt_lag, dead_lag, lost_lag, and cog_z
##   • IPW score chunks ($scores) contain hhidpn and all derived score columns
##     referenced in $meta (col_std, col_tertile_binary, etc.)
##   • Baseline scores are merged by hhidpn; weights are propagated across all
##     follow-up rows for each person
##   • Thread safety is enforced (setDTthreads(1); single-thread BLAS)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(future)
  library(furrr)
  library(parallel)
  library(fs)
})

data.table::setDTthreads(1)

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set. Point it to your code root, e.g.\n",
       "  /restricted/projectnb/gly-ukb/multiverse/code")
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
# Thread safety
# -----------------------
setup_thread_safety()

# -----------------------
# Within-task parallelism
# -----------------------
NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NWORKERS", "")))
if (is.na(NWORKERS) || NWORKERS < 1L) {
  NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", "")))
}
if (is.na(NWORKERS) || NWORKERS < 1L) NWORKERS <- 1L

if (NWORKERS > 1L) {
  .cl <- parallel::makeCluster(NWORKERS)
  future::plan(future::cluster, workers = .cl)
  on.exit({
    try(future::plan(future::sequential), silent = TRUE)
    try(parallel::stopCluster(.cl),       silent = TRUE)
  }, add = TRUE)
} else {
  future::plan(future::sequential)
}

options(
  future.globals.maxSize     = 1000L * 1024L^2,
  future.globals.onReference = "ignore",
  future.rng.onMisuse        = "ignore"
)

# -----------------------
# Compression setting
# -----------------------
.compress <- "xz"
if (!is.null(PARAMS$computation$io$compression) && nzchar(PARAMS$computation$io$compression)) {
  .compress <- PARAMS$computation$io$compression
}

# -----------------------
# Runtime toggles
# -----------------------
TRUNC_EPS <- suppressWarnings(as.numeric(Sys.getenv("IPW_TRUNC_EPS", "0.05")))
if (!is.finite(TRUNC_EPS) || TRUNC_EPS <= 0 || TRUNC_EPS >= 0.5) {
  stop("[FATAL] IPW_TRUNC_EPS must be in (0, 0.5); got: ",
       Sys.getenv("IPW_TRUNC_EPS", "0.05"))
}

IPW_BASELINE_YEAR <- suppressWarnings(
  as.integer(Sys.getenv("IPW_BASELINE_YEAR", "2010"))
)
if (!is.finite(IPW_BASELINE_YEAR)) {
  stop("[FATAL] IPW_BASELINE_YEAR must be an integer; got: ",
       Sys.getenv("IPW_BASELINE_YEAR"))
}

IPW_SAVE_DIAG <- as.logical(Sys.getenv("IPW_SAVE_DIAG", "TRUE"))

# -----------------------
# Resolve paths
# -----------------------
HRS_LAGGED_PATH  <- get_path("stage_02", "hrs_analytic_lagged", paths = PATHS)
IPW_MANIFEST_PATH <- get_path("stage_02", "manifest_ipw",       paths = PATHS)
IPW_SCORES_DIR   <- get_path("stage_05", "ipw_scores_chunks",   paths = PATHS)
WEIGHTS_DIR      <- get_path("stage_05", "weights_chunks",      paths = PATHS, create_dir = TRUE)
DIAG_DIR         <- get_path("stage_05", "diagnostics_chunks",  paths = PATHS, create_dir = TRUE)

log_info("Stage 05B starting.")
log_info("hrs_analytic_lagged: ", HRS_LAGGED_PATH)
log_info("manifest_ipw:        ", IPW_MANIFEST_PATH)
log_info("ipw_scores_chunks:   ", IPW_SCORES_DIR)
log_info("weights_chunks dir:  ", WEIGHTS_DIR)
log_info("diagnostics dir:     ", DIAG_DIR)
log_info("TRUNC_EPS=",        TRUNC_EPS,
         " | IPW_BASELINE_YEAR=", IPW_BASELINE_YEAR,
         " | IPW_SAVE_DIAG=",  IPW_SAVE_DIAG)

# -----------------------
# Validate inputs exist
# -----------------------
if (!fs::file_exists(HRS_LAGGED_PATH)) {
  stop("[FATAL] hrs_analytic_lagged not found: ", HRS_LAGGED_PATH)
}
if (!fs::file_exists(IPW_MANIFEST_PATH)) {
  stop("[FATAL] manifest_ipw not found: ", IPW_MANIFEST_PATH)
}

# ==============================================================================
# SECTION 1: TASK ROUTING
# ==============================================================================

task_id <- get_task_id()
host    <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")

log_info("Host=", host, " | pid=", Sys.getpid(),
         " | task_id=", task_id,
         " | NSLOTS=", Sys.getenv("NSLOTS", "NA"))

# Load manifest and resolve ipw_chunk_id for this task
log_info("Loading IPW manifest...")
ipw_manifest <- read_rds_safe(IPW_MANIFEST_PATH)
setDT(ipw_manifest)

if (!all(c("task_index", "ipw_chunk_id") %chin% names(ipw_manifest))) {
  stop("[FATAL] manifest_ipw.rds must contain columns: task_index, ipw_chunk_id")
}
if (task_id > nrow(ipw_manifest)) {
  stop("[FATAL] task_id ", task_id, " exceeds manifest size ", nrow(ipw_manifest))
}

this_task <- ipw_manifest[task_index == task_id]
if (nrow(this_task) != 1L) {
  stop("[FATAL] manifest has ", nrow(this_task), " rows for task_index=", task_id,
       " (expected exactly 1)")
}

ipw_chunk_id <- this_task$ipw_chunk_id

log_info("task_index=", task_id, " | ipw_chunk_id=", sprintf("%04d", ipw_chunk_id))

# -----------------------
# Skip-if-complete check
# -----------------------
weights_out_path <- fs::path(
  WEIGHTS_DIR,
  sprintf("ipw_weights_chunk_%04d.rds", ipw_chunk_id)
)

if (is_valid_rds(weights_out_path)) {
  log_info("Skipping IPW chunk #", sprintf("%04d", ipw_chunk_id),
           " — output already valid: ", basename(weights_out_path))
  quit(save = "no")
}

# -----------------------
# Validate score chunk exists
# -----------------------
ipw_scores_path <- fs::path(
  IPW_SCORES_DIR,
  sprintf("ipw_scores_chunk_%04d.rds", ipw_chunk_id)
)
if (!fs::file_exists(ipw_scores_path)) {
  stop("[FATAL] IPW score chunk not found (run 05A first): ", ipw_scores_path)
}

# ==============================================================================
# SECTION 2: LOAD DATA
# ==============================================================================

log_info("Loading HRS lagged analytic panel...")
hrs_lag <- read_rds_safe(HRS_LAGGED_PATH)
if (!is.data.table(hrs_lag)) setDT(hrs_lag)

required_cols <- c(
  "hhidpn", "year", "cog_z", "first_year_cog", "base_social_isolation_yr",
  "base_age", "gender", "race", "educat",
  "conde_lag", "depress_lag", "adl_score_lag", "hlt_lag",
  "dead_lag", "lost_lag",
  "dead01", "lost01"
)
missing_cols <- setdiff(required_cols, names(hrs_lag))
if (length(missing_cols)) {
  stop("[FATAL] hrs_analytic_lagged is missing required columns: ",
       paste(missing_cols, collapse = ", "))
}

hrs_lag[, hhidpn := as.character(hhidpn)]
hrs_lag[, year   := suppressWarnings(as.integer(year))]
if (any(!is.finite(hrs_lag$year))) {
  stop("[FATAL] Non-finite year values after coercion in hrs_analytic_lagged.")
}
hrs_lag[, gender := as.factor(gender)]
hrs_lag[, race   := as.factor(race)]
hrs_lag[, educat := as.factor(educat)]
hrs_lag[, dead01 := as.integer(dead01)]
hrs_lag[, lost01 := as.integer(lost01)]

setorder(hrs_lag, hhidpn, year)

log_info("Loaded hrs_analytic_lagged: ", nrow(hrs_lag), " rows | ",
         length(unique(hrs_lag$hhidpn)), " unique participants")

log_info("Loading IPW score chunk: ", basename(ipw_scores_path))
ipw_chunk_obj <- read_rds_safe(ipw_scores_path)

if (!is.list(ipw_chunk_obj) || !all(c("scores", "meta") %chin% names(ipw_chunk_obj))) {
  stop("[FATAL] IPW score chunk must be a list with $scores and $meta.")
}

scores_dt <- ipw_chunk_obj$scores
meta_dt   <- ipw_chunk_obj$meta
if (!is.data.table(scores_dt)) setDT(scores_dt)
if (!is.data.table(meta_dt))   setDT(meta_dt)

if (!"hhidpn" %chin% names(scores_dt)) {
  stop("[FATAL] scores_dt is missing hhidpn.")
}
scores_dt[, hhidpn := as.character(hhidpn)]

log_info("Loaded IPW score chunk #", sprintf("%04d", ipw_chunk_id),
         ": ", nrow(scores_dt), " participants | ",
         ncol(scores_dt) - 1L, " score columns")

# ==============================================================================
# SECTION 3: MERGE BASELINE SCORES INTO LONGITUDINAL PANEL
# ==============================================================================

# Baseline scores are merged by hhidpn only — each person carries their
# baseline score value across all follow-up rows
log_info("Merging baseline IPW scores into lagged panel...")

setkey(scores_dt, hhidpn)
setkey(hrs_lag,   hhidpn)

ipw_long <- scores_dt[hrs_lag, on = "hhidpn"]

log_info("Merged panel: ", nrow(ipw_long), " rows | ",
         ncol(ipw_long), " columns | ",
         length(unique(ipw_long$hhidpn)), " unique participants")

key_cols <- c("hhidpn", "year")
if ("time" %chin% names(ipw_long)) key_cols <- c(key_cols, "time")

# ==============================================================================
# SECTION 4: IPW WEIGHT ESTIMATION HELPERS
# ==============================================================================

# -----------------------
# Safe probability clipping
# -----------------------
safe_prob <- function(p, eps) pmin(pmax(p, eps), 1 - eps)

# -----------------------
# Per-score IPW estimator
# -----------------------
# Fits 4 logistic models (numerator/denominator × survival/censoring),
# computes row-level stabilized weights, cumulates by person, normalizes
# to baseline year, and truncates at [trunc_eps, 1/trunc_eps].
# Returns a data.table keyed on key_cols with one ipw_final_<score_col> column,
# or an empty data.table on failure.
compute_ipw_for_score_col <- function(ipw_long, score_col, key_cols,
                                      trunc_eps     = TRUNC_EPS,
                                      baseline_year = IPW_BASELINE_YEAR) {
  if (!score_col %chin% names(ipw_long)) {
    stop("[FATAL] score_col not found in ipw_long: ", score_col)
  }
  
  dt <- copy(ipw_long)
  dt <- dt[!is.na(get(score_col))]
  
  if (!nrow(dt)) {
    log_warn("[", score_col, "] No non-missing score values; returning empty.")
    return(data.table())
  }
  
  # Exclude rows where participant was already dead or lost at the prior wave
  if ("dead_lag" %chin% names(dt)) dt <- dt[is.na(dead_lag) | dead_lag == 0L]
  if ("lost_lag" %chin% names(dt)) dt <- dt[is.na(lost_lag) | lost_lag == 0L]
  
  if ("year" %chin% names(dt)) dt <- dt[year >= baseline_year]
  
  if (!nrow(dt)) {
    log_warn("[", score_col, "] No rows after lag + baseline year filters; returning empty.")
    return(data.table())
  }
  
  dt[, Y_surv := 1L - dead01]
  dt[, Y_unc  := 1L - lost01]
  
  # Complete-case filter on all model variables
  needed_vars <- intersect(
    c("Y_surv", "Y_unc",
      "year", "base_age", "gender", "race", "educat",
      "conde_lag", "depress_lag", "adl_score_lag", "hlt_lag",
      score_col),
    names(dt)
  )
  n_before <- nrow(dt)
  dt <- dt[complete.cases(dt[, needed_vars, with = FALSE])]
  
  if (!nrow(dt)) {
    log_warn("[", score_col, "] 0 complete-case rows after NA filter; returning empty.")
    return(data.table())
  }
  
  log_info("[", score_col, "] complete-case rows: ", nrow(dt), " / ", n_before)
  
  # Model formulas
  base_terms  <- "as.numeric(year) + base_age + gender + race + educat"
  denom_terms <- paste0(
    "as.numeric(year) + base_age + gender + race + educat + ",
    "conde_lag + depress_lag + adl_score_lag + hlt_lag + ",
    score_col
  )
  
  form_num_surv <- as.formula(paste0("Y_surv ~ ", base_terms))
  form_den_surv <- as.formula(paste0("Y_surv ~ ", denom_terms))
  form_num_unc  <- as.formula(paste0("Y_unc  ~ ", base_terms))
  form_den_unc  <- as.formula(paste0("Y_unc  ~ ", denom_terms))
  
  fit_or_null <- function(formula, data) {
    tryCatch(
      glm(formula, family = binomial(), data = data),
      error = function(e) NULL
    )
  }
  
  fit_num_surv <- fit_or_null(form_num_surv, dt)
  fit_den_surv <- fit_or_null(form_den_surv, dt)
  fit_num_unc  <- fit_or_null(form_num_unc,  dt)
  fit_den_unc  <- fit_or_null(form_den_unc,  dt)
  
  if (any(sapply(list(fit_num_surv, fit_den_surv, fit_num_unc, fit_den_unc), is.null))) {
    log_warn("[", score_col, "] One or more IPW models failed; returning empty.")
    return(data.table())
  }
  
  # Predicted probabilities (clipped to safe range)
  dt[, p_num_surv := safe_prob(predict(fit_num_surv, newdata = dt, type = "response"), trunc_eps)]
  dt[, p_den_surv := safe_prob(predict(fit_den_surv, newdata = dt, type = "response"), trunc_eps)]
  dt[, p_num_unc  := safe_prob(predict(fit_num_unc,  newdata = dt, type = "response"), trunc_eps)]
  dt[, p_den_unc  := safe_prob(predict(fit_den_unc,  newdata = dt, type = "response"), trunc_eps)]
  
  # Row-level stabilized weights
  dt[, w_S_row   := p_num_surv / p_den_surv]
  dt[, w_UC_row  := p_num_unc  / p_den_unc]
  dt[, w_tot_row := w_S_row * w_UC_row]
  
  # Cumulative product by person (ordered by key_cols)
  data.table::setorderv(dt, key_cols)
  dt[!is.na(w_tot_row), w_cum := cumprod(w_tot_row), by = hhidpn]
  
  # Normalize to baseline year: divide each person's trajectory by their
  # baseline-year cumulative weight so that w_cum = 1 at baseline
  if ("year" %chin% names(dt)) {
    dt[, w_cum := {
      wc     <- w_cum
      base_w <- wc[year == baseline_year][1L]
      if (length(base_w) == 0L || !is.finite(base_w) || base_w == 0) wc
      else wc / base_w
    }, by = hhidpn]
  }
  
  dt[, w_cum_raw := w_cum]
  
  # ---------------------------
  # Optional diagnostics
  # ---------------------------
  diag_obj <- NULL
  if (isTRUE(IPW_SAVE_DIAG)) {
    qfun <- function(x, probs) {
      x <- x[is.finite(x)]
      if (!length(x)) return(rep(NA_real_, length(probs)))
      as.numeric(stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE))
    }
    
    probs5 <- c(0.05, 0.25, 0.50, 0.75, 0.95)
    trunc_hi <- 1 / trunc_eps
    
    q_den_surv <- qfun(dt$p_den_surv, probs5)
    q_den_unc  <- qfun(dt$p_den_unc,  probs5)
    q_w_tot    <- qfun(dt$w_tot_row,  probs5)
    q_w_cum    <- qfun(dt$w_cum_raw,  probs5)
    
    summary_row <- data.table(
      score_col = score_col,
      n_rows    = nrow(dt),
      
      p_den_surv_q05 = q_den_surv[1], p_den_surv_q25 = q_den_surv[2],
      p_den_surv_q50 = q_den_surv[3], p_den_surv_q75 = q_den_surv[4],
      p_den_surv_q95 = q_den_surv[5],
      
      p_den_unc_q05  = q_den_unc[1],  p_den_unc_q25  = q_den_unc[2],
      p_den_unc_q50  = q_den_unc[3],  p_den_unc_q75  = q_den_unc[4],
      p_den_unc_q95  = q_den_unc[5],
      
      prop_den_surv_at_bound = mean(
        is.finite(dt$p_den_surv) &
          (dt$p_den_surv <= trunc_eps | dt$p_den_surv >= 1 - trunc_eps)
      ),
      prop_den_unc_at_bound = mean(
        is.finite(dt$p_den_unc) &
          (dt$p_den_unc <= trunc_eps | dt$p_den_unc >= 1 - trunc_eps)
      ),
      
      w_tot_q05 = q_w_tot[1], w_tot_q25 = q_w_tot[2], w_tot_q50 = q_w_tot[3],
      w_tot_q75 = q_w_tot[4], w_tot_q95 = q_w_tot[5],
      w_tot_max = if (any(is.finite(dt$w_tot_row))) max(dt$w_tot_row, na.rm = TRUE) else NA_real_,
      
      w_cum_raw_q05 = q_w_cum[1], w_cum_raw_q25 = q_w_cum[2],
      w_cum_raw_q50 = q_w_cum[3], w_cum_raw_q75 = q_w_cum[4],
      w_cum_raw_q95 = q_w_cum[5],
      w_cum_raw_max = if (any(is.finite(dt$w_cum_raw))) max(dt$w_cum_raw, na.rm = TRUE) else NA_real_,
      
      prop_trunc_hi = mean(is.finite(dt$w_cum_raw) & dt$w_cum_raw >  trunc_hi),
      prop_trunc_lo = mean(is.finite(dt$w_cum_raw) & dt$w_cum_raw <  trunc_eps)
    )
    
    # Sample of up to 50 most extreme weight rows
    extreme_rows <- dt[
      is.finite(w_cum_raw) & (w_cum_raw >= trunc_hi | w_cum_raw <= trunc_eps),
      .(hhidpn, year, w_S_row, w_UC_row, w_tot_row, w_cum_raw,
        p_num_surv, p_den_surv, p_num_unc, p_den_unc)
    ]
    if (nrow(extreme_rows) > 50L) extreme_rows <- extreme_rows[1:50]
    
    diag_obj <- list(summary_row = summary_row, extreme_rows = extreme_rows)
  }
  
  # Truncate final cumulative weights
  dt[!is.na(w_cum) & w_cum > 1 / trunc_eps, w_cum := 1 / trunc_eps]
  dt[!is.na(w_cum) & w_cum < trunc_eps,     w_cum := trunc_eps]
  
  # Return key columns + final weight only
  out_cols    <- c(key_cols, "w_cum")
  out         <- unique(dt[, out_cols, with = FALSE])
  ipw_colname <- paste0("ipw_final_", score_col)
  setnames(out, "w_cum", ipw_colname)
  
  list(weights = out, diag = diag_obj)
}

# ==============================================================================
# SECTION 5: LOOP OVER SCORE COLUMNS
# ==============================================================================

derived_cols <- c(
  "col_std",
  "col_tertile_binary",
  "col_quartile_binary",
  "col_quintile_binary",
  "col_median_binary"
)

missing_meta_cols <- setdiff(derived_cols, names(meta_dt))
if (length(missing_meta_cols)) {
  stop("[FATAL] meta_dt missing expected columns: ",
       paste(missing_meta_cols, collapse = ", "))
}

score_cols <- meta_dt[, unique(unlist(.SD)), .SDcols = derived_cols]
score_cols <- score_cols[!is.na(score_cols) & nzchar(score_cols)]

missing_score_cols <- setdiff(score_cols, names(ipw_long))
if (length(missing_score_cols)) {
  stop("[FATAL] Score columns from meta not found in merged panel: ",
       paste(missing_score_cols, collapse = ", "))
}

log_info("IPW chunk #", sprintf("%04d", ipw_chunk_id),
         ": estimating weights for ", length(score_cols), " derived score columns",
         " (NWORKERS=", NWORKERS, ")")

# Initialize output as the full key grid (hhidpn × year [× time])
key_long     <- unique(ipw_long[, ..key_cols])
data.table::setorderv(key_long, key_cols)
weights_long <- copy(key_long)

# Worker function: estimate weights for one score column
.process_one_score_col <- function(sc) {
  tryCatch(
    compute_ipw_for_score_col(
      ipw_long      = ipw_long,
      score_col     = sc,
      key_cols      = key_cols,
      trunc_eps     = TRUNC_EPS,
      baseline_year = IPW_BASELINE_YEAR
    ),
    error = function(e) {
      message(sprintf("[WARN][chunk %04d] Weight estimation failed for %s — %s",
                      ipw_chunk_id, sc, e$message))
      NULL
    }
  )
}

weight_results <- furrr::future_map(
  score_cols,
  .process_one_score_col,
  .options = furrr::furrr_options(
    seed     = TRUE,
    packages = c("data.table"),          # ADD
    globals = list(
      ipw_long                  = ipw_long,
      key_cols                  = key_cols,
      TRUNC_EPS                 = TRUNC_EPS,
      IPW_BASELINE_YEAR         = IPW_BASELINE_YEAR,
      IPW_SAVE_DIAG             = IPW_SAVE_DIAG,
      ipw_chunk_id              = ipw_chunk_id,
      compute_ipw_for_score_col = compute_ipw_for_score_col,
      safe_prob                 = safe_prob,
      log_info                  = log_info,
      log_warn                  = log_warn,
      log_msg                   = log_msg    # ADD THIS
    )
  )
)
names(weight_results) <- score_cols

# Sequential join of results into weights_long accumulator
ipw_diag_list <- list()

for (j in seq_along(score_cols)) {
  sc          <- score_cols[j]
  result      <- weight_results[[j]]
  ipw_colname <- paste0("ipw_final_", sc)
  
  if (is.null(result)) {
    weights_long[, (ipw_colname) := NA_real_]
    next
  }
  
  w_long_sc <- result$weights
  
  if (!nrow(w_long_sc)) {
    weights_long[, (ipw_colname) := NA_real_]
    next
  }
  
  data.table::setkeyv(weights_long, key_cols)
  data.table::setkeyv(w_long_sc,   key_cols)
  weights_long[w_long_sc, (ipw_colname) := get(ipw_colname), on = key_cols]
  
  if (!is.null(result$diag)) ipw_diag_list[[sc]] <- result$diag
}

log_info("Finished weight estimation for chunk #", sprintf("%04d", ipw_chunk_id),
         " | weight rows=", nrow(weights_long),
         " | weight columns=", sum(grepl("^ipw_final_", names(weights_long))))

# ==============================================================================
# SECTION 6: SAVE OUTPUTS
# ==============================================================================

# -----------------------
# Weights output
# -----------------------
out_obj <- list(
  weights_long = weights_long,
  meta         = meta_dt
)

write_rds_safe(
  obj      = out_obj,
  path     = weights_out_path,
  compress = .compress,
  validate = TRUE,
  verbose  = TRUE
)

log_info("Saved weights chunk #", sprintf("%04d", ipw_chunk_id),
         ": ", basename(weights_out_path))

# -----------------------
# Diagnostics output
# -----------------------
if (isTRUE(IPW_SAVE_DIAG)) {
  if (length(ipw_diag_list) > 0L) {
    summary_rows <- lapply(ipw_diag_list, function(z) z$summary_row)
    summary_rows <- Filter(Negate(is.null), summary_rows)
    
    ipw_diag_summary <- if (length(summary_rows) > 0L) {
      rbindlist(summary_rows, use.names = TRUE, fill = TRUE)
    } else {
      data.table()
    }
    
    diag_out <- list(
      diag_per_score = ipw_diag_list,
      diag_summary   = ipw_diag_summary
    )
    
    diag_out_path <- fs::path(
      DIAG_DIR,
      sprintf("ipw_diag_chunk_%04d.rds", ipw_chunk_id)
    )
    
    write_rds_safe(
      obj      = diag_out,
      path     = diag_out_path,
      compress = .compress,
      validate = TRUE,
      verbose  = TRUE
    )
    
    log_info("Saved diagnostics chunk #", sprintf("%04d", ipw_chunk_id),
             ": ", basename(diag_out_path))
    
  } else {
    log_warn("IPW_SAVE_DIAG=TRUE but no diagnostics were produced for chunk #",
             sprintf("%04d", ipw_chunk_id), " — skipping diagnostic write.")
  }
} else {
  log_info("IPW_SAVE_DIAG=FALSE — skipping diagnostic write for chunk #",
           sprintf("%04d", ipw_chunk_id))
}

rm(hrs_lag, scores_dt, ipw_long, weights_long, out_obj); gc(FALSE)
log_info("Stage 05B complete for chunk #", sprintf("%04d", ipw_chunk_id))