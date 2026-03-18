#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 06_specification_analysis/06A-analyze_specifications.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   Dual-mode script controlled by PRECHUNK_ONLY env var:
##
##   MODE 1  -- PRECHUNK (PRECHUNK_ONLY=TRUE)
##     Non-array. Run once per analysis (level, decline) before submitting
##     the array. Reads Stage 04A preprocessed results, filters to the
##     primary analysis stratum (cf_scenario=min_obs, model_type=expanded,
##     source_tag=full), joins item indicators from the score index, builds
##     aggregated item family indicators and decision variables, adds outcome
##     columns, and writes row-wise chunks to:
##         stage_06 / multiverse_results_chunked / {analysis}_chunk_{id}.rds
##
##   MODE 2  -- MODEL FITTING (PRECHUNK_ONLY unset or FALSE)
##     ARRAY SCRIPT (SGE qsub -t 1-8). Each task maps to one
##     (analysis_label x --  slot_id) combination:
##         task 14 -> level,   slots 14
##         task 58 -> decline, slots 14
##
##     MODEL GRID (unweighted only; weighted dropped in this pipeline):
##         slot  predictor_family  outcome_type  model_class
##         ----  ----------------  ------------  ---------------
##          1    items             delta         linear  (biglm)
##          2    items             sign          logistic (bigglm / glm fallback)
##          3    decisions         delta         linear  (biglm)
##          4    decisions         sign          logistic (grouped glm)
##
##     Each task streams over the pre-chunked files for its analysis,
##     fits the appropriate model, and writes:
##         stage_06 / results_slots_dir / exploratory_{analysis}_slot_{slot}.rds
##
## PIPELINE POSITION
##   * Stage 06: Specification Analysis
##   * Inputs  (prechunk mode):
##       - Stage 04A preprocessed level/decline results
##       - Stage 02  score index  (score_index_full_vs_lit)
##   * Inputs  (model fitting mode):
##       - stage_06 / multiverse_results_chunked / {analysis}_chunk_*.rds
##   * Downstream:
##       - 06B-generate_specification_figures.R
##
## PIPELINE / CONFIG
##   * config/paths.yml           (inputs + outputs)
##   * config/analysis_params.yml (optional)
##   * code/utils/io_helpers.R
##
## REQUIRED ENVIRONMENT VARIABLES
##   * MULTIVERSE_CODE_ROOT
##
## RUNTIME TOGGLES (ENV VARS)
##   * PRECHUNK_ONLY    : logical; if TRUE run prechunk mode (default: FALSE)
##   * ANALYSIS_LABEL   : "level" or "decline"  -- required in PRECHUNK_ONLY mode;
##                        ignored in array mode (derived from task_id)
##   * META_CHUNK_SIZE  : integer rows per chunk (default: 2000000)
##   * CF_SCENARIO_06   : stratum filter (default: "min_obs")
##   * MODEL_TYPE_06    : stratum filter (default: "expanded")
##   * SOURCE_TAG_06    : stratum filter (default: "full")
##   * CHUNK_ROWS_06    : biglm streaming chunk size (default: 50000)
##   * MIN_EVENTS_06    : min events per class for logistic sparsity check (default: 5)
##
## OUTPUTS
##   * Prechunk: {analysis}_chunk_{####}.rds in multiverse_results_chunked/
##   * Array:    exploratory_{analysis}_slot_{##}.rds in results_slots_dir/
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(biglm)
  library(dplyr)
  library(stringr)
  library(fs)
})

data.table::setDTthreads(1)

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")
io_path <- fs::path(code_root, "utils", "io_helpers.R")
if (!fs::file_exists(io_path)) stop("[FATAL] io_helpers.R not found: ", io_path)
source(io_path)

PATHS  <- load_paths()
PARAMS <- load_params()

.compress <- "xz"
if (!is.null(PARAMS$computation$io$compression) && nzchar(PARAMS$computation$io$compression)) {
  .compress <- PARAMS$computation$io$compression
}

# ==============================================================================
# SECTION 1: RUNTIME TOGGLES
# ==============================================================================

PRECHUNK_ONLY  <- as.logical(Sys.getenv("PRECHUNK_ONLY", "FALSE"))
if (is.na(PRECHUNK_ONLY)) PRECHUNK_ONLY <- FALSE

CF_SCENARIO    <- Sys.getenv("CF_SCENARIO_06", "min_obs")
MODEL_TYPE_F   <- Sys.getenv("MODEL_TYPE_06",  "expanded")
SOURCE_TAG     <- Sys.getenv("SOURCE_TAG_06",  "full")

META_CHUNK_SIZE <- suppressWarnings(as.integer(Sys.getenv("META_CHUNK_SIZE", "2000000")))
if (is.na(META_CHUNK_SIZE) || META_CHUNK_SIZE < 1L) META_CHUNK_SIZE <- 2000000L

CHUNK_ROWS      <- suppressWarnings(as.integer(Sys.getenv("CHUNK_ROWS_06", "50000")))
if (is.na(CHUNK_ROWS) || CHUNK_ROWS < 1L) CHUNK_ROWS <- 50000L

MIN_EVENTS      <- suppressWarnings(as.integer(Sys.getenv("MIN_EVENTS_06", "5")))
if (is.na(MIN_EVENTS) || MIN_EVENTS < 1L) MIN_EVENTS <- 5L

log_info("Stage 06A starting.")
log_info("PRECHUNK_ONLY=", PRECHUNK_ONLY,
         " | CF_SCENARIO=", CF_SCENARIO,
         " | MODEL_TYPE=", MODEL_TYPE_F,
         " | SOURCE_TAG=", SOURCE_TAG)

# ==============================================================================
# SECTION 2: CONSTANTS  -- ITEM FAMILIES + DECISION VARS
# ==============================================================================

ITEM_DETAIL_COLS <- c(
  "charity_binary_m",       "charity_binary_w",
  "chi_email_binary_m",     "chi_email_binary_w",
  "chi_meet_binary_m",      "chi_meet_binary_w",
  "chi_near",
  "chi_phone_binary_m",     "chi_phone_binary_w",
  "cntct_neighb_m",         "cntct_neighb_w",
  "edu_act_binary_m",       "edu_act_binary_w",
  "fam_email_binary_m",     "fam_email_binary_w",
  "fam_meet_binary_m",      "fam_meet_binary_w",
  "fam_phone_binary_m",     "fam_phone_binary_w",
  "fri_email_binary_m",     "fri_email_binary_w",
  "fri_meet_binary_m",      "fri_meet_binary_w",
  "fri_near",
  "fri_phone_binary_m",     "fri_phone_binary_w",
  "live_alone",             "live_w_partner",
  "non_religious_binary_m", "non_religious_binary_w",
  "rel_near",
  "religious_binary_m",     "religious_binary_w",
  "sport_social_binary_m",  "sport_social_binary_w",
  "unmarried",              "volunteer"
)

ITEM_FAMILIES <- list(
  charity_binary       = c("charity_binary_m",       "charity_binary_w"),
  chi_email_binary     = c("chi_email_binary_m",     "chi_email_binary_w"),
  chi_meet_binary      = c("chi_meet_binary_m",      "chi_meet_binary_w"),
  chi_near             = "chi_near",
  chi_phone_binary     = c("chi_phone_binary_m",     "chi_phone_binary_w"),
  cntct_neighb         = c("cntct_neighb_m",         "cntct_neighb_w"),
  edu_act_binary       = c("edu_act_binary_m",       "edu_act_binary_w"),
  fam_email_binary     = c("fam_email_binary_m",     "fam_email_binary_w"),
  fam_meet_binary      = c("fam_meet_binary_m",      "fam_meet_binary_w"),
  fam_phone_binary     = c("fam_phone_binary_m",     "fam_phone_binary_w"),
  fri_email_binary     = c("fri_email_binary_m",     "fri_email_binary_w"),
  fri_meet_binary      = c("fri_meet_binary_m",      "fri_meet_binary_w"),
  fri_near             = "fri_near",
  fri_phone_binary     = c("fri_phone_binary_m",     "fri_phone_binary_w"),
  live_alone           = "live_alone",
  live_w_partner       = "live_w_partner",
  non_religious_binary = c("non_religious_binary_m", "non_religious_binary_w"),
  rel_near             = "rel_near",
  religious_binary     = c("religious_binary_m",     "religious_binary_w"),
  sport_social_binary  = c("sport_social_binary_m",  "sport_social_binary_w"),
  unmarried            = "unmarried",
  volunteer            = "volunteer"
)

ITEM_AGG_COLS <- names(ITEM_FAMILIES)

SCORE_TYPE_LEVELS <- c("continuous", "median", "tertile", "quartile", "quintile")

# Predictor sets per family
PREDICTORS <- list(
  items     = ITEM_AGG_COLS,
  decisions = c("score_type", "n_items", "is_weekly")
)

# Model grid: 4 slots (unweighted only)
MODEL_GRID <- data.table(
  slot_id          = 1:4,
  predictor_family = c("items",  "items",  "decisions", "decisions"),
  outcome_type     = c("delta",  "sign",   "delta",     "sign"),
  model_class      = c("linear", "logistic", "linear",  "logistic")
)

# ==============================================================================
# SECTION 3: SHARED HELPERS
# ==============================================================================

# Build aggregated item family indicators from detailed columns
.add_item_families <- function(dt) {
  dt <- as.data.table(dt)
  for (fam in names(ITEM_FAMILIES)) {
    cols <- intersect(ITEM_FAMILIES[[fam]], names(dt))
    if (!length(cols)) {
      dt[[fam]] <- NA_integer_
    } else if (length(cols) == 1L) {
      dt[[fam]] <- as.integer(dt[[cols]] > 0)
    } else {
      dt[[fam]] <- as.integer(rowSums(dt[, ..cols], na.rm = TRUE) > 0)
    }
  }
  dt[]
}

# Add decision variables: is_weekly, score_type factor
.add_decision_vars <- function(dt) {
  dt <- as.data.table(dt)
  
  # is_weekly: prefer cutoff column, fall back to score_name detection
  if ("cutoff" %in% names(dt)) {
    dt[, is_weekly := as.integer(cutoff == "weekly")]
  } else {
    dt[, is_weekly := as.integer(
      str_detect(score_name, "_w_") | str_detect(score_name, "weekly")
    )]
  }
  
  # score_type factor with canonical levels
  if (!("score_type" %in% names(dt))) {
    dt[, score_type := fcase(
      str_detect(score_name, "tertile"),  "tertile",
      str_detect(score_name, "quint"),    "quintile",
      str_detect(score_name, "quart"),    "quartile",
      str_detect(score_name, "median"),   "median",
      default = "continuous"
    )]
  }
  dt[, score_type := factor(score_type, levels = SCORE_TYPE_LEVELS)]
  dt[]
}

# Add outcome columns: sign_binary (1 = delta < 0)
.add_outcomes <- function(dt) {
  dt <- as.data.table(dt)
  dt <- dt[is.finite(delta) & is.finite(se) & se > 0]
  dt[, sign_binary := as.integer(delta < 0)]
  dt[]
}

# biglm streaming chunk indices
.chunk_idx <- function(n, size = CHUNK_ROWS) {
  if (n <= 0L) return(list())
  starts <- seq.int(1L, n, by = size)
  Map(seq.int, starts, pmin(starts + size - 1L, n))
}

# ==============================================================================
# SECTION 4: MODEL FITTING FUNCTIONS
# ==============================================================================

# --- Linear (biglm), unweighted ---
.fit_linear_biglm <- function(chunks_dir, analysis_label,
                              outcome_var, rhs_vars, model_label) {
  
  chunk_files <- sort(as.character(fs::dir_ls(
    chunks_dir,
    regexp = paste0(analysis_label, "_chunk_\\d{4}\\.rds$"),
    type   = "file"
  )))
  
  if (!length(chunk_files)) {
    stop("[LINEAR] No chunk files found for: ", analysis_label)
  }
  
  form      <- as.formula(paste(outcome_var, "~", paste(rhs_vars, collapse = " + ")))
  need_cols <- unique(c(outcome_var, rhs_vars))
  fit       <- NULL
  n_total   <- 0L
  
  for (fp in chunk_files) {
    dt <- readRDS(fp)
    if (!is.data.table(dt)) setDT(dt)
    dt <- dt[is.finite(get(outcome_var)) & is.finite(se) & se > 0,
             ..need_cols]
    dt <- dt[complete.cases(dt)]
    if (!nrow(dt)) next
    
    df <- as.data.frame(dt)
    n_total <- n_total + nrow(df)
    idx_list <- .chunk_idx(nrow(df))
    
    for (k in seq_along(idx_list)) {
      chunk_df <- df[idx_list[[k]], , drop = FALSE]
      if (is.null(fit)) {
        fit <- biglm::biglm(form, data = chunk_df)
      } else {
        fit <- update(fit, moredata = chunk_df)
      }
    }
  }
  
  if (is.null(fit)) {
    log_warn("[LINEAR] ", model_label, ": no data across all chunks.")
    return(NULL)
  }
  
  log_info("[LINEAR] ", model_label, " | n=", n_total)
  
  est   <- coef(fit)
  vc    <- vcov(fit)
  se    <- sqrt(diag(vc))
  z     <- est / se
  p     <- 2 * (1 - pnorm(abs(z)))
  rsq   <- tryCatch(summary(fit)$rsq, error = function(e) NA_real_)
  
  data.table(
    term        = names(est),
    estimate    = as.numeric(est),
    se          = as.numeric(se),
    z_value     = as.numeric(z),
    p_value     = as.numeric(p),
    CI_lower    = as.numeric(est - 1.96 * se),
    CI_upper    = as.numeric(est + 1.96 * se),
    model_class = "linear",
    fit_method  = "biglm",
    n_obs       = n_total,
    n_event     = NA_integer_,
    n_non_event = NA_integer_,
    r_squared   = rsq
  )
}

# --- Logistic items (bigglm, ungrouped) with glm fallback ---
.fit_logistic_items <- function(chunks_dir, analysis_label,
                                outcome_var, rhs_vars, model_label) {
  
  chunk_files <- sort(as.character(fs::dir_ls(
    chunks_dir,
    regexp = paste0(analysis_label, "_chunk_\\d{4}\\.rds$"),
    type   = "file"
  )))
  
  if (!length(chunk_files)) {
    stop("[LOGIT-ITEMS] No chunk files found for: ", analysis_label)
  }
  
  form      <- as.formula(paste(outcome_var, "~", paste(rhs_vars, collapse = " + ")))
  need_cols <- unique(c(outcome_var, rhs_vars))
  fit       <- NULL
  n_total   <- 0L
  n_event   <- 0L
  
  for (fp in chunk_files) {
    dt <- readRDS(fp)
    if (!is.data.table(dt)) setDT(dt)
    dt <- dt[!is.na(get(outcome_var)) & is.finite(se) & se > 0,
             ..need_cols]
    dt <- dt[complete.cases(dt)]
    if (!nrow(dt)) next
    
    df <- as.data.frame(dt)
    n_total   <- n_total + nrow(df)
    n_event   <- n_event + sum(df[[outcome_var]] == 1L)
    idx_list  <- .chunk_idx(nrow(df))
    
    for (k in seq_along(idx_list)) {
      chunk_df <- df[idx_list[[k]], , drop = FALSE]
      fit_res <- tryCatch({
        if (is.null(fit)) {
          biglm::bigglm(form, data = chunk_df, family = binomial())
        } else {
          update(fit, moredata = chunk_df)
        }
      }, error = function(e) {
        log_warn("[LOGIT-ITEMS] bigglm chunk failed: ", e$message)
        NULL
      })
      if (!is.null(fit_res)) fit <- fit_res
    }
  }
  
  n_non_event <- n_total - n_event
  
  # Sparsity guard
  if (min(n_event, n_non_event) < MIN_EVENTS) {
    log_warn("[LOGIT-ITEMS] ", model_label, ": too sparse (events=", n_event,
             ", non-events=", n_non_event, ").")
    return(data.table(
      term = "(Intercept)", estimate = NA_real_, se = NA_real_,
      z_value = NA_real_, p_value = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
      model_class = "logistic", fit_method = "too_sparse",
      n_obs = n_total, n_event = n_event, n_non_event = n_non_event,
      r_squared = NA_real_
    ))
  }
  
  if (!is.null(fit)) {
    log_info("[LOGIT-ITEMS] ", model_label, " | n=", n_total)
    est  <- coef(fit)
    vc   <- vcov(fit)
    se   <- sqrt(diag(vc))
    z    <- est / se
    p    <- 2 * (1 - pnorm(abs(z)))
    return(data.table(
      term        = names(est),
      estimate    = as.numeric(est),
      se          = as.numeric(se),
      z_value     = as.numeric(z),
      p_value     = as.numeric(p),
      CI_lower    = as.numeric(est - 1.96 * se),
      CI_upper    = as.numeric(est + 1.96 * se),
      model_class = "logistic",
      fit_method  = "bigglm_items",
      n_obs       = n_total,
      n_event     = n_event,
      n_non_event = n_non_event,
      r_squared   = NA_real_
    ))
  }
  
  # glm fallback on subsample
  log_warn("[LOGIT-ITEMS] bigglm failed for ", model_label, "; attempting glm fallback.")
  
  all_chunks <- lapply(chunk_files, function(fp) {
    dt <- readRDS(fp)
    if (!is.data.table(dt)) setDT(dt)
    dt <- dt[!is.na(get(outcome_var)) & is.finite(se) & se > 0, ..need_cols]
    dt[complete.cases(dt)]
  })
  dt_all <- rbindlist(all_chunks, use.names = TRUE, fill = TRUE)
  
  MAX_N <- 2000000L
  if (nrow(dt_all) > MAX_N) {
    set.seed(42L)
    dt_all <- dt_all[sample.int(nrow(dt_all), MAX_N)]
  }
  
  fit_glm <- tryCatch(
    glm(form, data = as.data.frame(dt_all), family = binomial()),
    error = function(e) NULL
  )
  
  if (is.null(fit_glm)) {
    return(data.table(
      term = "(Intercept)", estimate = NA_real_, se = NA_real_,
      z_value = NA_real_, p_value = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
      model_class = "logistic", fit_method = "failed_bigglm_and_glm",
      n_obs = nrow(dt_all), n_event = n_event, n_non_event = n_non_event,
      r_squared = NA_real_
    ))
  }
  
  s <- summary(fit_glm)$coefficients
  data.table(
    term        = rownames(s),
    estimate    = as.numeric(s[, "Estimate"]),
    se          = as.numeric(s[, "Std. Error"]),
    z_value     = as.numeric(s[, "z value"]),
    p_value     = as.numeric(s[, "Pr(>|z|)"]),
    CI_lower    = as.numeric(s[, "Estimate"] - 1.96 * s[, "Std. Error"]),
    CI_upper    = as.numeric(s[, "Estimate"] + 1.96 * s[, "Std. Error"]),
    model_class = "logistic",
    fit_method  = "glm_items_subsample",
    n_obs       = nrow(dt_all),
    n_event     = n_event,
    n_non_event = n_non_event,
    r_squared   = NA_real_
  )
}

# --- Logistic decisions (grouped glm on collapsed counts) ---
.fit_logistic_decisions <- function(chunks_dir, analysis_label,
                                    outcome_var, rhs_vars, model_label) {
  
  chunk_files <- sort(as.character(fs::dir_ls(
    chunks_dir,
    regexp = paste0(analysis_label, "_chunk_\\d{4}\\.rds$"),
    type   = "file"
  )))
  
  if (!length(chunk_files)) {
    stop("[LOGIT-DEC] No chunk files found for: ", analysis_label)
  }
  
  need_cols <- unique(c(outcome_var, rhs_vars))
  
  # Stream over chunks accumulating group counts
  collapsed_list <- lapply(chunk_files, function(fp) {
    dt <- readRDS(fp)
    if (!is.data.table(dt)) setDT(dt)
    dt <- dt[!is.na(get(outcome_var)), ..need_cols]
    dt <- dt[complete.cases(dt)]
    if (!nrow(dt)) return(NULL)
    dt[, .(
      successes = sum(get(outcome_var) == 1L),
      failures  = sum(get(outcome_var) == 0L)
    ), by = rhs_vars]
  })
  
  collapsed_list <- Filter(Negate(is.null), collapsed_list)
  if (!length(collapsed_list)) {
    log_warn("[LOGIT-DEC] No data for: ", model_label)
    return(NULL)
  }
  
  collapsed <- rbindlist(collapsed_list, use.names = TRUE, fill = TRUE)[,
                                                                        .(successes = sum(successes), failures = sum(failures)),
                                                                        by = rhs_vars
  ]
  
  n_event     <- sum(collapsed$successes)
  n_non_event <- sum(collapsed$failures)
  n_total     <- n_event + n_non_event
  
  if (min(n_event, n_non_event) < MIN_EVENTS) {
    log_warn("[LOGIT-DEC] ", model_label, ": too sparse.")
    return(data.table(
      term = "(Intercept)", estimate = NA_real_, se = NA_real_,
      z_value = NA_real_, p_value = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
      model_class = "logistic", fit_method = "too_sparse_grouped_glm",
      n_obs = nrow(collapsed), n_event = n_event, n_non_event = n_non_event,
      r_squared = NA_real_
    ))
  }
  
  log_info("[LOGIT-DEC] ", model_label,
           " | groups=", nrow(collapsed),
           " | events=", n_event, " | non-events=", n_non_event)
  
  form    <- as.formula(paste("cbind(successes, failures) ~",
                              paste(rhs_vars, collapse = " + ")))
  fit_glm <- tryCatch(
    glm(form, data = as.data.frame(collapsed), family = binomial()),
    error = function(e) {
      log_warn("[LOGIT-DEC] glm failed: ", e$message)
      NULL
    }
  )
  
  if (is.null(fit_glm)) {
    return(data.table(
      term = "(Intercept)", estimate = NA_real_, se = NA_real_,
      z_value = NA_real_, p_value = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
      model_class = "logistic", fit_method = "failed_grouped_glm",
      n_obs = nrow(collapsed), n_event = n_event, n_non_event = n_non_event,
      r_squared = NA_real_
    ))
  }
  
  s <- summary(fit_glm)$coefficients
  data.table(
    term        = rownames(s),
    estimate    = as.numeric(s[, "Estimate"]),
    se          = as.numeric(s[, "Std. Error"]),
    z_value     = as.numeric(s[, "z value"]),
    p_value     = as.numeric(s[, "Pr(>|z|)"]),
    CI_lower    = as.numeric(s[, "Estimate"] - 1.96 * s[, "Std. Error"]),
    CI_upper    = as.numeric(s[, "Estimate"] + 1.96 * s[, "Std. Error"]),
    model_class = "logistic",
    fit_method  = "grouped_glm_decisions",
    n_obs       = nrow(collapsed),
    n_event     = n_event,
    n_non_event = n_non_event,
    r_squared   = NA_real_
  )
}

# ==============================================================================
# SECTION 5: PRECHUNK BRANCH
# ==============================================================================

if (PRECHUNK_ONLY) {
  
  ANALYSIS_LABEL <- tolower(Sys.getenv("ANALYSIS_LABEL", ""))
  if (!ANALYSIS_LABEL %in% c("level", "decline")) {
    stop("[FATAL] PRECHUNK_ONLY=TRUE requires ANALYSIS_LABEL='level' or 'decline'.")
  }
  
  log_info("=== PRECHUNK MODE | ANALYSIS_LABEL=", ANALYSIS_LABEL, " ===")
  
  PREPROC_PATH     <- get_path("stage_04", paste0("preprocessed_", ANALYSIS_LABEL),
                               paths = PATHS)
  SCORE_INDEX_PATH <- get_path("stage_02", "score_index_full_vs_lit", paths = PATHS)
  CHUNKS_DIR       <- get_path("stage_06", "multiverse_results_chunked",
                               paths = PATHS, create_dir = TRUE)
  
  if (!fs::file_exists(PREPROC_PATH)) {
    stop("[FATAL] Preprocessed file not found: ", PREPROC_PATH)
  }
  if (!fs::file_exists(SCORE_INDEX_PATH)) {
    stop("[FATAL] Score index not found: ", SCORE_INDEX_PATH)
  }
  
  log_info("Loading preprocessed data: ", basename(PREPROC_PATH))
  dt <- read_rds_safe(PREPROC_PATH)
  setDT(dt)
  log_info("Rows before filter: ", nrow(dt))
  
  dt <- dt[cf_scenario == CF_SCENARIO &
             model_type  == MODEL_TYPE_F &
             source_tag  == SOURCE_TAG]
  
  if (!nrow(dt)) {
    stop("[FATAL] No rows after filter: cf_scenario=", CF_SCENARIO,
         " model_type=", MODEL_TYPE_F, " source_tag=", SOURCE_TAG)
  }
  log_info("Rows after filter: ", nrow(dt))
  
  # Derive score_base_id if absent
  if (!"score_base_id" %in% names(dt)) {
    dt[, score_base_id := gsub("_raw$", "", score_name)]
  }
  
  log_info("Loading score index: ", basename(SCORE_INDEX_PATH))
  si <- read_rds_safe(SCORE_INDEX_PATH)
  setDT(si)
  # Always retain item_vars (pipe-delimited membership string) alongside any
  # individual item columns that may exist in future index builds.
  si_keep <- intersect(
    c("score_base_id", "n_items", "item_vars", ITEM_DETAIL_COLS),
    names(si)
  )
  si <- si[source_tag == "full", si_keep, with = FALSE]
  
  # Overwrite n_items from score index (authoritative)
  dt[, n_items := NULL]
  dt <- merge(dt, si, by = "score_base_id", all.x = TRUE, sort = FALSE)
  
  missing_items <- sum(is.na(dt$n_items))
  if (missing_items > 0L) {
    log_warn(missing_items, " rows have NA n_items after score index join.")
  }
  
  # Expand item_vars (pipe-delimited) into per-item binary indicator columns
  # when individual item columns are absent (current index schema stores membership
  # as a single packed string rather than one column per item).
  # Expansion is performed on the unique string lookup table for efficiency --
  # there are O(thousands) unique item_vars values vs O(tens of millions) rows.
  need_expansion <- "item_vars" %in% names(dt) &&
    !all(ITEM_DETAIL_COLS %in% names(dt))
  
  if (need_expansion) {
    log_info("Expanding item_vars into binary item indicators (unique-string lookup)...")
    unique_iv <- data.table(item_vars = unique(dt$item_vars))
    for (col in ITEM_DETAIL_COLS) {
      # Match col as a whole pipe-delimited token (not a substring of another name)
      pat <- paste0("(^|\\|)", col, "(\\||$)")
      unique_iv[, (col) := fifelse(
        is.na(item_vars),
        NA_integer_,
        as.integer(grepl(pat, item_vars, perl = TRUE))
      )]
    }
    dt <- merge(dt, unique_iv, by = "item_vars", all.x = TRUE, sort = FALSE)
    dt[, item_vars := NULL]
    log_info("Item indicator expansion complete.")
  } else if ("item_vars" %in% names(dt)) {
    # Individual columns already present; drop the packed string
    dt[, item_vars := NULL]
  }
  
  # Build aggregated item families
  log_info("Building item family indicators...")
  dt <- .add_item_families(dt)
  
  # Add decision variables
  dt <- .add_decision_vars(dt)
  
  # Add outcome columns and filter
  dt <- .add_outcomes(dt)
  
  if (!nrow(dt)) stop("[FATAL] No rows after outcome filtering.")
  log_info("Rows after outcome filtering: ", nrow(dt))
  
  # Trim to only columns needed downstream
  KEEP <- unique(c("delta", "se", "sign_binary",
                   "score_type", "is_weekly", "n_items",
                   ITEM_AGG_COLS))
  KEEP <- intersect(KEEP, names(dt))
  dt   <- dt[, ..KEEP]
  
  # Set factor levels explicitly for consistent biglm/glm across chunks
  dt[, score_type := factor(score_type, levels = SCORE_TYPE_LEVELS)]
  
  # Write chunks
  n_rows   <- nrow(dt)
  n_chunks <- ceiling(n_rows / META_CHUNK_SIZE)
  dt[, .chunk := ceiling(.I / META_CHUNK_SIZE)]
  
  log_info("Writing ", n_chunks, " chunks to: ", CHUNKS_DIR,
           " | rows_per_chunk~", META_CHUNK_SIZE)
  
  for (cid in seq_len(n_chunks)) {
    sub      <- dt[.chunk == cid]
    sub[, .chunk := NULL]
    out_path <- fs::path(CHUNKS_DIR,
                         sprintf("%s_chunk_%04d.rds", ANALYSIS_LABEL, cid))
    write_rds_safe(sub, out_path, compress = .compress, validate = FALSE, verbose = FALSE)
    log_info("  Chunk ", cid, "/", n_chunks, ": ", nrow(sub), " rows -> ",
             basename(out_path))
  }
  
  log_info("Prechunk complete for ANALYSIS_LABEL=", ANALYSIS_LABEL)
  quit(save = "no")
}

# ==============================================================================
# SECTION 6: ARRAY TASK ROUTING
# ==============================================================================

task_id        <- get_task_id()
ANALYSIS_LABEL <- if (task_id <= 4L) "level" else "decline"
SLOT_ID        <- ((task_id - 1L) %% 4L) + 1L

mg <- MODEL_GRID[slot_id == SLOT_ID]
if (!nrow(mg)) stop("[FATAL] Invalid slot_id=", SLOT_ID)

PRED_FAMILY  <- mg$predictor_family
OUTCOME_TYPE <- mg$outcome_type
MODEL_CLASS  <- mg$model_class
RHS_VARS     <- PREDICTORS[[PRED_FAMILY]]
OUTCOME_VAR  <- if (OUTCOME_TYPE == "delta") "delta" else "sign_binary"

log_info("task_id=", task_id,
         " | analysis=", ANALYSIS_LABEL,
         " | slot=", SLOT_ID,
         " | pred=", PRED_FAMILY,
         " | outcome=", OUTCOME_TYPE,
         " | class=", MODEL_CLASS)

# Resolve paths
CHUNKS_DIR  <- get_path("stage_06", "multiverse_results_chunked", paths = PATHS)
SLOTS_DIR   <- get_path("stage_06", "results_slots_dir", paths = PATHS, create_dir = TRUE)

# Check chunks exist
chunk_files_check <- as.character(fs::dir_ls(
  CHUNKS_DIR,
  regexp = paste0(ANALYSIS_LABEL, "_chunk_\\d{4}\\.rds$"),
  type   = "file"
))
if (!length(chunk_files_check)) {
  stop("[FATAL] No chunks found for analysis='", ANALYSIS_LABEL,
       "' in: ", CHUNKS_DIR,
       "\n  Run 06A with PRECHUNK_ONLY=TRUE ANALYSIS_LABEL=", ANALYSIS_LABEL, " first.")
}
log_info("Found ", length(chunk_files_check), " chunk files for ", ANALYSIS_LABEL)

# ==============================================================================
# SECTION 7: FIT MODEL
# ==============================================================================

model_label <- paste(ANALYSIS_LABEL, PRED_FAMILY, OUTCOME_TYPE, sep = "_")

res <- tryCatch({
  if (MODEL_CLASS == "linear") {
    .fit_linear_biglm(CHUNKS_DIR, ANALYSIS_LABEL, OUTCOME_VAR, RHS_VARS, model_label)
  } else if (PRED_FAMILY == "items") {
    .fit_logistic_items(CHUNKS_DIR, ANALYSIS_LABEL, OUTCOME_VAR, RHS_VARS, model_label)
  } else {
    .fit_logistic_decisions(CHUNKS_DIR, ANALYSIS_LABEL, OUTCOME_VAR, RHS_VARS, model_label)
  }
}, error = function(e) {
  log_error("[FATAL] Model fitting failed: ", e$message)
  NULL
})

if (is.null(res) || !nrow(res)) {
  stop("[FATAL] No results from model slot=", SLOT_ID, " analysis=", ANALYSIS_LABEL)
}

# Attach metadata columns
res[, `:=`(
  analysis_label   = ANALYSIS_LABEL,
  cf_scenario      = CF_SCENARIO,
  model_type       = MODEL_TYPE_F,
  source_tag       = SOURCE_TAG,
  predictor_family = PRED_FAMILY,
  outcome_type     = OUTCOME_TYPE,
  model_class      = MODEL_CLASS,
  slot_id          = SLOT_ID
)]

# Canonical column order
col_order <- c(
  "analysis_label", "cf_scenario", "model_type", "source_tag",
  "predictor_family", "outcome_type", "model_class", "fit_method",
  "slot_id", "term",
  "estimate", "se", "z_value", "p_value", "CI_lower", "CI_upper",
  "n_obs", "n_event", "n_non_event", "r_squared"
)
setcolorder(res, intersect(col_order, names(res)))

# ==============================================================================
# SECTION 8: SAVE
# ==============================================================================

out_path <- fs::path(SLOTS_DIR,
                     sprintf("exploratory_%s_slot_%02d.rds", ANALYSIS_LABEL, SLOT_ID))

write_rds_safe(res, out_path, compress = .compress, validate = TRUE, verbose = TRUE)

log_info("Saved: ", basename(out_path), " (", nrow(res), " rows)")
log_info("Stage 06A complete | task=", task_id,
         " | analysis=", ANALYSIS_LABEL, " | slot=", SLOT_ID)