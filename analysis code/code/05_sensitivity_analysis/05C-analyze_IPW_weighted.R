#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 05_sensitivity_analysis/05C-analyze_IPW_weighted.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • ARRAY SCRIPT (SGE qsub -t 1-N).
##   • Runs BOTH IPW-weighted and unweighted cognitive Level / Decline analyses
##     for the sampled FULL score universe, using IPW score chunks (05A) and
##     weight chunks (05B). Both analyses are written to a single output file
##     distinguished by the weight_mode column ("ipw" vs "unweighted").
##
##   • For each task (= IPW chunk):
##       1) Resolves ipw_chunk_id via manifest_ipw.rds
##       2) Loads HRS analytic panel (level: hrs_analytic; decline: hrs_analytic_lagged)
##       3) Loads IPW score chunk (05A) and weight chunk (05B)
##       4) For each base score × score_type combination:
##            - Derives exposure column + counterfactual scalars from 05A meta
##            - Builds analysis dataset (HRS + baseline exposure + row-level weights)
##            - Fits 4 models per score (2 model_types × 2 weight_modes):
##                weight_mode = "ipw":
##                  GEE (geepack::geeglm; exchangeable correlation; IPW weights)
##                weight_mode = "unweighted":
##                  LMM (lme4::lmer; bobyqa optimizer; exact Stage 03 engine)
##            - Extracts β + robust/REML SE and computes g-computation contrasts:
##                Δ_min_obs = β × (score_min − score_obs)
##                Δ_min_max = β × (score_min − score_max)
##       5) Assembles and saves a single per-chunk result file
##
## ANALYSIS TOGGLE (ENV VAR)
##   • ANALYSIS_LABEL: "level" (default) or "decline"
##       - Controls which HRS dataset is loaded, which model formulas are used,
##         and which output directory receives results
##
## PIPELINE POSITION
##   • Stage 05: Sensitivity Analysis (IPW)
##   • Inputs:
##       - Stage 02 analytic panel (hrs_analytic or hrs_analytic_lagged)
##       - Stage 02D IPW chunk manifest   (manifest_ipw.rds)
##       - Stage 05A IPW score chunks     (ipw_scores_chunks/)
##       - Stage 05B IPW weight chunks    (weights_chunks/)
##   • Downstream consumers:
##       - 05D-generate_IPW_figures_and_diagnostics.R
##
## PIPELINE / CONFIG (CENTRALIZED)
##   • config/paths.yml           (raw inputs + stage outputs)
##   • config/analysis_params.yml (optional; compression, score_types, filters)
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
##   • ANALYSIS_LABEL  : "level" or "decline" (default: "level")
##   • NWORKERS        : reserved; no within-task parallelism used here
##
## ARRAY SHAPE (SCC)
##   • Tasks 1..N map to IPW chunks via manifest_ipw.rds
##   • N = nrow(manifest_ipw) = 4,189 chunks
##   • Submit separately for level and decline (ANALYSIS_LABEL toggle)
##
## MODELS
##   • Unweighted (LMM — exact Stage 03 engine):
##       Level basic   : cog_z ~ age + gender + race + base_educat + exposure + (1|hhidpn)
##       Level expanded: + base_conde + base_bmi + base_adl + base_depress
##       Decline basic : cog_z ~ base_age*time + gender*time + race*time +
##                               base_educat*time + time*exposure + (1|hhidpn)
##       Decline expanded: + base_conde*time + base_bmi*time + base_adl*time +
##                               base_depress*time
##       Optimizer: bobyqa; REML = FALSE
##   • IPW-weighted (GEE):
##       Same covariate sets as above; no random effects term
##       family = gaussian; corstr = "exchangeable"
##       Weights: row-level ipw_final_<exposure_col> from 05B
##
## INPUTS (configured via config/paths.yml)
##   • stage_02 / hrs_analytic          → 02_score_generation/hrs_analytic.rds
##   • stage_02 / hrs_analytic_lagged   → 02_score_generation/hrs_analytic_lagged.rds
##   • stage_02 / manifest_ipw          → 02_score_generation/ipw_scores/manifest_ipw.rds
##   • stage_05 / ipw_scores_chunks     → 05_sensitivity_analysis/ipw_scores/chunks/
##   • stage_05 / weights_chunks        → 05_sensitivity_analysis/weights/chunks/
##
## OUTPUT (configured via config/paths.yml)
##   • stage_05 / level_results_chunks  → 05_sensitivity_analysis/results/level/chunks/
##       - level_ipw_full_chunk_%04d.rds
##   • stage_05 / decline_results_chunks → 05_sensitivity_analysis/results/decline/chunks/
##       - decline_ipw_full_chunk_%04d.rds
##
##   Each output file is a data.table with schema compatible with Stage 04A
##   preprocessing, extended by weight_mode and IPW-specific provenance columns:
##     analysis_type, task_id, ipw_chunk_id, score_base_id, score_name,
##     cutoff, source_tag, score_type, model_type, weight_mode,
##     cf_scenario, delta, se_beta, se_theoretical, contrast_scalar,
##     n_ids_sample, score_obs, score_cf_min, score_cf_max,
##     n_items, item_vars, exposure_col, ipw_col
##
## ASSUMPTIONS
##   • 05A score chunks contain hhidpn and all derived columns referenced by $meta
##   • 05B weight chunks contain hhidpn, year (and time for decline), plus
##     ipw_final_<exposure_col> columns
##   • Exposure columns are baseline-level (one value per person); they are
##     merged into the panel by hhidpn and treated as time-constant
##   • min_obs_decline filter (default: 2) applied for decline only
##   • Thread safety is enforced (setDTthreads(1); single-thread BLAS)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(lme4)
  library(geepack)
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

# ==============================================================================
# SECTION 1: RUNTIME TOGGLES + TASK ROUTING
# ==============================================================================

# -----------------------
# Analysis label toggle
# -----------------------
ANALYSIS_LABEL <- tolower(Sys.getenv("ANALYSIS_LABEL", "level"))
if (!ANALYSIS_LABEL %in% c("level", "decline")) {
  stop("[FATAL] ANALYSIS_LABEL must be 'level' or 'decline'; got: ", ANALYSIS_LABEL)
}

# -----------------------
# Score types + decline filter
# -----------------------
score_types <- PARAMS$main_analysis$score_types
if (is.null(score_types) || !length(score_types)) {
  score_types <- c("continuous", "tertile", "quartile", "quintile", "median")
}
score_types <- as.character(score_types)

min_obs_decline <- 2L
if (!is.null(PARAMS$main_analysis$filters$min_obs_decline)) {
  min_obs_decline <- as.integer(PARAMS$main_analysis$filters$min_obs_decline)
  if (is.na(min_obs_decline) || min_obs_decline < 1L) min_obs_decline <- 2L
}

# -----------------------
# Resolve paths
# -----------------------
HRS_PATH      <- if (ANALYSIS_LABEL == "level") {
  get_path("stage_02", "hrs_analytic",        paths = PATHS)
} else {
  get_path("stage_02", "hrs_analytic_lagged", paths = PATHS)
}

IPW_MANIFEST_PATH <- get_path("stage_02", "manifest_ipw",       paths = PATHS)
IPW_SCORES_DIR    <- get_path("stage_05", "ipw_scores_chunks",  paths = PATHS)
WEIGHTS_DIR       <- get_path("stage_05", "weights_chunks",     paths = PATHS)

RESULTS_DIR <- if (ANALYSIS_LABEL == "level") {
  get_path("stage_05", "level_results_chunks",   paths = PATHS, create_dir = TRUE)
} else {
  get_path("stage_05", "decline_results_chunks", paths = PATHS, create_dir = TRUE)
}

# -----------------------
# Task routing
# -----------------------
task_id <- get_task_id()
host    <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")

log_info("Stage 05C starting.")
log_info("Host=", host, " | pid=", Sys.getpid(),
         " | task_id=", task_id,
         " | ANALYSIS_LABEL=", ANALYSIS_LABEL)
log_info("hrs_analytic:    ", HRS_PATH)
log_info("manifest_ipw:    ", IPW_MANIFEST_PATH)
log_info("ipw_scores_dir:  ", IPW_SCORES_DIR)
log_info("weights_dir:     ", WEIGHTS_DIR)
log_info("results_dir:     ", RESULTS_DIR)

if (!fs::file_exists(IPW_MANIFEST_PATH)) {
  stop("[FATAL] manifest_ipw not found: ", IPW_MANIFEST_PATH)
}

log_info("Loading IPW manifest...")
ipw_manifest <- read_rds_safe(IPW_MANIFEST_PATH)
setDT(ipw_manifest)

if (!all(c("task_index", "ipw_chunk_id") %chin% names(ipw_manifest))) {
  stop("[FATAL] manifest_ipw.rds must contain: task_index, ipw_chunk_id")
}
if (task_id > nrow(ipw_manifest)) {
  stop("[FATAL] task_id ", task_id, " exceeds manifest size ", nrow(ipw_manifest))
}

this_task    <- ipw_manifest[task_index == task_id]
if (nrow(this_task) != 1L) {
  stop("[FATAL] manifest has ", nrow(this_task), " rows for task_index=", task_id,
       " (expected exactly 1)")
}
ipw_chunk_id <- this_task$ipw_chunk_id

log_info("task_index=", task_id, " | ipw_chunk_id=", sprintf("%04d", ipw_chunk_id))

# -----------------------
# Skip-if-complete check
# -----------------------
out_path <- fs::path(
  RESULTS_DIR,
  sprintf("%s_ipw_full_chunk_%04d.rds", ANALYSIS_LABEL, ipw_chunk_id)
)

if (is_valid_rds(out_path)) {
  log_info("Skipping chunk #", sprintf("%04d", ipw_chunk_id),
           " — output already valid: ", basename(out_path))
  quit(save = "no")
}

# ==============================================================================
# SECTION 2: LOAD DATA
# ==============================================================================

# -----------------------
# Validate chunk inputs exist
# -----------------------
ipw_scores_path  <- fs::path(IPW_SCORES_DIR,
                             sprintf("ipw_scores_chunk_%04d.rds",  ipw_chunk_id))
ipw_weights_path <- fs::path(WEIGHTS_DIR,
                             sprintf("ipw_weights_chunk_%04d.rds", ipw_chunk_id))

if (!fs::file_exists(ipw_scores_path)) {
  stop("[FATAL] IPW score chunk not found (run 05A first): ", ipw_scores_path)
}
if (!fs::file_exists(ipw_weights_path)) {
  stop("[FATAL] IPW weight chunk not found (run 05B first): ", ipw_weights_path)
}

# -----------------------
# HRS analytic panel
# -----------------------
if (!fs::file_exists(HRS_PATH)) {
  stop("[FATAL] HRS analytic dataset not found: ", HRS_PATH)
}

log_info("Loading HRS analytic panel...")
hrs <- read_rds_safe(HRS_PATH)
if (!is.data.table(hrs)) setDT(hrs)
hrs[, hhidpn := as.character(hhidpn)]

log_info("Loaded HRS (", ANALYSIS_LABEL, "): ",
         nrow(hrs), " rows | ", length(unique(hrs$hhidpn)), " participants")

# -----------------------
# IPW score chunk (05A)
# -----------------------
log_info("Loading IPW score chunk: ", basename(ipw_scores_path))
scores_obj <- read_rds_safe(ipw_scores_path)

if (!is.list(scores_obj) || !all(c("scores", "meta") %chin% names(scores_obj))) {
  stop("[FATAL] IPW score chunk must be a list with $scores and $meta.")
}

scores_dt <- scores_obj$scores
meta_dt   <- scores_obj$meta
if (!is.data.table(scores_dt)) setDT(scores_dt)
if (!is.data.table(meta_dt))   setDT(meta_dt)
scores_dt[, hhidpn := as.character(hhidpn)]

required_meta_cols <- c(
  "score_base_id", "cutoff", "n_items", "item_vars",
  "col_std", "col_tertile_binary", "col_quartile_binary",
  "col_quintile_binary", "col_median_binary"
)
missing_meta <- setdiff(required_meta_cols, names(meta_dt))
if (length(missing_meta)) {
  stop("[FATAL] IPW score meta missing required columns: ",
       paste(missing_meta, collapse = ", "))
}

log_info("Score chunk #", sprintf("%04d", ipw_chunk_id),
         ": ", nrow(meta_dt), " base scores | ",
         ncol(scores_dt) - 1L, " score columns")

# -----------------------
# IPW weight chunk (05B)
# -----------------------
log_info("Loading IPW weight chunk: ", basename(ipw_weights_path))
weights_obj <- read_rds_safe(ipw_weights_path)

if (!is.list(weights_obj) || !"weights_long" %chin% names(weights_obj)) {
  stop("[FATAL] IPW weight chunk must be a list with $weights_long.")
}

weights_dt <- weights_obj$weights_long
if (!is.data.table(weights_dt)) setDT(weights_dt)
weights_dt[, hhidpn := as.character(hhidpn)]

log_info("Weight chunk #", sprintf("%04d", ipw_chunk_id),
         ": ", nrow(weights_dt), " rows | ",
         sum(grepl("^ipw_final_", names(weights_dt))), " weight columns")

# ==============================================================================
# SECTION 3: ANALYSIS HELPERS
# ==============================================================================

# -----------------------
# Exposure column → score_type mapping (from 05A meta)
# -----------------------
exposure_col_for <- function(meta_row, type_key) {
  switch(type_key,
         "continuous" = meta_row$col_std,
         "tertile"    = meta_row$col_tertile_binary,
         "quartile"   = meta_row$col_quartile_binary,
         "quintile"   = meta_row$col_quintile_binary,
         "median"     = meta_row$col_median_binary,
         stop("[FATAL] Unknown score_type: ", type_key)
  )
}

# -----------------------
# Counterfactual scalars
# -----------------------
# Continuous: min/max of observed baseline exposure values in analytic sample
# Binary: 0 (min) / 1 (max) — fixed by operationalization
cf_scalars_for <- function(exposure_vec, type_key) {
  if (type_key == "continuous") {
    list(
      cf_min = suppressWarnings(min(exposure_vec, na.rm = TRUE)),
      cf_max = suppressWarnings(max(exposure_vec, na.rm = TRUE))
    )
  } else {
    list(cf_min = 0, cf_max = 1)
  }
}

# -----------------------
# Coefficient extractors (unified: handles both lmer and geeglm)
# -----------------------
.get_coef_table <- function(fit) {
  tryCatch(
    {
      s <- summary(fit)
      if (!is.null(s$coefficients)) s$coefficients else NULL
    },
    error = function(e) NULL
  )
}

.se_col_name <- function(tab) {
  # geepack uses "Std.err"; lme4 uses "Std. Error"
  if ("Std.err"   %in% colnames(tab)) return("Std.err")
  if ("Std. Error" %in% colnames(tab)) return("Std. Error")
  colnames(tab)[2L]  # fallback: second column
}

extract_beta_main <- function(fit, var_name) {
  tab <- .get_coef_table(fit)
  if (is.null(tab)) return(NA_real_)
  rn  <- rownames(tab)
  hit <- which(rn %chin% var_name)
  if (!length(hit)) hit <- which(rn %chin% paste0("`", var_name, "`"))
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], "Estimate"])
}

extract_se_main <- function(fit, var_name) {
  tab <- .get_coef_table(fit)
  if (is.null(tab)) return(NA_real_)
  rn  <- rownames(tab)
  hit <- which(rn %chin% var_name)
  if (!length(hit)) hit <- which(rn %chin% paste0("`", var_name, "`"))
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], .se_col_name(tab)])
}

extract_beta_time_interaction <- function(fit, var_name) {
  tab <- .get_coef_table(fit)
  if (is.null(tab)) return(NA_real_)
  rn     <- rownames(tab)
  target <- c(paste0("time:", var_name), paste0(var_name, ":time"))
  hit    <- which(rn %chin% target)
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], "Estimate"])
}

extract_se_time_interaction <- function(fit, var_name) {
  tab <- .get_coef_table(fit)
  if (is.null(tab)) return(NA_real_)
  rn     <- rownames(tab)
  target <- c(paste0("time:", var_name), paste0(var_name, ":time"))
  hit    <- which(rn %chin% target)
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], .se_col_name(tab)])
}

# -----------------------
# LMM fitter (unweighted — exact Stage 03 engine)
# -----------------------
fit_lmm <- function(md_df, var_name, form) {
  tryCatch(
    lmer(form, data = md_df, REML = FALSE,
         control = lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)),
    error = function(e) {
      log_warn("LMM fit failed [", var_name, "]: ", e$message)
      NULL
    }
  )
}

# -----------------------
# GEE fitter (IPW-weighted)
# -----------------------
fit_gee <- function(md_df, var_name, form) {
  tryCatch(
    geepack::geeglm(
      formula = form,
      id      = hhidpn,
      data    = md_df,
      family  = gaussian,
      corstr  = "exchangeable",
      weights = .ipw_w          # references the column directly by literal name
    ),
    error = function(e) {
      log_warn("GEE fit failed [", var_name, "]: ", e$message)
      NULL
    }
  )
}

# -----------------------
# Result row builder
# -----------------------
make_result_rows <- function(beta, se_beta, cf_scenario_vals,
                             score_obs, score_cf_min, score_cf_max,
                             n_ids, analysis_label, ipw_chunk_id, task_id,
                             score_base_id, score_name, cutoff, source_tag,
                             score_type, model_type, weight_mode,
                             n_items, item_vars, exposure_col, ipw_col_name) {
  rows <- list()
  for (scenario in names(cf_scenario_vals)) {
    contrast <- cf_scenario_vals[[scenario]]
    delta    <- if (is.finite(beta) && is.finite(contrast)) beta * contrast else NA_real_
    se_theo  <- if (is.finite(se_beta)) abs(contrast) * se_beta else NA_real_
    
    rows[[length(rows) + 1L]] <- data.table(
      analysis_type   = analysis_label,
      task_id         = task_id,
      ipw_chunk_id    = ipw_chunk_id,
      score_base_id   = score_base_id,
      score_name      = score_name,
      cutoff          = cutoff,
      source_tag      = source_tag,
      score_type      = score_type,
      model_type      = model_type,
      weight_mode     = weight_mode,
      cf_scenario     = scenario,
      delta           = delta,
      se_beta         = se_beta,
      se_theoretical  = se_theo,
      contrast_scalar = contrast,
      n_ids_sample    = n_ids,
      score_obs       = score_obs,
      score_cf_min    = score_cf_min,
      score_cf_max    = score_cf_max,
      n_items         = n_items,
      item_vars       = item_vars,
      exposure_col    = exposure_col,
      ipw_col         = ipw_col_name
    )
  }
  rows
}

# ==============================================================================
# SECTION 4: PER-SCORE PROCESSING LOOP
# ==============================================================================

n_scores <- nrow(meta_dt)

# Weight join key columns (level uses hhidpn+year; decline also needs time)
weight_key_cols <- if (ANALYSIS_LABEL == "decline" && "time" %chin% names(weights_dt)) {
  c("hhidpn", "year", "time")
} else {
  c("hhidpn", "year")
}

log_info("Processing ", n_scores, " base scores for chunk #",
         sprintf("%04d", ipw_chunk_id), " (", ANALYSIS_LABEL,
         " | NWORKERS=", NWORKERS, ")...")

# Worker function: process one base score, return list of result row data.tables
.process_one_base_score <- function(i) {
  ms            <- meta_dt[i]
  score_base_id <- ms$score_base_id
  cutoff        <- ms$cutoff
  n_items       <- ms$n_items
  item_vars_fmt <- paste(as.character(ms$item_vars), collapse = ";")
  
  rows_out <- list()
  
  for (type_key in score_types) {
    
    exposure_col <- tryCatch(
      exposure_col_for(ms, type_key),
      error = function(e) NULL
    )
    if (is.null(exposure_col) || !nzchar(exposure_col)) next
    if (!exposure_col %chin% names(scores_dt))          next
    
    score_dt <- scores_dt[, .(hhidpn, exposure = get(exposure_col))]
    score_dt <- score_dt[is.finite(exposure)]
    if (!nrow(score_dt)) next
    
    score_obs <- mean(score_dt$exposure, na.rm = TRUE)
    cfs       <- cf_scalars_for(score_dt$exposure, type_key)
    if (!is.finite(cfs$cf_min) || !is.finite(cfs$cf_max)) next
    
    cf_scenario_vals <- list(
      min_obs = cfs$cf_min - score_obs,
      min_max = cfs$cf_min - cfs$cf_max
    )
    
    ipw_col_name <- paste0("ipw_final_", exposure_col)
    has_ipw      <- ipw_col_name %chin% names(weights_dt)
    
    w_keep <- intersect(c(weight_key_cols, if (has_ipw) ipw_col_name else NULL),
                        names(weights_dt))
    w_sub  <- weights_dt[, w_keep, with = FALSE]
    if (has_ipw) w_sub <- w_sub[is.finite(get(ipw_col_name))]
    
    md <- merge(hrs, w_sub, by = weight_key_cols, all = FALSE)
    if (!nrow(md)) next
    md <- merge(md, score_dt, by = "hhidpn", all = FALSE)
    if (!nrow(md)) next
    
    if (ANALYSIS_LABEL == "decline") {
      md <- md[is.finite(exposure) & !is.na(cog_z) & is.finite(time)]
      if (!nrow(md)) next
      ids_ok <- md[, .N, by = hhidpn][N >= min_obs_decline, hhidpn]
      if (!length(ids_ok)) next
      md <- md[hhidpn %chin% as.character(ids_ok)]
    } else {
      md <- md[is.finite(exposure) & !is.na(cog_z)]
      if (!nrow(md)) next
    }
    
    md_df        <- as.data.frame(md)
    md_df$hhidpn <- as.character(md_df$hhidpn)
    n_ids        <- length(unique(md_df$hhidpn))
    
    if (ANALYSIS_LABEL == "level") {
      form_basic_lmm <- as.formula("cog_z ~ age + gender + race + base_educat + exposure + (1 | hhidpn)")
      form_exp_lmm   <- as.formula(paste0("cog_z ~ age + gender + race + base_educat + ",
                                          "base_conde + base_bmi + base_adl + base_depress + exposure + (1 | hhidpn)"))
      form_basic_gee <- as.formula("cog_z ~ age + gender + race + base_educat + exposure")
      form_exp_gee   <- as.formula(paste0("cog_z ~ age + gender + race + base_educat + ",
                                          "base_conde + base_bmi + base_adl + base_depress + exposure"))
    } else {
      form_basic_lmm <- as.formula(paste0("cog_z ~ base_age*time + gender*time + race*time + ",
                                          "base_educat*time + time*exposure + (1 | hhidpn)"))
      form_exp_lmm   <- as.formula(paste0("cog_z ~ base_age*time + gender*time + race*time + base_educat*time + ",
                                          "base_conde*time + base_bmi*time + base_adl*time + base_depress*time + ",
                                          "time*exposure + (1 | hhidpn)"))
      form_basic_gee <- as.formula(paste0("cog_z ~ base_age*time + gender*time + race*time + ",
                                          "base_educat*time + time*exposure"))
      form_exp_gee   <- as.formula(paste0("cog_z ~ base_age*time + gender*time + race*time + base_educat*time + ",
                                          "base_conde*time + base_bmi*time + base_adl*time + base_depress*time + ",
                                          "time*exposure"))
    }
    
    exp_needed   <- c("base_conde", "base_bmi", "base_adl", "base_depress")
    has_expanded <- all(exp_needed %chin% names(md_df)) &&
      all(sapply(exp_needed, function(v) any(is.finite(md_df[[v]]))))
    
    for (model_type in c("basic", "expanded")) {
      if (model_type == "expanded" && !has_expanded) next
      
      form_lmm <- if (model_type == "basic") form_basic_lmm else form_exp_lmm
      form_gee <- if (model_type == "basic") form_basic_gee else form_exp_gee
      
      # Unweighted LMM
      fit_unw <- fit_lmm(md_df, "exposure", form_lmm)
      if (!is.null(fit_unw)) {
        beta_unw <- if (ANALYSIS_LABEL == "level") extract_beta_main(fit_unw, "exposure") else
          extract_beta_time_interaction(fit_unw, "exposure")
        se_unw   <- if (ANALYSIS_LABEL == "level") extract_se_main(fit_unw, "exposure") else
          extract_se_time_interaction(fit_unw, "exposure")
        rows_out <- c(rows_out,
                      make_result_rows(
                        beta = beta_unw, se_beta = se_unw,
                        cf_scenario_vals = cf_scenario_vals,
                        score_obs = score_obs, score_cf_min = cfs$cf_min, score_cf_max = cfs$cf_max,
                        n_ids = n_ids, analysis_label = ANALYSIS_LABEL,
                        ipw_chunk_id = ipw_chunk_id, task_id = task_id,
                        score_base_id = score_base_id, score_name = exposure_col,
                        cutoff = cutoff, source_tag = "full", score_type = type_key,
                        model_type = model_type, weight_mode = "unweighted",
                        n_items = n_items, item_vars = item_vars_fmt,
                        exposure_col = exposure_col, ipw_col_name = NA_character_
                      )
        )
      }
      
      # IPW-weighted GEE
      if (has_ipw) {
        md_ipw <- md_df[is.finite(md_df[[ipw_col_name]]), ]
        if (nrow(md_ipw)) {
          md_ipw$.ipw_w <- md_ipw[[ipw_col_name]]
          fit_ipw <- fit_gee(md_ipw, "exposure", form_gee)
          if (!is.null(fit_ipw)) {
            beta_ipw <- if (ANALYSIS_LABEL == "level") extract_beta_main(fit_ipw, "exposure") else
              extract_beta_time_interaction(fit_ipw, "exposure")
            se_ipw   <- if (ANALYSIS_LABEL == "level") extract_se_main(fit_ipw, "exposure") else
              extract_se_time_interaction(fit_ipw, "exposure")
            rows_out <- c(rows_out,
                          make_result_rows(
                            beta = beta_ipw, se_beta = se_ipw,
                            cf_scenario_vals = cf_scenario_vals,
                            score_obs = score_obs, score_cf_min = cfs$cf_min, score_cf_max = cfs$cf_max,
                            n_ids = length(unique(md_ipw$hhidpn)), analysis_label = ANALYSIS_LABEL,
                            ipw_chunk_id = ipw_chunk_id, task_id = task_id,
                            score_base_id = score_base_id, score_name = exposure_col,
                            cutoff = cutoff, source_tag = "full", score_type = type_key,
                            model_type = model_type, weight_mode = "ipw",
                            n_items = n_items, item_vars = item_vars_fmt,
                            exposure_col = exposure_col, ipw_col_name = ipw_col_name
                          )
            )
          }
        }
      }
    }   # model_type
  }     # score_type
  
  rows_out
}

result_rows_nested <- furrr::future_map(
  seq_len(n_scores),
  .process_one_base_score,
  .options = furrr::furrr_options(
    seed     = TRUE,
    packages = c("data.table", "lme4", "geepack"),   # ADD
    globals  = list(
      meta_dt                       = meta_dt,
      scores_dt                     = scores_dt,
      hrs                           = hrs,
      weights_dt                    = weights_dt,
      weight_key_cols               = weight_key_cols,
      score_types                   = score_types,
      ANALYSIS_LABEL                = ANALYSIS_LABEL,
      ipw_chunk_id                  = ipw_chunk_id,
      task_id                       = task_id,
      min_obs_decline               = min_obs_decline,
      exposure_col_for              = exposure_col_for,
      cf_scalars_for                = cf_scalars_for,
      fit_lmm                       = fit_lmm,
      fit_gee                       = fit_gee,
      make_result_rows              = make_result_rows,
      extract_beta_main             = extract_beta_main,
      extract_se_main               = extract_se_main,
      extract_beta_time_interaction = extract_beta_time_interaction,
      extract_se_time_interaction   = extract_se_time_interaction,
      .get_coef_table               = .get_coef_table,
      .se_col_name                  = .se_col_name,
      log_info                      = log_info,      # ADD
      log_warn                      = log_warn,      # ADD
      log_msg                       = log_msg        # ADD
    )
  )
)

result_rows <- unlist(result_rows_nested, recursive = FALSE)

# ==============================================================================
# SECTION 5: ASSEMBLE AND SAVE
# ==============================================================================

log_info("Assembling results...")

results_all <- rbindlist(result_rows, use.names = TRUE, fill = TRUE)

if (!nrow(results_all)) {
  stop("[FATAL] No results generated for chunk #", sprintf("%04d", ipw_chunk_id),
       " (", ANALYSIS_LABEL, ") — nothing to save.")
}

log_info("Results rows: ", nrow(results_all),
         " | weight_mode breakdown:")
print(results_all[, .N, by = .(weight_mode, model_type, cf_scenario)][
  order(weight_mode, model_type, cf_scenario)])

write_rds_safe(
  obj      = results_all,
  path     = out_path,
  compress = .compress,
  validate = TRUE,
  verbose  = TRUE
)

log_info("Saved: ", basename(out_path), " (", nrow(results_all), " rows)")
log_info("Stage 05C complete for chunk #", sprintf("%04d", ipw_chunk_id),
         " (", ANALYSIS_LABEL, ")")