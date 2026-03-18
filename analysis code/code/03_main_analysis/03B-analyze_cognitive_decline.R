#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/03B-analyze_cognitive_decline.R
## DATE    : 13-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   * Estimate multiverse results for cognitive DECLINE using linear mixed models:
##       1) Iterate over social isolation score specifications (FULL + LIT)
##       2) Fit LMMs with random intercepts for participants (hhidpn)
##       3) Extract *_time*score (time interaction) and its SE
##       4) Compute g-computation contrasts for hypothetical interventions:
##           - Min*Observed:   * = *_time*score * (score_min * score_obs)
##           - Min*Max:        * = *_time*score * (score_min * score_max)
##       5) Save tidy, per-chunk results for downstream preprocessing/figures
##
## PIPELINE POSITION
##   * Stage 03: Main Analysis (DECLINE)
##   * Inputs:
##       - Stage 02 analytic LAGGED dataset (time-indexed panel with time)
##       - FULL chunk manifest + score chunk files (monthly/weekly cutoffs)
##       - Optional literature score file
##   * Downstream consumers:
##       - Stage 03 preprocessing/summary scripts (spec summaries, figures, meta-regression)
##
## CONFIG / I-O CONTRACT (NEW STRUCTURE)
##   * Uses centralized pipeline config:
##       - config/paths.yml
##       - config/analysis_params.yml (optional; score types, filters, etc.)
##       - code/utils/io_helpers.R
##   * Required env vars (recommended via config/scc_env.sh or ~/.Renviron):
##       - MULTIVERSE_CODE_ROOT
##       - MULTIVERSE_OUT_ROOT (optional override)
##       - PATHS_YML (optional override)
##       - PARAMS_YML (optional override)
##
## RUNTIME CONTROLS (SCC)
##   * Array execution:
##       - Task ID is read from SGE_TASK_ID / SLURM_ARRAY_TASK_ID (via io_helpers)
##   * Optional env vars:
##       - ONLY_SOURCE: "", "full", "lit" (default: both)
##       - NWORKERS: PSOCK workers for within-task parallelism (default: allocated cores)
##
## FILTERS (analysis_params.yml)
##   * Minimum observations per person for decline models:
##       - min_obs_decline (default: 2)
##     Individuals with fewer than min_obs_decline non-missing rows are excluded.
##
## MODELS
##   * Basic:
##       cog_z ~ base_age*time + gender*time + race*time + base_educat*time
##              + time*score + (1 | hhidpn)
##   * Expanded:
##       cog_z ~ base_age*time + gender*time + race*time + base_educat*time
##              + base_conde*time + base_bmi*time + base_adl*time + base_depress*time
##              + time*score + (1 | hhidpn)
##
## OUTPUT (paths.yml)
##   * Stage 03 decline results (one file per cutoff * source * chunk):
##       - output/03_main_analysis/decline_results/
##           decline_<cutoff>_<source>_chunk_<####>.rds
##
## ASSUMPTIONS
##   * Stage 02 lagged dataset includes time, cog_z, and baseline covariates
##   * FULL exposure operationalizations can be derived from baseline score values
##     (standardization + quantile-based binary thresholds)
##   * Literature scores are treated as provided (no re-operationalization), and
##     counterfactual bounds are based on observed min/max within analytic sample
##   * Thread safety is enforced (setDTthreads(1); single-thread BLAS)
##
#################################################################################

suppressPackageStartupMessages({
  library(lme4)
  library(parallel)
  library(data.table)
  library(fs)
})

options(scipen = 999, digits = 4)
data.table::setDTthreads(1)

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

# -------------------
# Task routing
# -------------------
task_id <- get_task_id()
host <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")

log_info("Host=", host, " | pid=", Sys.getpid(),
         " | NWORKERS=", CONFIG$nworkers,
         " | task_id=", task_id,
         " | ONLY_SOURCE=", ifelse(nzchar(CONFIG$only_source), CONFIG$only_source, "[both]"))

task_manifest <- build_task_manifest(
  manifest_full_path = CONFIG$manifest_full,
  lit_scores_path    = CONFIG$scores_literature,
  only_source        = CONFIG$only_source
)

log_info("Task manifest summary:")
print(task_manifest[, .N, by = .(source_tag, cutoff)][order(source_tag, cutoff)])

if (task_id > nrow(task_manifest)) {
  stop("[FATAL] task_id ", task_id, " exceeds number of tasks ", nrow(task_manifest))
}

this_task <- task_manifest[task_id]
chunk_path   <- this_task$path
chunk_cutoff <- this_task$cutoff
chunk_source <- this_task$source_tag
chunk_id_num <- this_task$chunk_id

log_info("Processing task=", sprintf("%04d", task_id),
         " | cutoff=", chunk_cutoff,
         " | source=", chunk_source,
         " | chunk_id=", chunk_id_num)

# -------------------
# Load HRS analytic lagged
# -------------------
log_info("Loading HRS analytic lagged data...")
hrs_decline_cols <- c(
  "hhidpn", "time", "year", "first_year_cog", "base_age", "cog_z",
  "gender", "race", "base_educat",
  "base_conde", "base_bmi", "base_adl", "base_depress"
)
hrs <- load_hrs_dt(CONFIG$hrs_analytic_lagged, required_cols = hrs_decline_cols)
hrs[, hhidpn := as.character(hhidpn)]

# -------------------
# Load score chunk
# -------------------
lit_score_map <- c(
  "crowe_top_quintile"     = "score_crowe",
  "lyu_iso_ge2"            = "score_lyu",
  "pengroth_sum"           = "score_pengroth",
  "quach_disconnected_le2" = "score_quach",
  "kotwal_iso_le2"         = "score_kotwal"
)

log_info("Loading score chunk...")
score_chunk <- load_score_chunk(chunk_path, chunk_source, lit_score_map = lit_score_map)
score_chunk[, hhidpn := as.character(hhidpn)]
score_names <- setdiff(names(score_chunk), "hhidpn")

log_info("Loaded ", nrow(score_chunk), " participants with scores")
log_info("Scores in this chunk: ", length(score_names))

# -------------------------
# Params: score_types + filters
# -------------------------
score_types <- CONFIG$params$main_analysis$score_types
if (is.null(score_types) || !length(score_types)) {
  score_types <- c("continuous", "tertile", "quartile", "quintile", "median")
}
score_types <- as.character(score_types)

min_obs_decline <- 2L
if (!is.null(CONFIG$params$main_analysis$filters$min_obs_decline)) {
  min_obs_decline <- as.integer(CONFIG$params$main_analysis$filters$min_obs_decline)
  if (is.na(min_obs_decline) || min_obs_decline < 1L) min_obs_decline <- 2L
}

# -------------------------
# Core fit & delta function
# -------------------------
fit_and_compute_decline <- function(model_dt, var_name, cf_min_col, cf_max_col, form,
                                    analytical_ids = NULL) {
  if (!is.null(analytical_ids)) model_dt <- model_dt[hhidpn %chin% analytical_ids]
  
  if (!nrow(model_dt) || !("cog_z" %chin% names(model_dt))) {
    return(list(
      delta_min_obs = NA_real_, delta_min_max = NA_real_, n_ids = NA_integer_,
      se_time_score = NA_real_, score_obs = NA_real_,
      score_cf_min = NA_real_, score_cf_max = NA_real_,
      contrast_min_obs = NA_real_, contrast_min_max = NA_real_,
      fit_object = NULL
    ))
  }
  
  md_df <- as.data.frame(model_dt)
  md_df$hhidpn <- as.character(md_df$hhidpn)
  
  fit <- tryCatch(
    lmer(form, data = md_df, REML = FALSE,
         control = lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)),
    error = function(e) {
      log_warn("Model fit failed: ", e$message)
      NULL
    }
  )
  
  if (is.null(fit)) {
    return(list(
      delta_min_obs = NA_real_, delta_min_max = NA_real_, n_ids = NA_integer_,
      se_time_score = NA_real_, score_obs = NA_real_,
      score_cf_min = NA_real_, score_cf_max = NA_real_,
      contrast_min_obs = NA_real_, contrast_min_max = NA_real_,
      fit_object = NULL
    ))
  }
  
  beta_ts <- beta_time_interaction(fit, var_name)
  se_ts   <- se_time_interaction(fit, var_name)
  
  score_obs    <- suppressWarnings(mean(md_df[[var_name]],   na.rm = TRUE))
  score_cf_min <- suppressWarnings(mean(md_df[[cf_min_col]], na.rm = TRUE))
  score_cf_max <- suppressWarnings(mean(md_df[[cf_max_col]], na.rm = TRUE))
  
  contrast_min_obs <- score_cf_min - score_obs
  contrast_min_max <- score_cf_min - score_cf_max
  
  delta_min_obs <- if (is.finite(beta_ts) && is.finite(contrast_min_obs)) beta_ts * contrast_min_obs else NA_real_
  delta_min_max <- if (is.finite(beta_ts) && is.finite(contrast_min_max)) beta_ts * contrast_min_max else NA_real_
  
  list(
    delta_min_obs = delta_min_obs,
    delta_min_max = delta_min_max,
    n_ids = length(unique(md_df$hhidpn)),
    se_time_score = se_ts,
    score_obs = score_obs,
    score_cf_min = score_cf_min,
    score_cf_max = score_cf_max,
    contrast_min_obs = contrast_min_obs,
    contrast_min_max = contrast_min_max,
    fit_object = fit
  )
}

# -------------------------
# Score-level processor
# -------------------------
process_one_score <- function(sn) {
  score_col <- data.table(hhidpn = score_chunk$hhidpn, score_raw = score_chunk[[sn]])
  merged_long <- hrs[score_col, on = "hhidpn"]
  
  # Base completeness filter
  merged_long <- merged_long[!is.na(score_raw) & !is.na(time) & !is.na(cog_z)]
  
  if (!nrow(merged_long)) return(list(result_rows = list()))
  
  # Enforce min_obs_decline at person level
  ids_ok <- merged_long[, .N, by = hhidpn][N >= min_obs_decline, hhidpn]
  analytical_ids <- as.character(ids_ok)
  if (!length(analytical_ids)) return(list(result_rows = list()))
  
  merged_long <- merged_long[hhidpn %chin% analytical_ids]
  
  # -------------------------
  # LIT branch (as-is)
  # -------------------------
  if (identical(chunk_source, "lit")) {
    merged_long[, (sn) := score_raw]
    
    keep_basic <- intersect(c("hhidpn","time","base_age","gender","race","base_educat","cog_z", sn), names(merged_long))
    keep_exp   <- intersect(c(keep_basic, "base_conde","base_bmi","base_adl","base_depress"), names(merged_long))
    
    model_basic_fit <- merged_long[, ..keep_basic]
    model_exp_fit   <- merged_long[, ..keep_exp]
    
    # CF scalars from baseline distribution (one row per person)
    base_score_dt <- unique(model_basic_fit[, .(hhidpn, s = get(sn))], by = "hhidpn")
    score_obs    <- suppressWarnings(mean(base_score_dt$s, na.rm = TRUE))
    score_cf_min <- suppressWarnings(min(base_score_dt$s,  na.rm = TRUE))
    score_cf_max <- suppressWarnings(max(base_score_dt$s,  na.rm = TRUE))
    
    contrast_min_obs <- score_cf_min - score_obs
    contrast_min_max <- score_cf_min - score_cf_max
    
    formula_basic <- as.formula(
      paste0("cog_z ~ base_age*time + gender*time + race*time + base_educat*time + time*", sn,
             " + (1 | hhidpn)")
    )
    formula_expanded <- as.formula(
      paste0("cog_z ~ base_age*time + gender*time + race*time + base_educat*time + ",
             "base_conde*time + base_bmi*time + base_adl*time + base_depress*time + ",
             "time*", sn,
             " + (1 | hhidpn)")
    )
    
    result_rows <- list()
    
    for (model_type in c("basic","expanded")) {
      if (model_type == "expanded" && !nrow(model_exp_fit)) next
      
      form         <- if (model_type == "basic") formula_basic else formula_expanded
      model_dt_fit <- if (model_type == "basic") model_basic_fit else model_exp_fit
      
      out <- fit_and_compute_decline(
        model_dt_fit, var_name = sn, cf_min_col = sn, cf_max_col = sn, form = form,
        analytical_ids = analytical_ids
      )
      
      beta_ts <- beta_time_interaction(out$fit_object, sn)
      
      delta_min_obs <- if (is.finite(beta_ts) && is.finite(contrast_min_obs)) beta_ts * contrast_min_obs else NA_real_
      delta_min_max <- if (is.finite(beta_ts) && is.finite(contrast_min_max)) beta_ts * contrast_min_max else NA_real_
      
      se_min_obs <- if (is.finite(out$se_time_score)) abs(contrast_min_obs) * out$se_time_score else NA_real_
      se_min_max <- if (is.finite(out$se_time_score)) abs(contrast_min_max) * out$se_time_score else NA_real_
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "decline",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = "lit",
        model_type       = model_type,
        cf_scenario      = "min_obs",
        delta_decline    = delta_min_obs,
        se_time_score    = out$se_time_score,
        contrast_scalar  = contrast_min_obs,
        se_theoretical   = se_min_obs,
        n_ids_sample     = length(unique(model_dt_fit$hhidpn)),
        score_obs        = score_obs,
        score_cf_min     = score_cf_min,
        score_cf_max     = score_cf_max
      )
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "decline",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = "lit",
        model_type       = model_type,
        cf_scenario      = "min_max",
        delta_decline    = delta_min_max,
        se_time_score    = out$se_time_score,
        contrast_scalar  = contrast_min_max,
        se_theoretical   = se_min_max,
        n_ids_sample     = length(unique(model_dt_fit$hhidpn)),
        score_obs        = score_obs,
        score_cf_min     = score_cf_min,
        score_cf_max     = score_cf_max
      )
    }
    
    return(list(result_rows = result_rows))
  }
  
  # -------------------------
  # FULL branch (operationalize)
  # -------------------------
  sub_for_expo <- merged_long[, .(hhidpn, year, first_year_cog, score_raw)]
  expo_point   <- build_exposures_on_long_dt(sub_for_expo, analytical_ids = analytical_ids)
  
  keep_basic <- intersect(c("hhidpn","time","base_age","gender","race","base_educat","cog_z"), names(merged_long))
  keep_exp   <- intersect(c(keep_basic, "base_conde","base_bmi","base_adl","base_depress"), names(merged_long))
  
  pre_basic <- merged_long[, ..keep_basic]
  pre_exp   <- merged_long[, ..keep_exp]
  
  model_dt_basic <- expo_point[pre_basic, on = "hhidpn"]
  model_dt_exp   <- expo_point[pre_exp,   on = "hhidpn"]
  
  result_rows <- list()
  
  for (type_key in score_types) {
    var_name    <- score_type_var_map(type_key)
    cf_min_name <- cf_col_for(type_key, "min")
    cf_max_name <- cf_col_for(type_key, "max")
    
    need_basic <- c("hhidpn","cog_z","time","base_age","gender","race","base_educat",
                    var_name, cf_min_name, cf_max_name)
    need_exp   <- c(need_basic, "base_conde","base_bmi","base_adl","base_depress")
    
    if (!all(need_basic %chin% names(model_dt_basic))) next
    
    model_basic_fit <- model_dt_basic[, ..need_basic]
    model_exp_fit   <- if (all(need_exp %chin% names(model_dt_exp))) model_dt_exp[, ..need_exp] else NULL
    
    formula_basic <- as.formula(
      paste0("cog_z ~ base_age*time + gender*time + race*time + base_educat*time + time*", var_name,
             " + (1 | hhidpn)")
    )
    formula_expanded <- as.formula(
      paste0("cog_z ~ base_age*time + gender*time + race*time + base_educat*time + ",
             "base_conde*time + base_bmi*time + base_adl*time + base_depress*time + ",
             "time*", var_name,
             " + (1 | hhidpn)")
    )
    
    for (model_type in c("basic","expanded")) {
      if (model_type == "expanded" && is.null(model_exp_fit)) next
      
      form         <- if (model_type == "basic") formula_basic else formula_expanded
      model_dt_fit <- if (model_type == "basic") model_basic_fit else model_exp_fit
      
      out <- fit_and_compute_decline(
        model_dt_fit, var_name, cf_min_name, cf_max_name, form,
        analytical_ids = analytical_ids
      )
      
      se_min_obs <- if (is.finite(out$se_time_score)) abs(out$contrast_min_obs) * out$se_time_score else NA_real_
      se_min_max <- if (is.finite(out$se_time_score)) abs(out$contrast_min_max) * out$se_time_score else NA_real_
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "decline",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = type_key,
        model_type       = model_type,
        cf_scenario      = "min_obs",
        delta_decline    = out$delta_min_obs,
        se_time_score    = out$se_time_score,
        contrast_scalar  = out$contrast_min_obs,
        se_theoretical   = se_min_obs,
        n_ids_sample     = out$n_ids,
        score_obs        = out$score_obs,
        score_cf_min     = out$score_cf_min,
        score_cf_max     = out$score_cf_max
      )
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "decline",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = type_key,
        model_type       = model_type,
        cf_scenario      = "min_max",
        delta_decline    = out$delta_min_max,
        se_time_score    = out$se_time_score,
        contrast_scalar  = out$contrast_min_max,
        se_theoretical   = se_min_max,
        n_ids_sample     = out$n_ids,
        score_obs        = out$score_obs,
        score_cf_min     = out$score_cf_min,
        score_cf_max     = out$score_cf_max
      )
    }
  }
  
  list(result_rows = result_rows)
}

# -------------------------
# Parallel dispatch
# -------------------------
log_info("Dispatching with NWORKERS=", CONFIG$nworkers)

cl <- NULL
if (is.finite(CONFIG$nworkers) && CONFIG$nworkers > 1L) {
  cl <- makeCluster(CONFIG$nworkers, type = "PSOCK")
  
  clusterEvalQ(cl, {
    library(data.table)
    library(lme4)
    data.table::setDTthreads(1)
  })
  
  clusterExport(cl, c(
    "task_id","chunk_cutoff","chunk_source","chunk_id_num",
    "hrs","score_chunk","score_names","score_types","min_obs_decline",
    "fit_and_compute_decline","process_one_score",
    "build_exposures_on_long_dt","beta_time_interaction","se_time_interaction",
    "score_type_var_map","cf_col_for",
    "log_warn"
  ), envir = environment())
}

results_list <- if (!is.null(cl)) parLapply(cl, score_names, process_one_score) else lapply(score_names, process_one_score)
if (!is.null(cl)) stopCluster(cl)

# -------------------------
# Assemble + save
# -------------------------
log_info("Assembling results...")
results_all <- rbindlist(
  lapply(results_list, function(x) rbindlist(x$result_rows, use.names = TRUE, fill = TRUE)),
  use.names = TRUE, fill = TRUE
)

if (nrow(results_all)) {
  results_all[, delta   := delta_decline]
  results_all[, se_beta := se_time_score]
}

log_info("Results rows: ", nrow(results_all))

out_path <- fs::path(
  CONFIG$results_dir_decline,
  sprintf("decline_%s_%s_chunk_%04d.rds", chunk_cutoff, chunk_source, chunk_id_num)
)

write_rds_safe(
  obj      = results_all,
  path     = out_path,
  compress = CONFIG$compress,
  validate = CONFIG$validate_after_write,
  verbose  = TRUE
)

log_info("Saved: ", basename(out_path), " (", nrow(results_all), " rows)")
log_info("Analysis complete!")