#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/03A-analyze_cognitive_level.R
## DATE    : 13-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   * Estimate multiverse results for cognitive LEVEL using linear mixed models:
##       1) Iterate over social isolation score specifications (FULL + LIT)
##       2) Fit LMMs with random intercepts for participants (hhidpn)
##       3) Extract *_score (main score effect) and its SE
##       4) Compute g-computation contrasts for hypothetical interventions:
##           - Min*Observed:   E[Y | do(score = min)] * E[Y | observed]
##           - Min*Max:        E[Y | do(score = min)] * E[Y | do(score = max)]
##       5) Save tidy, per-chunk results for downstream preprocessing/figures
##
## PIPELINE POSITION
##   * Stage 03: Main Analysis (LEVEL)
##   * Inputs:
##       - Stage 02 analytic dataset (clean long panel)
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
## MODELS
##   * Basic (default):
##       cog_z ~ age + gender + race + base_educat + score + (1 | hhidpn)
##   * Expanded:
##       cog_z ~ age + gender + race + base_educat
##              + base_conde + base_bmi + base_adl + base_depress
##              + score + (1 | hhidpn)
##
## OUTPUT (paths.yml)
##   * Stage 03 level results (one file per cutoff * source * chunk):
##       - output/03_main_analysis/level_results/
##           level_<cutoff>_<source>_chunk_<####>.rds
##
## ASSUMPTIONS
##   * Stage 02 analytic dataset includes cog_z and core covariates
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
# Load HRS analytic
# -------------------
log_info("Loading HRS analytic data...")
hrs <- load_hrs_dt(CONFIG$hrs_analytic, required_cols = NULL)
hrs[, hhidpn := as.character(hhidpn)]

# -------------------
# Load score chunk
# -------------------
# Keep your old lit mapping as a safe fallback (only applied if those columns exist)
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
# Params: score_types list
# -------------------------
score_types <- CONFIG$params$main_analysis$score_types
if (is.null(score_types) || !length(score_types)) {
  # sensible default matching your old behavior
  score_types <- c("continuous", "tertile", "quartile", "quintile", "median")
}
score_types <- as.character(score_types)

# -------------------------
# Core fit & delta function
# -------------------------
fit_and_compute_level <- function(model_dt, var_name, cf_min_col, cf_max_col, form,
                                  analytical_ids = NULL) {
  if (!is.null(analytical_ids)) model_dt <- model_dt[hhidpn %chin% analytical_ids]
  
  if (!nrow(model_dt) || !("cog_z" %chin% names(model_dt))) {
    return(list(
      delta_min_obs = NA_real_, delta_min_max = NA_real_, n_ids = NA_integer_,
      se_score_main = NA_real_, score_obs = NA_real_,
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
      se_score_main = NA_real_, score_obs = NA_real_,
      score_cf_min = NA_real_, score_cf_max = NA_real_,
      contrast_min_obs = NA_real_, contrast_min_max = NA_real_,
      fit_object = NULL
    ))
  }
  
  beta_main <- beta_score_main(fit, var_name)
  se_main   <- se_score_main(fit, var_name)
  
  score_obs    <- suppressWarnings(mean(md_df[[var_name]],   na.rm = TRUE))
  score_cf_min <- suppressWarnings(mean(md_df[[cf_min_col]], na.rm = TRUE))
  score_cf_max <- suppressWarnings(mean(md_df[[cf_max_col]], na.rm = TRUE))
  
  contrast_min_obs <- score_cf_min - score_obs
  contrast_min_max <- score_cf_min - score_cf_max
  
  delta_min_obs <- beta_main * contrast_min_obs
  delta_min_max <- beta_main * contrast_min_max
  
  list(
    delta_min_obs = delta_min_obs,
    delta_min_max = delta_min_max,
    n_ids = length(unique(md_df$hhidpn)),
    se_score_main = se_main,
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
  merged_dt <- hrs[score_col, on = "hhidpn"]
  
  analytical_ids <- merged_dt[!is.na(score_raw) & !is.na(cog_z), unique(hhidpn)]
  if (!length(analytical_ids)) return(list(result_rows = list()))
  
  # -------------------------
  # LIT branch (as-is)
  # -------------------------
  if (identical(chunk_source, "lit")) {
    merged_dt[, (sn) := score_raw]
    
    keep_basic <- intersect(c("hhidpn","age","gender","race","base_educat","cog_z", sn), names(merged_dt))
    keep_exp   <- intersect(c(keep_basic, "base_conde","base_bmi","base_adl","base_depress"), names(merged_dt))
    
    model_basic_fit <- merged_dt[hhidpn %chin% analytical_ids, ..keep_basic]
    model_exp_fit   <- merged_dt[hhidpn %chin% analytical_ids, ..keep_exp]
    
    score_vec <- model_basic_fit[[sn]]
    score_obs    <- suppressWarnings(mean(score_vec, na.rm = TRUE))
    score_cf_min <- suppressWarnings(min(score_vec,  na.rm = TRUE))
    score_cf_max <- suppressWarnings(max(score_vec,  na.rm = TRUE))
    
    contrast_min_obs <- score_cf_min - score_obs
    contrast_min_max <- score_cf_min - score_cf_max
    
    formula_basic <- as.formula(
      paste0("cog_z ~ age + gender + race + base_educat + ", sn, " + (1 | hhidpn)")
    )
    formula_expanded <- as.formula(
      paste0("cog_z ~ age + gender + race + base_educat + ",
             "base_conde + base_bmi + base_adl + base_depress + ",
             sn, " + (1 | hhidpn)")
    )
    
    result_rows <- list()
    
    for (model_type in c("basic","expanded")) {
      if (model_type == "expanded" && !nrow(model_exp_fit)) next
      form         <- if (model_type == "basic") formula_basic else formula_expanded
      model_dt_fit <- if (model_type == "basic") model_basic_fit else model_exp_fit
      
      out <- fit_and_compute_level(
        model_dt_fit, var_name = sn, cf_min_col = sn, cf_max_col = sn, form = form,
        analytical_ids = analytical_ids
      )
      
      beta_main <- beta_score_main(out$fit_object, sn)
      
      delta_min_obs <- if (is.finite(beta_main) && is.finite(contrast_min_obs)) beta_main * contrast_min_obs else NA_real_
      delta_min_max <- if (is.finite(beta_main) && is.finite(contrast_min_max)) beta_main * contrast_min_max else NA_real_
      
      se_min_obs <- if (is.finite(out$se_score_main)) abs(contrast_min_obs) * out$se_score_main else NA_real_
      se_min_max <- if (is.finite(out$se_score_main)) abs(contrast_min_max) * out$se_score_main else NA_real_
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "level",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = "lit",
        model_type       = model_type,
        cf_scenario      = "min_obs",
        delta_level      = delta_min_obs,
        se_score_main    = out$se_score_main,
        contrast_scalar  = contrast_min_obs,
        se_theoretical   = se_min_obs,
        n_ids_sample     = length(unique(model_dt_fit$hhidpn)),
        score_obs        = score_obs,
        score_cf_min     = score_cf_min,
        score_cf_max     = score_cf_max
      )
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "level",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = "lit",
        model_type       = model_type,
        cf_scenario      = "min_max",
        delta_level      = delta_min_max,
        se_score_main    = out$se_score_main,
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
  sub_for_expo <- merged_dt[, .(hhidpn, year, first_year_cog, score_raw)]
  expo_point   <- build_exposures_on_long_dt(sub_for_expo, analytical_ids = analytical_ids)
  
  keep_basic <- intersect(c("hhidpn","age","gender","race","base_educat","cog_z"), names(merged_dt))
  keep_exp   <- intersect(c(keep_basic, "base_conde","base_bmi","base_adl","base_depress"), names(merged_dt))
  
  pre_basic <- merged_dt[hhidpn %chin% analytical_ids, ..keep_basic]
  pre_exp   <- merged_dt[hhidpn %chin% analytical_ids, ..keep_exp]
  
  model_dt_basic <- expo_point[pre_basic, on = "hhidpn"]
  model_dt_exp   <- expo_point[pre_exp,   on = "hhidpn"]
  
  result_rows <- list()
  
  for (type_key in score_types) {
    var_name    <- score_type_var_map(type_key)
    cf_min_name <- cf_col_for(type_key, "min")
    cf_max_name <- cf_col_for(type_key, "max")
    
    need_basic <- c("hhidpn","cog_z","age","gender","race","base_educat",
                    var_name, cf_min_name, cf_max_name)
    need_exp   <- c(need_basic, "base_conde","base_bmi","base_adl","base_depress")
    
    if (!all(need_basic %chin% names(model_dt_basic))) next
    
    model_basic_fit <- model_dt_basic[, ..need_basic]
    model_exp_fit   <- if (all(need_exp %chin% names(model_dt_exp))) model_dt_exp[, ..need_exp] else NULL
    
    formula_basic <- as.formula(
      paste0("cog_z ~ age + gender + race + base_educat + ", var_name, " + (1 | hhidpn)")
    )
    formula_expanded <- as.formula(
      paste0("cog_z ~ age + gender + race + base_educat + ",
             "base_conde + base_bmi + base_adl + base_depress + ",
             var_name, " + (1 | hhidpn)")
    )
    
    for (model_type in c("basic","expanded")) {
      if (model_type == "expanded" && is.null(model_exp_fit)) next
      
      form         <- if (model_type == "basic") formula_basic else formula_expanded
      model_dt_fit <- if (model_type == "basic") model_basic_fit else model_exp_fit
      
      out <- fit_and_compute_level(
        model_dt_fit, var_name, cf_min_name, cf_max_name, form,
        analytical_ids = analytical_ids
      )
      
      se_min_obs <- if (is.finite(out$se_score_main)) abs(out$contrast_min_obs) * out$se_score_main else NA_real_
      se_min_max <- if (is.finite(out$se_score_main)) abs(out$contrast_min_max) * out$se_score_main else NA_real_
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "level",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = type_key,
        model_type       = model_type,
        cf_scenario      = "min_obs",
        delta_level      = out$delta_min_obs,
        se_score_main    = out$se_score_main,
        contrast_scalar  = out$contrast_min_obs,
        se_theoretical   = se_min_obs,
        n_ids_sample     = out$n_ids,
        score_obs        = out$score_obs,
        score_cf_min     = out$score_cf_min,
        score_cf_max     = out$score_cf_max
      )
      
      result_rows[[length(result_rows) + 1L]] <- data.table(
        analysis_type    = "level",
        task_id          = task_id,
        score_name       = sn,
        cutoff           = chunk_cutoff,
        source_tag       = chunk_source,
        score_type       = type_key,
        model_type       = model_type,
        cf_scenario      = "min_max",
        delta_level      = out$delta_min_max,
        se_score_main    = out$se_score_main,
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
    "hrs","score_chunk","score_names","score_types",
    "fit_and_compute_level","process_one_score",
    "build_exposures_on_long_dt","beta_score_main","se_score_main",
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
  results_all[, delta   := delta_level]
  results_all[, se_beta := se_score_main]
}

log_info("Results rows: ", nrow(results_all))

out_path <- fs::path(
  CONFIG$results_dir_level,
  sprintf("level_%s_%s_chunk_%04d.rds", chunk_cutoff, chunk_source, chunk_id_num)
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