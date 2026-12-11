#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/03A-analyze_cognitive_level-timescale_sample.R
##
## ROLE
##   * Alternate-timescale LEVEL analysis for the 5% score-validation sample.
##   * Mirrors the FULL branch of 03A-analyze_cognitive_level.R EXACTLY, except
##     for the covariate list:
##         BASE (03A)     : cog_z ~ age + gender + race + base_educat [+ expanded] + score + (1 | hhidpn)
##         THIS SCRIPT    : cog_z ~ time + base_age + gender + race + base_educat [+ expanded] + score + (1 | hhidpn)
##
## REVISION (01-OCT-2026)
##   * Exposure construction now happens INSIDE this script, identically to 03A:
##       1) Raw score sum computed from hrs_score_gen.rds using the same rule as
##          02C (row-mean imputation if >= floor(p/2) items observed; else NA)
##       2) build_exposures_on_long_dt() (main_analysis_helpers.R) standardizes
##          within the analytic sample and derives the tertile/quartile/quintile/
##          median binaries + counterfactual columns -- same function 03A uses
##       3) Same analytical_ids filter, contrasts, score_obs, SE, and output
##          columns as 03A's FULL branch
##   * The pre-standardized columns from 03-compute_sample_scores.R are NO LONGER
##     used. Score definitions (score_base_id, cutoff, item_vars) come from
##     sample_scores_meta.rds, subset to this task's sample_chunk_id.
##
## RUNTIME
##   * Array execution: task_id indexes manifest_sample.rds
##     (task_index -> sample_chunk_id), same as before.
##       qsub -t 1-N jobs/03A_level_timescale.sh    (N = nrow(manifest_sample.rds))
##   * Skips a chunk if its output already exists and is valid -- move/delete
##     outputs from the previous version of this script BEFORE resubmitting.
##
## OUTPUT
##   * output/03_main_analysis/level_results/timescale_sample/
##       level_timescale_sample_chunk_<####>.rds   (one per sample_chunk_id)
##   * score_name = score_base_id (no "_raw" suffix); delta + se columns are
##     present for 04E-alt_lvl_figures.R
##
#################################################################################

suppressPackageStartupMessages({
  library(lme4)
  library(parallel)
  library(data.table)
  library(matrixStats)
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
for (p in c(cfg_path, hlp_path)) {
  if (!fs::file_exists(p)) stop("[FATAL] Required file not found: ", p)
}
source(cfg_path)   # sources io_helpers.R; provides CONFIG
source(hlp_path)   # build_exposures_on_long_dt(), beta/se extractors, type maps

PATHS <- CONFIG$paths

# -----------------------
# Paths
# -----------------------
HRS_SCORE_GEN_PATH   <- get_path("stage_02", "hrs_score_gen",      paths = PATHS)
SAMPLE_META_PATH     <- get_path("stage_02", "sample_scores_meta", paths = PATHS)
SAMPLE_MANIFEST_PATH <- get_path("stage_02", "manifest_sample",    paths = PATHS)

OUT_DIR <- fs::path(CONFIG$results_dir_level, "timescale_sample")
fs::dir_create(OUT_DIR, recurse = TRUE)

for (p in c(HRS_SCORE_GEN_PATH, SAMPLE_META_PATH, SAMPLE_MANIFEST_PATH, CONFIG$hrs_analytic)) {
  if (!fs::file_exists(p)) stop("[FATAL] Required input not found: ", p)
}

# -----------------------
# Task routing
# -----------------------
task_id <- get_task_id()
host    <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")
log_info("Host=", host, " | pid=", Sys.getpid(),
         " | task_id=", task_id, " | NWORKERS=", CONFIG$nworkers)

sample_manifest <- read_rds_safe(SAMPLE_MANIFEST_PATH)
setDT(sample_manifest)
if (!all(c("task_index", "sample_chunk_id") %chin% names(sample_manifest))) {
  stop("[FATAL] manifest_sample.rds must contain columns: task_index, sample_chunk_id")
}
if (task_id > nrow(sample_manifest)) {
  stop("[FATAL] task_id ", task_id, " exceeds manifest size ", nrow(sample_manifest))
}
this_task <- sample_manifest[task_index == task_id]
if (nrow(this_task) != 1L) {
  stop("[FATAL] manifest has ", nrow(this_task), " rows for task_index=", task_id)
}
sample_chunk_id <- this_task$sample_chunk_id
log_info("task_index=", task_id, " | sample_chunk_id=", sprintf("%04d", sample_chunk_id))

out_path <- fs::path(OUT_DIR, sprintf("level_timescale_sample_chunk_%04d.rds", sample_chunk_id))
if (is_valid_rds(out_path)) {
  log_info("Skipping chunk #", sprintf("%04d", sample_chunk_id),
           " -- output already valid: ", basename(out_path))
  quit(save = "no")
}

# -----------------------
# Score definitions for this chunk
# -----------------------
sample_meta <- read_rds_safe(SAMPLE_META_PATH)
setDT(sample_meta)
.this_chunk_id <- sample_chunk_id
meta_chunk <- sample_meta[sample_chunk_id == .this_chunk_id,
                          .(score_base_id, cutoff, item_vars, n_items)]
rm(sample_meta); invisible(gc(FALSE))
if (!nrow(meta_chunk)) stop("[FATAL] No sampled scores for sample_chunk_id=", sample_chunk_id)
log_info("Scores in this chunk: ", nrow(meta_chunk))

# -----------------------
# Baseline items (only the columns this chunk needs)
# -----------------------
item_lists <- lapply(meta_chunk$item_vars, function(iv) {
  x <- unlist(strsplit(iv, "|", fixed = TRUE))
  x[nzchar(x)]
})
all_items <- unique(unlist(item_lists))

hrs_base <- read_rds_safe(HRS_SCORE_GEN_PATH)
setDT(hrs_base)
miss_items <- setdiff(all_items, names(hrs_base))
if (length(miss_items)) stop("[FATAL] hrs_score_gen missing item columns: ", paste(miss_items, collapse = ", "))
if (anyNA(hrs_base$hhidpn) || anyDuplicated(hrs_base$hhidpn)) {
  stop("[FATAL] hrs_score_gen hhidpn must be non-missing and unique.")
}
hrs_base <- hrs_base[, c("hhidpn", all_items), with = FALSE]
hrs_base[, hhidpn := as.character(hhidpn)]
log_info("Loaded hrs_score_gen: ", nrow(hrs_base), " participants | ", length(all_items), " item columns")

# -----------------------
# HRS analytic panel (same file as 03A)
# -----------------------
hrs <- load_hrs_dt(CONFIG$hrs_analytic, required_cols = NULL)
hrs[, hhidpn := as.character(hhidpn)]
need_hrs <- c("hhidpn", "year", "first_year_cog", "cog_z", "time", "base_age",
              "gender", "race", "base_educat",
              "base_conde", "base_bmi", "base_adl", "base_depress")
miss_hrs <- setdiff(need_hrs, names(hrs))
if (length(miss_hrs)) stop("[FATAL] hrs_analytic missing columns: ", paste(miss_hrs, collapse = ", "))
hrs <- hrs[, ..need_hrs]

# -----------------------
# Score types
# -----------------------
score_types <- CONFIG$params$main_analysis$score_types
if (is.null(score_types) || !length(score_types)) {
  score_types <- c("continuous", "tertile", "quartile", "quintile", "median")
}
score_types <- as.character(score_types)

# ==============================================================================
# Raw score sum -- identical rule to 02C-compute_multiverse_scores.R
# ==============================================================================
compute_raw_sum <- function(df, combo) {
  sub_matrix <- as.matrix(df[, ..combo])
  storage.mode(sub_matrix) <- "numeric"
  p <- ncol(sub_matrix)
  
  nonmiss   <- matrixStats::rowSums2(!is.na(sub_matrix))
  threshold <- floor(p / 2)
  row_means <- matrixStats::rowMeans2(sub_matrix, na.rm = TRUE)
  
  ok_rows <- which(nonmiss >= threshold & is.finite(row_means))
  if (length(ok_rows)) {
    sm     <- sub_matrix[ok_rows, , drop = FALSE]
    na_idx <- which(is.na(sm), arr.ind = TRUE)
    if (nrow(na_idx)) {
      sm[na_idx] <- row_means[ok_rows][na_idx[, 1]]
      sub_matrix[ok_rows, ] <- sm
    }
  }
  
  sum_scores <- matrixStats::rowSums2(sub_matrix)
  sum_scores[nonmiss < threshold] <- NA_real_
  sum_scores
}

# ==============================================================================
# Fit + delta -- identical to 03A fit_and_compute_level()
# ==============================================================================
fit_and_compute_level <- function(model_dt, var_name, cf_min_col, cf_max_col, form,
                                  analytical_ids = NULL) {
  empty <- list(
    delta_min_obs = NA_real_, delta_min_max = NA_real_, n_ids = NA_integer_,
    se_score_main = NA_real_, score_obs = NA_real_,
    score_cf_min = NA_real_, score_cf_max = NA_real_,
    contrast_min_obs = NA_real_, contrast_min_max = NA_real_,
    fit_object = NULL
  )
  if (!is.null(analytical_ids)) model_dt <- model_dt[hhidpn %chin% analytical_ids]
  if (!nrow(model_dt) || !("cog_z" %chin% names(model_dt))) return(empty)
  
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
  if (is.null(fit)) return(empty)
  
  beta_main <- beta_score_main(fit, var_name)
  se_main   <- se_score_main(fit, var_name)
  
  score_obs    <- suppressWarnings(mean(md_df[[var_name]],   na.rm = TRUE))
  score_cf_min <- suppressWarnings(mean(md_df[[cf_min_col]], na.rm = TRUE))
  score_cf_max <- suppressWarnings(mean(md_df[[cf_max_col]], na.rm = TRUE))
  
  contrast_min_obs <- score_cf_min - score_obs
  contrast_min_max <- score_cf_min - score_cf_max
  
  list(
    delta_min_obs    = beta_main * contrast_min_obs,
    delta_min_max    = beta_main * contrast_min_max,
    n_ids            = length(unique(md_df$hhidpn)),
    se_score_main    = se_main,
    score_obs        = score_obs,
    score_cf_min     = score_cf_min,
    score_cf_max     = score_cf_max,
    contrast_min_obs = contrast_min_obs,
    contrast_min_max = contrast_min_max,
    fit_object       = fit
  )
}

# ==============================================================================
# Per-score processor -- 03A FULL branch with the timescale covariate list
# ==============================================================================
process_one_score <- function(i) {
  sbid   <- meta_chunk$score_base_id[i]
  cutoff <- meta_chunk$cutoff[i]
  combo  <- item_lists[[i]]
  
  score_raw <- tryCatch(compute_raw_sum(hrs_base, combo), error = function(e) {
    log_warn("Raw score failed [", sbid, "]: ", e$message)
    NULL
  })
  if (is.null(score_raw)) return(list(result_rows = list()))
  
  score_col <- data.table(hhidpn = hrs_base$hhidpn, score_raw = score_raw)
  merged_dt <- hrs[score_col, on = "hhidpn"]
  
  analytical_ids <- merged_dt[!is.na(score_raw) & !is.na(cog_z), unique(hhidpn)]
  if (!length(analytical_ids)) return(list(result_rows = list()))
  
  sub_for_expo <- merged_dt[, .(hhidpn, year, first_year_cog, score_raw)]
  expo_point   <- build_exposures_on_long_dt(sub_for_expo, analytical_ids = analytical_ids)
  
  keep_basic <- intersect(c("hhidpn", "time", "base_age", "gender", "race", "base_educat", "cog_z"),
                          names(merged_dt))
  keep_exp   <- intersect(c(keep_basic, "base_conde", "base_bmi", "base_adl", "base_depress"),
                          names(merged_dt))
  
  pre_basic <- merged_dt[hhidpn %chin% analytical_ids, ..keep_basic]
  pre_exp   <- merged_dt[hhidpn %chin% analytical_ids, ..keep_exp]
  
  model_dt_basic <- expo_point[pre_basic, on = "hhidpn"]
  model_dt_exp   <- expo_point[pre_exp,   on = "hhidpn"]
  
  result_rows <- list()
  
  for (type_key in score_types) {
    var_name    <- score_type_var_map(type_key)
    cf_min_name <- cf_col_for(type_key, "min")
    cf_max_name <- cf_col_for(type_key, "max")
    
    need_basic <- c("hhidpn", "cog_z", "time", "base_age", "gender", "race", "base_educat",
                    var_name, cf_min_name, cf_max_name)
    need_exp   <- c(need_basic, "base_conde", "base_bmi", "base_adl", "base_depress")
    
    if (!all(need_basic %chin% names(model_dt_basic))) next
    
    model_basic_fit <- model_dt_basic[, ..need_basic]
    model_exp_fit   <- if (all(need_exp %chin% names(model_dt_exp))) model_dt_exp[, ..need_exp] else NULL
    
    formula_basic <- as.formula(
      paste0("cog_z ~ time + base_age + gender + race + base_educat + ", var_name, " + (1 | hhidpn)")
    )
    formula_expanded <- as.formula(
      paste0("cog_z ~ time + base_age + gender + race + base_educat + ",
             "base_conde + base_bmi + base_adl + base_depress + ",
             var_name, " + (1 | hhidpn)")
    )
    
    for (model_type in c("basic", "expanded")) {
      if (model_type == "expanded" && is.null(model_exp_fit)) next
      
      form         <- if (model_type == "basic") formula_basic else formula_expanded
      model_dt_fit <- if (model_type == "basic") model_basic_fit else model_exp_fit
      
      out <- fit_and_compute_level(model_dt_fit, var_name, cf_min_name, cf_max_name, form,
                                   analytical_ids = analytical_ids)
      
      se_min_obs <- if (is.finite(out$se_score_main)) abs(out$contrast_min_obs) * out$se_score_main else NA_real_
      se_min_max <- if (is.finite(out$se_score_main)) abs(out$contrast_min_max) * out$se_score_main else NA_real_
      
      for (cf_scenario in c("min_obs", "min_max")) {
        is_mo <- cf_scenario == "min_obs"
        result_rows[[length(result_rows) + 1L]] <- data.table(
          analysis_type   = "level",
          task_id         = task_id,
          sample_chunk_id = sample_chunk_id,
          score_name      = sbid,
          cutoff          = cutoff,
          source_tag      = "full",
          score_type      = type_key,
          model_type      = model_type,
          cf_scenario     = cf_scenario,
          delta_level     = if (is_mo) out$delta_min_obs else out$delta_min_max,
          se_score_main   = out$se_score_main,
          contrast_scalar = if (is_mo) out$contrast_min_obs else out$contrast_min_max,
          se_theoretical  = if (is_mo) se_min_obs else se_min_max,
          n_ids_sample    = out$n_ids,
          score_obs       = out$score_obs,
          score_cf_min    = out$score_cf_min,
          score_cf_max    = out$score_cf_max
        )
      }
    }
  }
  
  list(result_rows = result_rows)
}

# ==============================================================================
# Parallel dispatch (same pattern as 03A)
# ==============================================================================
log_info("Dispatching ", nrow(meta_chunk), " scores x ", length(score_types),
         " score_types with NWORKERS=", CONFIG$nworkers)

idx <- seq_len(nrow(meta_chunk))
cl  <- NULL
if (is.finite(CONFIG$nworkers) && CONFIG$nworkers > 1L) {
  cl <- makeCluster(CONFIG$nworkers, type = "PSOCK")
  clusterEvalQ(cl, {
    library(data.table)
    library(lme4)
    library(matrixStats)
    data.table::setDTthreads(1)
  })
  clusterExport(cl, c(
    "task_id", "sample_chunk_id", "meta_chunk", "item_lists",
    "hrs", "hrs_base", "score_types",
    "compute_raw_sum", "fit_and_compute_level", "process_one_score",
    "build_exposures_on_long_dt", "beta_score_main", "se_score_main",
    "score_type_var_map", "cf_col_for",
    "log_warn", "log_msg"
  ), envir = environment())
}

results_list <- if (!is.null(cl)) parLapply(cl, idx, process_one_score) else lapply(idx, process_one_score)
if (!is.null(cl)) stopCluster(cl)

# ==============================================================================
# Assemble + save
# ==============================================================================
results_all <- rbindlist(
  lapply(results_list, function(x) rbindlist(x$result_rows, use.names = TRUE, fill = TRUE)),
  use.names = TRUE, fill = TRUE
)

if (nrow(results_all)) {
  results_all[, delta   := delta_level]
  results_all[, se      := se_theoretical]
  results_all[, se_beta := se_score_main]
}

log_info("Results rows: ", nrow(results_all))

write_rds_safe(
  obj      = results_all,
  path     = out_path,
  compress = CONFIG$compress,
  validate = CONFIG$validate_after_write,
  verbose  = TRUE
)

log_info("Saved: ", basename(out_path), " (", nrow(results_all), " rows)")
log_info("Analysis complete!")
