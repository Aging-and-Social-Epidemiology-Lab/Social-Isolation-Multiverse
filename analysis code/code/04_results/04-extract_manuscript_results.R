#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 04-extract_manuscript_results.R
##
## ROLE
##   Programmatically extract every point estimate cited in the manuscript text,
##   ordered by appearance. Produces:
##       (1) manuscript_extract.csv  — master flat table (scalar estimates)
##       (2) manuscript_extract.rds  — named list of all group data frames
##       (3) manuscript_G0*.csv      — one CSV per extraction group
##       (4) manuscript_G01_table1_raw.csv — Table 1 pass-through for annotation
##
## EXTRACTION GROUPS (manuscript order)
##   G01  Sample characteristics             (Table 1, n_ids range)
##   G02  Binary operationalization counts   (score index, lit score proportions)
##   G03  Cognitive level main results       (spec summary: full, min_obs)
##   G04  Cognitive level LIT results        (spec summary: lit, min_obs)
##   G05  Level IPW sensitivity              (ipw_preprocessed_level)
##   G06  Cognitive decline main results     (spec summary: full, min_obs)
##   G07  Cognitive decline LIT results      (spec summary: lit, min_obs)
##   G08  Decline IPW sensitivity            (ipw_preprocessed_decline)
##   G09  Specification curve: level         (06A slots 1-4, all item/decision terms)
##   G10  Specification curve: decline       (06A slots 1-4, all item/decision terms)
##   G11  Discussion calibration             (spec summary years/pct, calib CSV)
##
## PIPELINE / CONFIG
##   * config/paths.yml  (inputs + stage outputs)
##   * CF_SCENARIO env var: primary counterfactual (default: min_obs)
##
## INPUTS
##   Stage 02: score_index_full_vs_lit.rds, literature_scores_baseline.rds
##   Stage 04: preprocessed_level.rds, preprocessed_decline.rds
##   Stage 04C outputs (in tables_dir):
##       table1_combined_<minobs|minmax>.csv
##       04E_spec_summary_by_cf.rds
##       lit_expanded_cf_ranges_with_betas.csv
##   Stage 05: ipw_preprocessed_level.rds, ipw_preprocessed_decline.rds
##   Stage 06: exploratory_{level|decline}_slot_0{1-4}.rds
##
## OUTPUTS (all written to stage_04 tables_dir)
##   manuscript_extract.csv / .rds
##   manuscript_G01.csv … manuscript_G11.csv
##   manuscript_G01_table1_raw.csv
##
## NOTES
##   * G09/G10 (spec curve) are wider data frames — all item-family and
##     score_type/decision terms are extracted. Annotation of which specific
##     term corresponds to each manuscript number is left to the analyst.
##   * Logistic model estimates (slots 2, 4) are kept on log-OR scale in
##     `estimate`; exponentiated OR is provided in `estimate_or`.
##   * Script will warn (not stop) for any missing input files and omit
##     the corresponding rows from the output.
##
#################################################################################

options(scipen = 999, digits = 6)

suppressPackageStartupMessages({
  library(yaml)
  library(fs)
  library(data.table)
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------------------------
# 0. Logging
# ------------------------------------------------------------------------------
say <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(..., collapse = "")))
}

# ------------------------------------------------------------------------------
# 1. Config + paths
# ------------------------------------------------------------------------------
PATHS_YML <- Sys.getenv("PATHS_YML", "config/paths.yml")
if (!file.exists(PATHS_YML)) stop("[FATAL] Missing paths.yml: ", PATHS_YML)
paths    <- yaml::read_yaml(PATHS_YML)
out_root <- paths$out_root
if (is.null(out_root) || !nzchar(out_root)) stop("[FATAL] paths.yml missing out_root")
abs_out <- function(rel) file.path(out_root, rel)

CF_PRIMARY <- tolower(Sys.getenv("CF_SCENARIO", "min_obs"))
if (!CF_PRIMARY %in% c("min_obs", "min_max")) CF_PRIMARY <- "min_obs"
scenario_suffix <- if (CF_PRIMARY == "min_obs") "minobs" else "minmax"

say("[CONFIG] PATHS_YML    = ", PATHS_YML)
say("[CONFIG] out_root     = ", out_root)
say("[CONFIG] CF_PRIMARY   = ", CF_PRIMARY)

# --- Stage 02 ---
SCORE_INDEX_PATH <- abs_out(paths$outputs$stage_02$score_index_full_vs_lit)
LIT_SCORES_PATH  <- abs_out(paths$outputs$stage_02$scores_literature)

# --- Stage 04 ---
PRE_LVL_PATH  <- abs_out(paths$outputs$stage_04$preprocessed_level)
PRE_DEC_PATH  <- abs_out(paths$outputs$stage_04$preprocessed_decline)
TABLES_DIR    <- abs_out(paths$outputs$stage_04$tables_dir)
PROCESSED_DIR <- abs_out(paths$outputs$stage_04$processed_dir)

# Full binary-operationalization universe (ALL specs, built by 04B jobs 9-13,
# before any level/decline model is fit). Used for "pre-analysis" prevalence.
SEQ_RDS <- file.path(PROCESSED_DIR, "isolation_binary_sequence.rds.xz")

# --- Stage 04C outputs (in tables_dir; not registered in paths.yml) ---
TABLE1_PATH     <- file.path(TABLES_DIR, paste0("table1_combined_", scenario_suffix, ".csv"))
SPEC_BY_CF_PATH <- file.path(TABLES_DIR, "04E_spec_summary_by_cf.rds")
CALIB_PATH      <- file.path(TABLES_DIR, "lit_expanded_cf_ranges_with_betas.csv")

# --- Stage 05 ---
IPW_LVL_PATH <- abs_out(paths$outputs$stage_05$preprocessed_level)
IPW_DEC_PATH <- abs_out(paths$outputs$stage_05$preprocessed_decline)

# --- Stage 06 ---
SLOTS_DIR <- abs_out(paths$outputs$stage_06$results_slots_dir)

# --- Outputs ---
fs::dir_create(TABLES_DIR, recurse = TRUE)
MASTER_CSV <- file.path(TABLES_DIR, "manuscript_extract.csv")
MASTER_RDS <- file.path(TABLES_DIR, "manuscript_extract.rds")

# ------------------------------------------------------------------------------
# 2. Input guards (warn, don't stop — allow partial extraction)
# ------------------------------------------------------------------------------
.check_inputs <- function() {
  paths_to_check <- list(
    "Stage 02: score_index"  = SCORE_INDEX_PATH,
    "Stage 02: lit_scores"   = LIT_SCORES_PATH,
    "Stage 04: pre_level"    = PRE_LVL_PATH,
    "Stage 04: pre_decline"  = PRE_DEC_PATH,
    "Stage 04C: table1"      = TABLE1_PATH,
    "Stage 04C: spec_by_cf"  = SPEC_BY_CF_PATH,
    "Stage 04C: calib"       = CALIB_PATH,
    "Stage 05: ipw_level"    = IPW_LVL_PATH,
    "Stage 05: ipw_decline"  = IPW_DEC_PATH,
    "Stage 04B: seq_rds"     = SEQ_RDS
  )
  for (nm in names(paths_to_check)) {
    if (!file.exists(paths_to_check[[nm]])) {
      say("[WARN] Missing: ", nm, " -> ", paths_to_check[[nm]])
    }
  }
  for (analysis in c("level", "decline")) {
    for (slot in 1:4) {
      p <- file.path(SLOTS_DIR, sprintf("exploratory_%s_slot_%02d.rds", analysis, slot))
      if (!file.exists(p)) say("[WARN] Missing slot: ", basename(p))
    }
  }
}
.check_inputs()

# ------------------------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------------------------
Z95 <- 1.96

# Safe read helpers (return NULL with a warning if file absent)
.rds <- function(p) {
  if (!file.exists(p)) { say("[SKIP] ", basename(p)); return(NULL) }
  say("[READ] ", basename(p))
  obj <- readRDS(p)
  if (is.data.table(obj)) as.data.frame(obj) else obj
}
.csv <- function(p) {
  if (!file.exists(p)) { say("[SKIP] ", basename(p)); return(NULL) }
  say("[READ] ", basename(p))
  readr::read_csv(p, show_col_types = FALSE)
}

# Format helpers
.f <- function(x, d = 4) {
  ifelse(is.finite(x),
         format(round(x, d), nsmall = d, scientific = FALSE, trim = TRUE),
         NA_character_)
}
.f_pct <- function(x, d = 1) ifelse(is.finite(x), paste0(.f(x, d), "%"), NA_character_)

# Construct a single tidy extract row
.row <- function(group, group_label, item_id, item_label,
                 analysis    = NA_character_,
                 source_tag  = NA_character_,
                 model_type  = NA_character_,
                 cf_scenario = NA_character_,
                 term        = NA_character_,
                 estimate    = NA_real_,
                 ci_lower    = NA_real_,
                 ci_upper    = NA_real_,
                 n           = NA_real_,
                 value_char  = NA_character_,
                 notes       = NA_character_) {
  tibble(
    group = group, group_label = group_label,
    item_id = item_id, item_label = item_label,
    analysis = analysis, source_tag = source_tag,
    model_type = model_type, cf_scenario = cf_scenario,
    term = term, estimate = estimate,
    ci_lower = ci_lower, ci_upper = ci_upper,
    n = n, value_char = value_char, notes = notes
  )
}

# Filter spec summary to one stratum
.spec <- function(spec, analysis_f, source_f, model_f, cf_f) {
  spec %>% filter(
    tolower(analysis)    == tolower(analysis_f),
    tolower(source_tag)  == tolower(source_f),
    tolower(model_type)  == tolower(model_f),
    tolower(cf_scenario) == tolower(cf_f)
  )
}

# Pool significance counts across model types within one analysis × source × CF
.pool_sig <- function(spec, analysis_f, source_f, cf_f) {
  d <- spec %>%
    filter(
      tolower(analysis)    == tolower(analysis_f),
      tolower(source_tag)  == tolower(source_f),
      tolower(cf_scenario) == tolower(cf_f),
      is.finite(n), is.finite(n_pos_sig), is.finite(n_null), is.finite(n_neg_sig)
    )
  if (!nrow(d)) {
    return(tibble(n = NA_real_, prop_pos_sig = NA_real_,
                  prop_null = NA_real_, prop_neg_sig = NA_real_))
  }
  n_total <- sum(d$n)
  tibble(
    n            = n_total,
    prop_pos_sig = sum(d$n_pos_sig) / n_total,
    prop_null    = sum(d$n_null)    / n_total,
    prop_neg_sig = sum(d$n_neg_sig) / n_total
  )
}

# Build significance proportion rows for one stratum (or pooled)
.sig_rows <- function(sig, group, group_label, analysis_f, source_f, model_f, cf_f) {
  prefix <- paste0(tolower(analysis_f), "_", tolower(source_f), "_",
                   tolower(model_f), "_", tolower(cf_f))
  list(
    pos  = .row(group, group_label, paste0(prefix, "_prop_pos_sig"),
                paste0(analysis_f, " ", source_f, " ", model_f, " prop pos sig"),
                analysis=analysis_f, source_tag=source_f, model_type=model_f, cf_scenario=cf_f,
                estimate=sig$prop_pos_sig, n=sig$n,
                value_char=.f_pct(100*sig$prop_pos_sig, 1)),
    null = .row(group, group_label, paste0(prefix, "_prop_null"),
                paste0(analysis_f, " ", source_f, " ", model_f, " prop null"),
                analysis=analysis_f, source_tag=source_f, model_type=model_f, cf_scenario=cf_f,
                estimate=sig$prop_null, n=sig$n,
                value_char=.f_pct(100*sig$prop_null, 1)),
    neg  = .row(group, group_label, paste0(prefix, "_prop_neg_sig"),
                paste0(analysis_f, " ", source_f, " ", model_f, " prop neg sig"),
                analysis=analysis_f, source_tag=source_f, model_type=model_f, cf_scenario=cf_f,
                estimate=sig$prop_neg_sig, n=sig$n,
                value_char=.f_pct(100*sig$prop_neg_sig, 3))
  )
}

# Build delta_min + delta_max rows for one stratum
.delta_rows <- function(s, group, group_label, analysis_f, source_f, model_f, cf_f,
                        sig_digits = 4) {
  prefix <- paste0(tolower(analysis_f), "_", tolower(source_f), "_",
                   tolower(model_f), "_", tolower(cf_f))
  list(
    delta_min = .row(
      group, group_label, paste0(prefix, "_delta_min"),
      paste0(analysis_f, " ", source_f, " ", model_f, " delta_min"),
      analysis=analysis_f, source_tag=source_f, model_type=model_f, cf_scenario=cf_f,
      estimate  = s$delta_min,
      ci_lower  = s$ci_lo_at_delta_min,
      ci_upper  = s$ci_hi_at_delta_min,
      n         = s$n,
      value_char = paste0(.f(s$delta_min, sig_digits),
                          " (95% CI: ", .f(s$ci_lo_at_delta_min, sig_digits),
                          " to ",       .f(s$ci_hi_at_delta_min, sig_digits), ")"),
      notes = paste0("score_name_at_min=", s$score_name_at_min)
    ),
    delta_max = .row(
      group, group_label, paste0(prefix, "_delta_max"),
      paste0(analysis_f, " ", source_f, " ", model_f, " delta_max"),
      analysis=analysis_f, source_tag=source_f, model_type=model_f, cf_scenario=cf_f,
      estimate  = s$delta_max,
      ci_lower  = s$ci_lo_at_delta_max,
      ci_upper  = s$ci_hi_at_delta_max,
      n         = s$n,
      value_char = paste0(.f(s$delta_max, sig_digits),
                          " (95% CI: ", .f(s$ci_lo_at_delta_max, sig_digits),
                          " to ",       .f(s$ci_hi_at_delta_max, sig_digits), ")"),
      notes = paste0("score_name_at_max=", s$score_name_at_max)
    )
  )
}

# Inline spec summary computation — mirrors 04C PART B logic.
# Used as a fallback when 04E_spec_summary_by_cf.rds is not yet available.
.compute_spec_summary_inline <- function(pre_lvl, pre_dec) {
  SD_PER_YEAR <- 0.05
  
  dt_all <- bind_rows(
    if (!is.null(pre_lvl)) as.data.frame(pre_lvl) else NULL,
    if (!is.null(pre_dec)) as.data.frame(pre_dec) else NULL
  )
  
  if (!nrow(dt_all)) {
    say("[SPEC] No rows in pre_lvl + pre_dec — cannot compute inline spec summary.")
    return(NULL)
  }
  
  dt_all <- dt_all %>%
    mutate(
      analysis    = tolower(as.character(analysis)),
      source_tag  = tolower(as.character(source_tag)),
      model_type  = tolower(as.character(model_type)),
      cf_scenario = tolower(as.character(cf_scenario))
    ) %>%
    filter(
      analysis    %in% c("level", "decline"),
      source_tag  %in% c("full", "lit"),
      model_type  %in% c("basic", "expanded"),
      cf_scenario %in% c("min_obs", "min_max"),
      is.finite(delta), is.finite(se)
    ) %>%
    mutate(
      ci_lo = delta - Z95 * se,
      ci_hi = delta + Z95 * se
    )
  
  if (!nrow(dt_all)) {
    say("[SPEC] 0 valid rows after filtering — inline spec summary empty.")
    return(NULL)
  }
  say("[SPEC] Inline spec summary: ", nrow(dt_all), " valid rows across all strata.")
  
  grid <- expand.grid(
    analysis    = c("level", "decline"),
    source_tag  = c("full", "lit"),
    model_type  = c("basic", "expanded"),
    cf_scenario = c("min_obs", "min_max"),
    stringsAsFactors = FALSE
  )
  
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]
    d <- dt_all %>%
      filter(analysis == g$analysis, source_tag == g$source_tag,
             model_type == g$model_type, cf_scenario == g$cf_scenario)
    
    if (!nrow(d)) {
      return(tibble(
        analysis = g$analysis, source_tag = g$source_tag,
        model_type = g$model_type, cf_scenario = g$cf_scenario,
        n = 0L,
        delta_min = NA_real_, delta_max = NA_real_,
        ci_lo_at_delta_min = NA_real_, ci_hi_at_delta_min = NA_real_,
        ci_lo_at_delta_max = NA_real_, ci_hi_at_delta_max = NA_real_,
        score_name_at_min = NA_character_, score_name_at_max = NA_character_,
        delta_median = NA_real_, delta_q25 = NA_real_, delta_q75 = NA_real_,
        n_pos_sig = NA_integer_, n_null = NA_integer_, n_neg_sig = NA_integer_,
        prop_pos_sig = NA_real_, prop_null = NA_real_, prop_neg_sig = NA_real_,
        years_min = NA_real_, years_max = NA_real_, years_median = NA_real_,
        pct_min = NA_real_, pct_max = NA_real_, pct_median = NA_real_
      ))
    }
    
    i_min <- which.min(d$delta)[1L]
    i_max <- which.max(d$delta)[1L]
    
    pos_sig <- d$ci_lo > 0
    neg_sig <- d$ci_hi < 0
    null_ci <- !(pos_sig | neg_sig)
    n_total <- nrow(d)
    
    is_level   <- g$analysis == "level"
    is_decline <- g$analysis == "decline"
    dm <- d$delta[i_min]
    dM <- d$delta[i_max]
    med_d <- as.numeric(median(d$delta, na.rm = TRUE))
    
    tibble(
      analysis = g$analysis, source_tag = g$source_tag,
      model_type = g$model_type, cf_scenario = g$cf_scenario,
      n            = n_total,
      delta_min    = dm, delta_max = dM,
      ci_lo_at_delta_min = d$ci_lo[i_min], ci_hi_at_delta_min = d$ci_hi[i_min],
      ci_lo_at_delta_max = d$ci_lo[i_max], ci_hi_at_delta_max = d$ci_hi[i_max],
      score_name_at_min = if ("score_name" %in% names(d)) as.character(d$score_name[i_min]) else NA_character_,
      score_name_at_max = if ("score_name" %in% names(d)) as.character(d$score_name[i_max]) else NA_character_,
      delta_median = med_d,
      delta_q25    = as.numeric(quantile(d$delta, 0.25, na.rm = TRUE)),
      delta_q75    = as.numeric(quantile(d$delta, 0.75, na.rm = TRUE)),
      n_pos_sig    = as.integer(sum(pos_sig, na.rm = TRUE)),
      n_null       = as.integer(sum(null_ci, na.rm = TRUE)),
      n_neg_sig    = as.integer(sum(neg_sig, na.rm = TRUE)),
      prop_pos_sig = sum(pos_sig, na.rm = TRUE) / n_total,
      prop_null    = sum(null_ci, na.rm = TRUE)  / n_total,
      prop_neg_sig = sum(neg_sig, na.rm = TRUE)  / n_total,
      years_min    = if (is_level)   dm    / SD_PER_YEAR else NA_real_,
      years_max    = if (is_level)   dM    / SD_PER_YEAR else NA_real_,
      years_median = if (is_level)   med_d / SD_PER_YEAR else NA_real_,
      pct_min      = if (is_decline) 100 * dm    / SD_PER_YEAR else NA_real_,
      pct_max      = if (is_decline) 100 * dM    / SD_PER_YEAR else NA_real_,
      pct_median   = if (is_decline) 100 * med_d / SD_PER_YEAR else NA_real_
    )
  })
  
  bind_rows(rows)
}

# ------------------------------------------------------------------------------
# 3b. Prevalence helpers (SI prevalence tracking: pre-analysis + level/decline)
# ------------------------------------------------------------------------------

# Distribution summary of a prevalence vector (proportions in [0,1])
.prevalence_summary <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(tibble(n = 0L, min = NA_real_, q25 = NA_real_, median = NA_real_,
                  q75 = NA_real_, mean = NA_real_, max = NA_real_, iqr = NA_real_))
  }
  q <- as.numeric(stats::quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE))
  tibble(n = length(x), min = min(x), q25 = q[1], median = q[2],
         q75 = q[3], mean = mean(x), max = max(x), iqr = q[3] - q[1])
}

# Grouped version -- one row per group, same columns as .prevalence_summary()
.prevalence_summary_by <- function(df, value_col, ...) {
  df %>%
    filter(is.finite(.data[[value_col]])) %>%
    group_by(...) %>%
    summarise(.prevalence_summary(.data[[value_col]]), .groups = "drop")
}

# Counts of exact/near-extreme prevalence values (0%, 100%, <1%, >99%),
# optionally grouped (e.g. by cutoff, family/score_type)
.prevalence_extreme_counts <- function(df, value_col, ...) {
  df %>%
    filter(is.finite(.data[[value_col]])) %>%
    group_by(...) %>%
    summarise(
      n_scores              = dplyr::n(),
      n_at_zero             = sum(.data[[value_col]] == 0),
      n_at_full             = sum(.data[[value_col]] == 1),
      n_near_zero_lt1pct    = sum(.data[[value_col]] < 0.01),
      n_near_full_gt99pct   = sum(.data[[value_col]] > 0.99),
      .groups = "drop"
    ) %>%
    mutate(
      pct_at_zero           = 100 * n_at_zero / n_scores,
      pct_at_full           = 100 * n_at_full / n_scores,
      pct_near_zero_lt1pct  = 100 * n_near_zero_lt1pct / n_scores,
      pct_near_full_gt99pct = 100 * n_near_full_gt99pct / n_scores
    )
}

# Expand one .prevalence_summary() row into the 7 scalar .row() entries
# (min/q25/median/q75/mean/max/iqr) used in the flat master table.
.prevalence_scalar_rows <- function(stats_row, group, group_label, id_prefix, label_prefix,
                                    analysis = NA_character_, source_tag = NA_character_) {
  mk <- function(stat, digits = 1) {
    val <- stats_row[[stat]]
    .row(group, group_label, paste0(id_prefix, "_", stat),
         paste0(label_prefix, ": ", stat),
         analysis = analysis, source_tag = source_tag,
         estimate = val, n = stats_row$n,
         value_char = .f_pct(100 * val, digits))
  }
  list(
    min    = mk("min"),
    q25    = mk("q25"),
    median = mk("median"),
    q75    = mk("q75"),
    mean   = mk("mean"),
    max    = mk("max"),
    iqr    = mk("iqr", digits = 2)
  )
}

# Binary SI prevalence among scores that actually produced level/decline
# results (source_tag=="full", model_type=="expanded", cf_scenario==CF_PRIMARY
# -- i.e. exactly one row per unique score, matching the stratum used
# elsewhere in this script). Returns scalar .row()s, an optional detail table
# (by cutoff x score_type), and the "max n isolated under median cutoff" row.
.results_prevalence_block <- function(pre_df, analysis_label, id_prefix, median_max_id) {
  out <- list(scalar = list(), detail = NULL, median_max_row = NULL)
  if (is.null(pre_df)) return(out)
  
  bin_rows <- pre_df %>%
    filter(
      score_type  != "continuous",
      source_tag  == "full",
      model_type  == "expanded",
      cf_scenario == CF_PRIMARY,
      is.finite(score_obs)
    )
  if (!nrow(bin_rows)) return(out)
  
  stats <- .prevalence_summary(bin_rows$score_obs)
  label <- paste0("Binary SI prevalence among scores producing ", analysis_label,
                  " results (full, expanded, ", CF_PRIMARY, ")")
  out$scalar <- .prevalence_scalar_rows(stats, "G02", "Binary Prevalence", id_prefix, label,
                                        analysis = analysis_label, source_tag = "full")
  
  out$detail <- if ("cutoff" %in% names(bin_rows)) {
    .prevalence_summary_by(bin_rows, "score_obs", cutoff, score_type)
  } else {
    .prevalence_summary_by(bin_rows, "score_obs", score_type)
  }
  
  med_rows <- pre_df %>%
    filter(score_type == "median", source_tag == "full",
           model_type == "expanded", cf_scenario == CF_PRIMARY,
           is.finite(score_obs), is.finite(n_ids_sample))
  if (nrow(med_rows)) {
    n_iso <- round(med_rows$score_obs * med_rows$n_ids_sample)
    out$median_max_row <- .row(
      "G02", "Binary Prevalence", median_max_id,
      paste0("Max n individuals isolated under median cutoff (", analysis_label, ", full)"),
      analysis = analysis_label, source_tag = "full",
      estimate   = max(n_iso, na.rm = TRUE),
      value_char = format(as.integer(max(n_iso, na.rm = TRUE)), big.mark = ","),
      notes      = paste0("round(score_obs * n_ids_sample), score_type='median', ",
                          "expanded/", CF_PRIMARY, " (one row per unique score)")
    )
  }
  out
}

# Load a Stage 06 slot file
.slot <- function(analysis, slot_num) {
  p <- file.path(SLOTS_DIR, sprintf("exploratory_%s_slot_%02d.rds", analysis, slot_num))
  .rds(p)
}

# Item-family and decision term constants (from 06A)
ITEM_AGG_COLS <- c(
  "charity_binary", "chi_email_binary", "chi_meet_binary", "chi_near",
  "chi_phone_binary", "cntct_neighb", "edu_act_binary", "fam_email_binary",
  "fam_meet_binary", "fam_phone_binary", "fri_email_binary", "fri_meet_binary",
  "fri_near", "fri_phone_binary", "live_alone", "live_w_partner",
  "non_religious_binary", "rel_near", "religious_binary", "sport_social_binary",
  "unmarried", "volunteer"
)
SCORE_TYPE_TERMS <- c("score_typemedian", "score_typetertile",
                      "score_typequartile", "score_typequintile")
DECISION_TERMS   <- c("n_items", "is_weekly", SCORE_TYPE_TERMS)

# ------------------------------------------------------------------------------
# 4. Load all inputs
# ------------------------------------------------------------------------------
say("\n========== Loading inputs ==========")

score_index <- .rds(SCORE_INDEX_PATH)
lit_scores  <- .rds(LIT_SCORES_PATH)
pre_lvl     <- .rds(PRE_LVL_PATH)
pre_dec     <- .rds(PRE_DEC_PATH)
table1      <- .csv(TABLE1_PATH)
spec_by_cf  <- .rds(SPEC_BY_CF_PATH)

# Fallback: if 04C has not yet produced the spec summary, compute it inline
# from the already-loaded preprocessed level/decline files.
if (is.null(spec_by_cf)) {
  say("[SPEC] 04E_spec_summary_by_cf.rds not found — computing inline from pre_lvl + pre_dec")
  spec_by_cf <- .compute_spec_summary_inline(pre_lvl, pre_dec)
  if (!is.null(spec_by_cf) && nrow(spec_by_cf)) {
    say("[SPEC] Inline spec summary produced: ", nrow(spec_by_cf),
        " strata rows (", sum(spec_by_cf$n, na.rm = TRUE), " total specs)")
  } else {
    say("[WARN] Inline spec summary also empty — G03/G04/G06/G07/G11 will be empty. ",
        "Ensure preprocessed_level.rds and preprocessed_decline.rds exist and have rows.")
  }
} else {
  say("[SPEC] Loaded from file: ", nrow(spec_by_cf), " strata rows")
}

calib       <- .csv(CALIB_PATH)
ipw_lvl     <- .rds(IPW_LVL_PATH)
ipw_dec     <- .rds(IPW_DEC_PATH)

# Full binary-operationalization universe (pre-analysis; built by 04B jobs 9-13)
seq_obj <- if (fs::file_exists(SEQ_RDS)) {
  say("[READ] ", basename(SEQ_RDS))
  readRDS(SEQ_RDS)
} else {
  say("[SKIP] ", basename(SEQ_RDS),
      " -- run 04B-plot_main_results.R (jobs 9-13) first for full-universe prevalence rows.")
  NULL
}
seq_dt <- if (!is.null(seq_obj)) data.table::as.data.table(seq_obj$sequence) else NULL
if (!is.null(seq_dt)) seq_dt[, y_raw := n_isolated / n_nonmissing]

# Slot files loaded on demand per group (avoid loading all 8 at once)

# ------------------------------------------------------------------------------
# EXTRACTION
# ------------------------------------------------------------------------------
all_groups <- list()

# ==============================================================================
# G01 — Sample Characteristics
# ==============================================================================
say("\n========== G01: Sample Characteristics ==========")

g01 <- list()

# n_ids_sample range across both analyses
if (!is.null(pre_lvl) && !is.null(pre_dec)) {
  n_all <- c(pre_lvl$n_ids_sample, pre_dec$n_ids_sample)
  n_all <- n_all[is.finite(n_all)]
  g01$n_min <- .row("G01", "Sample Characteristics", "n_ids_min",
                    "Min analytic sample size across all operationalizations (level + decline)",
                    estimate   = min(n_all),
                    value_char = format(as.integer(min(n_all)), big.mark = ","),
                    notes      = "range(n_ids_sample) from preprocessed_level + preprocessed_decline")
  g01$n_max <- .row("G01", "Sample Characteristics", "n_ids_max",
                    "Max analytic sample size (largest operationalization)",
                    estimate   = max(n_all),
                    value_char = format(as.integer(max(n_all)), big.mark = ","))
} else {
  say("[G01] Skipping n_ids range: preprocessed files unavailable")
}

# Table 1: pass through as raw CSV (see manuscript_G01_table1_raw.csv)
if (!is.null(table1)) say("[G01] Table 1 rows: ", nrow(table1))

all_groups$G01 <- bind_rows(g01)

# ==============================================================================
# G02 — Binary Operationalization Prevalence
# ==============================================================================
say("\n========== G02: Binary Operationalization Prevalence ==========")

g02 <- list()

# Total binary operationalizations: n_full_base_scores × 4 binary types
if (!is.null(score_index)) {
  n_full         <- sum(score_index$source_tag == "full", na.rm = TRUE)
  n_binary_total <- n_full * 4L
  g02$n_binary <- .row("G02", "Binary Prevalence", "n_binary_total",
                       "Total binary operationalizations (full base scores × 4 types)",
                       estimate   = n_binary_total,
                       value_char = format(n_binary_total, big.mark = ","),
                       notes      = "nrow(score_index[source_tag=='full']) × 4 (tertile/quartile/quintile/median)")
  say("[G02] n_full base scores = ", n_full, " | n_binary = ", n_binary_total)
}

# ---- (A) FULL-UNIVERSE (pre-analysis) prevalence, from isolation_binary_sequence ----
# Tracks prevalence across ALL binary operationalizations BEFORE any level/decline
# model is fit -- i.e. the exposure distribution itself, not just the subset of
# scores that happened to be sampled/converge downstream. Source: 04B jobs 9-13.
if (!is.null(seq_dt)) {
  
  fu_overall <- .prevalence_summary(seq_dt$y_raw)
  fu_rows <- .prevalence_scalar_rows(
    fu_overall, "G02", "Binary Prevalence", "prop_iso_full_universe",
    "Full-universe binary SI prevalence (all specs, pre-analysis)"
  )
  g02$fu_min    <- fu_rows$min
  g02$fu_q25    <- fu_rows$q25
  g02$fu_median <- fu_rows$median
  g02$fu_q75    <- fu_rows$q75
  g02$fu_mean   <- fu_rows$mean
  g02$fu_max    <- fu_rows$max
  g02$fu_iqr    <- fu_rows$iqr
  
  fu_extreme_overall <- .prevalence_extreme_counts(seq_dt, "y_raw")
  g02$fu_n_at_zero <- .row("G02", "Binary Prevalence", "n_iso_full_universe_at_zero",
                           "N binary specs at exactly 0% prevalence (full universe)",
                           estimate   = fu_extreme_overall$n_at_zero, n = fu_extreme_overall$n_scores,
                           value_char = paste0(format(fu_extreme_overall$n_at_zero, big.mark = ","),
                                               " (", .f(fu_extreme_overall$pct_at_zero, 4), "%)"),
                           notes      = "y_raw == 0 (n_isolated / n_nonmissing), all cutoffs/families")
  g02$fu_n_at_full <- .row("G02", "Binary Prevalence", "n_iso_full_universe_at_full",
                           "N binary specs at exactly 100% prevalence (full universe)",
                           estimate   = fu_extreme_overall$n_at_full, n = fu_extreme_overall$n_scores,
                           value_char = paste0(format(fu_extreme_overall$n_at_full, big.mark = ","),
                                               " (", .f(fu_extreme_overall$pct_at_full, 4), "%)"),
                           notes      = "y_raw == 1, all cutoffs/families")
  g02$fu_n_near_zero <- .row("G02", "Binary Prevalence", "n_iso_full_universe_near_zero",
                             "N binary specs with prevalence < 1% (full universe)",
                             estimate   = fu_extreme_overall$n_near_zero_lt1pct, n = fu_extreme_overall$n_scores,
                             value_char = paste0(format(fu_extreme_overall$n_near_zero_lt1pct, big.mark = ","),
                                                 " (", .f(fu_extreme_overall$pct_near_zero_lt1pct, 4), "%)"))
  g02$fu_n_near_full <- .row("G02", "Binary Prevalence", "n_iso_full_universe_near_full",
                             "N binary specs with prevalence > 99% (full universe)",
                             estimate   = fu_extreme_overall$n_near_full_gt99pct, n = fu_extreme_overall$n_scores,
                             value_char = paste0(format(fu_extreme_overall$n_near_full_gt99pct, big.mark = ","),
                                                 " (", .f(fu_extreme_overall$pct_near_full_gt99pct, 4), "%)"))
  
  # Wider detail tables -> own sheets/CSVs (not part of the flat scalar master table)
  all_groups$G02_FU_CutoffFamily <- .prevalence_summary_by(seq_dt, "y_raw", cutoff, family)
  all_groups$G02_FU_Family       <- .prevalence_summary_by(seq_dt, "y_raw", family)
  all_groups$G02_FU_Extreme      <- bind_rows(
    fu_extreme_overall %>% mutate(cutoff = "ALL", family = "ALL", .before = 1),
    .prevalence_extreme_counts(seq_dt, "y_raw", cutoff, family)
  )
  
  say("[G02] Full-universe prevalence: n=", fu_overall$n,
      " | range=[", .f_pct(100 * fu_overall$min, 4), ", ", .f_pct(100 * fu_overall$max, 4), "]",
      " | median=", .f_pct(100 * fu_overall$median, 4))
} else {
  say("[G02] Skipping full-universe prevalence rows: isolation_binary_sequence.rds.xz unavailable.")
}

# ---- (B) LEVEL results prevalence: scores that actually produced level results ----
# Item ids kept as the original "prop_iso_*" / "n_iso_median_max" (unchanged)
# for backward compatibility with any existing manuscript cross-references.
# NOTE: also now filters model_type=="expanded" & cf_scenario==CF_PRIMARY so
# each unique score is counted once (previously counted once per model_type x
# cf_scenario combination -- same mean/median, but inflated n).
lvl_prev <- .results_prevalence_block(pre_lvl, "level", "prop_iso", "n_iso_median_max")
if (length(lvl_prev$scalar)) {
  g02$prop_min    <- lvl_prev$scalar$min
  g02$prop_q25    <- lvl_prev$scalar$q25
  g02$prop_median <- lvl_prev$scalar$median
  g02$prop_q75    <- lvl_prev$scalar$q75
  g02$prop_mean   <- lvl_prev$scalar$mean
  g02$prop_max    <- lvl_prev$scalar$max
  g02$prop_iqr    <- lvl_prev$scalar$iqr
}
if (!is.null(lvl_prev$median_max_row)) g02$n_iso_median_max <- lvl_prev$median_max_row
if (!is.null(lvl_prev$detail))         all_groups$G02_Level_ByType <- lvl_prev$detail

# ---- (C) DECLINE results prevalence: scores that actually produced decline results ----
dec_prev <- .results_prevalence_block(pre_dec, "decline", "prop_iso_decline", "n_iso_median_max_decline")
if (length(dec_prev$scalar)) {
  g02$prop_decline_min    <- dec_prev$scalar$min
  g02$prop_decline_q25    <- dec_prev$scalar$q25
  g02$prop_decline_median <- dec_prev$scalar$median
  g02$prop_decline_q75    <- dec_prev$scalar$q75
  g02$prop_decline_mean   <- dec_prev$scalar$mean
  g02$prop_decline_max    <- dec_prev$scalar$max
  g02$prop_decline_iqr    <- dec_prev$scalar$iqr
}
if (!is.null(dec_prev$median_max_row)) g02$n_iso_median_max_decline <- dec_prev$median_max_row
if (!is.null(dec_prev$detail))         all_groups$G02_Decline_ByType <- dec_prev$detail

# Literature score proportions isolated
if (!is.null(lit_scores)) {
  # Binary indicator columns and their corresponding author labels
  lit_bin_map <- c(
    crowe  = "crowe_top_quintile",
    lyu    = "lyu_iso_ge2",
    quach  = "quach_disconnected_le2",
    kotwal = "kotwal_iso_le2"
  )
  for (nm in names(lit_bin_map)) {
    col <- lit_bin_map[[nm]]
    if (!col %in% names(lit_scores)) { say("[G02] Column not found: ", col); next }
    vals   <- lit_scores[[col]]
    n_obs  <- sum(!is.na(vals))
    prop   <- mean(vals == 1L, na.rm = TRUE)
    g02[[paste0("lit_prop_", nm)]] <- .row(
      "G02", "Binary Prevalence", paste0("lit_prop_iso_", nm),
      paste0("Proportion isolated: ", nm, " (", col, ")"),
      source_tag = "lit",
      estimate   = prop,
      n          = n_obs,
      value_char = .f_pct(100 * prop, 1),
      notes      = paste0("mean(", col, " == 1, na.rm=TRUE); n=", n_obs)
    )
  }
  # Note: pengroth_sum is continuous — no binary proportion
  say("[G02] Note: pengroth_sum is continuous; no binary isolation proportion extracted")
}

all_groups$G02 <- bind_rows(g02)
# ==============================================================================
# G03 — Cognitive Level Main Results (full, min_obs)
# ==============================================================================
say("\n========== G03: Cognitive Level Main Results ==========")

g03 <- list()

if (!is.null(spec_by_cf)) {
  
  # Delta range for basic and expanded
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "level", "full", mt, CF_PRIMARY)
    if (!nrow(s)) { say("[G03] No rows: level/full/", mt, "/", CF_PRIMARY); next }
    dr <- .delta_rows(s, "G03", "Level Main Results", "level", "full", mt, CF_PRIMARY, sig_digits = 4)
    g03[[paste0(mt, "_dmin")]] <- dr$delta_min
    g03[[paste0(mt, "_dmax")]] <- dr$delta_max
  }
  
  # Significance proportions: per model type + pooled
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "level", "full", mt, CF_PRIMARY)
    if (!nrow(s)) next
    sig <- tibble(n=s$n, prop_pos_sig=s$prop_pos_sig, prop_null=s$prop_null, prop_neg_sig=s$prop_neg_sig)
    sr  <- .sig_rows(sig, "G03", "Level Main Results", "level", "full", mt, CF_PRIMARY)
    g03[[paste0(mt, "_sig_pos")]]  <- sr$pos
    g03[[paste0(mt, "_sig_null")]] <- sr$null
    g03[[paste0(mt, "_sig_neg")]]  <- sr$neg
  }
  # Pooled across basic + expanded
  sig_pool <- .pool_sig(spec_by_cf, "level", "full", CF_PRIMARY)
  sr_pool  <- .sig_rows(sig_pool, "G03", "Level Main Results", "level", "full", "pooled", CF_PRIMARY)
  g03$pooled_sig_pos  <- sr_pool$pos
  g03$pooled_sig_null <- sr_pool$null
  g03$pooled_sig_neg  <- sr_pool$neg
  
  # Age beta (Results text: ~0.02 SD/yr)
  if (!is.null(calib)) {
    calib_lvl <- calib %>%
      filter(tolower(analysis) == "level", tolower(cf_scenario) == CF_PRIMARY) %>%
      distinct(calibration_score, beta_age_level)
    if (nrow(calib_lvl)) {
      beta_age_mean <- mean(calib_lvl$beta_age_level, na.rm = TRUE)
      g03$beta_age_level <- .row("G03", "Level Main Results", "beta_age_level_mean",
                                 "Mean beta_age_level across calibration scores (used for ~0.02 text)",
                                 analysis = "level", cf_scenario = CF_PRIMARY,
                                 estimate   = beta_age_mean,
                                 value_char = .f(beta_age_mean, 4),
                                 notes      = paste0("calibration scores: ",
                                                     paste(calib_lvl$calibration_score, collapse = ", ")))
      
      # Years range using age-beta denominator (Results: -4 to 20 years)
      calib_full <- calib %>%
        filter(tolower(analysis) == "level", tolower(source_tag) == "full",
               tolower(cf_scenario) == CF_PRIMARY)
      if (nrow(calib_full)) {
        yrs_min <- min(calib_full$years_age_min, na.rm = TRUE)
        yrs_max <- max(calib_full$years_age_max, na.rm = TRUE)
        g03$years_age_min <- .row("G03", "Level Main Results", "lvl_full_years_age_min",
                                  "Level full: min years (age-beta denominator; Results text)",
                                  analysis="level", source_tag="full", cf_scenario=CF_PRIMARY,
                                  estimate=yrs_min, value_char=.f(yrs_min, 1),
                                  notes="min(years_age_min) across calibration scores; delta/|beta_age_level|")
        g03$years_age_max <- .row("G03", "Level Main Results", "lvl_full_years_age_max",
                                  "Level full: max years (age-beta denominator; Results text)",
                                  analysis="level", source_tag="full", cf_scenario=CF_PRIMARY,
                                  estimate=yrs_max, value_char=.f(yrs_max, 1),
                                  notes="max(years_age_max) across calibration scores")
      }
    }
  }
}
if (!is.null(pre_lvl)) {
  lvl_mean_rows <- pre_lvl %>%
    filter(
      tolower(source_tag)  == "full",
      tolower(model_type)  == "expanded",
      tolower(cf_scenario) == CF_PRIMARY,
      is.finite(delta)
    )
  
  if (nrow(lvl_mean_rows)) {
    mean_delta_lvl <- mean(lvl_mean_rows$delta, na.rm = TRUE)
    
    g03$expanded_mean_delta <- .row(
      "G03", "Level Main Results", "level_full_expanded_mean_delta",
      "Mean delta across level specifications (full, expanded, min_obs)",
      analysis = "level", source_tag = "full",
      model_type = "expanded", cf_scenario = CF_PRIMARY,
      estimate   = mean_delta_lvl,
      n          = nrow(lvl_mean_rows),
      value_char = .f(mean_delta_lvl, 4),
      notes      = "mean(delta) from preprocessed_level filtered to source_tag='full', model_type='expanded', cf_scenario=CF_PRIMARY"
    )
  }
}

all_groups$G03 <- bind_rows(g03)

# ==============================================================================
# G04 — Cognitive Level LIT Results (lit, min_obs)
# ==============================================================================
say("\n========== G04: Cognitive Level LIT Results ==========")

g04 <- list()

if (!is.null(spec_by_cf)) {
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "level", "lit", mt, CF_PRIMARY)
    if (!nrow(s)) { say("[G04] No rows: level/lit/", mt, "/", CF_PRIMARY); next }
    dr <- .delta_rows(s, "G04", "Level LIT Results", "level", "lit", mt, CF_PRIMARY, sig_digits = 4)
    g04[[paste0(mt, "_dmin")]] <- dr$delta_min
    g04[[paste0(mt, "_dmax")]] <- dr$delta_max
  }
}

all_groups$G04 <- bind_rows(g04)

# ==============================================================================
# G05 — Level IPW Sensitivity
# ==============================================================================
say("\n========== G05: Level IPW Sensitivity ==========")

g05 <- list()

if (!is.null(ipw_lvl)) {
  ipw_f <- ipw_lvl %>%
    filter(tolower(model_type)  == "expanded",
           tolower(cf_scenario) == CF_PRIMARY,
           tolower(source_tag)  == "full",
           is.finite(delta_ipw), is.finite(delta_unweighted))
  
  n_defs  <- nrow(ipw_f)
  r_delta <- if (n_defs > 1L)
    cor(ipw_f$delta_ipw, ipw_f$delta_unweighted, use = "complete.obs")
  else NA_real_
  
  g05$n_defs <- .row("G05", "Level IPW", "ipw_lvl_n_defs",
                     "N score definitions in IPW level subset (expanded, min_obs, full)",
                     analysis="level", model_type="expanded", cf_scenario=CF_PRIMARY, source_tag="full",
                     n = n_defs, value_char = format(n_defs, big.mark = ","),
                     notes = "nrow(ipw_preprocessed_level filtered to expanded+min_obs+full, finite deltas)")
  g05$r_delta <- .row("G05", "Level IPW", "ipw_lvl_r_delta",
                      "Pearson r: IPW vs unweighted delta (level, expanded, min_obs, full)",
                      analysis="level", model_type="expanded", cf_scenario=CF_PRIMARY, source_tag="full",
                      estimate = r_delta, n = n_defs, value_char = .f(r_delta, 3),
                      notes = "cor(delta_ipw, delta_unweighted, use='complete.obs')")
  say("[G05] Level IPW: n=", n_defs, " | r=", round(r_delta, 4))
} else {
  say("[G05] Skipping: ipw_preprocessed_level unavailable")
}

all_groups$G05 <- bind_rows(g05)

# ==============================================================================
# G06 — Cognitive Decline Main Results (full, min_obs)
# ==============================================================================
say("\n========== G06: Cognitive Decline Main Results ==========")

g06 <- list()

if (!is.null(spec_by_cf)) {
  
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "decline", "full", mt, CF_PRIMARY)
    if (!nrow(s)) { say("[G06] No rows: decline/full/", mt, "/", CF_PRIMARY); next }
    dr <- .delta_rows(s, "G06", "Decline Main Results", "decline", "full", mt, CF_PRIMARY, sig_digits = 5)
    g06[[paste0(mt, "_dmin")]] <- dr$delta_min
    g06[[paste0(mt, "_dmax")]] <- dr$delta_max
  }
  
  # Significance proportions: per model type + pooled
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "decline", "full", mt, CF_PRIMARY)
    if (!nrow(s)) next
    sig <- tibble(n=s$n, prop_pos_sig=s$prop_pos_sig, prop_null=s$prop_null, prop_neg_sig=s$prop_neg_sig)
    sr  <- .sig_rows(sig, "G06", "Decline Main Results", "decline", "full", mt, CF_PRIMARY)
    g06[[paste0(mt, "_sig_pos")]]  <- sr$pos
    g06[[paste0(mt, "_sig_null")]] <- sr$null
    g06[[paste0(mt, "_sig_neg")]]  <- sr$neg
  }
  sig_pool <- .pool_sig(spec_by_cf, "decline", "full", CF_PRIMARY)
  sr_pool  <- .sig_rows(sig_pool, "G06", "Decline Main Results", "decline", "full", "pooled", CF_PRIMARY)
  g06$pooled_sig_pos  <- sr_pool$pos
  g06$pooled_sig_null <- sr_pool$null
  g06$pooled_sig_neg  <- sr_pool$neg
}

# Mean delta for abstract text: decline, full, expanded, min_obs
if (!is.null(pre_dec)) {
  dec_mean_rows <- pre_dec %>%
    filter(
      tolower(source_tag)  == "full",
      tolower(model_type)  == "expanded",
      tolower(cf_scenario) == CF_PRIMARY,
      is.finite(delta)
    )
  
  if (nrow(dec_mean_rows)) {
    mean_delta_dec <- mean(dec_mean_rows$delta, na.rm = TRUE)
    
    g06$expanded_mean_delta <- .row(
      "G06", "Decline Main Results", "decline_full_expanded_mean_delta",
      "Mean delta across decline specifications (full, expanded, min_obs)",
      analysis = "decline", source_tag = "full",
      model_type = "expanded", cf_scenario = CF_PRIMARY,
      estimate   = mean_delta_dec,
      n          = nrow(dec_mean_rows),
      value_char = .f(mean_delta_dec, 5),
      notes      = "mean(delta) from preprocessed_decline filtered to source_tag='full', model_type='expanded', cf_scenario=CF_PRIMARY"
    )
  }
}

all_groups$G06 <- bind_rows(g06)

# ==============================================================================
# G07 — Cognitive Decline LIT Results (lit, min_obs)
# ==============================================================================
say("\n========== G07: Cognitive Decline LIT Results ==========")

g07 <- list()

if (!is.null(spec_by_cf)) {
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "decline", "lit", mt, CF_PRIMARY)
    if (!nrow(s)) { say("[G07] No rows: decline/lit/", mt, "/", CF_PRIMARY); next }
    dr <- .delta_rows(s, "G07", "Decline LIT Results", "decline", "lit", mt, CF_PRIMARY, sig_digits = 5)
    g07[[paste0(mt, "_dmin")]] <- dr$delta_min
    g07[[paste0(mt, "_dmax")]] <- dr$delta_max
  }
}

all_groups$G07 <- bind_rows(g07)

# ==============================================================================
# G08 — Decline IPW Sensitivity
# ==============================================================================
say("\n========== G08: Decline IPW Sensitivity ==========")

g08 <- list()

if (!is.null(ipw_dec)) {
  ipw_f <- ipw_dec %>%
    filter(tolower(model_type)  == "expanded",
           tolower(cf_scenario) == CF_PRIMARY,
           tolower(source_tag)  == "full",
           is.finite(delta_ipw), is.finite(delta_unweighted))
  
  n_defs  <- nrow(ipw_f)
  r_delta <- if (n_defs > 1L)
    cor(ipw_f$delta_ipw, ipw_f$delta_unweighted, use = "complete.obs")
  else NA_real_
  
  g08$n_defs <- .row("G08", "Decline IPW", "ipw_dec_n_defs",
                     "N score definitions in IPW decline subset (expanded, min_obs, full)",
                     analysis="decline", model_type="expanded", cf_scenario=CF_PRIMARY, source_tag="full",
                     n = n_defs, value_char = format(n_defs, big.mark = ","))
  g08$r_delta <- .row("G08", "Decline IPW", "ipw_dec_r_delta",
                      "Pearson r: IPW vs unweighted delta (decline, expanded, min_obs, full)",
                      analysis="decline", model_type="expanded", cf_scenario=CF_PRIMARY, source_tag="full",
                      estimate = r_delta, n = n_defs, value_char = .f(r_delta, 3),
                      notes = "cor(delta_ipw, delta_unweighted, use='complete.obs')")
  say("[G08] Decline IPW: n=", n_defs, " | r=", round(r_delta, 4))
} else {
  say("[G08] Skipping: ipw_preprocessed_decline unavailable")
}

all_groups$G08 <- bind_rows(g08)

# ==============================================================================
# G09 — Specification Curve: Level (all item-family and decision terms)
# ==============================================================================
say("\n========== G09: Specification Curve - Level ==========")

g09_list <- list()

for (slot in 1:4) {
  s <- .slot("level", slot)
  if (is.null(s) || !nrow(s)) next
  
  pred_family <- unique(tolower(as.character(s$predictor_family)))[1]
  keep_terms  <- if (pred_family == "items") ITEM_AGG_COLS else DECISION_TERMS
  
  sub <- s %>%
    filter(term %in% keep_terms) %>%
    select(term, estimate, se, CI_lower, CI_upper, p_value,
           predictor_family, outcome_type, model_class, fit_method,
           n_obs, n_event, n_non_event) %>%
    mutate(
      group        = "G09",
      group_label  = "Specification Curve Level",
      analysis     = "level",
      model_type   = "expanded",
      cf_scenario  = CF_PRIMARY,
      source_tag   = "full",
      slot_id      = slot,
      # Exponentiated OR for logistic slots (slots 2 and 4)
      estimate_or  = ifelse(tolower(model_class) == "logistic", exp(estimate), NA_real_),
      ci_lower_or  = ifelse(tolower(model_class) == "logistic", exp(CI_lower),  NA_real_),
      ci_upper_or  = ifelse(tolower(model_class) == "logistic", exp(CI_upper),  NA_real_)
    )
  
  g09_list[[paste0("slot_", slot)]] <- sub
  say("[G09] Slot ", slot, " (", pred_family, " × ",
      unique(s$outcome_type)[1], "): ", nrow(sub), " terms extracted")
}

all_groups$G09 <- bind_rows(g09_list)

# ==============================================================================
# G10 — Specification Curve: Decline (all item-family and decision terms)
# ==============================================================================
say("\n========== G10: Specification Curve - Decline ==========")

g10_list <- list()

for (slot in 1:4) {
  s <- .slot("decline", slot)
  if (is.null(s) || !nrow(s)) next
  
  pred_family <- unique(tolower(as.character(s$predictor_family)))[1]
  keep_terms  <- if (pred_family == "items") ITEM_AGG_COLS else DECISION_TERMS
  
  sub <- s %>%
    filter(term %in% keep_terms) %>%
    select(term, estimate, se, CI_lower, CI_upper, p_value,
           predictor_family, outcome_type, model_class, fit_method,
           n_obs, n_event, n_non_event) %>%
    mutate(
      group        = "G10",
      group_label  = "Specification Curve Decline",
      analysis     = "decline",
      model_type   = "expanded",
      cf_scenario  = CF_PRIMARY,
      source_tag   = "full",
      slot_id      = slot,
      estimate_or  = ifelse(tolower(model_class) == "logistic", exp(estimate), NA_real_),
      ci_lower_or  = ifelse(tolower(model_class) == "logistic", exp(CI_lower),  NA_real_),
      ci_upper_or  = ifelse(tolower(model_class) == "logistic", exp(CI_upper),  NA_real_)
    )
  
  g10_list[[paste0("slot_", slot)]] <- sub
  say("[G10] Slot ", slot, " (", pred_family, " × ",
      unique(s$outcome_type)[1], "): ", nrow(sub), " terms extracted")
}

all_groups$G10 <- bind_rows(g10_list)

# ==============================================================================
# G11 — Discussion Calibration
# ==============================================================================
say("\n========== G11: Discussion Calibration ==========")

g11 <- list()

# 11a: Full multiverse years range using fixed 0.05 SD/yr denominator
#      (spec_by_cf$years_* = delta / 0.05; level only)
#      — covers Discussion text: "-2.5 to 20 years, median 1 year"
if (!is.null(spec_by_cf)) {
  for (mt in c("basic", "expanded")) {
    s <- .spec(spec_by_cf, "level", "full", mt, CF_PRIMARY)
    if (!nrow(s)) next
    for (stat in c("min", "max", "median")) {
      col_nm <- paste0("years_", stat)
      if (!col_nm %in% names(s)) next
      val <- s[[col_nm]]
      g11[[paste0("years_005_", mt, "_", stat)]] <- .row(
        "G11", "Discussion Calibration",
        paste0("lvl_full_", mt, "_years_005_", stat),
        paste0("Level full ", mt, ": years (0.05 denom) ", stat),
        analysis="level", source_tag="full", model_type=mt, cf_scenario=CF_PRIMARY,
        estimate   = val,
        value_char = .f(val, 1),
        notes      = paste0("delta_", stat, " / 0.05 SD-per-year"))
    }
  }
}

# 11b: Years range using age-beta denominator
#      (calib CSV: years_age_min/max; Discussion: "~0.5 to 1.5 years" for LIT)
#      Also extract full multiverse range with age-beta (already in G03; kept here for Discussion context)
if (!is.null(calib)) {
  
  for (src in c("full", "lit")) {
    calib_s <- calib %>%
      filter(tolower(analysis) == "level",
             tolower(source_tag) == src,
             tolower(cf_scenario) == CF_PRIMARY)
    if (!nrow(calib_s)) next
    
    yrs_min <- min(calib_s$years_age_min, na.rm = TRUE)
    yrs_max <- max(calib_s$years_age_max, na.rm = TRUE)
    
    g11[[paste0("years_age_", src, "_min")]] <- .row(
      "G11", "Discussion Calibration",
      paste0("lvl_", src, "_years_age_min"),
      paste0("Level ", src, ": years min (age-beta denom)"),
      analysis="level", source_tag=src, model_type="expanded", cf_scenario=CF_PRIMARY,
      estimate   = yrs_min,
      value_char = .f(yrs_min, 1),
      notes      = paste0("min(years_age_min) across calibration_scores: ",
                          paste(calib_s$calibration_score, collapse = ", ")))
    g11[[paste0("years_age_", src, "_max")]] <- .row(
      "G11", "Discussion Calibration",
      paste0("lvl_", src, "_years_age_max"),
      paste0("Level ", src, ": years max (age-beta denom)"),
      analysis="level", source_tag=src, model_type="expanded", cf_scenario=CF_PRIMARY,
      estimate   = yrs_max,
      value_char = .f(yrs_max, 1),
      notes      = paste0("max(years_age_max) across calibration_scores: ",
                          paste(calib_s$calibration_score, collapse = ", ")))
  }
  
  # 11c: Decline % reduction using time-beta denominator
  #      (Discussion: "10% to 67% per year")
  calib_dec <- calib %>%
    filter(tolower(analysis) == "decline",
           tolower(source_tag) == "full",
           tolower(cf_scenario) == CF_PRIMARY)
  if (nrow(calib_dec)) {
    pct_min <- min(calib_dec$pct_time_min, na.rm = TRUE)
    pct_max <- max(calib_dec$pct_time_max, na.rm = TRUE)
    
    g11$dec_pct_time_min <- .row("G11", "Discussion Calibration", "dec_full_pct_time_min",
                                 "Decline full: min % reduction in decline rate (time-beta denom)",
                                 analysis="decline", source_tag="full", model_type="expanded", cf_scenario=CF_PRIMARY,
                                 estimate   = pct_min,
                                 value_char = .f_pct(pct_min, 1),
                                 notes      = paste0("min(pct_time_min) = 100 * delta_min / |beta_time_decline|; ",
                                                     "calibration_scores: ", paste(calib_dec$calibration_score, collapse=", ")))
    g11$dec_pct_time_max <- .row("G11", "Discussion Calibration", "dec_full_pct_time_max",
                                 "Decline full: max % reduction in decline rate (time-beta denom)",
                                 analysis="decline", source_tag="full", model_type="expanded", cf_scenario=CF_PRIMARY,
                                 estimate   = pct_max,
                                 value_char = .f_pct(pct_max, 1),
                                 notes      = "max(pct_time_max) = 100 * delta_max / |beta_time_decline|")
    
    # 11d: 60-yr-old derived years
    #      "20 yrs of aging would take X yrs" = 20 / (1 - pct/100)
    #      (Discussion: "18 to 60 years")
    years_ref       <- 20
    years_at_pctmin <- years_ref / (1 - pct_min / 100)
    years_at_pctmax <- years_ref / (1 - pct_max / 100)
    
    g11$disc_60yo_low <- .row("G11", "Discussion Calibration", "disc_60yo_years_at_pct_min",
                              "60-yr-old: 20 yrs of aging takes X yrs at min pct reduction (lower bound)",
                              analysis="decline", source_tag="full", model_type="expanded", cf_scenario=CF_PRIMARY,
                              estimate   = years_at_pctmin,
                              value_char = .f(years_at_pctmin, 1),
                              notes      = paste0("20 / (1 - pct_time_min/100) = 20 / (1 - ",
                                                  .f(pct_min, 2), "/100)"))
    g11$disc_60yo_high <- .row("G11", "Discussion Calibration", "disc_60yo_years_at_pct_max",
                               "60-yr-old: 20 yrs of aging takes X yrs at max pct reduction (upper bound)",
                               analysis="decline", source_tag="full", model_type="expanded", cf_scenario=CF_PRIMARY,
                               estimate   = years_at_pctmax,
                               value_char = .f(years_at_pctmax, 1),
                               notes      = paste0("20 / (1 - pct_time_max/100) = 20 / (1 - ",
                                                   .f(pct_max, 2), "/100)"))
    
    say("[G11] Decline pct range: ", .f(pct_min,1), "% to ", .f(pct_max,1), "%")
    say("[G11] 60yo years: ", .f(years_at_pctmin,1), " to ", .f(years_at_pctmax,1))
  }
}

all_groups$G11 <- bind_rows(g11)

# ==============================================================================
# 5. Assemble and write outputs
# ==============================================================================
say("\n========== Writing outputs ==========")

# Master flat table (scalar groups only; G09/G10 are wider DFs written separately)
SCALAR_GROUPS <- c("G01","G02","G03","G04","G05","G06","G07","G08","G11")
master <- bind_rows(all_groups[SCALAR_GROUPS])

readr::write_csv(master, MASTER_CSV, na = "")
say("[WRITE] Master extract CSV: ", basename(MASTER_CSV), " (", nrow(master), " rows)")

saveRDS(all_groups, MASTER_RDS, compress = "xz")
say("[WRITE] Master extract RDS: ", basename(MASTER_RDS))

# Per-group CSVs
for (gid in names(all_groups)) {
  g <- all_groups[[gid]]
  if (is.null(g) || !is.data.frame(g) || !nrow(g)) {
    say("[SKIP] ", gid, ": empty")
    next
  }
  out_f <- file.path(TABLES_DIR, paste0("manuscript_", gid, ".csv"))
  readr::write_csv(g, out_f, na = "")
  say("[WRITE] ", gid, ": ", basename(out_f), " (", nrow(g), " rows)")
}

# Table 1 raw pass-through (for manual annotation of specific cells)
if (!is.null(table1)) {
  tbl1_out <- file.path(TABLES_DIR, "manuscript_G01_table1_raw.csv")
  readr::write_csv(table1, tbl1_out, na = "")
  say("[WRITE] Table 1 raw: ", basename(tbl1_out), " (", nrow(table1), " rows)")
}

# Summary of spec curve row counts
for (gid in c("G09", "G10")) {
  if (!is.null(all_groups[[gid]]) && nrow(all_groups[[gid]])) {
    say("[INFO] ", gid, " spec curve terms extracted: ", nrow(all_groups[[gid]]))
  }
}

# ------------------------------------------------------------------------------
# 6. Single workbook (.xlsx) with one sheet per group, in place of the many
#    per-group CSVs. The master flat table, per-group CSVs, and .rds are still
#    written above for backward compatibility with any existing downstream
#    scripts; set KEEP_PER_GROUP_CSV <- FALSE below to stop writing those once
#    everything has moved over to reading the workbook instead.
# ------------------------------------------------------------------------------
KEEP_PER_GROUP_CSV <- TRUE

.xlsx_safe_sheet_name <- function(x) {
  x <- gsub("[:\\\\/?*\\[\\]]", "_", x)   # Excel-forbidden characters
  substr(x, 1, 31)                        # Excel's 31-char sheet-name limit
}

if (requireNamespace("openxlsx", quietly = TRUE)) {
  MASTER_XLSX <- file.path(TABLES_DIR, "manuscript_extract.xlsx")
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold")
  
  add_sheet <- function(df, name) {
    nm <- .xlsx_safe_sheet_name(name)
    existing <- openxlsx::sheets(wb)
    if (nm %in% existing) nm <- .xlsx_safe_sheet_name(paste0(nm, "_2"))
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, df, headerStyle = hs)
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
    invisible(nm)
  }
  
  add_sheet(master, "Master")
  for (gid in names(all_groups)) {
    g <- all_groups[[gid]]
    if (is.null(g) || !is.data.frame(g) || !nrow(g)) next
    add_sheet(g, gid)
  }
  if (!is.null(table1)) add_sheet(table1, "G01_Table1_Raw")
  
  openxlsx::saveWorkbook(wb, MASTER_XLSX, overwrite = TRUE)
  say("[WRITE] Workbook: ", basename(MASTER_XLSX), " (", length(openxlsx::sheets(wb)), " sheets)")
} else {
  say("[WARN] Package 'openxlsx' not installed -- skipping .xlsx workbook. ",
      "Install with install.packages('openxlsx') to enable it; CSV/rds outputs above are unaffected.")
}

if (!KEEP_PER_GROUP_CSV) {
  say("[INFO] KEEP_PER_GROUP_CSV=FALSE -- per-group CSVs above are legacy; ",
      "the .xlsx workbook is now the primary human-facing output.")
}

say("\n[DONE] 04-extract_manuscript_results.R complete.")
