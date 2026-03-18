#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 04C-extract_and_tables.R
## DATE    : 15-FEB-2026
## AUTHORS : Dylan Tran, Ruijia Chen, Andrew Philips
##
## ROLE
##   - Generate Stage 04 tables and extracted summaries used for manuscript text:
##       (1) Table 1 baseline characteristics for smallest vs largest analytic samples
##           (Level-only, Decline-only, Combined)
##       (2) Specification-level delta summaries (min/max/median/IQR) by:
##           - analysis (Level vs Decline)
##           - source (FULL vs LIT)
##           - model type (Basic vs Expanded)
##           - counterfactual scenario (min_obs vs min_max), plus pooled-CF summaries
##       (3) Calibration-based interpretability summaries using literature exposures:
##           - Refit EXPANDED LMMs for two LIT scores (pengroth_sum, crowe_top_quintile)
##           - Convert multiverse delta ranges to "years-equivalent" (Level) and
##             "% reduction in annual cognitive aging" (Decline) under multiple
##             denominator choices (empirical age/time betas and 0.05 SD/year)
##
## PIPELINE / CONFIG (CENTRALIZED)
##   - config/paths.yml (inputs + stage outputs)
##   - PATHS_YML env var optionally overrides default config path
##   - CF_SCENARIO env var toggles min_obs vs min_max (default: min_obs)
##   - MODEL_TYPE env var toggles basic vs expanded for Table 1 selection
##     (default: expanded)
##
## INPUTS (configured via paths.yml)
##   - Stage 01:
##       - output/01_data_prep/hrs_cleaned.rds
##   - Stage 04:
##       - output/04_results/processed/preprocessed_level.rds
##       - output/04_results/processed/preprocessed_decline.rds
##   - Stage 02:
##       - output/02_score_generation/multiverse_scores/stats_chunks/   [derived chunks]
##       - output/02_score_generation/multiverse_scores/chunks/         [raw score chunks]
##       - output/02_score_generation/literature_scores_baseline.rds    [LIT exposures]
##
## OUTPUTS (written to Stage 04 tables_dir)
##   - Table 1 (scenario-specific):
##       - table1_level_only_<minobs|minmax>.csv
##       - table1_decline_only_<minobs|minmax>.csv
##       - table1_combined_<minobs|minmax>.csv
##       - ids_<mode>_small.rds
##       - ids_<mode>_large.rds
##       - table1_metadata_<minobs|minmax>.csv
##       - table_one.csv  (alias to combined table for pipeline consistency)
##   - Spec summaries:
##       - 04E_spec_summary_by_cf.rds
##       - 04E_spec_summary_by_cf.csv
##       - 04E_text_ready_by_cf.csv
##       - 04E_spec_summary_pooled_cf.rds
##       - 04E_spec_summary_pooled_cf.csv
##       - 04E_text_ready_pooled_cf.csv
##   - Calibration ranges (always ON):
##       - lit_expanded_cf_ranges_with_betas.csv
##
## NOTES
##   - Single-node script (no array / no parallelism required).
##   - Delta/CI text fields use significant digits (NOT fixed decimals) to avoid
##     rounding small but non-zero estimates to "0.00".
##   - Calibration is always executed (lightweight relative to full multiverse).
##
#################################################################################

options(scipen = 999, digits = 6)

suppressPackageStartupMessages({
  library(yaml)
  library(fs)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(readr)
  library(purrr)
  library(tableone)
  library(lme4)
})

# ------------------------------------------------------------------------------
# 0. Logging helper
# ------------------------------------------------------------------------------
say <- function(...) cat(sprintf("[%s] %s\n",
                                 format(Sys.time(), "%H:%M:%S"),
                                 paste0(..., collapse = "")))

# ------------------------------------------------------------------------------
# 1. Load config/paths.yml + build absolute paths
# ------------------------------------------------------------------------------
PATHS_YML <- Sys.getenv("PATHS_YML", "config/paths.yml")
if (!file.exists(PATHS_YML)) stop("Missing paths.yml: ", PATHS_YML)

paths <- yaml::read_yaml(PATHS_YML)

code_root <- paths$code_root
out_root  <- paths$out_root
if (is.null(out_root) || !nzchar(out_root)) stop("paths.yml missing out_root")

abs_out <- function(rel) file.path(out_root, rel)

# Core inputs (new pipeline)
HRS_CLEAN_PATH <- abs_out(paths$outputs$stage_01$hrs_cleaned)

PRE_LVL_PATH   <- abs_out(paths$outputs$stage_04$preprocessed_level)
PRE_DEC_PATH   <- abs_out(paths$outputs$stage_04$preprocessed_decline)

STATS_DIR      <- abs_out(paths$outputs$stage_02$scores_full_stats_chunks)
RAW_DIR        <- abs_out(paths$outputs$stage_02$scores_full_chunks)

# Tables dir (Stage 04)
TABLES_DIR     <- abs_out(paths$outputs$stage_04$tables_dir)
PROCESSED_DIR  <- abs_out(paths$outputs$stage_04$processed_dir)

dir_create(TABLES_DIR, recurse = TRUE)
dir_create(PROCESSED_DIR, recurse = TRUE)

# Manifest cache (small, very helpful)
MANIFEST_PATH  <- file.path(PROCESSED_DIR, "score_to_raw_manifest.rds")

# LIT baseline exposures for calibration
LIT_BASELINE_FILE <- abs_out(paths$outputs$stage_02$scores_literature)

# ------------------------------------------------------------------------------
# 2. Analysis filters (defaults preserved from old scripts)
# ------------------------------------------------------------------------------
CF_SCENARIO_RAW <- Sys.getenv("CF_SCENARIO", "min_obs")

CF_SCENARIO_TARGET <- dplyr::case_match(
  tolower(CF_SCENARIO_RAW),
  "min_obs"  ~ "min_obs",
  "minobs"   ~ "min_obs",
  "min_max"  ~ "min_max",
  "minmax"   ~ "min_max",
  .default   = "min_obs"
)

MODEL_TYPE_TARGET  <- Sys.getenv("MODEL_TYPE", "expanded")
SOURCE_TAG_TARGET  <- "full"

MODES <- c("level_only", "decline_only", "combined")

scenario_suffix <- if (CF_SCENARIO_TARGET == "min_obs") "minobs" else "minmax"

say("[CONFIG] PATHS_YML          = ", PATHS_YML)
say("[CONFIG] out_root           = ", out_root)
say("[CONFIG] CF_SCENARIO_RAW    = ", CF_SCENARIO_RAW)
say("[CONFIG] CF_SCENARIO_TARGET = ", CF_SCENARIO_TARGET)
say("[CONFIG] MODEL_TYPE_TARGET  = ", MODEL_TYPE_TARGET)
say("[CONFIG] SOURCE_TAG_TARGET  = ", SOURCE_TAG_TARGET)
say("[CONFIG] MODES              = ", paste(MODES, collapse = ", "))
say("[CONFIG] STATS_DIR          = ", STATS_DIR)
say("[CONFIG] RAW_DIR            = ", RAW_DIR)
say("[CONFIG] TABLES_DIR         = ", TABLES_DIR)
say("[CONFIG] PROCESSED_DIR      = ", PROCESSED_DIR)

# ------------------------------------------------------------------------------
# 3. Table 1 defaults (unchanged)
# ------------------------------------------------------------------------------
TABLE1_CONT <- c("base_age", "base_bmi", "base_conde",
                 "base_adl", "base_depress", "cog_z")
TABLE1_CAT  <- c("gender", "race", "educat")

# ------------------------------------------------------------------------------
# 4. Manifest helpers: score_name + cutoff -> raw chunk path
# ------------------------------------------------------------------------------

# stats file name pattern (robust):
#   monthly_full_chunk_0001_stats.rds
#   weekly_full_chunk_0001_stats.rds
.stats_pattern <- "^(monthly|weekly)_full_chunk_(\\d{4})_stats\\.rds(\\.xz)?$"

.raw_candidates_for <- function(raw_dir, cutoff, chunk_id_int) {
  # Try both .rds and .rds.xz
  base1 <- sprintf("%s_full_chunk_%04d_raw.rds", cutoff, chunk_id_int)
  base2 <- sprintf("%s_full_chunk_%04d_raw.rds.xz", cutoff, chunk_id_int)
  c(file.path(raw_dir, base1), file.path(raw_dir, base2))
}

build_score_to_chunk_manifest <- function(stats_dir, raw_dir, manifest_path = NULL) {
  say("[MANIFEST] Building score-to-raw manifest from stats chunks...")
  
  if (!dir_exists(stats_dir)) stop("[MANIFEST] Stats dir not found: ", stats_dir)
  if (!dir_exists(raw_dir))  stop("[MANIFEST] Raw chunks dir not found: ", raw_dir)
  
  stats_files <- dir(stats_dir, full.names = TRUE)
  stats_files <- stats_files[grepl(.stats_pattern, basename(stats_files))]
  if (!length(stats_files)) stop("[MANIFEST] No stats files found under: ", stats_dir)
  
  pieces <- lapply(stats_files, function(f) {
    fname <- basename(f)
    m <- regexec(.stats_pattern, fname)
    parts <- regmatches(fname, m)[[1]]
    if (length(parts) < 3L) stop("[MANIFEST] Could not parse: ", fname)
    
    cutoff   <- parts[2]
    chunk_id <- as.integer(parts[3])
    
    dt <- readRDS(f)
    if (!is.data.table(dt)) dt <- as.data.table(dt)
    
    # NEW — tolerate score_base_id (written by 02C) or score_name (legacy):
    id_col <- intersect(c("score_base_id", "score_name"), names(dt))[1]
    if (is.na(id_col)) stop("[MANIFEST] Neither score_base_id nor score_name found in: ", fname)
    sc <- unique(dt[[id_col]])
    
    raw_paths <- .raw_candidates_for(raw_dir, cutoff, chunk_id)
    
    data.table(
      score_name = sc,
      cutoff     = cutoff,
      chunk_id   = chunk_id,
      raw_path_1 = raw_paths[1],
      raw_path_2 = raw_paths[2]
    )
  })
  
  manifest <- rbindlist(pieces, use.names = TRUE, fill = TRUE)
  setDT(manifest)
  setkey(manifest, cutoff, score_name, chunk_id)
  
  say("[MANIFEST] Rows: ", nrow(manifest))
  
  if (!is.null(manifest_path)) {
    saveRDS(manifest, manifest_path, compress = "xz")
    say("[MANIFEST] Saved: ", manifest_path)
  }
  
  manifest
}

load_score_to_chunk_manifest <- function(stats_dir, raw_dir, manifest_path) {
  if (!is.null(manifest_path) && file.exists(manifest_path)) {
    say("[MANIFEST] Loading cached manifest: ", manifest_path)
    mf <- readRDS(manifest_path)
    if (!is.data.table(mf)) mf <- as.data.table(mf)
    setkey(mf, cutoff, score_name, chunk_id)
    return(mf)
  }
  build_score_to_chunk_manifest(stats_dir, raw_dir, manifest_path)
}

has_score_in_file <- function(path, score_name) {
  if (!file.exists(path)) return(FALSE)
  obj <- try(readRDS(path), silent = TRUE)
  if (inherits(obj, "try-error")) return(FALSE)
  nm <- names(obj)
  !is.null(nm) && score_name %in% nm
}

find_raw_path_for_score <- function(manifest, score_name_arg, cutoff_arg, raw_dir) {
  hits <- manifest[cutoff == cutoff_arg & score_name == score_name_arg]
  if (nrow(hits)) {
    # Try raw_path_1 then raw_path_2 for each hit
    for (i in seq_len(nrow(hits))) {
      cand <- c(hits$raw_path_1[i], hits$raw_path_2[i])
      for (rp in cand) {
        if (has_score_in_file(rp, score_name_arg)) {
          say("[LOOKUP] Manifest hit: ", score_name_arg, " | ", cutoff_arg,
              " | ", basename(rp))
          return(rp)
        }
      }
    }
    say("[LOOKUP] Manifest entries found but column missing; fallback scan.")
  } else {
    say("[LOOKUP] No manifest entry; fallback scan.")
  }
  
  # Fallback scan: only raw chunks for that cutoff
  pat <- sprintf("^%s_full_chunk_\\d+_raw\\.rds(\\.xz)?$", cutoff_arg)
  raw_files <- dir(raw_dir, pattern = pat, full.names = TRUE)
  if (!length(raw_files)) stop("[LOOKUP] No raw chunks for cutoff=", cutoff_arg, " under: ", raw_dir)
  
  for (rp in raw_files) {
    if (has_score_in_file(rp, score_name_arg)) {
      say("[LOOKUP] Fallback hit: ", score_name_arg, " in ", basename(rp))
      return(rp)
    }
  }
  
  stop("[LOOKUP] score_name='", score_name_arg, "' cutoff='", cutoff_arg,
       "' not found in any raw chunk under: ", raw_dir)
}

# ------------------------------------------------------------------------------
# 5. Table 1 helpers
# ------------------------------------------------------------------------------

get_analytic_ids_for_row <- function(row_dt, hrs_clean, manifest, raw_dir) {
  score_name <- row_dt$score_name[[1]]
  cutoff     <- row_dt$cutoff[[1]]
  source_tag <- row_dt$source_tag[[1]]
  
  if (!identical(source_tag, SOURCE_TAG_TARGET)) {
    stop("[IDS] Non-full source_tag encountered: ", source_tag)
  }
  
  raw_path <- find_raw_path_for_score(
    manifest = manifest,
    score_name_arg = score_name,
    cutoff_arg = cutoff,
    raw_dir = raw_dir
  )
  
  say("[IDS] Read raw chunk: ", basename(raw_path))
  score_chunk <- readRDS(raw_path)
  if (!is.data.table(score_chunk)) score_chunk <- as.data.table(score_chunk)
  
  if (!"hhidpn" %in% names(score_chunk)) stop("[IDS] hhidpn missing in: ", raw_path)
  if (!score_name %in% names(score_chunk)) stop("[IDS] score column missing: ", score_name)
  
  # Extract just IDs + this score (efficient)
  score_dt <- unique(score_chunk[, .(hhidpn, score_raw = get(score_name))])
  score_dt[, hhidpn := as.character(hhidpn)]
  
  hrs_ids <- hrs_clean %>%
    mutate(hhidpn = as.character(hhidpn)) %>%
    distinct(hhidpn)
  
  analytic_ids <- score_dt %>%
    filter(!is.na(score_raw)) %>%
    semi_join(hrs_ids, by = "hhidpn") %>%
    pull(hhidpn) %>%
    unique()
  
  say("[IDS] Reconstructed N_ids = ", length(analytic_ids),
      " | score=", score_name, " | cutoff=", cutoff)
  
  analytic_ids
}

make_baseline_df <- function(hrs_clean, ids) {
  if (!length(ids)) return(hrs_clean[0, , drop = FALSE])
  
  dat <- hrs_clean %>%
    mutate(hhidpn = as.character(hhidpn)) %>%
    filter(hhidpn %in% ids) %>%
    arrange(hhidpn, year)
  
  dat %>%
    group_by(hhidpn) %>%
    slice(1L) %>%
    ungroup()
}

build_table1_for_ids <- function(hrs_clean, ids, cont_vars, cat_vars) {
  dat_base <- make_baseline_df(hrs_clean, ids)
  if (!nrow(dat_base)) {
    warning("[TABLE1] No baseline rows for given ID set.")
    return(NULL)
  }
  
  vars_present_cont <- intersect(cont_vars, names(dat_base))
  vars_present_cat  <- intersect(cat_vars,  names(dat_base))
  vars_all          <- union(vars_present_cont, vars_present_cat)
  if (!length(vars_all)) stop("[TABLE1] None of the requested variables exist in data.")
  
  say("[TABLE1] Continuous:  ", paste(vars_present_cont, collapse = ", "))
  say("[TABLE1] Categorical: ", paste(vars_present_cat, collapse = ", "))
  
  tab <- CreateTableOne(
    vars       = vars_all,
    factorVars = vars_present_cat,
    data       = as.data.frame(dat_base)
  )
  
  as.data.frame(print(tab, printToggle = FALSE, noSpaces = TRUE))
}

combine_table1_small_large <- function(tab_small, tab_large,
                                       label_small = "Smallest sample",
                                       label_large = "Largest sample") {
  if (is.null(tab_small) || is.null(tab_large)) return(NULL)
  if (!identical(rownames(tab_small), rownames(tab_large))) {
    stop("[TABLE1] Row names differ between small and large tables.")
  }
  out <- cbind(tab_small, tab_large)
  colnames(out) <- c(label_small, label_large)
  tibble::rownames_to_column(as.data.frame(out), var = "Variable")
}

find_minmax_rows <- function(dt, mode_label) {
  dt <- dt %>%
    filter(is.finite(n_ids_sample)) %>%
    arrange(n_ids_sample, score_name)
  
  if (!nrow(dt)) {
    say("[MINMAX] No finite n_ids_sample for mode=", mode_label)
    return(NULL)
  }
  
  small <- dt %>% arrange(n_ids_sample, score_name) %>% slice(1L)
  large <- dt %>% arrange(desc(n_ids_sample), score_name) %>% slice(1L)
  
  say("[MINMAX][", mode_label, "] Smallest n_ids_sample=",
      small$n_ids_sample[[1]], " | score_name=", small$score_name[[1]],
      " | cutoff=", small$cutoff[[1]])
  
  say("[MINMAX][", mode_label, "] Largest  n_ids_sample=",
      large$n_ids_sample[[1]], " | score_name=", large$score_name[[1]],
      " | cutoff=", large$cutoff[[1]])
  
  list(small = small, large = large)
}

# ------------------------------------------------------------------------------
# 6. 03F-style spec summary helpers (safe formatting)
# ------------------------------------------------------------------------------
SD_PER_YEAR_AGING <- 0.05
Z_95 <- 1.96

fmt_sig <- function(x, sig = 6) {
  ifelse(
    is.finite(x),
    format(signif(x, sig), scientific = FALSE, trim = TRUE),
    NA_character_
  )
}

fmt_sig_pct <- function(x, digits = 1) {
  ifelse(is.finite(x), formatC(x, format = "f", digits = digits), NA_character_)
}

fmt_int <- function(x) {
  ifelse(is.finite(x), as.character(as.integer(round(x))), NA_character_)
}

fmt_range_ci_safe <- function(a, lo_a, hi_a, b, lo_b, hi_b, sig = 6) {
  paste0(
    fmt_sig(a, sig), " (95% CI: ", fmt_sig(lo_a, sig), " to ", fmt_sig(hi_a, sig), ")",
    " to ",
    fmt_sig(b, sig), " (95% CI: ", fmt_sig(lo_b, sig), " to ", fmt_sig(hi_b, sig), ")"
  )
}

fmt_sig_breakdown <- function(p_pos, p_null, p_neg, digits = 1) {
  pct <- function(p) ifelse(is.finite(p), formatC(100 * p, format = "f", digits = digits), NA_character_)
  paste0("Pos sig: ", pct(p_pos), "% | Null: ", pct(p_null), "% | Neg sig: ", pct(p_neg), "%")
}

.compute_ci_cols <- function(df) {
  df %>% mutate(ci_lo = delta - Z_95 * se, ci_hi = delta + Z_95 * se)
}

.safe_quantile <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(stats::quantile(x, probs = p, na.rm = TRUE, names = FALSE, type = 7))
}

.summarize_spec <- function(df, analysis_label, source_tag_in, model_type_in, cf_scenario_in = NULL) {
  d <- df %>%
    filter(
      analysis == analysis_label,
      source_tag == source_tag_in,
      model_type == model_type_in,
      is.finite(delta), is.finite(se)
    )
  
  if (!is.null(cf_scenario_in)) d <- d %>% filter(cf_scenario == cf_scenario_in)
  
  d <- d %>% .compute_ci_cols()
  cf_out <- if (is.null(cf_scenario_in)) "pooled_cf" else cf_scenario_in
  
  if (!nrow(d)) {
    return(tibble(
      analysis = analysis_label,
      source_tag = source_tag_in,
      model_type = model_type_in,
      cf_scenario = cf_out,
      n = 0L,
      delta_min = NA_real_, delta_max = NA_real_,
      ci_lo_at_delta_min = NA_real_, ci_hi_at_delta_min = NA_real_,
      ci_lo_at_delta_max = NA_real_, ci_hi_at_delta_max = NA_real_,
      score_name_at_min = NA_character_, score_name_at_max = NA_character_,
      delta_median = NA_real_, delta_q25 = NA_real_, delta_q75 = NA_real_,
      n_pos_sig = NA_integer_, n_null = NA_integer_, n_neg_sig = NA_integer_,
      prop_pos_sig = NA_real_, prop_null = NA_real_, prop_neg_sig = NA_real_,
      prop_sum_sig = NA_real_,
      years_min = NA_real_, years_max = NA_real_, years_median = NA_real_,
      years_q25 = NA_real_, years_q75 = NA_real_,
      pct_min = NA_real_, pct_max = NA_real_, pct_median = NA_real_,
      pct_q25 = NA_real_, pct_q75 = NA_real_
    ))
  }
  
  i_min <- which.min(d$delta)[1]
  i_max <- which.max(d$delta)[1]
  
  pos_sig <- d$ci_lo > 0
  neg_sig <- d$ci_hi < 0
  null_ci <- !(pos_sig | neg_sig)
  
  n_total <- nrow(d)
  n_pos   <- sum(pos_sig, na.rm = TRUE)
  n_neg   <- sum(neg_sig, na.rm = TRUE)
  n_null  <- sum(null_ci, na.rm = TRUE)
  
  tibble(
    analysis = analysis_label,
    source_tag = source_tag_in,
    model_type = model_type_in,
    cf_scenario = cf_out,
    n = n_total,
    
    delta_min = d$delta[i_min],
    delta_max = d$delta[i_max],
    ci_lo_at_delta_min = d$ci_lo[i_min],
    ci_hi_at_delta_min = d$ci_hi[i_min],
    ci_lo_at_delta_max = d$ci_lo[i_max],
    ci_hi_at_delta_max = d$ci_hi[i_max],
    score_name_at_min = as.character(d$score_name[i_min]),
    score_name_at_max = as.character(d$score_name[i_max]),
    
    delta_median = .safe_quantile(d$delta, 0.50),
    delta_q25    = .safe_quantile(d$delta, 0.25),
    delta_q75    = .safe_quantile(d$delta, 0.75),
    
    n_pos_sig = as.integer(n_pos),
    n_null    = as.integer(n_null),
    n_neg_sig = as.integer(n_neg),
    prop_pos_sig = n_pos / n_total,
    prop_null    = n_null / n_total,
    prop_neg_sig = n_neg / n_total,
    prop_sum_sig = (n_pos + n_null + n_neg) / n_total,
    
    years_min = NA_real_, years_max = NA_real_, years_median = NA_real_,
    years_q25 = NA_real_, years_q75 = NA_real_,
    
    pct_min = NA_real_, pct_max = NA_real_, pct_median = NA_real_,
    pct_q25 = NA_real_, pct_q75 = NA_real_
  )
}

.add_calibration_fields_simple <- function(spec_tbl) {
  out <- spec_tbl
  
  is_level <- out$analysis == "level"
  out$years_min[is_level]    <- out$delta_min[is_level] / SD_PER_YEAR_AGING
  out$years_max[is_level]    <- out$delta_max[is_level] / SD_PER_YEAR_AGING
  out$years_median[is_level] <- out$delta_median[is_level] / SD_PER_YEAR_AGING
  out$years_q25[is_level]    <- out$delta_q25[is_level] / SD_PER_YEAR_AGING
  out$years_q75[is_level]    <- out$delta_q75[is_level] / SD_PER_YEAR_AGING
  
  is_decline <- out$analysis == "decline"
  out$pct_min[is_decline]    <- 100 * out$delta_min[is_decline] / SD_PER_YEAR_AGING
  out$pct_max[is_decline]    <- 100 * out$delta_max[is_decline] / SD_PER_YEAR_AGING
  out$pct_median[is_decline] <- 100 * out$delta_median[is_decline] / SD_PER_YEAR_AGING
  out$pct_q25[is_decline]    <- 100 * out$delta_q25[is_decline] / SD_PER_YEAR_AGING
  out$pct_q75[is_decline]    <- 100 * out$delta_q75[is_decline] / SD_PER_YEAR_AGING
  
  out
}

.make_text_ready <- function(spec_tbl) {
  spec_tbl %>%
    mutate(
      delta_range_text = fmt_range_ci_safe(
        delta_min, ci_lo_at_delta_min, ci_hi_at_delta_min,
        delta_max, ci_lo_at_delta_max, ci_hi_at_delta_max,
        sig = 6
      ),
      delta_median_iqr_text = paste0(
        fmt_sig(delta_median, 6), " (IQR: ", fmt_sig(delta_q25, 6), " to ", fmt_sig(delta_q75, 6), ")"
      ),
      sig_breakdown_text = fmt_sig_breakdown(prop_pos_sig, prop_null, prop_neg_sig, digits = 1),
      
      years_range_text = ifelse(
        analysis == "level",
        paste0(
          fmt_int(years_min), " to ", fmt_int(years_max),
          " (median ", fmt_int(years_median), "; IQR ", fmt_int(years_q25), " to ", fmt_int(years_q75), ")"
        ),
        NA_character_
      ),
      pct_range_text = ifelse(
        analysis == "decline",
        paste0(
          fmt_sig_pct(pct_min, 1), "% to ", fmt_sig_pct(pct_max, 1), "%",
          " (median ", fmt_sig_pct(pct_median, 1), "%; IQR ",
          fmt_sig_pct(pct_q25, 1), "% to ", fmt_sig_pct(pct_q75, 1), "%)"
        ),
        NA_character_
      )
    ) %>%
    select(
      analysis, source_tag, model_type, cf_scenario, n,
      delta_range_text, delta_median_iqr_text,
      years_range_text, pct_range_text,
      sig_breakdown_text,
      score_name_at_min, score_name_at_max,
      everything()
    )
}

# ------------------------------------------------------------------------------
# 7. 03G calibration helpers
# ------------------------------------------------------------------------------
safe_fixef <- function(mod, nm) {
  fe <- lme4::fixef(mod)
  if (!nm %in% names(fe)) {
    stop("Missing fixed effect '", nm, "'. Available: ", paste(names(fe), collapse = ", "))
  }
  unname(fe[[nm]])
}

get_time_score_term <- function(mod) {
  fe <- lme4::fixef(mod)
  if ("time:score" %in% names(fe)) return(unname(fe[["time:score"]]))
  if ("score:time" %in% names(fe)) return(unname(fe[["score:time"]]))
  stop("Could not find time:score term. Available: ", paste(names(fe), collapse = ", "))
}

# ------------------------------------------------------------------------------
# 8. Main driver
# ------------------------------------------------------------------------------
main <- function() {
  
  # ---- Guards ----
  if (!file.exists(HRS_CLEAN_PATH)) stop("Missing: ", HRS_CLEAN_PATH)
  if (!file.exists(PRE_LVL_PATH))   stop("Missing: ", PRE_LVL_PATH)
  if (!file.exists(PRE_DEC_PATH))   stop("Missing: ", PRE_DEC_PATH)
  if (!dir_exists(STATS_DIR))       stop("Missing dir: ", STATS_DIR)
  if (!dir_exists(RAW_DIR))         stop("Missing dir: ", RAW_DIR)
  if (!file.exists(LIT_BASELINE_FILE)) stop("Missing: ", LIT_BASELINE_FILE)
  
  # ---- Load core datasets ----
  say("[LOAD] hrs_cleaned: ", HRS_CLEAN_PATH)
  hrs_clean <- readRDS(HRS_CLEAN_PATH)
  if (!is.data.table(hrs_clean)) hrs_clean <- as.data.table(hrs_clean)
  
  say("[LOAD] preprocessed_level: ", PRE_LVL_PATH)
  pre_lvl <- readRDS(PRE_LVL_PATH)
  if (!is.data.table(pre_lvl)) pre_lvl <- as.data.table(pre_lvl)
  
  say("[LOAD] preprocessed_decline: ", PRE_DEC_PATH)
  pre_dec <- readRDS(PRE_DEC_PATH)
  if (!is.data.table(pre_dec)) pre_dec <- as.data.table(pre_dec)
  
  # ---- Filter preprocessed (Table 1 selection uses FULL + expanded + CF) ----
  flt <- function(dt, analysis_label) {
    dt %>%
      filter(
        source_tag  == SOURCE_TAG_TARGET,
        model_type  == MODEL_TYPE_TARGET,
        cf_scenario == CF_SCENARIO_TARGET
      ) %>%
      mutate(analysis = analysis_label)
  }
  
  pre_lvl_f <- flt(pre_lvl, "level")
  pre_dec_f <- flt(pre_dec, "decline")
  
  say("[FILTER] Level rows:   ", nrow(pre_lvl_f))
  say("[FILTER] Decline rows: ", nrow(pre_dec_f))
  
  # ---- Build/load manifest ----
  manifest <- load_score_to_chunk_manifest(STATS_DIR, RAW_DIR, MANIFEST_PATH)
  
  # ============================================================================
  # PART A: TABLE 1 (min/max sample) -- like old 03E
  # ============================================================================
  say("\n[PART A] Table 1 reconstruction")
  
  metadata_rows <- list()
  table1_files  <- c()
  
  for (mode in MODES) {
    say("\n[MODE] ===== ", mode, " =====")
    
    if (mode == "level_only") {
      dt_mode <- pre_lvl_f
    } else if (mode == "decline_only") {
      dt_mode <- pre_dec_f
    } else if (mode == "combined") {
      dt_mode <- bind_rows(pre_lvl_f, pre_dec_f)
    } else {
      warning("[MODE] Unknown mode: ", mode)
      next
    }
    
    if (!nrow(dt_mode)) {
      say("[MODE] No rows for mode=", mode, " after filters -- skip.")
      next
    }
    
    mm <- find_minmax_rows(dt_mode, mode_label = mode)
    if (is.null(mm)) next
    
    small_row <- mm$small
    large_row <- mm$large
    
    # IDs (at most 2 raw chunk reads per mode)
    ids_small <- get_analytic_ids_for_row(small_row, hrs_clean, manifest, RAW_DIR)
    ids_large <- get_analytic_ids_for_row(large_row, hrs_clean, manifest, RAW_DIR)
    
    ids_small_path <- file.path(TABLES_DIR, paste0("ids_", mode, "_small.rds"))
    ids_large_path <- file.path(TABLES_DIR, paste0("ids_", mode, "_large.rds"))
    saveRDS(ids_small, ids_small_path, compress = "xz")
    saveRDS(ids_large, ids_large_path, compress = "xz")
    say("[MODE] Saved IDs: ", basename(ids_small_path), " (N=", length(ids_small), "), ",
        basename(ids_large_path), " (N=", length(ids_large), ")")
    
    # Table 1
    say("[MODE] Building Table 1 (smallest)")
    tab_small <- build_table1_for_ids(hrs_clean, ids_small, TABLE1_CONT, TABLE1_CAT)
    
    say("[MODE] Building Table 1 (largest)")
    tab_large <- build_table1_for_ids(hrs_clean, ids_large, TABLE1_CONT, TABLE1_CAT)
    
    tab_combined <- combine_table1_small_large(tab_small, tab_large)
    if (is.null(tab_combined)) {
      warning("[MODE] Could not combine tables for mode=", mode)
      next
    }
    
    out_csv <- file.path(TABLES_DIR, paste0("table1_", mode, "_", scenario_suffix, ".csv"))
    write.csv(tab_combined, out_csv, row.names = FALSE)
    say("[MODE] Wrote: ", out_csv)
    
    table1_files <- c(table1_files, out_csv)
    
    meta_mode <- tibble(
      mode         = mode,
      sample_type  = c("smallest", "largest"),
      analysis     = c(small_row$analysis[[1]],  large_row$analysis[[1]]),
      score_name   = c(small_row$score_name[[1]], large_row$score_name[[1]]),
      cutoff       = c(small_row$cutoff[[1]],     large_row$cutoff[[1]]),
      source_tag   = c(small_row$source_tag[[1]], large_row$source_tag[[1]]),
      cf_scenario  = c(small_row$cf_scenario[[1]], large_row$cf_scenario[[1]]),
      model_type   = c(small_row$model_type[[1]],  large_row$model_type[[1]]),
      n_ids_sample = c(small_row$n_ids_sample[[1]], large_row$n_ids_sample[[1]]),
      N_ids_reconstructed = c(length(ids_small), length(ids_large))
    )
    metadata_rows[[length(metadata_rows) + 1L]] <- meta_mode
  }
  
  if (length(metadata_rows)) {
    meta_all <- bind_rows(metadata_rows)
    meta_csv <- file.path(TABLES_DIR, paste0("table1_metadata_", scenario_suffix, ".csv"))
    write.csv(meta_all, meta_csv, row.names = FALSE)
    say("[PART A] Wrote metadata: ", meta_csv)
  } else {
    say("[PART A] No Table 1 outputs produced.")
  }
  
  # Optional: also write a stable alias table_one.csv (points to the combined mode)
  # so downstream scripts expecting outputs$stage_04$table_one have something.
  # We copy (not symlink) for portability.
  table_one_alias <- abs_out(paths$outputs$stage_04$table_one)
  if (file.exists(file.path(TABLES_DIR, paste0("table1_combined_", scenario_suffix, ".csv")))) {
    file_copy(
      path = file.path(TABLES_DIR, paste0("table1_combined_", scenario_suffix, ".csv")),
      new_path = table_one_alias,
      overwrite = TRUE
    )
    say("[PART A] Also wrote alias: ", table_one_alias)
  }
  
  # ============================================================================
  # PART B: SPEC SUMMARIES (03F) -- by cf + pooled cf
  # ============================================================================
  say("\n[PART B] Spec summaries (03F merged)")
  
  # Bind rows and guard columns
  lvl_df <- as.data.frame(pre_lvl)
  dec_df <- as.data.frame(pre_dec)
  
  need_cols <- c("analysis","source_tag","model_type","cf_scenario","score_name","delta","se")
  missing_lvl <- setdiff(need_cols, names(lvl_df))
  missing_dec <- setdiff(need_cols, names(dec_df))
  if (length(missing_lvl)) stop("[LEVEL] Missing cols: ", paste(missing_lvl, collapse = ", "))
  if (length(missing_dec)) stop("[DECLINE] Missing cols: ", paste(missing_dec, collapse = ", "))
  
  dt_all <- bind_rows(lvl_df, dec_df) %>%
    mutate(
      analysis    = tolower(as.character(analysis)),
      source_tag  = tolower(as.character(source_tag)),
      model_type  = tolower(as.character(model_type)),
      cf_scenario = tolower(as.character(cf_scenario))
    ) %>%
    filter(
      analysis %in% c("level","decline"),
      source_tag %in% c("full","lit"),
      model_type %in% c("basic","expanded"),
      cf_scenario %in% c("min_obs","min_max"),
      is.finite(delta), is.finite(se)
    )
  
  say("[PART B] Rows after guards: ", nrow(dt_all))
  
  # (1) by cf
  spec_grid_by_cf <- expand.grid(
    analysis    = c("level","decline"),
    source_tag  = c("full","lit"),
    model_type  = c("basic","expanded"),
    cf_scenario = c("min_obs","min_max"),
    stringsAsFactors = FALSE
  ) %>% as_tibble()
  
  spec_summary_by_cf <- spec_grid_by_cf %>%
    mutate(
      row = purrr::pmap(
        list(analysis, source_tag, model_type, cf_scenario),
        function(a, s, m, cfs) .summarize_spec(dt_all, a, s, m, cfs)
      )
    ) %>%
    select(-analysis, -source_tag, -model_type, -cf_scenario) %>%
    tidyr::unnest(cols = c(row)) %>%
    .add_calibration_fields_simple()
  
  # (2) pooled cf
  spec_grid_pooled <- expand.grid(
    analysis   = c("level","decline"),
    source_tag = c("full","lit"),
    model_type = c("basic","expanded"),
    stringsAsFactors = FALSE
  ) %>% as_tibble()
  
  spec_summary_pooled_cf <- spec_grid_pooled %>%
    mutate(
      row = purrr::pmap(
        list(analysis, source_tag, model_type),
        function(a, s, m) .summarize_spec(dt_all, a, s, m, cf_scenario_in = NULL)
      )
    ) %>%
    select(-analysis, -source_tag, -model_type) %>%
    tidyr::unnest(cols = c(row)) %>%
    .add_calibration_fields_simple()
  
  # Write outputs (Stage 04 tables)
  out_rds_by_cf <- file.path(TABLES_DIR, "04E_spec_summary_by_cf.rds")
  out_csv_by_cf <- file.path(TABLES_DIR, "04E_spec_summary_by_cf.csv")
  out_txt_by_cf <- file.path(TABLES_DIR, "04E_text_ready_by_cf.csv")
  
  saveRDS(spec_summary_by_cf, out_rds_by_cf, compress = "xz")
  readr::write_csv(spec_summary_by_cf, out_csv_by_cf, na = "")
  readr::write_csv(.make_text_ready(spec_summary_by_cf), out_txt_by_cf, na = "")
  
  out_rds_pool <- file.path(TABLES_DIR, "04E_spec_summary_pooled_cf.rds")
  out_csv_pool <- file.path(TABLES_DIR, "04E_spec_summary_pooled_cf.csv")
  out_txt_pool <- file.path(TABLES_DIR, "04E_text_ready_pooled_cf.csv")
  
  saveRDS(spec_summary_pooled_cf, out_rds_pool, compress = "xz")
  readr::write_csv(spec_summary_pooled_cf, out_csv_pool, na = "")
  readr::write_csv(.make_text_ready(spec_summary_pooled_cf), out_txt_pool, na = "")
  
  say("[PART B] Wrote spec summary outputs into: ", TABLES_DIR)
  
  # ============================================================================
  # PART C: LIT CALIBRATION RANGES (03G) -- always ON
  # ============================================================================
  say("\n[PART C] LIT calibration (always ON)")
  
  CAL_SCORES <- c("pengroth_sum", "crowe_top_quintile")
  
  say("[CAL] Load baseline lit scores: ", LIT_BASELINE_FILE)
  lit_base <- readRDS(LIT_BASELINE_FILE)
  
  need_long <- c("hhidpn","cog_z","time","base_age","gender","race","educat",
                 "base_conde","base_bmi","base_adl","base_depress")
  missing_long <- setdiff(need_long, names(hrs_clean))
  if (length(missing_long)) stop("[CAL] hrs_clean missing: ", paste(missing_long, collapse = ", "))
  
  if (!("hhidpn" %in% names(lit_base))) stop("[CAL] lit_base missing hhidpn")
  missing_scores <- setdiff(CAL_SCORES, names(lit_base))
  if (length(missing_scores)) stop("[CAL] lit_base missing: ", paste(missing_scores, collapse = ", "))
  
  hrs_long <- as.data.frame(hrs_clean) %>%
    left_join(as.data.frame(lit_base) %>% select(hhidpn, all_of(CAL_SCORES)), by = "hhidpn") %>%
    mutate(
      gender = as.factor(gender),
      race   = as.factor(race),
      educat = as.factor(educat)
    )
  
  level_formula <- as.formula(
    "cog_z ~ base_age + gender + race + educat + score + base_conde + base_bmi + base_adl + base_depress + (1 | hhidpn)"
  )
  decline_formula <- as.formula(
    "cog_z ~ time * (base_age + gender + race + educat + score + base_conde + base_bmi + base_adl + base_depress) + (1 | hhidpn)"
  )
  
  say("[CAL] Refit expanded LMMs for: ", paste(CAL_SCORES, collapse = ", "))
  
  calib <- purrr::map_dfr(CAL_SCORES, function(score_id) {
    say("[CAL]  -> ", score_id)
    
    df <- hrs_long %>%
      select(all_of(need_long), all_of(score_id)) %>%
      rename(score = all_of(score_id)) %>%
      filter(is.finite(cog_z), is.finite(time), is.finite(base_age), is.finite(score))
    
    if (!nrow(df)) stop("[CAL] No rows after filtering for score=", score_id)
    
    m_level <- lmer(level_formula, data = df, REML = FALSE)
    m_decl  <- lmer(decline_formula, data = df, REML = FALSE)
    
    tibble(
      calibration_score = score_id,
      
      beta_age_level    = safe_fixef(m_level, "base_age"),
      beta_age_decline  = safe_fixef(m_decl,  "base_age"),
      beta_time_decline = safe_fixef(m_decl,  "time"),
      
      beta_score_level = safe_fixef(m_level, "score"),
      beta_time_score  = get_time_score_term(m_decl),
      
      n_rows_model_df = nrow(df),
      n_ids_model_df  = n_distinct(df$hhidpn),
      
      ratio_age_to_time = beta_age_decline / beta_time_decline,
      pct_diff_abs_age_vs_time = 100 * (abs(beta_age_decline) - abs(beta_time_decline)) / abs(beta_time_decline)
    )
  })
  
  # Use the by-cf spec summary (small table) for ranges
  spec <- spec_summary_by_cf
  
  spec_exp <- spec %>%
    mutate(
      analysis    = tolower(as.character(analysis)),
      source_tag  = tolower(as.character(source_tag)),
      model_type  = tolower(as.character(model_type)),
      cf_scenario = tolower(as.character(cf_scenario))
    ) %>%
    filter(
      model_type == "expanded",
      cf_scenario %in% c("min_obs","min_max"),
      source_tag %in% c("full","lit"),
      analysis %in% c("level","decline")
    ) %>%
    select(analysis, source_tag, model_type, cf_scenario, n,
           delta_min, delta_q25, delta_median, delta_q75, delta_max)
  
  if (!nrow(spec_exp)) stop("[CAL] No rows in spec_summary_by_cf after filters (expanded + cf-specific).")
  
  spec_long <- spec_exp %>%
    mutate(
      delta_vec = purrr::pmap(
        list(delta_min, delta_q25, delta_median, delta_q75, delta_max),
        function(a,b,c,d,e) {
          v <- c(min = a, q25 = b, median = c, q75 = d, max = e)
          as.numeric(v) |> setNames(names(v))
        }
      )
    )
  
  say("[CAL] Computing transformed ranges...")
  
  summary_tbl <- tidyr::crossing(
    calib %>% select(calibration_score, beta_age_level, beta_age_decline, beta_time_decline),
    spec_long %>% select(analysis, source_tag, cf_scenario, n, delta_vec)
  ) %>%
    rowwise() %>%
    mutate(
      delta_min    = delta_vec[["min"]],
      delta_q25    = delta_vec[["q25"]],
      delta_median = delta_vec[["median"]],
      delta_q75    = delta_vec[["q75"]],
      delta_max    = delta_vec[["max"]],
      
      denom_level_age = abs(beta_age_level),
      denom_decl_age  = abs(beta_age_decline),
      denom_decl_time = abs(beta_time_decline),
      
      years_age_min    = ifelse(analysis == "level",   delta_min    / denom_level_age, NA_real_),
      years_age_q25    = ifelse(analysis == "level",   delta_q25    / denom_level_age, NA_real_),
      years_age_median = ifelse(analysis == "level",   delta_median / denom_level_age, NA_real_),
      years_age_q75    = ifelse(analysis == "level",   delta_q75    / denom_level_age, NA_real_),
      years_age_max    = ifelse(analysis == "level",   delta_max    / denom_level_age, NA_real_),
      
      years_005_min    = ifelse(analysis == "level",   delta_min    / SD_PER_YEAR_AGING, NA_real_),
      years_005_q25    = ifelse(analysis == "level",   delta_q25    / SD_PER_YEAR_AGING, NA_real_),
      years_005_median = ifelse(analysis == "level",   delta_median / SD_PER_YEAR_AGING, NA_real_),
      years_005_q75    = ifelse(analysis == "level",   delta_q75    / SD_PER_YEAR_AGING, NA_real_),
      years_005_max    = ifelse(analysis == "level",   delta_max    / SD_PER_YEAR_AGING, NA_real_),
      
      pct_age_min      = ifelse(analysis == "decline", 100 * delta_min    / denom_decl_age, NA_real_),
      pct_age_q25      = ifelse(analysis == "decline", 100 * delta_q25    / denom_decl_age, NA_real_),
      pct_age_median   = ifelse(analysis == "decline", 100 * delta_median / denom_decl_age, NA_real_),
      pct_age_q75      = ifelse(analysis == "decline", 100 * delta_q75    / denom_decl_age, NA_real_),
      pct_age_max      = ifelse(analysis == "decline", 100 * delta_max    / denom_decl_age, NA_real_),
      
      pct_time_min     = ifelse(analysis == "decline", 100 * delta_min    / denom_decl_time, NA_real_),
      pct_time_q25     = ifelse(analysis == "decline", 100 * delta_q25    / denom_decl_time, NA_real_),
      pct_time_median  = ifelse(analysis == "decline", 100 * delta_median / denom_decl_time, NA_real_),
      pct_time_q75     = ifelse(analysis == "decline", 100 * delta_q75    / denom_decl_time, NA_real_),
      pct_time_max     = ifelse(analysis == "decline", 100 * delta_max    / denom_decl_time, NA_real_),
      
      pct_005_min      = ifelse(analysis == "decline", 100 * delta_min    / SD_PER_YEAR_AGING, NA_real_),
      pct_005_q25      = ifelse(analysis == "decline", 100 * delta_q25    / SD_PER_YEAR_AGING, NA_real_),
      pct_005_median   = ifelse(analysis == "decline", 100 * delta_median / SD_PER_YEAR_AGING, NA_real_),
      pct_005_q75      = ifelse(analysis == "decline", 100 * delta_q75    / SD_PER_YEAR_AGING, NA_real_),
      pct_005_max      = ifelse(analysis == "decline", 100 * delta_max    / SD_PER_YEAR_AGING, NA_real_)
    ) %>%
    ungroup() %>%
    select(
      calibration_score,
      analysis, source_tag, cf_scenario, n,
      
      delta_min, delta_q25, delta_median, delta_q75, delta_max,
      
      beta_age_level, beta_age_decline, beta_time_decline,
      denom_level_age, denom_decl_age, denom_decl_time,
      
      years_age_min, years_age_q25, years_age_median, years_age_q75, years_age_max,
      years_005_min, years_005_q25, years_005_median, years_005_q75, years_005_max,
      
      pct_age_min, pct_age_q25, pct_age_median, pct_age_q75, pct_age_max,
      pct_time_min, pct_time_q25, pct_time_median, pct_time_q75, pct_time_max,
      pct_005_min, pct_005_q25, pct_005_median, pct_005_q75, pct_005_max
    ) %>%
    arrange(calibration_score, analysis, source_tag, cf_scenario)
  
  out_cal <- file.path(TABLES_DIR, "lit_expanded_cf_ranges_with_betas.csv")
  readr::write_csv(summary_tbl, out_cal, na = "")
  say("[PART C] Wrote: ", out_cal)
  
  say("\n[OK] 04E complete.")
}

# Run in Rscript mode or interactive
main()