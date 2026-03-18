#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/helpers.R
## DATE    : 13-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   * Provide shared helper functions used by Stage 03 main analysis scripts:
##       1) Build a unified task manifest combining FULL score chunks + LIT scores
##       2) Load Stage 02 analysis-ready datasets and score chunk files
##       3) Construct person-level exposure variables from raw score values:
##           - Continuous standardized exposure (score_std)
##           - Binary operationalizations (tertile/quartile/quintile/median)
##           - Counterfactual exposures (cf_min_*, cf_max_*) for g-computation contrasts
##       4) Extract model coefficients and standard errors for:
##           - Level: main score effect (beta_score)
##           - Decline: time x score interaction (beta_time:score)
##
## PIPELINE POSITION
##   * Stage 03: Main Analysis (support utilities)
##   * Downstream consumers:
##       - 03A-analyze_cognitive_level.R
##       - 03B-analyze_cognitive_decline.R
##
## PIPELINE / CONFIG (NEW STRUCTURE)
##   * Relies on Stage 03 config.R (CONFIG object) and io_helpers.R utilities.
##   * Expected inputs are Stage 02 outputs referenced by paths.yml.
##
## INPUTS (INDIRECT; VIA CALLERS)
##   * Stage 02:
##       - HRS analytic datasets (clean long + lagged)
##       - FULL multiverse score chunks (manifest-driven)
##       - Literature score file (optional; if present)
##
## OUTPUT
##   * This file writes no analysis outputs. It provides functions used by Stage 03:
##       - Task manifest builders
##       - Exposure/counterfactual constructors
##       - Model coefficient extractors
##
## ASSUMPTIONS
##   * FULL score chunk files include hhidpn and one or more score columns
##   * HRS analytic datasets include hhidpn; decline datasets include time
##   * Baseline year definition is available as first_year_cog when present,
##     otherwise baseline uses min(year) per person
##   * Binary cutoffs are computed from the baseline standardized distribution
##     within the analytic sample for each score (chunk-safe fallback behavior)
##
#################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(fs)
  library(stats)
})

# --------------------------
# Score type variable mapping
# --------------------------
score_type_var_map <- function(type_key) {
  switch(type_key,
         "continuous" = "score_std",
         "tertile"    = "score_tertile_bin",
         "quartile"   = "score_quartile_bin",
         "quintile"   = "score_quintile_bin",
         "median"     = "score_median_bin",
         stop("[FATAL] Unknown score_type: ", type_key)
  )
}

# --------------------------------
# Counterfactual column name mapping
# --------------------------------
cf_col_for <- function(type_key, scenario) {
  stopifnot(scenario %in% c("min", "max"))
  switch(type_key,
         "continuous" = if (scenario == "min") "cf_min_std"      else "cf_max_std",
         "tertile"    = if (scenario == "min") "cf_min_tertile"  else "cf_max_tertile",
         "quartile"   = if (scenario == "min") "cf_min_quartile" else "cf_max_quartile",
         "quintile"   = if (scenario == "min") "cf_min_quintile" else "cf_max_quintile",
         "median"     = if (scenario == "min") "cf_min_median"   else "cf_max_median",
         stop("[FATAL] Unknown score_type: ", type_key)
  )
}

# -------------------------
# Robust manifest ingestion
# -------------------------
read_manifest_full <- function(path) {
  man <- read_rds_safe(path, verbose = TRUE)
  if (is.null(man)) stop("[FATAL] Could not read manifest_full: ", path)

  setDT(man)

  # Try to find a file/path column
  path_col <- NULL
  for (cand in c("path", "file", "filepath", "chunk_path")) {
    if (cand %chin% names(man)) { path_col <- cand; break }
  }

  if (!is.null(path_col)) {
    man[, path := as.character(get(path_col))]
  } else {
    # No path column -- construct from cutoff + chunk_id.
    # Chunks live in a sibling chunks/ directory next to the manifest file.
    # e.g. manifest: .../multiverse_scores/manifest_full.rds
    #      chunks:   .../multiverse_scores/chunks/monthly_full_chunk_0001.rds
    if (!("cutoff"   %chin% names(man))) stop("[FATAL] manifest_full has no path or cutoff column.")
    if (!("chunk_id" %chin% names(man))) stop("[FATAL] manifest_full has no path or chunk_id column.")
    chunks_dir <- fs::path(dirname(path), "chunks")
    man[, path := as.character(
      fs::path(chunks_dir,
               sprintf("%s_full_chunk_%04d_raw.rds", cutoff, as.integer(chunk_id)))
    )]
    log_info("No path column in manifest -- constructed ", nrow(man),
             " paths from cutoff + chunk_id (chunks_dir: ", chunks_dir, ")")
  }

  # Ensure cutoff + chunk_id exist; derive from filename if needed
  if (!("cutoff" %chin% names(man))) {
    bn <- basename(man$path)
    man[, cutoff := fifelse(grepl("weekly",  bn, ignore.case = TRUE), "weekly",
                    fifelse(grepl("monthly", bn, ignore.case = TRUE), "monthly",
                            NA_character_))]
  } else {
    man[, cutoff := as.character(cutoff)]
  }

  if (!("chunk_id" %chin% names(man))) {
    bn    <- basename(man$path)
    m     <- regexec("chunk[_-]?([0-9]+)", bn, ignore.case = TRUE)
    parts <- regmatches(bn, m)
    man[, chunk_id := as.integer(
      ifelse(lengths(parts) >= 2L,
             vapply(parts, `[[`, character(1), 2L),
             NA_character_)
    )]
  } else {
    man[, chunk_id := as.integer(chunk_id)]
  }

  # Drop rows with missing path
  man <- man[is.finite(nchar(path)) & nzchar(path)]
  if (!nrow(man)) stop("[FATAL] manifest_full yielded 0 rows with usable paths.")

  man[, source_tag := "full"]

  man[, .(path, cutoff, source_tag, chunk_id)]
}

# ---------------------------
# Build Stage 03 task manifest
# ---------------------------
build_task_manifest <- function(manifest_full_path, lit_scores_path, only_source = "") {
  only_src <- tolower(only_source)
  if (!only_src %in% c("", "full", "lit")) {
    stop("[FATAL] only_source must be '', 'full', or 'lit'. Got: ", only_source)
  }

  chunks_full <- read_manifest_full(manifest_full_path)

  chunks_lit <- if (!is.null(lit_scores_path) && file.exists(lit_scores_path)) {
    data.table(
      path       = as.character(lit_scores_path),
      cutoff     = "baseline",
      source_tag = "lit",
      chunk_id   = 1L
    )
  } else {
    data.table()
  }

  all_chunks <- rbindlist(list(chunks_full, chunks_lit), use.names = TRUE, fill = TRUE)

  if (nzchar(only_src)) {
    all_chunks <- all_chunks[tolower(source_tag) == only_src]
  }

  if (!nrow(all_chunks)) stop("[FATAL] No chunks found for only_source='", only_src, "'")

  setorder(all_chunks, source_tag, cutoff, chunk_id)
  all_chunks[, task_id := .I]
  all_chunks[]
}

# ------------
# Data loading
# ------------
load_hrs_dt <- function(path, required_cols = NULL) {
  hrs <- read_rds_safe(path, verbose = TRUE)
  if (is.null(hrs)) stop("[FATAL] Failed to load HRS dataset: ", path)
  setDT(hrs)
  if (!("hhidpn" %chin% names(hrs))) stop("[FATAL] HRS dataset missing hhidpn")
  hrs[, hhidpn := as.character(hhidpn)]

  if (!is.null(required_cols)) {
    missing <- setdiff(required_cols, names(hrs))
    if (length(missing)) log_warn("HRS missing columns (will proceed): ", paste(missing, collapse = ", "))
    keep <- intersect(required_cols, names(hrs))
    if (!length(keep)) stop("[FATAL] HRS missing all required columns")
    hrs <- hrs[, ..keep]
  }

  hrs
}

# -----------------
# Load score chunk
# -----------------
# For FULL: expect hhidpn + score columns (raw score values)
# For LIT:  expect hhidpn + columns named by lit_score_map or already in new-style
#           names (the *values* of lit_score_map, e.g. score_crowe, score_lyu, ...).
#
# PATCH (13-MAR-2026): Previous implementation had a silent fallback that returned
#   the entire file unchanged when old-style column names were absent. This caused
#   column leakage — all non-hhidpn columns (including both old- and new-style names
#   present from migration) were iterated as score_names, doubling lit estimates from
#   the expected 5 × 4 = 20 to 10 × 4 = 40. The fallback also skipped person-level
#   deduplication.  Fixed by:
#     1) Checking explicitly for both old-style (map keys) and new-style (map values).
#     2) Selecting exactly the intended score columns on both paths.
#     3) Always applying unique(by = "hhidpn") regardless of which path fires.
#     4) Replacing the silent passthrough with a hard stop so unexpected column
#        layouts surface immediately in SCC logs rather than producing wrong results.
load_score_chunk <- function(path, source_tag, lit_score_map = NULL) {
  sc <- read_rds_safe(path, verbose = TRUE)
  if (is.null(sc)) stop("[FATAL] Failed to load score chunk: ", path)
  setDT(sc)

  if (!("hhidpn" %chin% names(sc))) stop("[FATAL] Score chunk missing hhidpn: ", path)
  sc[, hhidpn := as.character(hhidpn)]

  if (identical(source_tag, "lit") && !is.null(lit_score_map)) {
    has_old_names <- all(names(lit_score_map)    %chin% names(sc))
    has_new_names <- all(unname(lit_score_map)   %chin% names(sc))

    log_info("[load_score_chunk] LIT file columns (excl. hhidpn): ",
             paste(setdiff(names(sc), "hhidpn"), collapse = ", "))
    log_info("[load_score_chunk] has_old_names=", has_old_names,
             " | has_new_names=", has_new_names)

    if (has_old_names) {
      ## Old-style column names (e.g. crowe_top_quintile): select and rename.
      log_info("[load_score_chunk] Using OLD-style names; renaming to new-style.")
      keep <- c("hhidpn", names(lit_score_map))
      sc   <- sc[, ..keep]
      setnames(sc, old = names(lit_score_map), new = unname(lit_score_map))
    } else if (has_new_names) {
      ## New-style column names already present (e.g. score_crowe): select exactly.
      log_info("[load_score_chunk] Using NEW-style names; selecting target columns.")
      keep <- c("hhidpn", unname(lit_score_map))
      sc   <- sc[, ..keep]
    } else {
      ## Neither naming convention found — hard stop rather than silent leakage.
      stop(
        "[FATAL] Lit score file has neither old-style nor new-style expected columns.\n",
        "  Expected old-style : ", paste(names(lit_score_map),  collapse = ", "), "\n",
        "  Expected new-style : ", paste(unname(lit_score_map), collapse = ", "), "\n",
        "  Found (excl. hhidpn): ",
        paste(setdiff(names(sc), "hhidpn"), collapse = ", "), "\n",
        "  File: ", path
      )
    }

    ## Always deduplicate to one row per person, regardless of path taken above.
    sc <- unique(sc, by = "hhidpn")
    log_info("[load_score_chunk] LIT rows after dedup: ", nrow(sc),
             " | score columns: ", paste(setdiff(names(sc), "hhidpn"), collapse = ", "))
  }

  score_cols <- setdiff(names(sc), "hhidpn")
  if (!length(score_cols)) stop("[FATAL] No score columns found in: ", path)

  sc[]
}

# ==========================================================
# Exposure construction (baseline person-level, chunk fallback)
# ==========================================================
# - baseline year per person: first_year_cog if available, else min(year)
# - standardize baseline raw score
# - derive binary cutoffs from baseline score_std distribution
# - CF bounds: continuous from min/max raw in dt; binaries fixed at 0/1
build_exposures_on_long_dt <- function(sub_dt_long, analytical_ids = NULL) {
  req <- c("hhidpn", "year", "score_raw")
  if (!all(req %chin% names(sub_dt_long))) {
    return(data.table(hhidpn = character()))
  }

  dt <- copy(sub_dt_long)
  dt[, hhidpn := as.character(hhidpn)]

  if (!is.null(analytical_ids)) dt <- dt[hhidpn %chin% analytical_ids]
  if (!nrow(dt)) return(data.table(hhidpn = character()))

  # Baseline year per person: prefer first_year_cog if present
  if ("first_year_cog" %chin% names(dt)) {
    dt[, baseline_year := {
      fy <- first_year_cog[1L]
      if (!is.na(fy)) fy else suppressWarnings(min(year, na.rm = TRUE))
    }, by = hhidpn]
  } else {
    dt[, baseline_year := suppressWarnings(min(year, na.rm = TRUE)), by = hhidpn]
  }

  setorder(dt, hhidpn, year)
  base_dt <- dt[year == baseline_year, .(hhidpn, score_raw)]
  base_dt <- base_dt[!duplicated(hhidpn)]

  m <- suppressWarnings(mean(base_dt$score_raw, na.rm = TRUE))
  s <- suppressWarnings(sd(base_dt$score_raw,   na.rm = TRUE))

  expo <- data.table(hhidpn = base_dt$hhidpn)

  if (!is.finite(m) || !is.finite(s) || s == 0) {
    expo[, `:=`(
      score_std          = NA_real_,
      score_tertile_bin  = NA_integer_,
      score_quartile_bin = NA_integer_,
      score_quintile_bin = NA_integer_,
      score_median_bin   = NA_integer_,
      cf_min_std         = NA_real_,
      cf_max_std         = NA_real_,
      cf_min_tertile     = 0L, cf_max_tertile  = 1L,
      cf_min_quartile    = 0L, cf_max_quartile = 1L,
      cf_min_quintile    = 0L, cf_max_quintile = 1L,
      cf_min_median      = 0L, cf_max_median   = 1L
    )]
    setkey(expo, hhidpn)
    return(expo)
  }

  expo[, score_std := (base_dt$score_raw - m) / s]

  cuts    <- stats::quantile(expo$score_std, probs = c(2/3, 3/4, 4/5, 1/2),
                             na.rm = TRUE, names = FALSE)
  thr_ter <- cuts[1]
  thr_qua <- cuts[2]
  thr_qui <- cuts[3]
  thr_med <- cuts[4]

  ge_safe <- function(v, thr) if (is.finite(thr)) as.integer(v >= thr) else NA_integer_

  expo[, score_tertile_bin  := ge_safe(score_std, thr_ter)]
  expo[, score_quartile_bin := ge_safe(score_std, thr_qua)]
  expo[, score_quintile_bin := ge_safe(score_std, thr_qui)]
  expo[, score_median_bin   := ge_safe(score_std, thr_med)]

  min_raw <- suppressWarnings(min(dt$score_raw, na.rm = TRUE))
  max_raw <- suppressWarnings(max(dt$score_raw, na.rm = TRUE))

  expo[, `:=`(
    cf_min_std = if (is.finite(min_raw)) (min_raw - m) / s else NA_real_,
    cf_max_std = if (is.finite(max_raw)) (max_raw - m) / s else NA_real_
  )]

  expo[, `:=`(
    cf_min_tertile  = 0L, cf_max_tertile  = 1L,
    cf_min_quartile = 0L, cf_max_quartile = 1L,
    cf_min_quintile = 0L, cf_max_quintile = 1L,
    cf_min_median   = 0L, cf_max_median   = 1L
  )]

  expo[, baseline_year := NULL]
  setkey(expo, hhidpn)
  expo
}

# ------------------------
# Coefficient extraction
# ------------------------
beta_score_main <- function(fit, var_name) {
  tab <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(tab)) return(NA_real_)
  rn  <- rownames(tab)
  hit <- which(rn %chin% var_name)
  if (!length(hit)) hit <- which(rn %chin% paste0("`", var_name, "`"))
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], "Estimate"])
}

se_score_main <- function(fit, var_name) {
  tab <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(tab)) return(NA_real_)
  rn  <- rownames(tab)
  hit <- which(rn %chin% var_name)
  if (!length(hit)) hit <- which(rn %chin% paste0("`", var_name, "`"))
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], "Std. Error"])
}

beta_time_interaction <- function(fit, var_name) {
  tab <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(tab)) return(NA_real_)
  rn     <- rownames(tab)
  target <- c(paste0("time:", var_name), paste0(var_name, ":time"))
  hit    <- which(rn %chin% target)
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], "Estimate"])
}

se_time_interaction <- function(fit, var_name) {
  tab <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(tab)) return(NA_real_)
  rn     <- rownames(tab)
  target <- c(paste0("time:", var_name), paste0(var_name, ":time"))
  hit    <- which(rn %chin% target)
  if (!length(hit)) return(NA_real_)
  as.numeric(tab[hit[1L], "Std. Error"])
}