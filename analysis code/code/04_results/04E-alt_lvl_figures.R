#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 04_results/04E-alt_lvl_figures.R
##
## ROLE
##   NON-ARRAY SCRIPT. Compares the SAME scores' cognitive LEVEL results between:
##     - BASE level analysis (03A-analyze_cognitive_level.R; adjusts for current
##       age), read from the 04A-standardized file:
##           stage_04 / preprocessed_level
##     - ALTERNATE timescale level analysis
##       (03A-analyze_cognitive_level-timescale_sample.R; adjusts for years since
##       baseline + baseline age), read from its raw chunk files:
##           stage_03 / level_results / timescale_sample /
##               level_timescale_sample_chunk_####.rds
##       (04A does NOT process this variant.)
##
##   Steps:
##     1) Load both result sets and inner-join on
##        (score_name, score_type, cutoff, source_tag, model_type, cf_scenario)
##     2) Keep rows with finite delta and SE (> 0) in both
##     3) Write the matched comparison CSV + formal summary table CSV
##        (overall + single-factor strata; Pearson r, Lin's CCC, mean/abs diffs,
##        sign agreement, SE ratio) -- same content as the original Rmd
##     4) Make two 2x2 correlation figures (rows = cf_scenario,
##        cols = model_type, colour = score_type), styled identically to the
##        05E IPW correlation figures (Tasks 8-9):
##            Fig_alt_level_delta_corr.(png/pdf)
##            Fig_alt_level_se_corr.(png/pdf)
##
## INPUTS (config/paths.yml)
##   * stage_04 / preprocessed_level
##   * stage_03 / level_results  (+ "timescale_sample" subdirectory)
##
## OUTPUTS
##   * <out_root>/extra_checks/level_base_vs_timescale_comparison.csv
##   * <out_root>/extra_checks/level_base_vs_timescale_summary_table.csv
##   * stage_04 / figures_main  (04_results/figures_v2/main)
##       Fig_alt_level_delta_corr.png / .pdf
##       Fig_alt_level_se_corr.png    / .pdf
##
## REQUIRED ENVIRONMENT VARIABLES
##   * MULTIVERSE_CODE_ROOT (set by config/scc_env.sh)
##
## OPTIONAL TOGGLE
##   * REBUILD_COMPARISON : FALSE (default) = if the comparison CSV already
##       exists, skip loading/merging/summary table and only remake the figures.
##       TRUE = rebuild everything from the raw results.
##       e.g.  qsub -v REBUILD_COMPARISON=TRUE 04E_lvl_alt_figures.sh
##
#################################################################################

options(scipen = 999, digits = 6)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(grid)
  library(fs)
  library(ggsci)
  library(epiR)
  library(patchwork)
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

PATHS <- load_paths()

# -----------------------
# Paths
# -----------------------
BASE_LEVEL_PATH <- get_path("stage_04", "preprocessed_level", paths = PATHS, create_dir = FALSE)
LEVEL_DIR_BASE  <- get_path("stage_03", "level_results",      paths = PATHS, create_dir = FALSE)
TIMESCALE_DIR   <- fs::path(LEVEL_DIR_BASE, "timescale_sample")
FIG_DIR         <- get_path("stage_04", "figures_main",       paths = PATHS, create_dir = TRUE)
fs::dir_create(FIG_DIR, recurse = TRUE)

OUT_DIR_EXTRA <- fs::path(PATHS$meta$out_root, "extra_checks")
fs::dir_create(OUT_DIR_EXTRA, recurse = TRUE)
OUT_CSV   <- fs::path(OUT_DIR_EXTRA, "level_base_vs_timescale_comparison.csv")
TABLE_CSV <- fs::path(OUT_DIR_EXTRA, "level_base_vs_timescale_summary_table.csv")

log_info("Stage 04E (alt level figures) starting.")
log_info("Base level results:  ", BASE_LEVEL_PATH)
log_info("Timescale chunk dir: ", TIMESCALE_DIR)
log_info("Figures dir:         ", FIG_DIR)
log_info("Extra checks dir:    ", OUT_DIR_EXTRA)

JOIN_KEYS <- c("score_name", "score_type", "cutoff", "source_tag", "model_type", "cf_scenario")

# -----------------------
# Rebuild toggle
# -----------------------
# REBUILD_COMPARISON=FALSE (default): if the matched comparison CSV already
#   exists, skip Sections 1-4 (loading, merging, summary table) and make the
#   figures straight from that CSV.
# REBUILD_COMPARISON=TRUE: redo everything from the raw results (use after
#   re-running 03A or 03A-timescale_sample).
REBUILD_COMPARISON <- as.logical(Sys.getenv("REBUILD_COMPARISON", "FALSE"))
if (is.na(REBUILD_COMPARISON)) REBUILD_COMPARISON <- FALSE
USE_CACHE <- !REBUILD_COMPARISON && fs::file_exists(OUT_CSV)
log_info("REBUILD_COMPARISON=", REBUILD_COMPARISON,
         " | comparison CSV exists=", fs::file_exists(OUT_CSV),
         " | using cached CSV=", USE_CACHE)

# Lin's CCC helper (same behaviour as 05E .safe_ccc)
.safe_ccc <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x  <- x[ok]; y <- y[ok]
  if (length(x) < 2L || sd(x) == 0 || sd(y) == 0) {
    return(list(rho_c = NA_real_, lower = NA_real_, upper = NA_real_, c_b = NA_real_))
  }
  fit <- tryCatch(
    epiR::epi.ccc(x, y, ci = "z-transform", conf.level = 0.95),
    error = function(e) NULL
  )
  if (is.null(fit)) return(list(rho_c = NA_real_, lower = NA_real_, upper = NA_real_, c_b = NA_real_))
  list(
    rho_c = as.numeric(fit$rho.c$est),
    lower = as.numeric(fit$rho.c$lower),
    upper = as.numeric(fit$rho.c$upper),
    c_b   = as.numeric(fit$C.b)
  )
}

if (!USE_CACHE) {
  
  
  # ==============================================================================
  # SECTION 1: LOAD TIMESCALE VARIANT (raw chunks; small, so load first)
  # ==============================================================================
  if (!fs::dir_exists(TIMESCALE_DIR)) {
    stop("[FATAL] Timescale-sample results dir not found: ", TIMESCALE_DIR,
         "\n  Has 03A-analyze_cognitive_level-timescale_sample.R been run yet?")
  }
  
  ts_files <- list.files(TIMESCALE_DIR,
                         pattern = "^level_timescale_sample_chunk_\\d+\\.rds(\\.xz)?$",
                         full.names = TRUE)
  if (!length(ts_files)) stop("[FATAL] No timescale chunk files found in: ", TIMESCALE_DIR)
  log_info("Found ", length(ts_files), " timescale chunk files. Reading...")
  
  ts_parts <- lapply(ts_files, function(f) {
    obj <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(obj)) {
      log_warn("Could not read: ", basename(f))
      return(NULL)
    }
    dt <- as.data.table(obj)
    if (!nrow(dt)) return(NULL)
    miss <- setdiff(c(JOIN_KEYS, "delta", "se"), names(dt))
    if (length(miss)) {
      log_warn("Skipping ", basename(f), " -- missing columns: ", paste(miss, collapse = ", "))
      return(NULL)
    }
    dt[, c(JOIN_KEYS, "delta", "se"), with = FALSE]
  })
  ts_parts <- Filter(Negate(is.null), ts_parts)
  if (!length(ts_parts)) stop("[FATAL] No usable timescale chunk files.")
  
  ts_slim <- rbindlist(ts_parts, use.names = TRUE)
  rm(ts_parts); invisible(gc(FALSE))
  
  n_ts_raw <- nrow(ts_slim)
  ts_slim  <- unique(ts_slim, by = JOIN_KEYS)
  if (nrow(ts_slim) < n_ts_raw) {
    log_warn("Dropped ", n_ts_raw - nrow(ts_slim), " duplicate timescale rows (resubmitted chunks?).")
  }
  setnames(ts_slim, c("delta", "se"), c("delta_timescale", "se_timescale"))
  log_info("Timescale rows loaded: ", nrow(ts_slim))
  
  ts_score_names <- unique(ts_slim$score_name)
  
  # ==============================================================================
  # SECTION 2: LOAD BASE LEVEL RESULTS (04A output; subset to sampled scores)
  # ==============================================================================
  if (!fs::file_exists(BASE_LEVEL_PATH)) {
    stop("[FATAL] Base level results not found -- has 04A-process_results.R been run? Path: ",
         BASE_LEVEL_PATH)
  }
  log_info("Reading standardized BASE level results (large file)...")
  base_dt <- as.data.table(readRDS(BASE_LEVEL_PATH))
  n_base_total <- nrow(base_dt)
  log_info("Base level rows: ", n_base_total)
  
  miss_base <- setdiff(c(JOIN_KEYS, "delta", "se"), names(base_dt))
  if (length(miss_base)) stop("[FATAL] Base level results missing columns: ", paste(miss_base, collapse = ", "))
  
  base_slim <- base_dt[, c(JOIN_KEYS, "delta", "se"), with = FALSE]
  rm(base_dt); invisible(gc(FALSE))
  
  # Base FULL score names carry a "_raw" suffix (from 02C raw chunk columns);
  # timescale names are the bare score_base_id.
  base_slim[, score_name := gsub("_raw$", "", score_name)]
  base_slim <- base_slim[score_name %chin% ts_score_names]
  setnames(base_slim, c("delta", "se"), c("delta_base", "se_base"))
  log_info("Base rows for sampled scores: ", nrow(base_slim))
  
  # ==============================================================================
  # SECTION 3: MERGE + COMPARISON COLUMNS
  # ==============================================================================
  merged <- merge(base_slim, ts_slim, by = JOIN_KEYS, all = FALSE)
  log_info("Matched rows (present in both): ", nrow(merged),
           " | base total: ", n_base_total, " | timescale total: ", nrow(ts_slim))
  rm(base_slim, ts_slim); invisible(gc(FALSE))
  
  if (!nrow(merged)) stop("[FATAL] No overlapping rows between base and timescale results.")
  
  merged <- merged[is.finite(delta_base) & is.finite(delta_timescale) &
                     is.finite(se_base) & is.finite(se_timescale) &
                     se_base > 0 & se_timescale > 0]
  log_info("Matched rows with finite delta and SE in both: ", nrow(merged))
  
  merged[, delta_diff     := delta_timescale - delta_base]
  merged[, delta_abs_diff := abs(delta_diff)]
  merged[, sign_agree     := sign(delta_base) == sign(delta_timescale)]
  merged[, se_diff        := se_timescale - se_base]
  
  cat("========== OVERALL COMPARISON: BASE vs. TIMESCALE level results ==========\n")
  cat(sprintf("N matched scores:                 %d\n", nrow(merged)))
  cat(sprintf("Correlation of delta (base, ts):  %.4f\n", cor(merged$delta_base, merged$delta_timescale)))
  cat(sprintf("Mean delta_base:                  %.5f\n", mean(merged$delta_base)))
  cat(sprintf("Mean delta_timescale:             %.5f\n", mean(merged$delta_timescale)))
  cat(sprintf("Mean (timescale - base) diff:     %.5f\n", mean(merged$delta_diff)))
  cat(sprintf("Median abs diff:                  %.5f\n", median(merged$delta_abs_diff)))
  cat(sprintf("Max abs diff:                     %.5f\n", max(merged$delta_abs_diff)))
  cat(sprintf("Pct rows with SAME sign delta:    %.1f%%\n", 100 * mean(merged$sign_agree)))
  cat(sprintf("Mean se_base: %.5f | Mean se_timescale: %.5f\n\n",
              mean(merged$se_base), mean(merged$se_timescale)))
  
  n_sign_disagree <- merged[sign_agree == FALSE, .N]
  if (n_sign_disagree > 0) {
    log_warn(n_sign_disagree, " rows (", round(100 * n_sign_disagree / nrow(merged), 2),
             "%) have opposite-sign delta between base and timescale.")
  }
  
  fwrite(merged, OUT_CSV)
  log_info("Wrote matched comparison CSV: ", OUT_CSV)
  
  # ==============================================================================
  # SECTION 4: FORMAL SUMMARY TABLE (overall + single-factor strata)
  # ==============================================================================
  summarize_stratum <- function(d) {
    ccc <- .safe_ccc(d$delta_base, d$delta_timescale)
    data.table(
      n                = nrow(d),
      pearson_r        = cor(d$delta_base, d$delta_timescale),
      ccc              = ccc$rho_c,
      ccc_lo           = ccc$lower,
      ccc_hi           = ccc$upper,
      mean_delta_base  = mean(d$delta_base),
      mean_delta_ts    = mean(d$delta_timescale),
      mean_diff        = mean(d$delta_diff),
      mean_abs_diff    = mean(d$delta_abs_diff),
      pct_same_sign    = 100 * mean(d$sign_agree),
      pct_sign_flip    = 100 * mean(!d$sign_agree),
      se_ratio_base_ts = mean(d$se_base / d$se_timescale)
    )
  }
  
  log_info("Building summary table (CCC per stratum; may take a few minutes)...")
  overall       <- summarize_stratum(merged)[, stratum := "Overall"]
  by_cutoff     <- merged[, summarize_stratum(.SD), by = cutoff][,      stratum := paste0("Cutoff: ",      cutoff)]
  by_model      <- merged[, summarize_stratum(.SD), by = model_type][,  stratum := paste0("Model: ",       model_type)]
  by_cf         <- merged[, summarize_stratum(.SD), by = cf_scenario][, stratum := paste0("CF scenario: ", cf_scenario)]
  by_score_type <- merged[, summarize_stratum(.SD), by = score_type][,  stratum := paste0("Score type: ",  score_type)]
  
  comparison_table <- rbindlist(
    list(overall, by_cutoff, by_model, by_cf, by_score_type),
    use.names = TRUE, fill = TRUE
  )
  comparison_table[, c("cutoff", "model_type", "cf_scenario", "score_type") := NULL]
  setcolorder(comparison_table, "stratum")
  
  cat("\n========== FORMAL COMPARISON TABLE (overall + single-factor strata) ==========\n")
  print(comparison_table)
  
  fwrite(comparison_table, TABLE_CSV)
  log_info("Wrote summary table CSV: ", TABLE_CSV)
  
} else {
  
  # ----------------------------------------------------------------------------
  # Cached path: read the existing matched comparison CSV (Sections 1-4 skipped)
  # ----------------------------------------------------------------------------
  log_info("Reading cached comparison CSV: ", OUT_CSV)
  merged <- fread(OUT_CSV,
                  select = c("score_type", "model_type", "cf_scenario",
                             "delta_base", "delta_timescale",
                             "se_base", "se_timescale"))
  log_info("Cached rows: ", nrow(merged), " (summary table CSV left as is: ", TABLE_CSV, ")")
}

# ==============================================================================
# SECTION 5: FIGURE CONSTANTS + THEME (copied from 05E for identical styling)
# ==============================================================================
FIG_DPI        <- 300L
FIG_W          <- 12.4
FIG_H_CORR_2x2 <- 8.4

SCORE_TYPE_LEVELS <- c("continuous", "tertile", "quartile", "quintile", "median")
SCORE_TYPE_LABELS <- c("Continuous", "Tertile",  "Quartile", "Quintile", "Median")
MODEL_LABELS      <- c("basic" = "Basic", "expanded" = "Expanded")
CF_LABELS         <- c("min_obs" = "Min-Obs", "min_max" = "Min-Max")

theme_ipw <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      legend.position    = "bottom",
      legend.box         = "vertical",
      legend.box.just    = "center",
      legend.box.spacing = unit(0.2, "lines"),
      legend.margin      = margin(t = 0, r = 0, b = 2, l = 0),
      legend.title       = element_text(size = base_size),
      legend.text        = element_text(size = base_size - 1),
      
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      strip.background   = element_rect(fill = "white", colour = "black", linewidth = 0.5),
      strip.text         = element_text(face = "plain", size = base_size),
      plot.background    = element_rect(fill = "white", color = NA),
      
      plot.margin        = margin(t = 8, r = 8, b = 4, l = 8),
      panel.spacing      = unit(0.5, "lines"),
      panel.grid.major   = element_blank(),
      panel.grid.minor   = element_blank(),
      
      axis.text          = element_text(size = base_size - 0.5),
      axis.title         = element_text(size = base_size),
      axis.title.x       = element_text(margin = margin(t = 6)),
      axis.title.y       = element_text(margin = margin(r = 6))
    )
}

.save_fig <- function(plot, dir, stub, width, height) {
  if (is.null(plot)) {
    log_warn("Skipping NULL plot: ", stub)
    return(invisible(NULL))
  }
  png_path <- fs::path(dir, paste0(stub, ".png"))
  pdf_path <- fs::path(dir, paste0(stub, ".pdf"))
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = FIG_DPI, bg = "white", create.dir = TRUE)
  ggplot2::ggsave(pdf_path, plot = plot, width = width, height = height,
                  device = grDevices::cairo_pdf, bg = "white", create.dir = TRUE)
  log_info("Saved: ", basename(png_path), " + ", basename(pdf_path))
  invisible(NULL)
}

.coerce_factors <- function(df) {
  df |>
    dplyr::mutate(
      score_type  = factor(score_type,  levels = SCORE_TYPE_LEVELS, labels = SCORE_TYPE_LABELS),
      cf_scenario = factor(cf_scenario, levels = c("min_obs", "min_max")),
      model_type  = factor(model_type,  levels = c("basic", "expanded"))
    )
}

.compute_limits <- function(df, x_col, y_col) {
  df <- df |> dplyr::filter(is.finite(.data[[x_col]]), is.finite(.data[[y_col]]))
  x_range <- range(df[[x_col]], na.rm = TRUE)
  y_range <- range(df[[y_col]], na.rm = TRUE)
  dx <- diff(x_range); dy <- diff(y_range)
  list(
    x_limits = c(x_range[1] - 0.02 * dx, x_range[2] + 0.02 * dx),
    y_limits = c(y_range[1] - 0.10 * dy, y_range[2] + 0.10 * dy)
  )
}

# Annotation: Pearson's r + Lin's CCC + n per (cf_scenario x model_type) panel
.build_corr_ann <- function(df, x_col, y_col) {
  df |>
    dplyr::group_by(cf_scenario_label, model_type) |>
    dplyr::group_modify(~ {
      x  <- .x[[x_col]]
      y  <- .x[[y_col]]
      ok <- is.finite(x) & is.finite(y)
      n  <- sum(ok)
      r  <- if (n > 1L) cor(x[ok], y[ok]) else NA_real_
      ccc <- .safe_ccc(x, y)
      dplyr::tibble(n = n, r = r, rho_c = ccc$rho_c,
                    ccc_lower = ccc$lower, ccc_upper = ccc$upper, c_b = ccc$c_b)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      fmt_r   = ifelse(round(r, 4) >= 1,     "> 0.9999", sprintf("= %.4f", r)),
      fmt_ccc = ifelse(round(rho_c, 4) >= 1, "> 0.9999", sprintf("= %.4f", rho_c)),
      label = dplyr::case_when(
        is.finite(r) & is.finite(rho_c) ~ sprintf(
          "atop(\"r %s, ccc %s\", \"n = %s\")",
          fmt_r, fmt_ccc, scales::label_comma()(n)
        ),
        is.finite(r) ~ sprintf(
          "atop(\"r %s, ccc = NA\", \"n = %s\")",
          fmt_r, scales::label_comma()(n)
        ),
        TRUE ~ sprintf("atop(\"r = NA, ccc = NA\", \"n = %s\")", scales::label_comma()(n))
      )
    )
}

# 2x2 correlation scatter (rows = cf_scenario, cols = model_type; NPG score colours)
.make_corr_2x2 <- function(df, x_col, y_col, x_lab, y_lab) {
  df <- df |>
    dplyr::filter(is.finite(.data[[x_col]]), is.finite(.data[[y_col]])) |>
    .coerce_factors() |>
    dplyr::mutate(
      cf_scenario_label = factor(cf_scenario,
                                 levels = c("min_obs", "min_max"),
                                 labels = CF_LABELS)
    )
  if (!nrow(df)) return(NULL)
  
  lim    <- .compute_limits(df, x_col, y_col)
  ann_df <- .build_corr_ann(df, x_col, y_col)
  
  log_info("  Panel annotations (", x_col, " vs ", y_col, "):")
  print(as.data.frame(ann_df[, c("cf_scenario_label", "model_type", "n", "r", "rho_c",
                                 "ccc_lower", "ccc_upper", "c_b")]))
  
  ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], colour = score_type)) +
    geom_point(alpha = 0.7, size = 0.7) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    facet_grid(rows = vars(cf_scenario_label), cols = vars(model_type),
               labeller = labeller(model_type = MODEL_LABELS)) +
    scale_colour_npg(name = "Score type") +
    scale_x_continuous(limits = lim$x_limits) +
    scale_y_continuous(limits = lim$y_limits) +
    coord_cartesian(expand = FALSE) +
    geom_label(
      data  = ann_df,
      aes(x = -Inf, y = Inf, label = label),
      inherit.aes = FALSE, hjust = -0.05, vjust = 1.1,
      size = 2.5, label.size = 0,
      label.padding = unit(0.1,  "lines"),
      label.r       = unit(0.05, "lines"),
      fill          = scales::alpha("white", 0.85),
      parse         = TRUE
    ) +
    labs(x = x_lab, y = y_lab) +
    theme_ipw(base_size = 9)
}

# ==============================================================================
# SECTION 6: FIGURES
# ==============================================================================
#plot_df <- as.data.frame(merged[, .(score_type, model_type, cf_scenario,
#                                    delta_base, delta_timescale,
#                                    se_base, se_timescale)])
#rm(merged); invisible(gc(FALSE))

#log_info("[Fig 1] Level delta correlation: current age vs years since baseline")
#p_delta <- .make_corr_2x2(
 # plot_df, "delta_base", "delta_timescale",
#  x_lab = "Δ (Age as the time scale)",
 # y_lab = "Δ (Years since baseline as the time scale)"
#)
#.save_fig(p_delta, FIG_DIR, "Fig_alt_level_delta_corr", FIG_W, FIG_H_CORR_2x2)
#rm(p_delta); invisible(gc(FALSE))

#log_info("[Fig 2] Level SE correlation: current age vs years since baseline")
#p_se <- .make_corr_2x2(
 # plot_df, "se_base", "se_timescale",
#  x_lab = "SE(Δ) (Age as the time scale)",
#  y_lab = "SE(Δ) (Years since baseline as the time scale)"
#)
#.save_fig(p_se, FIG_DIR, "Fig_alt_level_se_corr", FIG_W, FIG_H_CORR_2x2)

#log_info("Stage 04E (alt level figures) complete.")



# ==============================================================================
# SECTION 6: FIGURES
# ==============================================================================
plot_df <- as.data.frame(merged[, .(score_type, model_type, cf_scenario,
                                    delta_base, delta_timescale,
                                    se_base, se_timescale)])
rm(merged); invisible(gc(FALSE))

log_info("[Fig 1] Level delta correlation: current age vs years since baseline")
p_delta <- .make_corr_2x2(
  plot_df, "delta_base", "delta_timescale",
  x_lab = "Δ (Age as the time scale)",
  y_lab = "Δ (Years since baseline as the time scale)"
)

log_info("[Fig 2] Level SE correlation: current age vs years since baseline")
p_se <- .make_corr_2x2(
  plot_df, "se_base", "se_timescale",
  x_lab = "SE(Δ) (Age as the time scale)",
  y_lab = "SE(Δ) (Years since baseline as the time scale)"
)

p_combined <- p_delta + p_se +
  patchwork::plot_layout(ncol = 2)

.save_fig(
  p_combined,
  FIG_DIR,
  "Fig_alt_level_delta_and_se_corr",
  width = 20,
  height = 8.4
)

rm(p_delta, p_se, p_combined)
invisible(gc(FALSE))
