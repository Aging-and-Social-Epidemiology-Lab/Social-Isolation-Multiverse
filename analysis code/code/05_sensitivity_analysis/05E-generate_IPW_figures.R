#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 05_sensitivity_analysis/05E-generate_IPW_figures.R
##
## ROLE
##   SGE TASK-ARRAY SCRIPT (tasks 1–11). Each task loads only its required
##   input file(s) and produces exactly one figure (PNG + PDF).
##
## JOB MAP
##   ── FAMILY A: Weight Diagnostics (from 05B cached summaries) ──────────────
##    1 → Fig A1: Participant-level IPW density by year       (weight_by_year)
##    2 → Fig A2: Per-score mean IPW density 1×2             (weight_summary)
##    3 → Fig A3: Per-score SD  IPW density 1×2             (weight_summary)
##   ── FAMILY B: Sensitivity Figures (from 05D preprocessed) ─────────────────
##    4 → Fig B1: Level  Δ–SE hexbin 2×2, min_obs           (preprocessed_level)
##    5 → Fig B2: Level  Δ–SE hexbin 2×2, min_max           (preprocessed_level)
##    6 → Fig B3: Decline Δ–SE hexbin 2×2, min_obs          (preprocessed_decline)
##    7 → Fig B4: Decline Δ–SE hexbin 2×2, min_max          (preprocessed_decline)
##    8 → Fig B5: Level  Δ  correlation 2×2                 (preprocessed_level)
##    9 → Fig B6: Level  SE correlation 2×2                 (preprocessed_level)
##   10 → Fig B7: Decline Δ  correlation 2×2                (preprocessed_decline)
##   11 → Fig B8: Decline SE correlation 2×2                (preprocessed_decline)
##
## PREPROCESSING BLOCK
##   A self-contained block (RUN_PREPROCESSING flag) builds the two cached
##   weight summary files from the 05B weight chunks. Set to FALSE (default)
##   once ipw_weight_summary.rds and ipw_weight_by_year.rds exist on disk.
##   Can be commented out entirely thereafter.
##
## PIPELINE / CONFIG (CENTRALIZED)
##   • config/paths.yml           (raw inputs + stage outputs)
##   • config/analysis_params.yml (optional; compression settings)
##   • code/utils/io_helpers.R    (standardized pathing, I/O, logging)
##
## REQUIRED ENVIRONMENT VARIABLES
##   • MULTIVERSE_CODE_ROOT
##
## OPTIONAL RUNTIME TOGGLES (ENV VARS)
##   • IPW_SHOW_TITLES : logical; add ggtitle() to figures (default: FALSE)
##   • IPW_USE_LOG_X   : logical; log10 x-axis for weight density plots (default: TRUE)
##   • IPW_YEAR_MIN    : integer; earliest year for weight-by-year plot (default: 2012)
##   • NWORKERS        : integer; parallel workers used ONLY inside the
##                       preprocessing block (defaults to NSLOTS → detectCores())
##
## INPUTS (configured via config/paths.yml stage_05 keys)
##   • weight_summary      → ipw_weight_summary.rds
##   • weight_by_year      → ipw_weight_by_year.rds
##   • preprocessed_level  → ipw_preprocessed_level.rds
##   • preprocessed_decline→ ipw_preprocessed_decline.rds
##
## OUTPUTS (stage_05 figures_weights / figures_sensitivity)
##   Family A:
##     Fig_IPW_density_by_year_participant_mean.(png/pdf)
##     Fig_IPW_score_mean_density_1x2.(png/pdf)
##     Fig_IPW_score_sd_density_1x2.(png/pdf)
##   Family B:
##     Fig_IPW_level_delta_se_compare_min_obs.(png/pdf)
##     Fig_IPW_level_delta_se_compare_min_max.(png/pdf)
##     Fig_IPW_decline_delta_se_compare_min_obs.(png/pdf)
##     Fig_IPW_decline_delta_se_compare_min_max.(png/pdf)
##     Fig_IPW_level_delta_corr.(png/pdf)
##     Fig_IPW_level_se_corr.(png/pdf)
##     Fig_IPW_decline_delta_corr.(png/pdf)
##     Fig_IPW_decline_se_corr.(png/pdf)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(grid)
  library(hexbin)
  library(fs)
  library(ggsci)
  library(parallel)
  library(future)
  library(furrr)
  library(epiR)
})

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

io_path <- fs::path(code_root, "utils", "io_helpers.R")
if (!fs::file_exists(io_path)) stop("[FATAL] io_helpers.R not found: ", io_path)
source(io_path)

# -----------------------
# Load YAML configurations
# -----------------------
PATHS  <- load_paths()
PARAMS <- load_params()

# -----------------------
# Task ID
# -----------------------
get_task_id <- function() {
  tid <- Sys.getenv("SGE_TASK_ID", unset = "")
  if (!nzchar(tid)) {
    args <- commandArgs(trailingOnly = TRUE)
    tid  <- if (length(args) >= 1L) args[1] else ""
  }
  suppressWarnings(as.integer(tid))
}

TASK_ID <- get_task_id()
if (is.na(TASK_ID) || TASK_ID < 1L || TASK_ID > 11L) {
  stop("[FATAL] TASK_ID must be 1–11. Got: ", TASK_ID)
}
log_info("Stage 05E | Task=", TASK_ID)

# -----------------------
# Paths (resolved upfront; each task uses only what it needs)
# -----------------------
WEIGHTS_DIR    <- get_path("stage_05", "weights_chunks",       paths = PATHS)
WEIGHT_SUMMARY <- get_path("stage_05", "weight_summary",       paths = PATHS)
WEIGHT_BY_YEAR <- get_path("stage_05", "weight_by_year",       paths = PATHS)
PRE_LEVEL      <- get_path("stage_05", "preprocessed_level",   paths = PATHS)
PRE_DECLINE    <- get_path("stage_05", "preprocessed_decline", paths = PATHS)
FIG_WEIGHTS    <- get_path("stage_05", "figures_weights",      paths = PATHS, create_dir = TRUE)
FIG_SENS       <- get_path("stage_05", "figures_sensitivity",  paths = PATHS, create_dir = TRUE)

# ==============================================================================
# PREPROCESSING BLOCK ─────────────────────────────────────────────────────────
# Run ONCE after 05B completes to build the two cached summary files.
# Set RUN_PREPROCESSING <- TRUE the first time only.
# Leave FALSE (or comment out this entire block) once the files exist.
# ==============================================================================
RUN_PREPROCESSING <- FALSE   # ← set TRUE to regenerate; FALSE once files exist

if (RUN_PREPROCESSING) {
  
  .compress <- "xz"
  if (!is.null(PARAMS$computation$io$compression) &&
      nzchar(PARAMS$computation$io$compression)) {
    .compress <- PARAMS$computation$io$compression
  }
  
  NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NWORKERS", "")))
  if (is.na(NWORKERS) || NWORKERS < 1L)
    NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", "")))
  if (is.na(NWORKERS) || NWORKERS < 1L)
    NWORKERS <- max(1L, parallel::detectCores(logical = FALSE))
  log_info("[PREPROC] NWORKERS=", NWORKERS)
  
  .classify_score_type_pre <- function(score_names) {
    dplyr::case_when(
      grepl("tertile_binary",  score_names) ~ "Tertile",
      grepl("quartile_binary", score_names) ~ "Quartile",
      grepl("quintile_binary", score_names) ~ "Quintile",
      grepl("median_binary",   score_names) ~ "Median",
      grepl("std",             score_names) ~ "Continuous",
      TRUE                                  ~ "Unknown"
    )
  }
  
  weight_files <- as.character(fs::dir_ls(
    WEIGHTS_DIR, regexp = "ipw_weights_chunk_\\d{4}\\.rds", type = "file"
  ))
  if (!length(weight_files)) stop("[PREPROC] No weight chunk files found: ", WEIGHTS_DIR)
  log_info("[PREPROC] Found ", length(weight_files), " weight chunk files.")
  
  Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
             BLIS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
  
  cl_w <- parallel::makeCluster(NWORKERS)
  future::plan(future::cluster, workers = cl_w)
  on.exit({
    try(future::plan(future::sequential), silent = TRUE)
    try(parallel::stopCluster(cl_w),      silent = TRUE)
  }, add = TRUE)
  options(future.globals.maxSize     = 1000L * 1024L^2,
          future.globals.onReference = "ignore",
          future.rng.onMisuse        = "ignore")
  
  .read_weight_chunk_w <- function(fp) {
    obj <- tryCatch(readRDS(fp), error = function(e) NULL)
    if (is.null(obj)) return(NULL)
    w <- if (is.list(obj) && "weights_long" %in% names(obj)) obj$weights_long
    else if (is.data.frame(obj) || data.table::is.data.table(obj)) obj
    else return(NULL)
    if (!data.table::is.data.table(w)) data.table::setDT(w)
    w[, hhidpn := as.character(hhidpn)]
    w[, year   := suppressWarnings(as.integer(year))]
    ipw_cols <- grep("^ipw_final_", names(w), value = TRUE)
    if (!length(ipw_cols)) return(NULL)
    summ <- data.table::rbindlist(lapply(ipw_cols, function(col) {
      x <- w[[col]]; x <- x[is.finite(x)]
      if (!length(x)) return(NULL)
      data.table::data.table(score=col, mean=mean(x), sd=sd(x), min=min(x), max=max(x), n=length(x))
    }), use.names=TRUE, fill=TRUE)
    tmp <- w[, c("hhidpn","year",ipw_cols), with=FALSE]
    tmp[, row_sum := rowSums(.SD, na.rm=TRUE), .SDcols=ipw_cols]
    tmp[, row_n   := rowSums(!is.na(.SD)),      .SDcols=ipw_cols]
    agg <- tmp[!is.na(year),
               .(sum_ipw=sum(row_sum,na.rm=TRUE), n_ipw=sum(row_n,na.rm=TRUE)),
               by=.(hhidpn,year)]
    list(summ=summ, agg=agg)
  }
  
  results <- furrr::future_map(
    as.list(weight_files), .read_weight_chunk_w,
    .options = furrr::furrr_options(seed=TRUE, packages="data.table",
                                    globals=".read_weight_chunk_w")
  )
  results <- Filter(Negate(is.null), results)
  log_info("[PREPROC] Read ", length(results), " / ", length(weight_files), " chunks.")
  try(future::plan(future::sequential), silent=TRUE)
  try(parallel::stopCluster(cl_w),      silent=TRUE)
  
  ipw_summary <- data.table::rbindlist(
    Filter(Negate(is.null), lapply(results, `[[`, "summ")), use.names=TRUE, fill=TRUE
  )
  if (any(duplicated(ipw_summary$score))) {
    ipw_summary <- ipw_summary[,
                               .(mean=mean(mean,na.rm=TRUE), sd=mean(sd,na.rm=TRUE),
                                 min=min(min,na.rm=TRUE),   max=max(max,na.rm=TRUE), n=sum(n,na.rm=TRUE)),
                               by=.(score)
    ]
  }
  ipw_summary[, score_type := .classify_score_type_pre(score)]
  
  weight_by_year_dt <- data.table::rbindlist(
    Filter(Negate(is.null), lapply(results, `[[`, "agg")), use.names=TRUE, fill=TRUE
  )
  weight_by_year_dt <- weight_by_year_dt[,
                                         .(sum_ipw=sum(sum_ipw), n_ipw=sum(n_ipw)), by=.(hhidpn,year)
  ]
  weight_by_year_dt <- weight_by_year_dt[n_ipw > 0]
  weight_by_year_dt[, ipw_mean := sum_ipw / n_ipw]
  
  rm(results); gc(FALSE)
  
  fs::dir_create(fs::path_dir(WEIGHT_SUMMARY), recurse=TRUE)
  fs::dir_create(fs::path_dir(WEIGHT_BY_YEAR),  recurse=TRUE)
  write_rds_safe(ipw_summary,       WEIGHT_SUMMARY, compress=.compress, validate=TRUE, verbose=TRUE)
  write_rds_safe(weight_by_year_dt, WEIGHT_BY_YEAR,  compress=.compress, validate=TRUE, verbose=TRUE)
  
  log_info("[PREPROC] Saved weight_summary  (", nrow(ipw_summary),       " scores)")
  log_info("[PREPROC] Saved weight_by_year  (", nrow(weight_by_year_dt), " participant-year rows)")
  rm(ipw_summary, weight_by_year_dt); gc(FALSE)
}
# ── END PREPROCESSING BLOCK ──────────────────────────────────────────────────

# ==============================================================================
# SECTION 1: CONSTANTS + FIGURE DIMENSIONS
# ==============================================================================

HEX_BINS        <- 40L     # ~419K pts/panel in IPW subset (~5% of full multiverse)
FIG_DPI         <- 300L
FIG_W           <- 12.4    # matches 04B primary figures
FIG_H_HEX_2x2  <- 8.4      # 2×2 hexbin (two mode rows × two model cols)
FIG_H_CORR_2x2 <- 8.4      # 2×2 correlation scatter
FIG_H_DENSITY  <- 4.0      # 1×2 score-type density panels
FIG_H_YEAR     <- 5.0      # single-panel year density ridges

SHOW_TITLES <- as.logical(Sys.getenv("IPW_SHOW_TITLES", "FALSE"))
USE_LOG_X   <- as.logical(Sys.getenv("IPW_USE_LOG_X",   "TRUE"))
YEAR_MIN    <- suppressWarnings(as.integer(Sys.getenv("IPW_YEAR_MIN", "2012")))
if (!is.finite(YEAR_MIN)) YEAR_MIN <- 2012L

SCORE_TYPE_LEVELS <- c("continuous", "tertile", "quartile", "quintile", "median")
SCORE_TYPE_LABELS <- c("Continuous", "Tertile",  "Quartile", "Quintile", "Median")
MODEL_LABELS      <- c("basic" = "Basic", "expanded" = "Expanded")
CF_LABELS         <- c("min_obs" = "Min-Obs", "min_max" = "Min-Max")
MODE_LEVELS       <- c("unweighted", "ipw")
MODE_LABELS       <- c("unweighted" = "Unweighted", "ipw" = "IPW-weighted")

# ==============================================================================
# SECTION 2: SHARED THEME + HELPERS
# ==============================================================================

# Single shared theme — matches 04B styling with two corrections:
#   • strip.text face = "plain" (user preference; 04B uses "bold")
#   • legend.title / legend.text restored (were missing in 04B post-migration)
#   • No legend box / border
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

# Save PNG + PDF with automatic directory creation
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

# Coerce factor levels for sensitivity data
.coerce_ipw_factors <- function(df) {
  df |>
    dplyr::mutate(
      score_type  = factor(score_type,  levels = SCORE_TYPE_LEVELS,
                           labels = SCORE_TYPE_LABELS),
      cf_scenario = factor(cf_scenario, levels = c("min_obs", "min_max")),
      model_type  = factor(model_type,  levels = c("basic", "expanded"))
    )
}

# Hexbin geometry (count fill)
.hex_logcount <- function(bins = HEX_BINS) {
  geom_hex(
    bins    = bins,
    mapping = aes(x = delta, y = se, fill = after_stat(count)),
    na.rm   = TRUE
  )
}

# Hexbin fill scale
.hex_scale <- function(palette = "plasma") {
  scale_fill_viridis_c(
    option = palette,
    trans  = "log10",
    name   = "Count per hex (log10)",
    guide  = guide_colorbar(
      title.position = "top", title.hjust = 0.5,
      barwidth       = unit(4, "cm"), barheight = unit(0.25, "cm"),
      label.position = "bottom", ticks.colour = NA
    )
  )
}

# Axis limits with padding
.compute_limits <- function(df, x_col = "delta", y_col = "se") {
  df <- df |> dplyr::filter(is.finite(.data[[x_col]]), is.finite(.data[[y_col]]))
  x_range <- range(df[[x_col]], na.rm = TRUE)
  y_range <- range(df[[y_col]], na.rm = TRUE)
  dx <- diff(x_range); dy <- diff(y_range)
  list(
    x_limits = c(x_range[1] - 0.02 * dx, x_range[2] + 0.02 * dx),
    y_limits = c(y_range[1] - 0.10 * dy, y_range[2] + 0.10 * dy)
  )
}

# Annotation data frame for 2×2 hexbin (one label per mode × model_type cell)
.build_hex_ann <- function(df) {
  df |>
    dplyr::group_by(mode, model_type) |>
    dplyr::summarise(
      delta_min = min(delta, na.rm = TRUE),
      delta_max = max(delta, na.rm = TRUE),
      se_min    = min(se,    na.rm = TRUE),
      se_max    = max(se,    na.rm = TRUE),
      .groups   = "drop"
    ) |>
    dplyr::mutate(
      label = sprintf(
        "atop(Delta*\": [%.3f, %.3f]\", \"SE\"*\": [%.3f, %.3f]\")",
        delta_min, delta_max, se_min, se_max
      )
    )
}

# Annotation data frame for 2×2 correlation (one label per cf_scenario × model_type cell)
# Safe CCC helper: returns list(rho_c, lower, upper) or NAs on failure/degenerate input
# Safe CCC helper: returns list(rho_c, lower, upper, c_b) or NAs on failure/degenerate input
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

# Annotation data frame for 2×2 correlation (one label per cf_scenario × model_type cell)
# Reports both Pearson's r (linear association) and Lin's CCC (agreement with the
# line of identity), since the two answer different questions -- r is insensitive
# to systematic shifts between unweighted and IPW-weighted estimates, CCC is not.
# Annotation data frame for 2×2 correlation (one label per cf_scenario × model_type cell)
# Reports Pearson's r (linear association), Lin's CCC (agreement with the line of
# identity), and Lin's bias correction factor C.b (deviation of the best-fit line
# from the 45-degree line; C.b = 1 indicates no such deviation; Lin 1989, p.258).
# r is insensitive to systematic shifts between unweighted and IPW-weighted
# estimates -- CCC and C.b are not.
# Annotation data frame for 2×2 correlation (one label per cf_scenario × model_type cell)
# Reports Pearson's r (linear association) and Lin's CCC (agreement with the line
# of identity), since r is insensitive to systematic shifts between unweighted and
# IPW-weighted estimates while CCC is not.
.build_corr_ann <- function(df, x_col, y_col) {
  df |>
    dplyr::group_by(cf_scenario_label, model_type) |>
    dplyr::group_modify(~ {
      x  <- .x[[x_col]]
      y  <- .x[[y_col]]
      ok <- is.finite(x) & is.finite(y)
      n  <- sum(ok)
      
      r <- if (n > 1L) cor(x[ok], y[ok]) else NA_real_
      ccc <- .safe_ccc(x, y)
      
      dplyr::tibble(n = n, r = r, rho_c = ccc$rho_c,
                    ccc_lower = ccc$lower, ccc_upper = ccc$upper,
                    c_b = ccc$c_b)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      label = dplyr::case_when(
        is.finite(r) & is.finite(rho_c) ~ sprintf(
          "atop(\"r = %.3f, ccc = %.3f\", \"n = %s\")",
          r, rho_c, scales::label_comma()(n)
        ),
        is.finite(r) ~ sprintf(
          "atop(\"r = %.3f, ccc = NA\", \"n = %s\")",
          r, scales::label_comma()(n)
        ),
        TRUE ~ sprintf("atop(\"r = NA, ccc = NA\", \"n = %s\")", scales::label_comma()(n))
      )
    )
}

# Load + validate a preprocessed sensitivity file
.load_preprocessed <- function(path, label) {
  if (!fs::file_exists(path))
    stop("[FATAL] Preprocessed file not found: ", path)
  df <- tryCatch(readRDS(path),
                 error = function(e) stop("[FATAL] Cannot read: ", path, "\n", e$message))
  if (is.null(df) || !nrow(df))
    stop("[FATAL] Empty preprocessed file: ", path)
  needed <- c("model_type", "cf_scenario", "score_type",
              "delta_ipw", "delta_unweighted", "se_ipw", "se_unweighted")
  miss <- setdiff(needed, names(df))
  if (length(miss))
    stop("[FATAL] [", label, "] Missing columns: ", paste(miss, collapse = ", "))
  df
}

# x-axis scale (log10 or linear) for weight density plots
.scale_x_ipw <- function() {
  if (isTRUE(USE_LOG_X)) ggplot2::scale_x_log10() else ggplot2::scale_x_continuous()
}

# ==============================================================================
# SECTION 3: FAMILY A — WEIGHT DIAGNOSTIC FIGURES (Tasks 1–3)
# ==============================================================================

# Task 1: Participant-level IPW by year (scaled density ridges, NPG year colors)
run_task_1 <- function() {
  log_info("[Task 1] Fig A1: Participant-level IPW density by year")
  
  if (!fs::file_exists(WEIGHT_BY_YEAR))
    stop("[FATAL] weight_by_year not found: ", WEIGHT_BY_YEAR,
         "\n  Run preprocessing block first (RUN_PREPROCESSING <- TRUE).")
  
  wby <- data.table::as.data.table(readRDS(WEIGHT_BY_YEAR))
  ipw_pt <- wby[year >= YEAR_MIN, .(hhidpn, year, ipw = ipw_mean)]
  log_info("  weight_by_year: ", nrow(ipw_pt), " rows | years: ",
           paste(sort(unique(ipw_pt$year)), collapse = ", "))
  
  x_limits  <- c(0.80, 1.25)
  yrs       <- sort(unique(ipw_pt$year))
  yr_counts <- table(ipw_pt$year)
  max_n     <- max(as.numeric(yr_counts))
  
  dens_dt <- data.table::rbindlist(lapply(yrs, function(yr) {
    vals    <- ipw_pt$ipw[ipw_pt$year == yr]
    vals    <- vals[is.finite(vals)]
    if (length(vals) < 2L) return(NULL)
    d       <- density(vals, from = x_limits[1], to = x_limits[2], n = 512L)
    n_ratio <- as.numeric(yr_counts[as.character(yr)]) / max_n
    data.table::data.table(year = yr, x = d$x, y = d$y / max(d$y) * n_ratio)
  }), use.names = TRUE)
  dens_dt[, year := factor(year)]
  
  finite_ipw <- ipw_pt$ipw[is.finite(ipw_pt$ipw)]
  ann <- sprintf("Range: [%.4f, %.4f]", min(finite_ipw), max(finite_ipw))
  
  p <- ggplot(dens_dt, aes(x = x, y = y, colour = year)) +
    geom_line(linewidth = 0.9) +
    annotate("text", x = Inf, y = Inf, label = ann,
             hjust = 1.05, vjust = 1.5, size = 3.0) +
    coord_cartesian(xlim = x_limits) +
    labs(x = "Participant-level mean IPW", y = "Scaled density", colour = "Year") +
    scale_colour_npg() +
    theme_ipw(base_size = 9) +
    theme(legend.position = "right")
  
  if (SHOW_TITLES)
    p <- p + ggtitle("Participant-level IPW by Year (peak \u221d #participants)")
  
  .save_fig(p, FIG_WEIGHTS, "Fig_IPW_density_by_year_participant_mean", FIG_W, FIG_H_YEAR)
}

# Shared helper for Tasks 2–3: 1×2 density (Overall | By score type)
.make_score_density <- function(df, value_col, xlab_base, title_label = NULL) {
  df <- as.data.frame(df) |>
    dplyr::filter(is.finite(.data[[value_col]])) |>
    dplyr::mutate(score_type = factor(score_type, levels = c(SCORE_TYPE_LABELS, "Unknown")))
  
  if (isTRUE(USE_LOG_X)) df <- df |> dplyr::filter(.data[[value_col]] > 0)
  if (!nrow(df)) return(NULL)
  
  panel_levels <- c("Overall", "By score type")
  df_overall   <- df |> dplyr::mutate(panel = factor("Overall",      levels = panel_levels))
  df_bytype    <- df |>
    dplyr::filter(score_type != "Unknown") |>
    dplyr::mutate(panel = factor("By score type", levels = panel_levels))
  
  r        <- range(df[[value_col]][is.finite(df[[value_col]])])
  ann_text <- paste0("n scores = ", dplyr::n_distinct(df$score), "\n",
                     sprintf("Range: [%.4f, %.4f]", r[1], r[2]))
  ann_df   <- data.frame(panel = factor(panel_levels, levels = panel_levels),
                         label = ann_text, stringsAsFactors = FALSE)
  
  p <- ggplot() +
    geom_density(data = df_overall,
                 aes(x = .data[[value_col]]),
                 linewidth = 0.9, fill = "grey80", colour = "black", alpha = 0.85) +
    geom_density(data = df_bytype,
                 aes(x = .data[[value_col]], colour = score_type, fill = score_type),
                 linewidth = 0.9, alpha = 0.22) +
    facet_grid(. ~ panel) +
    .scale_x_ipw() +
    scale_fill_npg(  name = "Score type", drop = TRUE) +
    scale_colour_npg(name = "Score type", drop = TRUE) +
    geom_text(data = ann_df, aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1.05, vjust = 1.3, size = 3.0) +
    labs(x = paste0(xlab_base, if (USE_LOG_X) " (log10)" else ""), y = "Density") +
    theme_ipw(base_size = 8)
  
  if (!is.null(title_label)) p <- p + ggtitle(title_label)
  p
}

# Task 2: Per-score mean IPW density 1×2
run_task_2 <- function() {
  log_info("[Task 2] Fig A2: Per-score mean IPW density 1×2")
  
  if (!fs::file_exists(WEIGHT_SUMMARY))
    stop("[FATAL] weight_summary not found: ", WEIGHT_SUMMARY,
         "\n  Run preprocessing block first (RUN_PREPROCESSING <- TRUE).")
  
  summ <- data.table::as.data.table(readRDS(WEIGHT_SUMMARY))
  log_info("  weight_summary: ", nrow(summ), " scores")
  
  p <- .make_score_density(summ, "mean", "Per-score mean IPW",
                           if (SHOW_TITLES) "Per-score mean IPW" else NULL)
  .save_fig(p, FIG_WEIGHTS, "Fig_IPW_score_mean_density_1x2", FIG_W, FIG_H_DENSITY)
}

# Task 3: Per-score SD IPW density 1×2
run_task_3 <- function() {
  log_info("[Task 3] Fig A3: Per-score SD IPW density 1×2")
  
  if (!fs::file_exists(WEIGHT_SUMMARY))
    stop("[FATAL] weight_summary not found: ", WEIGHT_SUMMARY,
         "\n  Run preprocessing block first (RUN_PREPROCESSING <- TRUE).")
  
  summ <- data.table::as.data.table(readRDS(WEIGHT_SUMMARY))
  summ <- summ[is.finite(sd) & sd > 0]
  log_info("  weight_summary (finite SD > 0): ", nrow(summ), " scores")
  
  p <- .make_score_density(summ, "sd", "Per-score SD of IPW",
                           if (SHOW_TITLES) "Per-score SD of IPW" else NULL)
  .save_fig(p, FIG_WEIGHTS, "Fig_IPW_score_sd_density_1x2", FIG_W, FIG_H_DENSITY)
}

# ==============================================================================
# SECTION 4: FAMILY B — SENSITIVITY FIGURES (Tasks 4–11)
# ==============================================================================

# ── Hexbin (Tasks 4–7) ────────────────────────────────────────────────────────

# Reshape preprocessed data into long (delta, se) with mode column
.prep_hex_data <- function(df, cf_val) {
  df0 <- df |>
    dplyr::filter(cf_scenario == cf_val) |>
    dplyr::select(model_type, cf_scenario, score_type,
                  delta_unweighted, se_unweighted, delta_ipw, se_ipw)
  
  dplyr::bind_rows(
    df0 |> dplyr::transmute(mode = "unweighted", model_type, cf_scenario, score_type,
                            delta = delta_unweighted, se = se_unweighted),
    df0 |> dplyr::transmute(mode = "ipw",        model_type, cf_scenario, score_type,
                            delta = delta_ipw,        se = se_ipw)
  ) |>
    dplyr::filter(is.finite(delta), is.finite(se)) |>
    .coerce_ipw_factors() |>
    dplyr::mutate(mode = factor(mode, levels = MODE_LEVELS, labels = MODE_LABELS))
}

# 2×2 hexbin plot (rows = mode, cols = model_type)
.make_hex_2x2 <- function(df_plot, x_lab, analysis) {
  if (!nrow(df_plot)) return(NULL)
  
  lim     <- .compute_limits(df_plot)
  ann_df  <- .build_hex_ann(df_plot)
  palette <- if (tolower(analysis) == "level") "plasma" else "viridis"
  
  ggplot(df_plot, aes(x = delta, y = se)) +
    .hex_logcount(bins = HEX_BINS) +
    geom_vline(xintercept = 0, color = "red", linewidth = 0.6, linetype = "dashed") +
    facet_grid(rows = vars(mode), cols = vars(model_type),
               labeller = labeller(model_type = MODEL_LABELS)) +
    .hex_scale(palette = palette) +
    scale_x_continuous(limits = lim$x_limits) +
    scale_y_continuous(limits = lim$y_limits) +
    coord_cartesian(expand = FALSE) +
    geom_label(
      data  = ann_df,
      aes(x = Inf, y = -Inf, label = label),
      hjust = 1.1, vjust = -0.1,
      size  = 3, label.size = 0,
      label.padding = unit(0.15, "lines"),
      label.r       = unit(0.1,  "lines"),
      fill          = scales::alpha("white", 0.8),
      parse         = TRUE
    ) +
    labs(x = x_lab, y = "Theoretical SE(\u0394)") +
    theme_ipw(base_size = 9)
}

# Generic hexbin task runner
.run_hex_task <- function(pre_path, cf_val, analysis, stub) {
  log_info("  Analysis=", analysis, " | cf=", cf_val)
  df      <- .load_preprocessed(pre_path, analysis)
  df_plot <- .prep_hex_data(df, cf_val)
  if (!nrow(df_plot)) {
    log_warn("  No data for cf=", cf_val, " — skipping.")
    return(invisible(NULL))
  }
  cf_lbl <- CF_LABELS[[cf_val]]
  x_lab  <- paste0("Estimated \u0394 (", analysis, ", ", cf_lbl, ")")
  p      <- .make_hex_2x2(df_plot, x_lab, analysis)
  .save_fig(p, FIG_SENS, stub, FIG_W, FIG_H_HEX_2x2)
}

run_task_4  <- function() { log_info("[Task 4]  Fig B1: Level  Δ–SE hexbin, min_obs")
  .run_hex_task(PRE_LEVEL,   "min_obs", "Level",   "Fig_IPW_level_delta_se_compare_min_obs") }

run_task_5  <- function() { log_info("[Task 5]  Fig B2: Level  Δ–SE hexbin, min_max")
  .run_hex_task(PRE_LEVEL,   "min_max", "Level",   "Fig_IPW_level_delta_se_compare_min_max") }

run_task_6  <- function() { log_info("[Task 6]  Fig B3: Decline Δ–SE hexbin, min_obs")
  .run_hex_task(PRE_DECLINE, "min_obs", "Decline", "Fig_IPW_decline_delta_se_compare_min_obs") }

run_task_7  <- function() { log_info("[Task 7]  Fig B4: Decline Δ–SE hexbin, min_max")
  .run_hex_task(PRE_DECLINE, "min_max", "Decline", "Fig_IPW_decline_delta_se_compare_min_max") }


# ── Correlation scatter (Tasks 8–11) ─────────────────────────────────────────

# 2×2 correlation scatter (rows = cf_scenario, cols = model_type; NPG score colors)
.make_corr_2x2 <- function(df, x_col, y_col, x_lab, y_lab) {
  df <- df |>
    dplyr::filter(is.finite(.data[[x_col]]), is.finite(.data[[y_col]])) |>
    .coerce_ipw_factors() |>
    dplyr::mutate(
      cf_scenario_label = factor(cf_scenario,
                                 levels = c("min_obs", "min_max"),
                                 labels = CF_LABELS)
    )
  if (!nrow(df)) return(NULL)
  
  lim    <- .compute_limits(df, x_col, y_col)
  ann_df <- .build_corr_ann(df, x_col, y_col)
  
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

# Generic correlation task runner
.run_corr_task <- function(pre_path, x_col, y_col, x_lab, y_lab, stub, analysis) {
  log_info("  Analysis=", analysis, " | ", x_col, " vs ", y_col)
  df <- .load_preprocessed(pre_path, analysis)
  p  <- .make_corr_2x2(df, x_col, y_col, x_lab, y_lab)
  .save_fig(p, FIG_SENS, stub, FIG_W, FIG_H_CORR_2x2)
}

run_task_8  <- function() { log_info("[Task 8]  Fig B5: Level  Δ  correlation 2×2")
  .run_corr_task(PRE_LEVEL,   "delta_unweighted", "delta_ipw",
                 "Unweighted \u0394",       "IPW-weighted \u0394",
                 "Fig_IPW_level_delta_corr",   "Level") }

run_task_9  <- function() { log_info("[Task 9]  Fig B6: Level  SE correlation 2×2")
  .run_corr_task(PRE_LEVEL,   "se_unweighted", "se_ipw",
                 "Unweighted SE(\u0394)",    "IPW-weighted SE(\u0394)",
                 "Fig_IPW_level_se_corr",      "Level") }

run_task_10 <- function() { log_info("[Task 10] Fig B7: Decline Δ  correlation 2×2")
  .run_corr_task(PRE_DECLINE, "delta_unweighted", "delta_ipw",
                 "Unweighted \u0394",       "IPW-weighted \u0394",
                 "Fig_IPW_decline_delta_corr", "Decline") }

run_task_11 <- function() { log_info("[Task 11] Fig B8: Decline SE correlation 2×2")
  .run_corr_task(PRE_DECLINE, "se_unweighted", "se_ipw",
                 "Unweighted SE(\u0394)",    "IPW-weighted SE(\u0394)",
                 "Fig_IPW_decline_se_corr",    "Decline") }

# ==============================================================================
# SECTION 5: DISPATCH
# ==============================================================================

switch(as.character(TASK_ID),
       "1"  = run_task_1(),
       "2"  = run_task_2(),
       "3"  = run_task_3(),
       "4"  = run_task_4(),
       "5"  = run_task_5(),
       "6"  = run_task_6(),
       "7"  = run_task_7(),
       "8"  = run_task_8(),
       "9"  = run_task_9(),
       "10" = run_task_10(),
       "11" = run_task_11(),
       stop("[FATAL] Unknown TASK_ID: ", TASK_ID)
)

log_info("Stage 05E complete | Task=", TASK_ID)
