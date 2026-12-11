#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 04B-plot_main_results.R
##
## ROLE
##   * Generate Stage 04 figures:
##       (1) Primary Delta vs SE hexbin figures (FULL) with appended histograms (MAIN only)
##       (2) Supplemental Delta vs SE hexbin figures with literature overlays (OVERLAY only)
##       (3) Social isolation count sequence figures (overall + by score type)
##
## JOB MAP (SGE array 1-13)
##   1: MAIN+HIST   Level   min_obs   FULL-only
##   2: MAIN+HIST   Level   min_max   FULL-only
##   3: MAIN+HIST   Decline min_obs   FULL-only
##   4: MAIN+HIST   Decline min_max   FULL-only
##   5: OVERLAY     Level   min_obs   FULL hex + LIT points (no histogram)
##   6: OVERLAY     Level   min_max   FULL hex + LIT points (no histogram)
##   7: OVERLAY     Decline min_obs   FULL hex + LIT points (no histogram)
##   8: OVERLAY     Decline min_max   FULL hex + LIT points (no histogram)
##   9: SI COUNT    Count  -- Overall rolling mean + local raw IQR band
##  10: SI COUNT    Count  -- Overall + score-type lines (Tertile/Quartile/Quintile/Median)
##  11: SI PREV     Prevalence -- Overall rolling mean + local raw IQR band
##  12: SI PREV     Prevalence -- Overall + score-type lines (Tertile/Quartile/Quintile/Median)
##  13: SI CSV      Summary CSV (counts + prevalence, FULL by cutoff/family + LIT per score)
##
## PIPELINE / CONFIG (CENTRALIZED)
##   * config/paths.yml (inputs + stage outputs)
##   * code/utils/io_helpers.R (pathing, I/O, logging)
##
## INPUTS (configured via paths.yml)
##   * Stage 04:
##       - output/04_results/processed/preprocessed_level.rds
##       - output/04_results/processed/preprocessed_decline.rds
##   * Stage 02:
##       - output/02_score_generation/score_index_full_vs_lit.rds
##       - output/02_score_generation/multiverse_scores/stats_chunks/   [derived chunks]
##
## OUTPUTS (written to Stage 04 figures_main)
##   * Main hex+hist:
##       - fig_main_level_hex_minobs_HIST.(png/pdf)
##       - fig_main_level_hex_minmax_HIST.(png/pdf)
##       - fig_main_decline_hex_minobs_HIST.(png/pdf)
##       - fig_main_decline_hex_minmax_HIST.(png/pdf)
##   * Overlay hex:
##       - fig_supp_level_hex_minobs_overlayLitPoints.(png/pdf)
##       - fig_supp_level_hex_minmax_overlayLitPoints.(png/pdf)
##       - fig_supp_decline_hex_minobs_overlayLitPoints.(png/pdf)
##       - fig_supp_decline_hex_minmax_overlayLitPoints.(png/pdf)
##   * SI count figures:
##       - Figure_isolation_sequence_IQR_main.(png/pdf)
##       - Figure_isolation_sequence_by_type_supp.(png/pdf)
##   * SI prevalence figures:
##       - Figure_isolation_sequence_IQR_prevalence_main.(png/pdf)
##       - Figure_isolation_sequence_by_type_prevalence_supp.(png/pdf)
##   * SI summary CSV:
##       - si_isolation_summary.csv
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(fs)
  library(dplyr)
  library(ggplot2)
  library(grid)    # unit()
  library(hexbin)
  library(scales)
  library(data.table)
  library(ggsci)
})

# ==============================================================================
# SECTION 0: PIPELINE INIT
# ==============================================================================

# Locate code root / io_helpers
CODE_ROOT <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(CODE_ROOT)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

io_helpers_path <- fs::path(CODE_ROOT, "utils", "io_helpers.R")
if (!fs::file_exists(io_helpers_path)) stop("[FATAL] io_helpers.R not found: ", io_helpers_path)
source(io_helpers_path)

paths  <- load_paths()
params <- load_params()

# Task id (SGE first, then CLI arg)
get_task_or_arg <- function() {
  tid <- Sys.getenv("SGE_TASK_ID", unset = "")
  if (!nzchar(tid)) {
    args <- commandArgs(trailingOnly = TRUE)
    tid <- if (length(args) >= 1L) args[1] else ""
  }
  suppressWarnings(as.integer(tid))
}

TASK_ID <- get_task_or_arg()
if (is.na(TASK_ID) || TASK_ID < 1L) {
  log_info("[RUN] No valid SGE_TASK_ID/CLI arg detected; running ALL jobs 1-13 sequentially (still per-job I/O).")
  TASKS_TO_RUN <- 1:15
} else {
  TASKS_TO_RUN <- TASK_ID
  log_info("[RUN] Task mode: running job ", TASK_ID, " of 13")
}

# ==============================================================================
# SECTION 1: SHARED KNOBS
# ==============================================================================

# ---------- Main hex + hist layout ----------
HEX_BINS  <- 180L
HIST_BINS <- 60L

FIG_WIDTH_MAIN   <- 8.2
FIG_HEIGHT_MAIN  <- 6.0
ROW_HEIGHTS_MAIN <- c(3, 1)
FIG_DPI          <- 600 #AiP 11/25 changed from 300 to 600 to increase resolution of main figures. 

# ---------- Overlay hex only ----------
FIG_WIDTH_OVERLAY  <- 7.2
FIG_HEIGHT_OVERLAY <- 5.2

# ---------- LIT overlay aesthetics ----------
LIT_POINT_SIZE  <- 1.8
LIT_POINT_ALPHA <- 0.9
LIT_POINT_FILL  <- "goldenrod2"
LIT_POINT_COLOR <- "black"

lit_levels <- c("Crowe", "Lyu", "Peng-Roth", "Quach", "Kotwal")
lit_labels <- c(
  "Crowe"     = "Crowe",
  "Lyu"       = "Lyu",
  "Peng-Roth" = "Peng-Roth",
  "Quach"     = "Quach",
  "Kotwal"    = "Kotwal"
)
lit_shapes <- c(
  "Crowe"     = 21,
  "Lyu"       = 22,
  "Peng-Roth" = 23,
  "Quach"     = 24,
  "Kotwal"    = 25
)

# Map raw score_name values (as written by 02D / 03A/B) to author labels.
# Diagnostic confirmed the actual names in the preprocessed files; update here
# if upstream score names ever change.
LIT_NAME_MAP <- c(
  "crowe_top_quintile"     = "Crowe",
  "crowe_sum"              = "Crowe",
  "lyu_iso_ge2"            = "Lyu",
  "lyu_sum"                = "Lyu",
  "pengroth_sum"           = "Peng-Roth",
  "quach_isolated_le2conn" = "Quach",
  "quach_disconnected_sum" = "Quach",
  "quach_connected_sum"    = "Quach",
  "kotwal_iso_le2"         = "Kotwal",
  "kotwal_total"           = "Kotwal",
  # Fallback: if 03A/B is later fixed to emit score_* names these also resolve
  "score_crowe"            = "Crowe",
  "score_lyu"              = "Lyu",
  "score_pengroth"         = "Peng-Roth",
  "score_quach"            = "Quach",
  "score_kotwal"           = "Kotwal"
)

# ---------- NPG (ggsci) palette -- SI sequence figures ----------
.npg_pal              <- ggsci::pal_npg("nrc")(10)
SI_RIBBON_FILL        <- .npg_pal[2]   # teal/blue  -- IQR ribbon (Jobs 9, 11)
SI_LINE_COLOR_OVERALL <- .npg_pal[1]   # red/coral  -- overall line (Jobs 9, 11)
SI_TYPE_COLORS <- c(
  "Overall"  = .npg_pal[1],
  "Tertile"  = .npg_pal[2],
  "Quartile" = .npg_pal[3],
  "Quintile" = .npg_pal[4],
  "Median"   = .npg_pal[5]
)

model_labels <- c("basic"="Basic","expanded"="Expanded")

# Output dirs (Stage 04 figures_main)
FIG_DIR <- get_path("stage_04", "figures_main", paths = paths, create_dir = TRUE)
fs::dir_create(FIG_DIR, recurse = TRUE)   # ensure full nested path exists (ggsave >= 3.5 requires it)

# Inputs (Stage 04 processed)
PRE_LVL <- get_path("stage_04", "preprocessed_level",   paths = paths, create_dir = FALSE)
PRE_DEC <- get_path("stage_04", "preprocessed_decline", paths = paths, create_dir = FALSE)

# SI sequence assets (Stage 02 + Stage 04 processed)
INDEX_FILE  <- get_path("stage_02", "score_index_full_vs_lit", paths = paths, create_dir = FALSE)
DERIVED_DIR <- get_path("stage_02", "scores_full_chunks",       paths = paths, create_dir = FALSE)

SEQ_RDS <- fs::path(get_path("stage_04", "processed_dir", paths = paths, create_dir = TRUE),
                    "isolation_binary_sequence.rds.xz")

# Literature scores file (for Job 13 CSV tally)
LIT_SCORES_PATH <- get_path("stage_02", "scores_literature", paths = paths, create_dir = FALSE)

# ==============================================================================
# SECTION 2: SMALL HELPERS
# ==============================================================================

coerce_factors <- function(df) {
  df %>%
    mutate(
      score_type  = factor(score_type,  levels = c("continuous","tertile","quartile","quintile","median","lit")),
      cf_scenario = factor(cf_scenario, levels = c("min_obs","min_max")),
      model_type  = factor(model_type,  levels = c("basic","expanded"))
    )
}

build_panel_summaries <- function(df_limits) {
  df_limits %>%
    group_by(model_type) %>%
    summarise(
      delta_min = min(delta, na.rm = TRUE),
      delta_max = max(delta, na.rm = TRUE),
      se_min    = min(se,    na.rm = TRUE),
      se_max    = max(se,    na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    mutate(
      label = sprintf(
        "atop(Delta*\": [%.3f, %.3f]\", \"SE\"*\": [%.3f, %.3f]\")",
        delta_min, delta_max, se_min, se_max
      )
    )
}

compute_limits <- function(df_limits) {
  df_limits <- df_limits %>% filter(is.finite(delta), is.finite(se))
  x_range <- range(df_limits$delta, na.rm = TRUE)
  y_range <- range(df_limits$se,    na.rm = TRUE)
  
  dx <- diff(x_range); dy <- diff(y_range)
  x_pad <- if (is.finite(dx) && dx > 0) 0.02 * dx else 0
  y_pad <- if (is.finite(dy) && dy > 0) 0.10 * dy else 0
  
  list(
    x_limits = c(x_range[1] - x_pad, x_range[2] + x_pad),
    y_limits = c(y_range[1] - y_pad, y_range[2] + y_pad)
  )
}

hex_logcount <- function(data = NULL, bins = HEX_BINS, ...) {
  geom_hex(
    data     = data,
    bins     = bins,
    mapping  = aes(x = delta, y = se, fill = after_stat(count)),
    na.rm    = TRUE,
    ...
  )
}

hex_scale_logcount <- function(palette = "plasma") {
  scale_fill_viridis_c(
    option = palette,
    trans  = "log10",
    name   = "Count per hex (log10)",
    guide  = guide_colorbar(
      title.position = "top",
      title.hjust    = 0.5,
      barwidth       = unit(4, "cm"),
      barheight      = unit(0.25, "cm"),
      label.position = "bottom",
      ticks.colour   = NA
    )
  )
}

combine_two_rows <- function(p_top, p_bottom, heights = ROW_HEIGHTS_MAIN) {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    return(p_top / p_bottom + patchwork::plot_layout(heights = heights))
  }
  if (requireNamespace("cowplot", quietly = TRUE)) {
    return(cowplot::plot_grid(p_top, p_bottom, ncol = 1, rel_heights = heights))
  }
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    return(gridExtra::arrangeGrob(p_top, p_bottom, ncol = 1, heights = heights))
  }
  stop("[FATAL] Need one of: patchwork, cowplot, or gridExtra to stack plots.")
}

# Robust read for plotting inputs
load_preprocessed_one <- function(path, label) {
  if (!fs::file_exists(path)) stop("[FATAL] Missing preprocessed file: ", path)
  df <- readRDS(path)
  if (is.null(df) || !nrow(df)) stop("[FATAL] Empty preprocessed file: ", path)
  
  needed <- c("delta","se","score_type","cf_scenario","model_type")
  miss <- setdiff(needed, names(df))
  if (length(miss)) stop("[FATAL] Missing required columns in ", label, ": ", paste(miss, collapse = ", "))
  
  df <- df %>% filter(is.finite(delta), is.finite(se)) %>% coerce_factors()
  if (!nrow(df)) stop("[FATAL] No finite delta/se rows in ", label)
  
  df
}

# ==============================================================================
# SECTION 3: PLOT BUILDERS (HEX + HIST MAIN; HEX OVERLAY ONLY)
# ==============================================================================

make_hex_main <- function(df_full, lim, y_lab, palette) {
  summary_df <- build_panel_summaries(df_full)
  
  ggplot(df_full) +
    hex_logcount(bins = HEX_BINS) +
    geom_vline(xintercept = 0, color = "red", linewidth = 0.6, linetype = "dashed") +
    facet_grid(cols = vars(model_type), labeller = labeller(model_type = model_labels)) +
    hex_scale_logcount(palette = palette) +
    scale_x_continuous(limits = lim$x_limits) +
    scale_y_continuous(limits = lim$y_limits) +
    coord_cartesian(expand = FALSE) +
    labs(x = NULL, y = y_lab) +
    geom_label(
      data  = summary_df,
      aes(x = Inf, y = -Inf, label = label),
      hjust = 1.1,
      vjust = -0.1,
      size  = 3,
      label.size    = 0,
      label.padding = unit(0.15, "lines"),
      label.r       = unit(0.1, "lines"),
      fill  = alpha("white", 0.8),
      parse = TRUE
    ) +
    theme_minimal() +
    theme(
      legend.position    = "bottom",
      legend.box         = "vertical",
      legend.box.spacing = unit(0.2, "lines"),
      legend.margin      = margin(t = 0, r = 0, b = 2, l = 0),
      
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      strip.background   = element_rect(fill = "white", colour = "black", linewidth = 0.5),
      strip.text         = element_text(face = "bold", size = 9),
      plot.background    = element_rect(fill = "white", color = NA),
      
      plot.margin        = margin(t = 8, r = 8, b = 4, l = 8),
      panel.spacing      = unit(0.5, "lines"),
      panel.grid.major   = element_blank(),
      panel.grid.minor   = element_blank(),
      
      axis.text          = element_text(size = 8.5),
      axis.title         = element_text(size = 9),
      axis.title.y       = element_text(margin = margin(r = 6)),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank()
    )
}

make_hex_overlay <- function(df_full, df_lit, lim, y_lab, palette) {
  df_limits  <- bind_rows(df_full, df_lit) %>% filter(is.finite(delta), is.finite(se))
  summary_df <- build_panel_summaries(df_limits)
  
  p <- ggplot() +
    hex_logcount(data = df_full, bins = HEX_BINS) +
    geom_vline(xintercept = 0, color = "red", linewidth = 0.6, linetype = "dashed") +
    facet_grid(cols = vars(model_type), labeller = labeller(model_type = model_labels)) +
    hex_scale_logcount(palette = palette) +
    scale_x_continuous(limits = lim$x_limits) +
    scale_y_continuous(limits = lim$y_limits) +
    coord_cartesian(expand = FALSE) +
    labs(x = "Estimated Delta", y = y_lab) +
    geom_label(
      data  = summary_df,
      aes(x = Inf, y = -Inf, label = label),
      hjust = 1.1,
      vjust = -0.1,
      size  = 3,
      label.size    = 0,
      label.padding = unit(0.15, "lines"),
      label.r       = unit(0.1, "lines"),
      fill  = alpha("white", 0.8),
      parse = TRUE
    ) +
    theme_minimal() +
    theme(
      legend.position    = "bottom",
      legend.box         = "vertical",
      legend.box.just    = "center",
      legend.box.spacing = unit(0.2, "lines"),
      legend.margin      = margin(t = 0, r = 0, b = 2, l = 0),
      
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      strip.background   = element_rect(fill = "white", colour = "black", linewidth = 0.5),
      strip.text         = element_text(face = "bold", size = 9),
      plot.background    = element_rect(fill = "white", color = NA),
      
      plot.margin        = margin(t = 8, r = 8, b = 10, l = 8),
      panel.spacing      = unit(0.5, "lines"),
      panel.grid.major   = element_blank(),
      panel.grid.minor   = element_blank(),
      
      axis.text          = element_text(size = 8.5),
      axis.title         = element_text(size = 9),
      axis.title.x       = element_text(margin = margin(t = 6)),
      axis.title.y       = element_text(margin = margin(r = 6))
    )
  
  if (nrow(df_lit) > 0) {
    if (!"score_name" %in% names(df_lit)) {
      stop("[FATAL] LIT overlay requested but 'score_name' missing on LIT rows.")
    }
    # Resolve raw score_name values to author-level labels via LIT_NAME_MAP.
    # Any score_name not in the map is left as-is (will become NA in the factor
    # and be silently dropped by ggplot, triggering a warning that aids debugging).
    df_lit <- df_lit %>%
      mutate(
        lit_author = dplyr::coalesce(LIT_NAME_MAP[score_name], score_name),
        lit_id     = factor(lit_author, levels = lit_levels)
      )
    
    p <- p +
      geom_point(
        data   = df_lit,
        aes(x = delta, y = se, shape = lit_id),
        size   = LIT_POINT_SIZE,
        alpha  = LIT_POINT_ALPHA,
        fill   = LIT_POINT_FILL,
        color  = LIT_POINT_COLOR,
        stroke = 0.35
      ) +
      scale_shape_manual(
        name   = "Literature score",
        values = lit_shapes,
        labels = lit_labels,
        drop   = FALSE
      ) +
      guides(
        fill  = guide_colorbar(order = 1),
        shape = guide_legend(
          title.position = "top",
          title.hjust    = 0.5,
          nrow           = 1,
          byrow          = TRUE,
          order          = 2,
          override.aes   = list(
            size   = 2.4,
            alpha  = 1,
            fill   = LIT_POINT_FILL,
            color  = LIT_POINT_COLOR,
            stroke = 0.35
          )
        )
      )
  }
  
  p
}

make_hist_row <- function(df_full, lim, x_lab) {
  ggplot(df_full, aes(x = delta)) +
    geom_histogram(
      bins      = HIST_BINS,
      color     = "black",
      linewidth = 0.25,
      fill      = "tomato",
      alpha     = 0.9,
      na.rm     = TRUE
    ) +
    geom_vline(xintercept = 0, color = "red", linewidth = 0.6, linetype = "dashed") +
    facet_grid(cols = vars(model_type), labeller = labeller(model_type = model_labels)) +
    scale_x_continuous(limits = lim$x_limits) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.06)),
      labels = scales::label_number(scale_cut = scales::cut_si(""), accuracy = 1)
    ) +
    labs(x = x_lab, y = "Count") +
    theme_minimal() +
    theme(
      legend.position  = "none",
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      strip.text       = element_blank(),
      strip.background = element_blank(),
      
      plot.margin      = margin(t = 2, r = 8, b = 8, l = 8),
      panel.spacing    = unit(0.5, "lines"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      axis.text        = element_text(size = 8.5),
      axis.title       = element_text(size = 9),
      axis.title.x     = element_text(margin = margin(t = 6)),
      axis.title.y     = element_text(margin = margin(r = 6))
    )
}

# ==============================================================================
# SECTION 4: SI SEQUENCE FIGURES (JOBS 9-12) + SUMMARY CSV (JOB 13)
# ==============================================================================

exists_valid_rds <- function(path) {
  if (!file.exists(path)) return(FALSE)
  ok <- try({ readRDS(path); TRUE }, silent = TRUE)
  isTRUE(ok)
}

atomic_save_rds <- function(obj, path, compress = "xz") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(obj, tmp, compress = compress)
  if (!file.rename(tmp, path)) { file.copy(tmp, path, overwrite = TRUE); unlink(tmp) }
  if (!exists_valid_rds(path)) stop("[FATAL] Post-write validation failed for: ", path)
}

FAMILY_RX <- "_(tertile|quartile|quintile|median)_binary$"
family_of <- function(score_id) sub(paste0("^.*", FAMILY_RX), "\\1", score_id)
base_of   <- function(score_id) sub(FAMILY_RX, "", score_id)

roll_mean_center <- function(x, k) {
  n <- length(x)
  if (k <= 1L || n == 0L) return(x)
  h   <- floor(k / 2)
  xv  <- ifelse(is.na(x), 0, x)
  cnt <- as.integer(!is.na(x))
  cs  <- c(0, cumsum(xv))
  cc  <- c(0, cumsum(cnt))
  idx <- seq_len(n)
  L   <- pmax(1L, idx - h)
  R   <- pmin(n,  idx + h)
  s   <- cs[R + 1L] - cs[L]
  m   <- cc[R + 1L] - cc[L]
  out <- s / m
  out[m == 0L] <- NA_real_
  out
}

build_plot_frames <- function(seq_dt, plot_max_points) {
  df_plot <- seq_dt[, .(x = seq_index, y_raw, y, family, base_index)]
  stride  <- max(1L, floor(nrow(df_plot) / as.integer(plot_max_points)))
  dfp     <- if (stride > 1L) df_plot[seq(1L, .N, by = stride)] else df_plot
  
  overall_df  <- seq_dt[, .(x = seq_index, y_overall = y)]
  overall_dfp <- if (stride > 1L) overall_df[seq(1L, .N, by = stride)] else overall_df
  
  list(dfp = dfp, overall_dfp = overall_dfp, stride = stride)
}

compute_y_config_count <- function(y_raw_max, y_pad_frac) {
  y_label    <- "Number of participants classified as isolated"
  y_max_obs  <- if (is.finite(y_raw_max)) y_raw_max else 0
  y_max_plot <- ceiling((y_max_obs * (1 + y_pad_frac)) / 500) * 500
  list(y_label = y_label, y_limits = c(0, y_max_plot), y_labeller = scales::label_comma())
}

compute_y_config_prevalence <- function(y_raw_prev_max, y_pad_frac) {
  y_label   <- "Prevalence of social isolation (%)"
  y_max_obs  <- if (is.finite(y_raw_prev_max)) y_raw_prev_max else 0
  # Round up to nearest 5 percentage points, cap at 100%
  y_max_plot <- min(1.0, ceiling((y_max_obs * (1 + y_pad_frac)) / 0.05) * 0.05)
  list(y_label = y_label, y_limits = c(0, y_max_plot),
       y_labeller = scales::label_percent(accuracy = 1))
}

# --------------------------------------------------------------------------
# write_si_summary_csv: Job 13 -- aggregate counts + prevalence and write CSV
# --------------------------------------------------------------------------
#   FULL rows: overall (per cutoff) + per cutoff x family
#   LIT rows:  per lit score column (binary check; skips non-binary with warning)
write_si_summary_csv <- function(seq_obj, lit_scores_path, out_csv) {
  
  seq_dt <- as.data.table(seq_obj$sequence)
  
  # ---- FULL: overall (per cutoff) ----
  full_overall <- seq_dt[, .(
    source       = "full",
    stratum      = "overall",
    n_isolated   = sum(n_isolated,   na.rm = TRUE),
    n_nonmissing = sum(n_nonmissing, na.rm = TRUE)
  ), by = cutoff]
  
  # ---- FULL: per cutoff x family ----
  full_by_family <- seq_dt[, .(
    source       = "full",
    n_isolated   = sum(n_isolated,   na.rm = TRUE),
    n_nonmissing = sum(n_nonmissing, na.rm = TRUE)
  ), by = .(cutoff, family)]
  setnames(full_by_family, "family", "stratum")
  full_by_family[, stratum := as.character(stratum)]
  
  full_rows <- rbindlist(list(full_overall, full_by_family), use.names = TRUE, fill = TRUE)
  
  # ---- LIT: tally binary columns from scores_literature ----
  lit_rows <- tryCatch({
    if (!file.exists(lit_scores_path)) {
      log_warn("[JOB 13] scores_literature not found: ", lit_scores_path, " -- skipping LIT rows.")
      data.table()
    } else {
      lit_dt <- readRDS(lit_scores_path)
      if (!is.data.table(lit_dt)) lit_dt <- as.data.table(lit_dt)
      
      lit_score_cols <- setdiff(names(lit_dt), "hhidpn")
      
      rbindlist(lapply(lit_score_cols, function(cn) {
        x      <- lit_dt[[cn]]
        unique_vals <- na.omit(unique(x))
        is_binary  <- all(unique_vals %in% c(0, 1))
        
        if (!is_binary) {
          log_warn("[JOB 13] Skipping non-binary lit column: ", cn,
                   " (unique values: ", paste(head(sort(unique_vals), 6), collapse = ", "), ")")
          return(data.table())
        }
        
        data.table(
          source       = "lit",
          cutoff       = "baseline",
          stratum      = cn,
          n_isolated   = sum(x == 1L, na.rm = TRUE),
          n_nonmissing = sum(!is.na(x))
        )
      }), use.names = TRUE, fill = TRUE)
    }
  }, error = function(e) {
    log_warn("[JOB 13] Error reading lit scores: ", e$message, " -- skipping LIT rows.")
    data.table()
  })
  
  # ---- Combine + compute prevalence ----
  all_rows <- rbindlist(list(full_rows, lit_rows), use.names = TRUE, fill = TRUE)
  all_rows[, prevalence_pct := round(100 * n_isolated / n_nonmissing, 2)]
  
  # Consistent column order
  setcolorder(all_rows, c("source", "cutoff", "stratum", "n_isolated", "n_nonmissing", "prevalence_pct"))
  setorderv(all_rows, c("source", "cutoff", "stratum"))
  
  dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
  fwrite(all_rows, out_csv)
  log_info("[JOB 13] CSV written: ", out_csv, " (", nrow(all_rows), " rows)")
  invisible(all_rows)
}

# Build (or load) SEQ_RDS, then make + save plots
run_si_jobs_9_12 <- function(which_job) {
  
  if (!fs::dir_exists(DERIVED_DIR)) {
    stop("[FATAL] Derived chunks dir not found: ", DERIVED_DIR,
         "\n        (Expected *_full_chunk_####_derived.rds under this directory.)")
  }
  if (!fs::file_exists(INDEX_FILE)) stop("[FATAL] Index file not found: ", INDEX_FILE)
  
  # ----------------------
  # Build SEQ_RDS if needed
  # ----------------------
  if (!fs::file_exists(SEQ_RDS)) {
    
    files <- fs::dir_ls(
      DERIVED_DIR,
      regexp = "(monthly|weekly)_full_chunk_\\d{4}_derived\\.rds$",
      type = "file"
    )
    if (!length(files)) stop("[FATAL] No FULL derived chunk files found in: ", DERIVED_DIR)
    
    tally_file <- function(f) {
      dt <- readRDS(f); if (!is.data.table(dt)) dt <- as.data.table(dt)
      bin_cols <- names(dt)[endsWith(names(dt), "_binary")]
      if (!length(bin_cols)) return(data.table())
      cutoff <- if (grepl("(^|[/_])monthly_", basename(f))) "monthly" else "weekly"
      rbindlist(lapply(bin_cols, function(cn) {
        x <- dt[[cn]]
        data.table(
          cutoff       = cutoff,
          score_id     = cn,
          n_isolated   = sum(x == 1L, na.rm = TRUE),
          n_nonmissing = sum(!is.na(x))
        )
      }))
    }
    
    log_info("[SI] Building SEQ_RDS from derived chunks (sequential; plot jobs are cheap). Files=", length(files))
    tallies_dt <- rbindlist(lapply(files, tally_file), use.names = TRUE, fill = TRUE)
    if (!nrow(tallies_dt)) stop("[FATAL] No *_binary columns found across chunks.")
    
    tallies_dt <- tallies_dt[, .(
      n_isolated   = sum(n_isolated),
      n_nonmissing = sum(n_nonmissing)
    ), by = .(cutoff, score_id)]
    
    family_levels <- c("tertile","quartile","quintile","median")
    tallies_dt[, family  := family_of(score_id)]
    tallies_dt[, base_id := base_of(score_id)]
    tallies_dt <- tallies_dt[family %chin% family_levels]
    
    idx <- readRDS(INDEX_FILE); if (!is.data.table(idx)) idx <- as.data.table(idx)
    setnames(idx, old = "score_base_id", new = "base_id", skip_absent = TRUE)
    
    idx_full <- idx[is_literature == FALSE | is.na(is_literature),
                    .(base_id, cutoff, n_items)]
    idx_full <- unique(idx_full, by = c("base_id","cutoff"))
    
    tallies_dt <- merge(tallies_dt, idx_full, by = c("base_id","cutoff"), all.x = TRUE)
    
    tallies_dt[, family := factor(family, levels = family_levels)]
    tallies_dt[, n_items := ifelse(is.na(n_items), Inf, n_items)]
    
    setorderv(tallies_dt, c("n_items", "family", "base_id"))
    
    base_order <- unique(tallies_dt[, .(base_id, n_items)])[order(n_items, base_id)]
    base_order[, base_index := .I]
    
    tallies_dt <- merge(tallies_dt, base_order[, .(base_id, base_index)], by = "base_id")
    setorderv(tallies_dt, c("base_index","family"))
    tallies_dt[, seq_index := .I]
    
    # Rolling settings (match old intent)
    PLOT_MAX_POINTS  <- 100000L
    ROLL_WINDOW_FRAC <- 0.0001
    ROLL_WINDOW_MIN  <- 50L
    Y_PAD_FRAC       <- 0.05
    
    SEQ_LEN <- nrow(tallies_dt)
    W <- max(ROLL_WINDOW_MIN, round(ROLL_WINDOW_FRAC * SEQ_LEN))
    W <- max(1L, W)
    
    tallies_dt[, y_raw := as.numeric(n_isolated)]
    tallies_dt[, y := roll_mean_center(y_raw, W)]
    
    y_max_obs <- suppressWarnings(max(tallies_dt$y_raw, na.rm = TRUE))
    if (!is.finite(y_max_obs)) y_max_obs <- 0
    
    seq_obj <- list(
      sequence = tallies_dt[, .(seq_index, y, y_raw,
                                base_index, base_id, cutoff, n_items, family,
                                n_isolated, n_nonmissing, score_id)],
      base_order   = base_order,
      metric       = "count",
      y_max_obs    = y_max_obs,
      roll_window  = W,
      plot_max_pts = PLOT_MAX_POINTS,
      y_pad_frac   = Y_PAD_FRAC
    )
    
    atomic_save_rds(seq_obj, SEQ_RDS, compress = "xz")
    log_info("[SI] Saved SEQ_RDS -> ", SEQ_RDS)
  }
  
  # ----------------------
  # Load + plot
  # ----------------------
  seq_obj <- readRDS(SEQ_RDS)
  seq_dt  <- as.data.table(seq_obj$sequence)
  
  W <- if ("roll_window" %in% names(seq_obj)) seq_obj$roll_window else 50L
  PLOT_MAX_POINTS <- if ("plot_max_pts" %in% names(seq_obj)) seq_obj$plot_max_pts else 100000L
  Y_PAD_FRAC <- if ("y_pad_frac" %in% names(seq_obj)) seq_obj$y_pad_frac else 0.05
  
  yconf <- compute_y_config_count(suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE)), Y_PAD_FRAC)
  pf <- build_plot_frames(seq_dt, PLOT_MAX_POINTS)
  
  # Local blocks for IQR band (25-75%) at W-scale
  seq_dt[, block_id := as.integer(ceiling(seq_index / W))]
  band_iqr <- seq_dt[, .(
    x_mid = mean(seq_index),
    y_min = as.numeric(quantile(y_raw, 0.25, na.rm = TRUE)),
    y_max = as.numeric(quantile(y_raw, 0.75, na.rm = TRUE))
  ), by = block_id]
  setorder(band_iqr, x_mid)
  
  band_df_iqr <- data.table(
    x     = band_iqr$x_mid,
    y_min = band_iqr$y_min,
    y_max = band_iqr$y_max
  )
  
  # Filenames (keep as-is)
  out_iqr_png      <- fs::path(FIG_DIR, "Figure_isolation_sequence_IQR_main.png")
  out_iqr_pdf      <- fs::path(FIG_DIR, "Figure_isolation_sequence_IQR_main.pdf")
  out_bt_png       <- fs::path(FIG_DIR, "Figure_isolation_sequence_by_type_supp.png")
  out_bt_pdf       <- fs::path(FIG_DIR, "Figure_isolation_sequence_by_type_supp.pdf")
  out_iqr_prev_png <- fs::path(FIG_DIR, "Figure_isolation_sequence_IQR_prevalence_main.png")
  out_iqr_prev_pdf <- fs::path(FIG_DIR, "Figure_isolation_sequence_IQR_prevalence_main.pdf")
  out_bt_prev_png  <- fs::path(FIG_DIR, "Figure_isolation_sequence_by_type_prevalence_supp.png")
  out_bt_prev_pdf  <- fs::path(FIG_DIR, "Figure_isolation_sequence_by_type_prevalence_supp.pdf")
  
  # Prefer ragg if available for PNG
  have_ragg <- requireNamespace("ragg", quietly = TRUE)
  
  # ---- JOB 9: IQR band + overall line ----
  if (which_job == 9L) {
    
    p_main_iqr <- ggplot() +
      geom_ribbon(
        data = band_df_iqr,
        aes(x = x, ymin = y_min, ymax = y_max),
        fill  = SI_RIBBON_FILL,
        alpha = 0.45
      ) +
      geom_line(
        data = pf$overall_dfp,
        aes(x = x, y = y_overall),
        linewidth = 0.9,
        color     = SI_LINE_COLOR_OVERALL
      ) +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf$y_labeller,
        limits = yconf$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf$y_label
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "none",
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    ggsave(
      out_iqr_png, p_main_iqr,
      width  = 7.2, height = 4.4,
      dpi    = 300,
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_iqr_pdf, p_main_iqr, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 9] Wrote: ", out_iqr_png, " and ", out_iqr_pdf)
    return(invisible(NULL))
  }
  
  # ---- JOB 10: overall + score-type lines ----
  if (which_job == 10L) {
    
    seq_dt[, y_overall := y]
    seq_dt[, y_tertile  := roll_mean_center(ifelse(family == "tertile",  y_raw, NA_real_), W)]
    seq_dt[, y_quartile := roll_mean_center(ifelse(family == "quartile", y_raw, NA_real_), W)]
    seq_dt[, y_quintile := roll_mean_center(ifelse(family == "quintile", y_raw, NA_real_), W)]
    seq_dt[, y_median   := roll_mean_center(ifelse(family == "median",   y_raw, NA_real_), W)]
    
    series_long <- data.table::melt(
      seq_dt,
      id.vars      = "seq_index",
      measure.vars = c("y_overall", "y_tertile", "y_quartile", "y_quintile", "y_median"),
      variable.name = "series",
      value.name    = "y_series"
    )
    
    series_long[, series_label := dplyr::case_when(
      series == "y_overall"  ~ "Overall",
      series == "y_tertile"  ~ "Tertile",
      series == "y_quartile" ~ "Quartile",
      series == "y_quintile" ~ "Quintile",
      series == "y_median"   ~ "Median",
      TRUE                   ~ NA_character_
    )]
    series_long <- series_long[!is.na(series_label) & !is.na(y_series)]
    series_long[, series_label := factor(series_label,
                                         levels = c("Overall","Tertile","Quartile","Quintile","Median"))]
    
    score_type_colors <- SI_TYPE_COLORS
    score_type_lwd <- c(
      "Overall"  = 1.1,
      "Tertile"  = 0.8,
      "Quartile" = 0.8,
      "Quintile" = 0.8,
      "Median"   = 0.8
    )
    
    p_by_type <- ggplot(series_long, aes(x = seq_index, y = y_series)) +
      geom_line(aes(color = series_label, linewidth = series_label)) +
      scale_color_manual(values = score_type_colors, name = "Score type") +
      scale_linewidth_manual(values = score_type_lwd, guide = "none") +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf$y_labeller,
        limits = yconf$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf$y_label
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "bottom",
        legend.title    = element_text(size = 9),
        legend.text     = element_text(size = 8),
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    ggsave(
      out_bt_png, p_by_type,
      width  = 7.2, height = 4.4,
      dpi    = 300,
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_bt_pdf, p_by_type, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 10] Wrote: ", out_bt_png, " and ", out_bt_pdf)
    return(invisible(NULL))
  }
  
  # ---- JOB 11: prevalence -- IQR band + overall line ----
  if (which_job == 11L) {
    
    # Re-derive y_raw as prevalence (n_isolated / n_nonmissing) and re-roll
    seq_dt[, y_raw := n_isolated / n_nonmissing]
    seq_dt[, y     := roll_mean_center(y_raw, W)]
    
    yconf_prev <- compute_y_config_prevalence(
      suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE)), Y_PAD_FRAC
    )
    pf_prev <- build_plot_frames(seq_dt, PLOT_MAX_POINTS)
    
    # Recompute IQR band on prevalence scale
    seq_dt[, block_id := as.integer(ceiling(seq_index / W))]
    band_iqr_prev <- seq_dt[, .(
      x_mid = mean(seq_index),
      y_min = as.numeric(quantile(y_raw, 0.25, na.rm = TRUE)),
      y_max = as.numeric(quantile(y_raw, 0.75, na.rm = TRUE))
    ), by = block_id]
    setorder(band_iqr_prev, x_mid)
    band_df_iqr_prev <- data.table(
      x     = band_iqr_prev$x_mid,
      y_min = band_iqr_prev$y_min,
      y_max = band_iqr_prev$y_max
    )
    
    p_prev_iqr <- ggplot() +
      geom_ribbon(
        data = band_df_iqr_prev,
        aes(x = x, ymin = y_min, ymax = y_max),
        fill  = SI_RIBBON_FILL,
        alpha = 0.45
      ) +
      geom_line(
        data = pf_prev$overall_dfp,
        aes(x = x, y = y_overall),
        linewidth = 0.9,
        color     = SI_LINE_COLOR_OVERALL
      ) +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf_prev$y_labeller,
        limits = yconf_prev$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf_prev$y_label
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "none",
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    ggsave(
      out_iqr_prev_png, p_prev_iqr,
      width  = 7.2, height = 4.4,
      dpi    = 300,
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_iqr_prev_pdf, p_prev_iqr, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 11] Wrote: ", out_iqr_prev_png, " and ", out_iqr_prev_pdf)
    return(invisible(NULL))
  }
  
  # ---- JOB 12: prevalence -- overall + score-type lines ----
  if (which_job == 12L) {
    
    # Re-derive y_raw as prevalence (n_isolated / n_nonmissing) and re-roll
    seq_dt[, y_raw := n_isolated / n_nonmissing]
    seq_dt[, y     := roll_mean_center(y_raw, W)]
    
    yconf_prev <- compute_y_config_prevalence(
      suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE)), Y_PAD_FRAC
    )
    
    seq_dt[, y_overall := y]
    seq_dt[, y_tertile  := roll_mean_center(ifelse(family == "tertile",  y_raw, NA_real_), W)]
    seq_dt[, y_quartile := roll_mean_center(ifelse(family == "quartile", y_raw, NA_real_), W)]
    seq_dt[, y_quintile := roll_mean_center(ifelse(family == "quintile", y_raw, NA_real_), W)]
    seq_dt[, y_median   := roll_mean_center(ifelse(family == "median",   y_raw, NA_real_), W)]
    
    series_long_prev <- data.table::melt(
      seq_dt,
      id.vars      = "seq_index",
      measure.vars = c("y_overall", "y_tertile", "y_quartile", "y_quintile", "y_median"),
      variable.name = "series",
      value.name    = "y_series"
    )
    
    series_long_prev[, series_label := dplyr::case_when(
      series == "y_overall"  ~ "Overall",
      series == "y_tertile"  ~ "Tertile",
      series == "y_quartile" ~ "Quartile",
      series == "y_quintile" ~ "Quintile",
      series == "y_median"   ~ "Median",
      TRUE                   ~ NA_character_
    )]
    series_long_prev <- series_long_prev[!is.na(series_label) & !is.na(y_series)]
    series_long_prev[, series_label := factor(series_label,
                                              levels = c("Overall","Tertile","Quartile","Quintile","Median"))]
    
    score_type_lwd_prev <- c(
      "Overall"  = 1.1,
      "Tertile"  = 0.8,
      "Quartile" = 0.8,
      "Quintile" = 0.8,
      "Median"   = 0.8
    )
    
    p_prev_by_type <- ggplot(series_long_prev, aes(x = seq_index, y = y_series)) +
      geom_line(aes(color = series_label, linewidth = series_label)) +
      scale_color_manual(values = SI_TYPE_COLORS, name = "Score type") +
      scale_linewidth_manual(values = score_type_lwd_prev, guide = "none") +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf_prev$y_labeller,
        limits = yconf_prev$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf_prev$y_label
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "bottom",
        legend.title    = element_text(size = 9),
        legend.text     = element_text(size = 8),
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    ggsave(
      out_bt_prev_png, p_prev_by_type,
      width  = 7.2, height = 4.4,
      dpi    = 300,
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_bt_prev_pdf, p_prev_by_type, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 12] Wrote: ", out_bt_prev_png, " and ", out_bt_prev_pdf)
    return(invisible(NULL))
  }
  
  # ---- JOB 13: summary CSV (counts + prevalence, FULL + LIT) ----
  if (which_job == 13L) {
    out_csv <- fs::path(FIG_DIR, "si_isolation_summary.csv")
    write_si_summary_csv(seq_obj, LIT_SCORES_PATH, out_csv)
    return(invisible(NULL))
  }
  # ---- JOB 14: RAW prevalence -- no rolling average, no IQR band ----
  if (which_job == 14L) {
    
    # Re-derive y_raw as prevalence (n_isolated / n_nonmissing); left UNROLLED.
    seq_dt[, y_raw := n_isolated / n_nonmissing]
    
    yconf_raw <- compute_y_config_prevalence(
      suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE)), Y_PAD_FRAC
    )
    
    # Same stride-downsampling used elsewhere, for plottable point density --
    # values themselves are untouched (no averaging/rolling applied).
    pf_raw     <- build_plot_frames(seq_dt, PLOT_MAX_POINTS)
    raw_points <- pf_raw$dfp   # data.table(x, y_raw, y, family, base_index)
    
    p_raw_prev <- ggplot(raw_points, aes(x = x, y = y_raw)) +
      geom_point(size = 0.25, alpha = 0.25, colour = SI_LINE_COLOR_OVERALL) +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf_raw$y_labeller,
        limits = yconf_raw$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf_raw$y_label
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "none",
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    out_raw_prev_png <- fs::path(FIG_DIR, "Figure_isolation_sequence_raw_prevalence_main.png")
    out_raw_prev_pdf <- fs::path(FIG_DIR, "Figure_isolation_sequence_raw_prevalence_main.pdf")
    
    ggsave(
      out_raw_prev_png, p_raw_prev,
      width  = 7.2, height = 4.4,
      dpi    = 600, #AiP - CHANGED 11/25 to 600 dpi
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_raw_prev_pdf, p_raw_prev, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 14] Wrote: ", out_raw_prev_png, " and ", out_raw_prev_pdf)
    return(invisible(NULL))
  }
  # ---- JOB 15: prevalence -- IQR band + overall line + min/max reference lines ----
  # ALT version of Job 11. Does NOT overwrite Job 11's output -- separate filenames.
  if (which_job == 15L) {
    
    # Re-derive y_raw as prevalence (n_isolated / n_nonmissing) and re-roll
    seq_dt[, y_raw := n_isolated / n_nonmissing]
    seq_dt[, y     := roll_mean_center(y_raw, W)]
    
    yconf_prev <- compute_y_config_prevalence(
      suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE)), Y_PAD_FRAC
    )
    pf_prev <- build_plot_frames(seq_dt, PLOT_MAX_POINTS)
    
    # Recompute IQR band on prevalence scale
    seq_dt[, block_id := as.integer(ceiling(seq_index / W))]
    band_iqr_prev <- seq_dt[, .(
      x_mid = mean(seq_index),
      y_min = as.numeric(quantile(y_raw, 0.25, na.rm = TRUE)),
      y_max = as.numeric(quantile(y_raw, 0.75, na.rm = TRUE))
    ), by = block_id]
    setorder(band_iqr_prev, x_mid)
    band_df_iqr_prev <- data.table(
      x     = band_iqr_prev$x_mid,
      y_min = band_iqr_prev$y_min,
      y_max = band_iqr_prev$y_max
    )
    
    # Overall RAW prevalence min/max across ALL definitions (not rolled)
    prev_min_overall <- suppressWarnings(min(seq_dt$y_raw, na.rm = TRUE))
    prev_max_overall <- suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE))
    
    minmax_label <- sprintf(
      "Raw prevalence range:\nmin = %s | max = %s",
      scales::percent(prev_min_overall, accuracy = 0.1),
      scales::percent(prev_max_overall, accuracy = 0.1)
    )
    
    p_prev_iqr_minmax <- ggplot() +
      geom_ribbon(
        data = band_df_iqr_prev,
        aes(x = x, ymin = y_min, ymax = y_max),
        fill  = SI_RIBBON_FILL,
        alpha = 0.45
      ) +
      geom_hline(
        yintercept = prev_min_overall,
        linetype = "dashed", linewidth = 0.5, colour = "grey35"
      ) +
      geom_hline(
        yintercept = prev_max_overall,
        linetype = "dashed", linewidth = 0.5, colour = "grey35"
      ) +
      geom_line(
        data = pf_prev$overall_dfp,
        aes(x = x, y = y_overall),
        linewidth = 0.9,
        color     = SI_LINE_COLOR_OVERALL
      ) +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf_prev$y_labeller,
        limits = yconf_prev$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf_prev$y_label
      ) +
      geom_label(
        data = data.frame(x = -Inf, y = Inf, label = minmax_label),
        aes(x = x, y = y, label = label),
        hjust = -0.02, vjust = 1.15,
        size  = 2.7, label.size = 0,
        label.padding = unit(0.2, "lines"),
        label.r       = unit(0.1, "lines"),
        fill  = scales::alpha("white", 0.85),
        colour = "grey20"
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "none",
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    # NEW filenames -- distinct from Job 11's output, nothing overwritten
    out_iqr_prev_minmax_png <- fs::path(FIG_DIR, "Figure_isolation_sequence_IQR_prevalence_minmax_main.png")
    out_iqr_prev_minmax_pdf <- fs::path(FIG_DIR, "Figure_isolation_sequence_IQR_prevalence_minmax_main.pdf")
    
    ggsave(
      out_iqr_prev_minmax_png, p_prev_iqr_minmax,
      width  = 7.2, height = 4.4,
      dpi    = 300,
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_iqr_prev_minmax_pdf, p_prev_iqr_minmax, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 15] Wrote: ", out_iqr_prev_minmax_png, " and ", out_iqr_prev_minmax_pdf)
    return(invisible(NULL))
  }
  # ---- JOB 16: RAW prevalence -- by score-type, no rolling average ----
  # ALT version of Job 12. Does NOT overwrite Job 12's output -- separate filenames.
  if (which_job == 16L) {
    
    # Re-derive y_raw as prevalence (n_isolated / n_nonmissing); left UNROLLED.
    seq_dt[, y_raw := n_isolated / n_nonmissing]
    
    yconf_raw <- compute_y_config_prevalence(
      suppressWarnings(max(seq_dt$y_raw, na.rm = TRUE)), Y_PAD_FRAC
    )
    
    # Same stride-downsampling used elsewhere, for plottable point density --
    # values themselves are untouched (no averaging/rolling applied).
    pf_raw     <- build_plot_frames(seq_dt, PLOT_MAX_POINTS)
    raw_points <- pf_raw$dfp   # data.table(x, y_raw, y, family, base_index)
    
    raw_points[, family_label := dplyr::case_when(
      family == "tertile"  ~ "Tertile",
      family == "quartile" ~ "Quartile",
      family == "quintile" ~ "Quintile",
      family == "median"   ~ "Median",
      TRUE                 ~ NA_character_
    )]
    raw_points <- raw_points[!is.na(family_label)]
    raw_points[, family_label := factor(family_label,
                                        levels = c("Tertile","Quartile","Quintile","Median"))]
    
    p_raw_by_type <- ggplot(raw_points, aes(x = x, y = y_raw, colour = family_label)) +
      geom_point(size = 0.25, alpha = 0.25) +
      scale_colour_manual(
        values = SI_TYPE_COLORS[c("Tertile","Quartile","Quintile","Median")],
        name   = "Score type"
      ) +
      scale_x_continuous(labels = scales::label_comma()) +
      scale_y_continuous(
        labels = yconf_raw$y_labeller,
        limits = yconf_raw$y_limits,
        expand = c(0.02, 0)
      ) +
      labs(
        x = "Binary social isolation definitions",
        y = yconf_raw$y_label
      ) +
      guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 9, margin = margin(r = 14)),
        axis.title.x = element_text(size = 9, margin = margin(t = 14)),
        axis.text    = element_text(size = 8, margin = margin(t = 4, r = 4)),
        legend.position = "bottom",
        legend.title    = element_text(size = 9),
        legend.text     = element_text(size = 8),
        plot.background = element_rect(fill = "white", color = NA),
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(t = 20, r = 30, b = 35, l = 30, unit = "pt")
      )
    
    out_raw_bt_prev_png <- fs::path(FIG_DIR, "Figure_isolation_sequence_by_type_prevalence_raw_supp.png")
    out_raw_bt_prev_pdf <- fs::path(FIG_DIR, "Figure_isolation_sequence_by_type_prevalence_raw_supp.pdf")
    
    ggsave(
      out_raw_bt_prev_png, p_raw_by_type,
      width  = 7.2, height = 4.4,
      dpi    = 300,
      device = if (have_ragg) ragg::agg_png else "png",
      bg     = "white"
    )
    ggsave(out_raw_bt_prev_pdf, p_raw_by_type, width = 7.2, height = 4.4, device = cairo_pdf)
    
    log_info("[JOB 16] Wrote: ", out_raw_bt_prev_png, " and ", out_raw_bt_prev_pdf)
    return(invisible(NULL))
  }
  
  stop("[FATAL] run_si_jobs_9_12 called with invalid which_job: ", which_job)
}

# ==============================================================================
# SECTION 5: RUN ONE JOB (1..13) - PER-JOB I/O (EFFICIENCY)
# ==============================================================================

run_one_job <- function(job_id) {
  
  # --- SI sequence jobs (count: 9-10; prevalence: 11-12) ---
  # --- SI sequence jobs (count: 9-10; prevalence: 11-12; raw prevalence: 14) ---
  if (job_id %in% c(9L, 10L, 11L, 12L, 13L, 14L, 15L, 16L)) {
    log_info("[JOB ", job_id, "] SI sequence figure job")
    return(run_si_jobs_9_12(job_id))
  }
  
  # --- Hexbin jobs (1..8) ---
  is_level   <- job_id %in% c(1L,2L,5L,6L)
  is_decline <- job_id %in% c(3L,4L,7L,8L)
  if (!is_level && !is_decline) stop("[FATAL] Invalid plot job_id: ", job_id)
  
  is_overlay <- job_id %in% c(5L,6L,7L,8L)
  cf_target  <- if (job_id %in% c(1L,3L,5L,7L)) "min_obs" else "min_max"
  
  analysis  <- if (is_level) "Level" else "Decline"
  palette   <- if (analysis == "Level") "plasma" else "viridis"
  in_path   <- if (is_level) PRE_LVL else PRE_DEC
  
  # Filenames (keep as-is)
  out_name <- switch(
    as.character(job_id),
    "1" = "fig_main_level_hex_minobs_HIST.png",
    "2" = "fig_main_level_hex_minmax_HIST.png",
    "3" = "fig_main_decline_hex_minobs_HIST.png",
    "4" = "fig_main_decline_hex_minmax_HIST.png",
    "5" = "fig_supp_level_hex_minobs_overlayLitPoints.png",
    "6" = "fig_supp_level_hex_minmax_overlayLitPoints.png",
    "7" = "fig_supp_decline_hex_minobs_overlayLitPoints.png",
    "8" = "fig_supp_decline_hex_minmax_overlayLitPoints.png",
    stop("[FATAL] Missing output mapping for job_id: ", job_id)
  )
  
  x_label <- switch(
    analysis,
    "Level"   = if (cf_target == "min_obs") "Estimated Delta (Level, Min-Obs)"   else "Estimated Delta (Level, Min-Max)",
    "Decline" = if (cf_target == "min_obs") "Estimated Delta (Decline, Min-Obs)" else "Estimated Delta (Decline, Min-Max)",
    "Estimated Delta"
  )
  
  log_info("[JOB ", job_id, "] ", analysis, " | cf_scenario=", cf_target, " | overlay=", is_overlay)
  
  # --------------------------
  # Load ONLY the needed dataset
  # --------------------------
  df <- load_preprocessed_one(in_path, analysis)
  
  # Filter cf
  df_cf <- df %>% filter(cf_scenario == cf_target) %>% as.data.frame()
  if (!nrow(df_cf)) stop("[FATAL] No rows after cf_scenario filter: ", cf_target, " for ", analysis)
  
  # Split FULL vs LIT
  if (!"source_tag" %in% names(df_cf)) {
    # Allowed for main plots; overlays require source_tag
    df_full <- df_cf
    df_lit  <- df_cf[0, , drop = FALSE]
  } else {
    df_full <- df_cf %>% filter(is.na(source_tag) | source_tag != "lit")
    df_lit  <- df_cf %>% filter(source_tag == "lit")
  }
  
  if (!nrow(df_full)) stop("[FATAL] No FULL rows available for job ", job_id, " (", analysis, ", ", cf_target, ").")
  
  # Limits:
  # - MAIN jobs: FULL-only limits
  # - OVERLAY jobs: FULL+LIT limits (if LIT present)
  df_limits <- if (is_overlay) bind_rows(df_full, df_lit) else df_full
  lim <- compute_limits(df_limits)
  
  # Build plot:
  if (!is_overlay) {
    # MAIN: hex + histogram appended
    p_top    <- make_hex_main(df_full, lim, "Theoretical Standard Error", palette)
    p_bottom <- make_hist_row(df_full, lim, x_label)
    p <- combine_two_rows(p_top, p_bottom, heights = ROW_HEIGHTS_MAIN)
    
    width  <- FIG_WIDTH_MAIN
    height <- FIG_HEIGHT_MAIN
  } else {
    # OVERLAY: hex only + lit points (NO histogram)
    if (!"source_tag" %in% names(df_cf)) stop("[FATAL] Overlay job requires 'source_tag' in preprocessed data.")
    p <- make_hex_overlay(df_full, df_lit, lim, "Theoretical Standard Error", palette)
    
    width  <- FIG_WIDTH_OVERLAY
    height <- FIG_HEIGHT_OVERLAY
  }
  
  out_png <- fs::path(FIG_DIR, out_name)
  out_pdf <- fs::path(FIG_DIR, sub("\\.png$", ".pdf", out_name))
  
  ggsave(out_png, p, width = width, height = height, dpi = FIG_DPI, bg = "white")
  ggsave(out_pdf, p, width = width, height = height, device = cairo_pdf)
  
  log_info("[JOB ", job_id, "] [OK] Wrote: ", out_png, " and ", out_pdf)
  invisible(NULL)
}

# ==============================================================================
# SECTION 6: DISPATCH
# ==============================================================================

for (jid in TASKS_TO_RUN) {
  run_one_job(as.integer(jid))
}

log_info("[DONE] Outputs written under: ", FIG_DIR)
