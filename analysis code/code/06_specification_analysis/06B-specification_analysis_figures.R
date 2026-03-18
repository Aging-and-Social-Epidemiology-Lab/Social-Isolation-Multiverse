#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 06_specification_analysis/06B-generate_specification_figures.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran, Andrew Philips
##
## ROLE
##   Non-array script. Run once after ALL 8 tasks of 06A have completed.
##
##   1. CONSOLIDATE — reads the 8 per-slot RDS files from results_slots_dir,
##      binds them into a single table, and writes:
##          stage_06 / results_all   (exploratory_results.rds)
##
##   2. SUMMARISE — extracts coefficient tables and writes:
##          stage_06 / top_predictors     (top_predictors.csv)
##          stage_06 / variance_explained (variance_explained.csv)
##          stage_06 / separation_flagged_terms.csv  ← NEW
##
##   3. FIGURES — produces forest plots for both analyses:
##          Per-slot figures (items delta, items sign, decisions delta,
##                            decisions sign) × (level, decline):
##              stage_06 / figures_items     / fig_{analysis}_slot_{N}.{png|pdf}
##              stage_06 / figures_decisions / fig_{analysis}_slot_{N}.{png|pdf}
##
##          2×1 summary figure (all 4 slots per analysis):
##              stage_06 / figures_summary / fig_{analysis}_summary_2x1.{png|pdf}
##
## REVISION NOTES (vs prior version)
##   • CHANGE 1 (Section 4): Added separation detection after consolidation.
##       Flags logistic estimates with |estimate| > 10 AND se > 10 as likely
##       complete/quasi-complete separation. Writes a QC CSV:
##           summaries_dir / separation_flagged_terms.csv
##       The underlying results_all object is NOT modified — flagging only.
##
##   • CHANGE 2 (Section 6b): Added .winsorise_logistic() helper.
##       Caps estimate, CI_lower, CI_upper at ±LOGISTIC_WINSOR_LIMIT (default 10)
##       for logistic slots ONLY and ONLY on the plot data copy — the saved
##       results files are never altered. A log_warn() is emitted listing
##       which terms were capped so the action is always traceable.
##
##   • CHANGE 3 (Section 10): Applied winsorization inside the figure loop.
##       Before passing data to .build_items_data() or .build_decisions_data(),
##       logistic slots (2 and 4) are winsorised on a copy of the data.
##       Linear slots (1 and 3) are unaffected.
##
## PIPELINE POSITION
##   • Stage 06: Specification Analysis
##   • Inputs : stage_06 / results_slots_dir / exploratory_{analysis}_slot_{##}.rds
##   • Outputs: all stage_06 result / summary / figure paths
##
## PIPELINE / CONFIG
##   • config/paths.yml           (inputs + outputs)
##   • config/analysis_params.yml (optional)
##   • code/utils/io_helpers.R
##   • code/utils/plotting_themes.R
##
## REQUIRED ENVIRONMENT VARIABLES
##   • MULTIVERSE_CODE_ROOT
##
## RUNTIME TOGGLES (ENV VARS)
##   • SPEC_SHOW_TITLES       : logical; add ggplot titles (default: FALSE)
##   • SPEC_TOP_N             : integer; top N predictors in summaries (default: 15)
##   • LOGISTIC_WINSOR_LIMIT  : numeric; cap for logistic CIs on plots (default: 10)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(stringr)
  library(dplyr)
  library(forcats)
  library(scales)
  library(grid)
  library(fs)
})

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

io_path    <- fs::path(code_root, "utils", "io_helpers.R")
theme_path <- fs::path(code_root, "utils", "plotting_themes.R")

if (!fs::file_exists(io_path))    stop("[FATAL] io_helpers.R not found: ",    io_path)
if (!fs::file_exists(theme_path)) stop("[FATAL] plotting_themes.R not found: ", theme_path)

source(io_path)
source(theme_path)

PATHS  <- load_paths()
PARAMS <- load_params()

.compress <- "xz"
if (!is.null(PARAMS$computation$io$compression) && nzchar(PARAMS$computation$io$compression)) {
  .compress <- PARAMS$computation$io$compression
}

# ==============================================================================
# SECTION 1: RUNTIME TOGGLES
# ==============================================================================

SHOW_TITLES <- as.logical(Sys.getenv("SPEC_SHOW_TITLES", "FALSE"))
if (is.na(SHOW_TITLES)) SHOW_TITLES <- FALSE

TOP_N <- suppressWarnings(as.integer(Sys.getenv("SPEC_TOP_N", "15")))
if (is.na(TOP_N) || TOP_N < 1L) TOP_N <- 15L

# ── CHANGE 2 (toggle) ─────────────────────────────────────────────────────────
# Cap for logistic estimate / CI columns on PLOT DATA ONLY.
# Does not affect saved results. Raise or lower as needed.
LOGISTIC_WINSOR_LIMIT <- suppressWarnings(
  as.numeric(Sys.getenv("LOGISTIC_WINSOR_LIMIT", "10"))
)
if (!is.finite(LOGISTIC_WINSOR_LIMIT) || LOGISTIC_WINSOR_LIMIT <= 0) {
  LOGISTIC_WINSOR_LIMIT <- 10
}
# ── END CHANGE 2 (toggle) ─────────────────────────────────────────────────────

log_info("Stage 06B starting.")
log_info("SHOW_TITLES=", SHOW_TITLES,
         " | TOP_N=", TOP_N,
         " | LOGISTIC_WINSOR_LIMIT=", LOGISTIC_WINSOR_LIMIT)

# ==============================================================================
# SECTION 2: RESOLVE PATHS
# ==============================================================================

SLOTS_DIR         <- get_path("stage_06", "results_slots_dir",  paths = PATHS)
RESULTS_ALL       <- get_path("stage_06", "results_all",         paths = PATHS, create_dir = TRUE)
SUMMARIES_DIR     <- get_path("stage_06", "summaries_dir",       paths = PATHS, create_dir = TRUE)
TOP_PRED_PATH     <- get_path("stage_06", "top_predictors",      paths = PATHS, create_dir = TRUE)
VAR_EXP_PATH      <- get_path("stage_06", "variance_explained",  paths = PATHS, create_dir = TRUE)
FIG_SUMMARY_DIR   <- get_path("stage_06", "figures_summary",     paths = PATHS, create_dir = TRUE)

# ==============================================================================
# SECTION 3: CONSOLIDATE SLOT FILES
# ==============================================================================

log_info("=== STEP 1: CONSOLIDATE ===")

slot_files <- sort(as.character(fs::dir_ls(
  SLOTS_DIR,
  regexp = "exploratory_(level|decline)_slot_\\d{2}\\.rds$",
  type   = "file"
)))

if (!length(slot_files)) {
  stop("[FATAL] No slot files found in: ", SLOTS_DIR,
       "\n  Expected pattern: exploratory_{analysis}_slot_NN.rds",
       "\n  Ensure all 8 tasks of 06A have completed successfully.")
}

log_info("Found ", length(slot_files), " slot files.")
if (length(slot_files) < 8L) {
  log_warn("Expected 8 slot files (4 slots × 2 analyses); only found ", length(slot_files),
           ". Results may be incomplete.")
}

all_slots <- lapply(slot_files, function(fp) {
  log_info("  Reading: ", basename(fp))
  dt <- read_rds_safe(fp)
  if (is.null(dt)) {
    log_warn("  [SKIP] Failed to read: ", basename(fp))
    return(NULL)
  }
  as.data.table(dt)
})
all_slots <- Filter(Negate(is.null), all_slots)

if (!length(all_slots)) stop("[FATAL] All slot files failed to load.")

results_all <- rbindlist(all_slots, use.names = TRUE, fill = TRUE)
log_info("Consolidated rows: ", nrow(results_all),
         " | analyses: ", paste(unique(results_all$analysis_label), collapse = ", "),
         " | slots: ",    paste(sort(unique(results_all$slot_id)), collapse = ", "))

write_rds_safe(results_all, RESULTS_ALL, compress = .compress,
               validate = TRUE, verbose = TRUE)

# ==============================================================================
# SECTION 4: SUMMARIES
# ==============================================================================

log_info("=== STEP 2: SUMMARIES ===")

# Helper: strip intercept and failed rows
.usable_terms <- function(dt) {
  dt[term != "(Intercept)" &
       is.finite(estimate) &
       !fit_method %chin% c("too_sparse", "too_sparse_grouped_glm",
                            "failed_grouped_glm", "failed_bigglm_and_glm",
                            "failed_bigglm_items")]
}

# ── Top predictors ─────────────────────────────────────────────────────────────
top_pred <- .usable_terms(results_all)[
  , .SD,
  .SDcols = c("analysis_label", "predictor_family", "outcome_type",
              "model_class", "term", "estimate", "se",
              "CI_lower", "CI_upper", "p_value", "n_obs")
][, abs_estimate := abs(estimate)][
  order(analysis_label, predictor_family, outcome_type, -abs_estimate)
][, head(.SD, TOP_N),
  by = .(analysis_label, predictor_family, outcome_type)][,
  abs_estimate := NULL]

fwrite(top_pred, TOP_PRED_PATH)
log_info("Saved top_predictors.csv: ", nrow(top_pred), " rows → ", basename(TOP_PRED_PATH))

# ── Variance explained ─────────────────────────────────────────────────────────
var_exp <- results_all[
  model_class == "linear" & is.finite(r_squared),
  .(analysis_label, predictor_family, outcome_type,
    model_class, fit_method, n_obs, r_squared)
][, unique(.SD)]

fwrite(var_exp, VAR_EXP_PATH)
log_info("Saved variance_explained.csv: ", nrow(var_exp), " rows → ", basename(VAR_EXP_PATH))

# ── CHANGE 1: Separation detection ────────────────────────────────────────────
# Flag logistic estimates where |estimate| > 10 AND se > 10.
# These are hallmarks of complete or quasi-complete separation (MLE divergence).
# The results_all object is NOT modified — this is a QC flag only.
# A CSV is written to summaries_dir for transparency and manuscript reference.

SEP_THRESHOLD <- 10   # log-OR magnitude above which we flag as likely separation

results_all[, separation_flag := (
  model_class == "logistic" &
  is.finite(estimate) &
  is.finite(se) &
  abs(estimate) > SEP_THRESHOLD &
  se            > SEP_THRESHOLD
)]

n_sep_flagged <- sum(results_all$separation_flag, na.rm = TRUE)

if (n_sep_flagged > 0L) {
  sep_terms <- unique(results_all[separation_flag == TRUE,
                                   paste(analysis_label, term, sep = "/")])
  log_warn("[SEPARATION] ", n_sep_flagged, " logistic row(s) flagged for likely complete ",
           "separation (|estimate| > ", SEP_THRESHOLD, " AND se > ", SEP_THRESHOLD, ").")
  log_warn("[SEPARATION] Affected analysis/term: ", paste(sep_terms, collapse = ", "))
  log_warn("[SEPARATION] These estimates are NOT removed from results_all. ",
           "Logistic PLOT DATA will be winsorised at ±", LOGISTIC_WINSOR_LIMIT,
           " for display only.")

  sep_table <- results_all[separation_flag == TRUE,
    .(analysis_label, predictor_family, outcome_type, model_class,
      fit_method, slot_id, term,
      estimate, se, CI_lower, CI_upper,
      n_obs, n_event, n_non_event)]

  sep_csv_path <- fs::path(SUMMARIES_DIR, "separation_flagged_terms.csv")
  fwrite(sep_table, sep_csv_path)
  log_info("[SEPARATION] QC table written: ", basename(sep_csv_path))

} else {
  log_info("[SEPARATION] No separation-flagged logistic estimates detected.")
}

# Drop helper column from results_all (not needed downstream)
results_all[, separation_flag := NULL]
# ── END CHANGE 1 ──────────────────────────────────────────────────────────────

# ==============================================================================
# SECTION 5: FIGURE CONSTANTS
# ==============================================================================

log_info("=== STEP 3: FIGURES ===")

W_1COL_IN <- 88  / 25.4
W_2COL_IN <- 180 / 25.4
FIG_DPI   <- 300L

SLOT_FIG_W    <- 5.4
SLOT_FIG_H    <- 6.6
SUMMARY_FIG_W <- W_2COL_IN
SUMMARY_FIG_H <- 6.5
SUMMARY_2X1_W <- W_2COL_IN * 1.35
SUMMARY_2X1_H <- 5.5

ITEM_DOMAIN_LEVELS     <- c("Structural", "Proximity", "Contact",
                            "Social activity", "Other")
DECISION_DOMAIN_LEVELS <- c("Number of items", "Score type, cutoff",
                            "Cutoff frequency", "Other")
SCORE_TYPE_LEVELS      <- c("continuous", "median", "tertile",
                            "quartile", "quintile")

NPG_ITEM_COLORS <- c(
  "Structural"      = "#E64B35",
  "Proximity"       = "#4DBBD5",
  "Contact"         = "#00A087",
  "Social activity" = "#3C5488",
  "Other"           = "#F39B7F"
)
NPG_DECISION_COLORS <- c(
  "Number of items"    = "#8491B4",
  "Score type, cutoff" = "#91D1C2",
  "Cutoff frequency"   = "#7E6148",
  "Other"              = "#B09C85"
)

# ==============================================================================
# SECTION 6: LABEL / DOMAIN HELPERS
# ==============================================================================

ITEM_LABEL_OVERRIDES <- c(
  live_alone           = "Lives alone",
  live_w_partner       = "Lives w/partner",
  unmarried            = "Unmarried",
  chi_meet_binary      = "Meets w/children",
  chi_phone_binary     = "Phone contact w/children",
  chi_email_binary     = "Email/text w/children",
  fam_meet_binary      = "Meets w/family",
  fam_phone_binary     = "Phone contact w/family",
  fam_email_binary     = "Email/text w/family",
  fri_meet_binary      = "Meets w/friends",
  fri_phone_binary     = "Phone contact w/friends",
  fri_email_binary     = "Email/text w/friends",
  charity_binary       = "Charity activities",
  edu_act_binary       = "Educational activities",
  sport_social_binary  = "Sports/social clubs",
  non_religious_binary = "Non-religious organizations",
  religious_binary     = "Religious service attendance",
  cntct_neighb         = "Contact w/neighbors",
  chi_near             = "Children live nearby",
  fri_near             = "Friends live nearby",
  rel_near             = "Relatives live nearby",
  volunteer            = "Volunteers"
)

DECISION_LABEL_OVERRIDES <- c(
  n_items            = "Number of items included",
  is_weekly          = "Weekly",
  score_typemedian   = "Above median",
  score_typetertile  = "Top tertile",
  score_typequartile = "Top quartile",
  score_typequintile = "Top quintile"
)

.item_domain <- function(v) {
  dplyr::case_when(
    v %in% c("live_alone", "live_w_partner", "unmarried")        ~ "Structural",
    v %in% c("chi_near", "fri_near", "rel_near")                 ~ "Proximity",
    str_detect(v, "^chi_|^fam_|^fri_|cntct_neighb")              ~ "Contact",
    v %in% c("charity_binary", "edu_act_binary", "sport_social_binary",
             "religious_binary", "non_religious_binary", "volunteer") ~ "Social activity",
    TRUE ~ "Other"
  )
}

.decision_domain <- function(v) {
  dplyr::case_when(
    str_detect(v, "n_items")     ~ "Number of items",
    str_detect(v, "^score_type") ~ "Score type, cutoff",
    v == "is_weekly"             ~ "Cutoff frequency",
    TRUE                         ~ "Other"
  )
}

.pretty_item_label <- function(v) {
  out <- character(length(v))
  hit <- v %in% names(ITEM_LABEL_OVERRIDES)
  out[hit]  <- ITEM_LABEL_OVERRIDES[v[hit]]
  out[!hit] <- v[!hit] |>
    str_remove("_binary(_m|_w)?$") |>
    str_remove("(_m|_w)$") |>
    str_replace_all("_", " ") |>
    str_squish() |>
    str_to_sentence()
  out
}

.pretty_decision_label <- function(v) {
  out <- character(length(v))
  hit <- v %in% names(DECISION_LABEL_OVERRIDES)
  out[hit]  <- DECISION_LABEL_OVERRIDES[v[hit]]
  out[!hit] <- v[!hit] |>
    str_replace("^score_type", "Score type: ") |>
    str_replace_all("_", " ") |>
    str_to_sentence()
  out
}

# ==============================================================================
# SECTION 6b: WINSORIZATION HELPER  ← CHANGE 2
# ==============================================================================
# Caps estimate, CI_lower, CI_upper on a COPY of plot data at ±limit.
# Only called for logistic slots (2 and 4). Never modifies results_all.
# Emits a log_warn() listing every term that was capped, so the action
# is always visible in the job log.

.winsorise_logistic <- function(dt, limit = LOGISTIC_WINSOR_LIMIT,
                                 analysis = "", slot_id = NA_integer_) {

  dt <- copy(dt)   # never mutate the caller's data

  capped_terms <- character(0)

  for (col in c("estimate", "CI_lower", "CI_upper")) {
    if (!col %in% names(dt)) next

    hi_mask <- is.finite(dt[[col]]) & dt[[col]] >  limit
    lo_mask <- is.finite(dt[[col]]) & dt[[col]] < -limit

    if (any(hi_mask) || any(lo_mask)) {
      affected <- unique(as.character(dt$term[hi_mask | lo_mask]))
      capped_terms <- union(capped_terms, affected)
      dt[hi_mask, (col) :=  limit]
      dt[lo_mask, (col) := -limit]
    }
  }

  if (length(capped_terms)) {
    log_warn("[WINSOR] analysis=", analysis, " slot=", slot_id,
             " | logistic estimates winsorised to ±", limit,
             " (plot display only — results_all unchanged).",
             " Affected terms: ", paste(capped_terms, collapse = ", "))
  }

  dt[]
}
# ── END CHANGE 2 ──────────────────────────────────────────────────────────────

# ==============================================================================
# SECTION 7: DATA BUILDERS FOR EACH SLOT
# ==============================================================================

.build_items_data <- function(res) {
  dt <- as.data.table(res)[term != "(Intercept)" & is.finite(estimate)]
  if (!nrow(dt)) return(NULL)
  dt[, domain_plot := factor(.item_domain(term), levels = ITEM_DOMAIN_LEVELS)]
  dt[, term_label  := .pretty_item_label(term)]
  dt[, row_kind    := "term"]
  setorder(dt, domain_plot, term_label)
  dt[, term_label := factor(term_label, levels = rev(unique(term_label)))]
  dt[]
}

.add_decision_group_rows <- function(dt) {
  dt <- as.data.table(dt)
  dt[, row_kind := "term"]

  has_items  <- any(str_detect(dt$term, "n_items"))
  has_cutoff <- any(dt$term == "is_weekly")
  has_score  <- any(str_detect(dt$term, "^score_type"))

  score_term_order <- c("score_typemedian", "score_typetertile",
                        "score_typequartile", "score_typequintile")
  score_map <- dt[str_detect(term, "^score_type"), .(term, term_label)]
  score_map[, ord := match(term, score_term_order)]
  score_map[is.na(ord), ord := 999L]
  setorder(score_map, ord, term_label)
  lbl_score <- score_map$term_label

  lbl_items <- dt[str_detect(term, "n_items"), term_label]
  lbl_week  <- dt[term == "is_weekly", term_label]

  .spacer <- function(i) data.table(
    term = paste0("spacer__", i), term_label = paste0("spacer ", i),
    domain_plot = factor("Other", levels = DECISION_DOMAIN_LEVELS),
    row_kind = "spacer",
    estimate = NA_real_, se = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_
  )

  extra_list <- list()
  si <- 1L
  spacer_after_items  <- character(0)
  spacer_after_cutoff <- character(0)

  if (has_items) {
    extra_list <- c(extra_list, list(data.table(
      term = "items__header", term_label = "Number of items",
      domain_plot = factor("Number of items", levels = DECISION_DOMAIN_LEVELS),
      row_kind = "header",
      estimate = NA_real_, se = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_
    )))
    if (has_cutoff || has_score) {
      extra_list <- c(extra_list, list(.spacer(si)))
      spacer_after_items <- paste0("spacer ", si); si <- si + 1L
    }
  }

  if (has_cutoff) {
    extra_list <- c(extra_list, list(
      data.table(term = "cutoff__header", term_label = "Cutoff",
                 domain_plot = factor("Cutoff frequency", levels = DECISION_DOMAIN_LEVELS),
                 row_kind = "header",
                 estimate = NA_real_, se = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_),
      data.table(term = "cutoff__ref", term_label = "Monthly (ref)",
                 domain_plot = factor("Cutoff frequency", levels = DECISION_DOMAIN_LEVELS),
                 row_kind = "ref", estimate = 0, se = NA_real_, CI_lower = 0, CI_upper = 0)
    ))
    if (has_score) {
      extra_list <- c(extra_list, list(.spacer(si)))
      spacer_after_cutoff <- paste0("spacer ", si); si <- si + 1L
    }
  }

  if (has_score) {
    extra_list <- c(extra_list, list(
      data.table(term = "scoretype__header", term_label = "Score Type",
                 domain_plot = factor("Score type, cutoff", levels = DECISION_DOMAIN_LEVELS),
                 row_kind = "header",
                 estimate = NA_real_, se = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_),
      data.table(term = "scoretype__ref", term_label = "Continuous (ref)",
                 domain_plot = factor("Score type, cutoff", levels = DECISION_DOMAIN_LEVELS),
                 row_kind = "ref", estimate = 0, se = NA_real_, CI_lower = 0, CI_upper = 0)
    ))
  }

  extra <- rbindlist(extra_list, fill = TRUE)
  if (nrow(extra)) dt <- rbind(extra, dt, fill = TRUE)

  y_order <- c(
    if (has_items)  c("Number of items",  lbl_items),
    spacer_after_items,
    if (has_cutoff) c("Cutoff", "Monthly (ref)", lbl_week),
    spacer_after_cutoff,
    if (has_score)  c("Score Type", "Continuous (ref)", lbl_score)
  )
  y_order <- y_order[y_order %in% as.character(dt$term_label)]
  y_order <- y_order[!duplicated(y_order)]

  dt[, term_label := factor(as.character(term_label), levels = rev(y_order))]
  dt[]
}

.build_decisions_data <- function(res) {
  dt <- as.data.table(res)[term != "(Intercept)" & is.finite(estimate)]
  if (!nrow(dt)) return(NULL)
  dt <- dt[str_detect(term, "^score_type") | term == "is_weekly" |
             str_detect(term, "n_items")]
  if (!nrow(dt)) return(NULL)
  dt[, term_label  := .pretty_decision_label(term)]
  dt[, domain_plot := factor(.decision_domain(term), levels = DECISION_DOMAIN_LEVELS)]
  dt[, base_order  := dplyr::case_when(
    .decision_domain(term) == "Number of items"    ~ 1L,
    .decision_domain(term) == "Cutoff frequency"   ~ 2L,
    .decision_domain(term) == "Score type, cutoff" ~ 3L,
    TRUE ~ 99L
  )]
  setorder(dt, base_order, term_label)
  dt[, base_order := NULL]
  .add_decision_group_rows(dt)
}

# ==============================================================================
# SECTION 8: CORE FOREST PLOT FUNCTION
# ==============================================================================

.plot_forest <- function(df,
                         x_scale_type    = c("delta", "OR"),
                         xlab            = NULL,
                         title           = NULL,
                         subtitle        = NULL,
                         ref_line        = 0,
                         show_legend     = TRUE,
                         legend_position = c("right", "bottom"),
                         x_limits        = NULL) {

  x_scale_type    <- match.arg(x_scale_type)
  legend_position <- match.arg(legend_position)
  dt <- as.data.table(df)

  if (!"row_kind" %in% names(dt)) dt[, row_kind := "term"]
  if (is.null(xlab)) xlab <- if (x_scale_type == "OR")
    "Log-Odds Ratio" else "Specification analysis coefficient"

  dt[, estimate_plot := estimate]
  dt[, CI_lower_plot := CI_lower]
  dt[, CI_upper_plot := CI_upper]

  has_domain <- "domain_plot" %in% names(dt) && any(!is.na(dt$domain_plot))

  if (!inherits(dt$term_label, "factor")) dt[, term_label := factor(term_label)]

  levs      <- levels(dt$term_label)
  ref_labs  <- unique(as.character(dt[row_kind == "ref", term_label]))
  levs_disp <- ifelse(levs %in% ref_labs, paste0("  ", levs), levs)

  dt[, y_var := factor(
    ifelse(row_kind == "ref",
           paste0("  ", as.character(term_label)),
           as.character(term_label)),
    levels = levs_disp
  )]

  y_limits_all  <- levels(dt$y_var)
  header_levels <- unique(as.character(dt[row_kind == "header", y_var]))

  dt_term  <- dt[row_kind == "term"  & !is.na(estimate_plot)]
  dt_ref   <- dt[row_kind == "ref"   & !is.na(estimate_plot)]
  dt_ticks <- dt[row_kind %in% c("term", "ref")]

  p <- ggplot(dt, aes(x = estimate_plot, y = y_var)) +
    geom_vline(xintercept = ref_line, linetype = "dashed", colour = "grey50") +
    theme_multiverse(base_size = 10) +
    theme(
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      axis.text.x       = element_text(size = 7),
      axis.ticks.y      = element_blank(),
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA)
    )

  if (nrow(dt_ref)) {
    p <- p + geom_point(
      data = dt_ref,
      aes(x = estimate_plot, y = y_var),
      colour = "grey70", size = 2, inherit.aes = FALSE
    )
  }

  if (nrow(dt_term)) {
    if (has_domain) {
      domain_vals <- na.omit(unique(dt$domain_plot))
      is_item_dom <- all(as.character(domain_vals) %in% ITEM_DOMAIN_LEVELS)
      palette     <- if (is_item_dom) NPG_ITEM_COLORS else NPG_DECISION_COLORS
      leg_name    <- if (is_item_dom) "Item domain" else "Decision feature"
      p <- p +
        geom_pointrange(
          data = dt_term,
          aes(x = estimate_plot, y = y_var,
              xmin = CI_lower_plot, xmax = CI_upper_plot,
              colour = domain_plot),
          inherit.aes = FALSE
        ) +
        scale_colour_manual(values = palette, name = leg_name)
    } else {
      p <- p + geom_pointrange(
        data = dt_term,
        aes(x = estimate_plot, y = y_var,
            xmin = CI_lower_plot, xmax = CI_upper_plot),
        inherit.aes = FALSE
      )
    }
  }

  p <- p + scale_x_continuous(
    n.breaks = 3,
    labels   = label_number(accuracy = if (x_scale_type == "OR") 0.001 else 0.0001,
                            trim = TRUE)
  )

  if (requireNamespace("ggtext", quietly = TRUE)) {
    p <- p +
      scale_y_discrete(
        limits = y_limits_all, drop = FALSE,
        labels = function(x) {
          x2 <- ifelse(str_detect(x, "^spacer\\s+\\d+$"), "", x)
          ifelse(x2 %in% header_levels, paste0("<b>", x2, "</b>"), x2)
        }
      ) +
      theme(axis.text.y = ggtext::element_markdown(size = 7))
  } else {
    p <- p +
      scale_y_discrete(
        limits = y_limits_all, drop = FALSE,
        labels = function(x) ifelse(str_detect(x, "^spacer\\s+\\d+$"), "", x)
      ) +
      theme(axis.text.y = element_text(size = 7))
  }

  if (nrow(dt_ticks)) {
    p <- p + geom_segment(
      data = dt_ticks,
      aes(x = -Inf, xend = -Inf, y = y_var, yend = y_var),
      inherit.aes = FALSE, linewidth = 0.30, colour = "grey30"
    )
  }

  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else if (legend_position == "bottom") {
    p <- p + theme(
      legend.position       = "bottom",
      legend.direction      = "horizontal",
      legend.title          = element_text(size = 8, face = "bold"),
      legend.text           = element_text(size = 7),
      legend.key.height     = unit(0.25, "cm"),
      legend.key.width      = unit(0.45, "cm"),
      legend.margin         = margin(t = 2),
      legend.background     = element_blank(),
      legend.box.background = element_blank()
    )
  }

  if (!is.null(x_limits) && length(x_limits) == 2L) {
    p <- p + coord_cartesian(xlim = x_limits, clip = "off")
  } else {
    p <- p + coord_cartesian(clip = "off")
  }

  p + labs(
    x        = xlab,
    y        = NULL,
    title    = if (SHOW_TITLES) title else NULL,
    subtitle = NULL
  )
}

# ==============================================================================
# SECTION 9: SAVE HELPER
# ==============================================================================

.save_fig <- function(p, dir, fname_base, width_in, height_in, dpi = FIG_DPI) {
  fs::dir_create(dir, recurse = TRUE)

  f_png <- fs::path(dir, paste0(fname_base, ".png"))
  ggplot2::ggsave(
    filename = f_png, plot = p,
    width = width_in, height = height_in, dpi = dpi,
    device = "png", bg = "white", limitsize = FALSE
  )
  log_info("  Saved: ", basename(f_png))

  f_pdf <- fs::path(dir, paste0(fname_base, ".pdf"))
  ggplot2::ggsave(
    filename = f_pdf, plot = p,
    width = width_in, height = height_in, dpi = dpi,
    device = cairo_pdf, bg = "white", limitsize = FALSE
  )
  log_info("  Saved: ", basename(f_pdf))

  invisible(p)
}

# ==============================================================================
# SECTION 10: FIGURE GENERATION
# ==============================================================================

ANALYSES <- c("level", "decline")

SLOT_META <- data.table(
  slot_id          = 1:4,
  predictor_family = c("items",  "items",  "decisions", "decisions"),
  outcome_type     = c("delta",  "sign",   "delta",     "sign"),
  model_class      = c("linear", "logistic", "linear",  "logistic")
)

slot_xtype <- list("delta", "OR", "delta", "OR")
slot_xlab  <- list(
  "Delta coefficient",
  "log(OR) for \u0394 < 0",
  "Delta coefficient",
  "log(OR) for \u0394 < 0"
)

# Logistic slot IDs — winsorization is applied only to these
LOGISTIC_SLOTS <- c(2L, 4L)

# ── Step 1: build plot data for all analyses ───────────────────────────────────
all_df_built <- list()

for (analysis in ANALYSES) {
  log_info("--- Building data for analysis=", analysis, " ---")

  slot_data <- lapply(1:4, function(sid) {
    dt <- results_all[analysis_label == analysis & slot_id == sid]
    if (!nrow(dt)) {
      log_warn("  No rows for analysis=", analysis, " slot=", sid)
      return(NULL)
    }
    dt
  })

  df_built <- vector("list", 4L)

  for (sid in 1:4) {
    res <- slot_data[[sid]]
    if (is.null(res)) { df_built[[sid]] <- NULL; next }

    sm  <- SLOT_META[slot_id == sid]
    fam <- sm$predictor_family

    # ── CHANGE 3: winsorise logistic plot data before building ────────────────
    # For logistic slots (2 and 4) apply winsorization on a copy so that
    # axis scales are readable when separation inflates any estimate.
    # Linear slots (1 and 3) are passed through unmodified.
    if (sid %in% LOGISTIC_SLOTS) {
      res <- .winsorise_logistic(res, limit = LOGISTIC_WINSOR_LIMIT,
                                  analysis = analysis, slot_id = sid)
    }
    # ── END CHANGE 3 ──────────────────────────────────────────────────────────

    df_b <- if (fam == "items") .build_items_data(res) else .build_decisions_data(res)
    df_built[[sid]] <- df_b

    if (is.null(df_b) || !nrow(df_b)) {
      log_warn("  No plot data for slot=", sid, " (", fam, " / ", sm$outcome_type, ")")
    }
  }

  all_df_built[[analysis]] <- df_built
}

# ── Step 2: four 2x1 summary figures ──────────────────────────────────────────
PANEL_MARGIN <- margin(t = 6, r = 18, b = 6, l = 18)

.build_panel <- function(df_b, sid, model_type) {
  if (is.null(df_b) || !nrow(df_b)) return(plot_spacer())

  .plot_forest(
    df              = df_b,
    x_scale_type    = slot_xtype[[sid]],
    xlab            = slot_xlab[[sid]],
    show_legend     = TRUE,
    legend_position = "bottom"
  ) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    theme(
      axis.title.x = element_text(size = 8.4, face = "bold", margin = margin(t = 7)),
      plot.margin  = PANEL_MARGIN,
      legend.position       = "bottom",
      legend.direction      = "horizontal",
      legend.box            = "horizontal",
      legend.justification  = "center",
      legend.box.just       = "center",
      legend.title          = element_text(size = 7, face = "bold"),
      legend.text           = element_text(size = 6.5),
      legend.key.height     = unit(0.22, "cm"),
      legend.key.width      = unit(0.38, "cm"),
      legend.spacing.x      = unit(0.10, "cm"),
      legend.margin         = margin(t = 2)
    )
}

MODEL_TYPES <- c("linear", "logistic")

for (analysis in ANALYSES) {
  for (mt in MODEL_TYPES) {

    sid_items <- if (mt == "linear") 1L else 2L
    sid_decs  <- if (mt == "linear") 3L else 4L

    log_info("  Building summary 2x1: analysis=", analysis, " | model=", mt,
             " | panels: items (slot ", sid_items, ") | decisions (slot ", sid_decs, ")")

    p_items <- .build_panel(all_df_built[[analysis]][[sid_items]], sid_items, mt)
    p_decs  <- .build_panel(all_df_built[[analysis]][[sid_decs]],  sid_decs,  mt)

    summary_2x1 <- (p_items | p_decs) +
      plot_layout(widths = c(1, 1), guides = "keep") +
      plot_annotation(
        theme = theme(plot.margin = margin(t = 6, r = 10, b = 10, l = 10))
      )

    .save_fig(
      summary_2x1,
      FIG_SUMMARY_DIR,
      sprintf("fig_%s_%s_summary_2x1", analysis, mt),
      SUMMARY_2X1_W,
      SUMMARY_2X1_H
    )
  }
}

log_info("Stage 06B complete.")
log_info("  exploratory_results.rds      : ", basename(RESULTS_ALL))
log_info("  top_predictors.csv           : ", basename(TOP_PRED_PATH))
log_info("  variance_explained.csv       : ", basename(VAR_EXP_PATH))
if (n_sep_flagged > 0L) {
  log_info("  separation_flagged_terms.csv : separation_flagged_terms.csv")
}