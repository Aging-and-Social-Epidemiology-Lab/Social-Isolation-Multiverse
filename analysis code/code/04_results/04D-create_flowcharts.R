#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 04D_create_flowcharts.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran, Ruijia Chen, Andrew Philips
##
## ROLE
##   • Generate Stage 04 flowchart figures (Nature Human Behaviour style):
##       (1) Analytical flow: Score Generation → G-Computation loop → OUTPUT
##       (2) Data curation + exposure–outcome timeline (LBQ Sample A vs B)
##
## PIPELINE / CONFIG (CENTRALIZED)
##   • config/paths.yml (inputs + stage outputs)
##   • PATHS_YML env var optionally overrides default config path
##
## INPUTS
##   • None (figures are programmatically drawn; no data inputs required).
##
## OUTPUTS (written to Stage 04 figures_flowcharts)
##   • flowchart_scoregen_with_gcomp_core_new.png
##   • flowchart_data_curation.png
##
## RUN MODES
##   • Single-node script (no array / no parallelism required).
##   • Recommended:
##       Rscript code/04_results/04D_create_flowcharts.R
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(fs)
  library(yaml)
  library(grid)
  library(ggplot2) # harmless to load (legacy script did); not required
})

# ------------------------------------------------------------------------------
# 0) Logging helper (match pipeline style)
# ------------------------------------------------------------------------------
say <- function(...) cat(sprintf("[%s] %s\n",
                                 format(Sys.time(), "%H:%M:%S"),
                                 paste0(..., collapse = "")))

# ------------------------------------------------------------------------------
# 1) Paths (paths.yml-driven)
# ------------------------------------------------------------------------------
PATHS_YML <- Sys.getenv("PATHS_YML", file.path("config", "paths.yml"))
if (!file.exists(PATHS_YML)) stop("[PATHS] Missing paths.yml at: ", PATHS_YML)

paths <- yaml::read_yaml(PATHS_YML)

out_root <- paths$out_root
if (is.null(out_root) || !nzchar(out_root)) stop("[PATHS] out_root missing in paths.yml")

flow_dir_rel <- paths$outputs$stage_04$figures_flowcharts
if (is.null(flow_dir_rel) || !nzchar(flow_dir_rel)) {
  stop("[PATHS] outputs.stage_04.figures_flowcharts missing in paths.yml")
}

OUT_DIR <- fs::path(out_root, flow_dir_rel)
fs::dir_create(OUT_DIR)

say("[CONFIG] PATHS_YML = ", PATHS_YML)
say("[CONFIG] OUT_DIR   = ", OUT_DIR)

# ==============================================================================
# FLOWCHART 1: Score Generation + G-Computation Loop (legacy preserved)
# ==============================================================================

# ---- Legacy palette (unchanged) ----
col_scoregen        <- "#E6EEF5" # Very light steel blue
col_gcomp           <- "#E8EDE5" # Very light sage green
col_scoregen_border <- "#4A6FA5" # Steel blue (muted)
col_gcomp_border    <- "#5B8266" # Sage green (muted)
col_connector       <- "#5D5D5D" # Dark gray for connectors
col_loop            <- "#8B5A83" # Muted purple/mauve for loop
col_text            <- "#2D2D2D" # Near black text
col_header          <- "#1A1A1A" # Black header
col_bg              <- "#FFFFFF" # White background

# ---- Legacy helper functions (unchanged) ----
draw_box <- function(x, y, width, height, label,
                     fill_col = "white",
                     border_col = "black",
                     label_col = "black",
                     cex = 1.0,
                     line_step = 0.22,
                     border_lwd = 1.8,
                     title_bold = TRUE) {
  
  rect(x - width/2, y - height/2,
       x + width/2, y + height/2,
       col = fill_col, border = border_col, lwd = border_lwd)
  
  lines   <- strsplit(label, "\n", fixed = TRUE)[[1]]
  n_lines <- length(lines)
  
  total_h <- (n_lines - 1) * line_step
  start_y <- y + total_h / 2
  
  for (i in seq_len(n_lines)) {
    font_type <- ifelse(i == 1 && title_bold, 2, 1)
    text(x, start_y - (i - 1) * line_step, lines[i],
         cex = cex, adj = c(0.5, 0.5), col = label_col, font = font_type)
  }
}

draw_header <- function(x, y, label, col = col_header, cex = 1.3) {
  text(x, y, label, cex = cex, col = col, font = 2, adj = c(0.5, 0.5))
}

draw_conn <- function(x0, y0, x1, y1, col = col_connector, lwd = 1.5, arr = FALSE) {
  if (arr) {
    arrows(x0, y0, x1, y1, col = col, lwd = lwd, length = 0.10, angle = 25, code = 2)
  } else {
    segments(x0, y0, x1, y1, col = col, lwd = lwd)
  }
}

mid_arrowhead <- function(x0, y0, x1, y1,
                          direction = c("forward","backward"),
                          col = col_loop,
                          lwd = 1.8,
                          head_len = 0.22) {
  direction <- match.arg(direction)
  mx <- (x0 + x1) / 2
  my <- (y0 + y1) / 2
  
  dx <- x1 - x0
  dy <- y1 - y0
  L  <- sqrt(dx*dx + dy*dy)
  if (L == 0) return(invisible(NULL))
  
  ux <- dx / L
  uy <- dy / L
  
  hx <- mx + ux * head_len/2
  hy <- my + uy * head_len/2
  tx <- mx - ux * head_len/2
  ty <- my - uy * head_len/2
  
  if (direction == "forward") {
    arrows(tx, ty, hx, hy, col = col, lwd = lwd, length = 0.10, angle = 25, code = 2)
  } else {
    arrows(hx, hy, tx, ty, col = col, lwd = lwd, length = 0.10, angle = 25, code = 2)
  }
}

# ---- Render flowchart 1 (unchanged drawing logic) ----
out1 <- fs::path(OUT_DIR, "flowchart_scoregen_with_gcomp_core_new.png")

png(file = out1, width = 16, height = 10, units = "in", res = 300)

par(mar = c(0.3, 0.3, 0.3, 0.3), family = "sans")
plot(1, type = "n", xlim = c(0, 16), ylim = c(0, 10.5),
     axes = FALSE, xlab = "", ylab = "")

rect(0, 0, 16, 10.5, col = col_bg, border = NA)

draw_header(4.0, 10.0, "Score Generation", col = col_scoregen_border, cex = 1.2)
draw_header(12.2, 10.0, "G-Computation",   col = col_gcomp_border,    cex = 1.2)

text(12.2, 9.55, "Iterate over", cex = 0.80, col = col_loop, font = 3, adj = c(0.5, 0.5))
text(12.2, 9.30, "~42M scores",  cex = 0.80, col = col_loop, font = 3, adj = c(0.5, 0.5))

# ---- G-COMPUTATION COLUMN (RIGHT) ----
x_right <- 12.2
box_w_g <- 5.0
gap     <- 0.5

g_h3 <- 0.60
g_h4 <- 0.75
g_h5 <- 0.95
g_h6 <- 0.80
g_h7 <- 0.70
g_h8 <- 0.65

g_y3 <- 8.5
g_y4 <- g_y3 - (g_h3/2 + gap + g_h4/2)
g_y5 <- g_y4 - (g_h4/2 + gap + g_h5/2)
g_y6 <- g_y5 - (g_h5/2 + gap + g_h6/2)
g_y7 <- g_y6 - (g_h6/2 + gap + g_h7/2)
g_y8 <- g_y7 - (g_h7/2 + gap + g_h8/2)

draw_box(x_right, g_y3, box_w_g, g_h3, "1. Select one SI score as exposure",
         fill_col = col_gcomp, border_col = col_gcomp_border,
         label_col = col_text, cex = 0.85)

g_lab4 <- paste("2. Fit linear mixed-effects model",
                "Random intercept for subjects",
                sep = "\n")
draw_box(x_right, g_y4, box_w_g, g_h4, g_lab4,
         fill_col = col_gcomp, border_col = col_gcomp_border,
         label_col = col_text, cex = 0.82, line_step = 0.22)

g_lab5 <- paste("3. Predict potential outcomes",
                "Observed: Y(SI = observed)",
                "Counterfactual: Y(SI = min)",
                sep = "\n")
draw_box(x_right, g_y5, box_w_g, g_h5, g_lab5,
         fill_col = col_gcomp, border_col = col_gcomp_border,
         label_col = col_text, cex = 0.82, line_step = 0.22)

g_lab6 <- paste("4. Compute causal contrast",
                "Delta = E[Y|SI=min] - E[Y|SI=obs]",
                sep = "\n")
draw_box(x_right, g_y6, box_w_g, g_h6, g_lab6,
         fill_col = col_gcomp, border_col = col_gcomp_border,
         label_col = col_text, cex = 0.82, line_step = 0.22)

g_lab7 <- paste("5. Compute standard error",
                "SE(Delta) = \u03B2 \u00D7 score contrast",
                sep = "\n")
draw_box(x_right, g_y7, box_w_g, g_h7, g_lab7,
         fill_col = col_gcomp, border_col = col_gcomp_border,
         label_col = col_text, cex = 0.82, line_step = 0.22)

g_lab8 <- "6. Save \u0394 and SE for this score"
draw_box(x_right, g_y8, box_w_g, g_h8, g_lab8,
         fill_col = col_gcomp, border_col = col_gcomp_border,
         label_col = col_text, cex = 0.83)

draw_conn(x_right, g_y3 - g_h3/2, x_right, g_y4 + g_h4/2, arr = TRUE)
draw_conn(x_right, g_y4 - g_h4/2, x_right, g_y5 + g_h5/2, arr = TRUE)
draw_conn(x_right, g_y5 - g_h5/2, x_right, g_y6 + g_h6/2, arr = TRUE)
draw_conn(x_right, g_y6 - g_h6/2, x_right, g_y7 + g_h7/2, arr = TRUE)
draw_conn(x_right, g_y7 - g_h7/2, x_right, g_y8 + g_h8/2, arr = TRUE)

# ---- SCORE-GEN COLUMN (LEFT): 1–4 ONLY ----
x_left      <- 4.0
box_w       <- 6.2
box_w_split <- 2.9

h_1 <- 0.85
h_2 <- 0.55
h_3 <- 0.85
h_4 <- 1.0

g_top_edge    <- g_y3 + g_h3/2
g_bottom_edge <- g_y8 - g_h8/2

target_span <- g_top_edge - g_bottom_edge
fixed_span  <- (h_1 + h_2 + h_3 + h_4)
gap_s <- (target_span - fixed_span)/3

y_1 <- g_top_edge - h_1/2
y_2 <- y_1 - (h_1/2 + gap_s + h_2/2)
y_3 <- y_2 - (h_2/2 + gap_s + h_3/2)
y_4 <- y_3 - (h_3/2 + gap_s + h_4/2)

lab_1 <- paste(
  "1. Extract baseline social isolation items",
  "22 variables: contact, proximity,",
  "volunteering, social activities",
  sep = "\n"
)
draw_box(x_left, y_1, box_w, h_1, lab_1,
         fill_col = col_scoregen, border_col = col_scoregen_border,
         label_col = col_text, cex = 0.88, line_step = 0.23)

gap_2 <- 0.4
x_2A  <- x_left - box_w_split/2 - gap_2/2
x_2B  <- x_left + box_w_split/2 + gap_2/2

draw_box(x_2A, y_2, box_w_split, h_2, "2A. Monthly cutoff",
         fill_col = col_scoregen, border_col = col_scoregen_border,
         label_col = col_text, cex = 0.85)
draw_box(x_2B, y_2, box_w_split, h_2, "2B. Weekly cutoff",
         fill_col = col_scoregen, border_col = col_scoregen_border,
         label_col = col_text, cex = 0.85)

lab_3 <- paste(
  "3. Generate item combinations",
  "All non-empty subsets: 2^22 - 1",
  "(~42 million definitions, including ~33 million binary definitions)",
  sep = "\n"
)
draw_box(x_left, y_3, box_w, h_3, lab_3,
         fill_col = col_scoregen, border_col = col_scoregen_border,
         label_col = col_text, cex = 0.88, line_step = 0.23)

lab_4 <- paste(
  "4. Compute composite SI scores",
  "Z-score continuous versions",
  "Dichotomize: 20th/25th/33rd/50th percentile",
  sep = "\n"
)
draw_box(x_left, y_4, box_w, h_4, lab_4,
         fill_col = col_scoregen, border_col = col_scoregen_border,
         label_col = col_text, cex = 0.88, line_step = 0.23)

split_y <- y_2 + h_2/2 + 0.22
draw_conn(x_left, y_1 - h_1/2, x_left, split_y)
draw_conn(x_left, split_y, x_2A, y_2 + h_2/2, arr = TRUE)
draw_conn(x_left, split_y, x_2B, y_2 + h_2/2, arr = TRUE)

join_y <- y_3 + h_3/2 + 0.22
draw_conn(x_2A, y_2 - h_2/2, x_2A, join_y)
draw_conn(x_2B, y_2 - h_2/2, x_2B, join_y)
draw_conn(x_2A, join_y, x_2B, join_y)
draw_conn(x_left, join_y, x_left, y_3 + h_3/2, arr = TRUE)

draw_conn(x_left, y_3 - h_3/2, x_left, y_4 + h_4/2, arr = TRUE)

# ---- FINAL OUTPUT ----
x_out <- x_right
w_out <- 5.8
h_out <- 0.65
out_gap <- 0.55
y_out <- g_y8 - (g_h8/2 + out_gap + h_out/2)

lab_out <- "OUTPUT: ~42M deltas and SEs"
draw_box(x_out, y_out, w_out, h_out, lab_out,
         fill_col = "#F2F2F2", border_col = col_connector,
         label_col = col_text, cex = 0.90, border_lwd = 2.2)

draw_conn(x_right, g_y8 - g_h8/2, x_out, y_out + h_out/2,
          col = col_connector, lwd = 3.0, arr = TRUE)

# ---- CROSS-COLUMN LOOP (mauve) ----
hub_x <- x_left + box_w/2
hub_y <- y_4

channel_x <- 8.3
g3_left   <- x_right - box_w_g/2
g8_left   <- x_right - box_w_g/2

loop_mid_y <- (g_y3 + g_y8) / 2
turn_x <- (hub_x + channel_x) / 2

draw_conn(hub_x, hub_y, turn_x, hub_y, col = col_loop, lwd = 1.8)
draw_conn(turn_x, hub_y, turn_x, loop_mid_y, col = col_loop, lwd = 1.8)
draw_conn(turn_x, loop_mid_y, channel_x, loop_mid_y, col = col_loop, lwd = 1.8)

draw_conn(channel_x, g_y8, channel_x, g_y3, col = col_loop, lwd = 1.8)
draw_conn(channel_x, g_y3, g3_left, g_y3, col = col_loop, lwd = 1.8)
draw_conn(g8_left, g_y8, channel_x, g_y8, col = col_loop, lwd = 1.8)

mid_arrowhead(channel_x, g_y3, g3_left, g_y3,
              direction = "forward", col = col_loop, lwd = 1.8, head_len = 0.22)

mid_arrowhead(channel_x, g_y8, g8_left, g_y8,
              direction = "backward", col = col_loop, lwd = 1.8, head_len = 0.22)

dev.off()
say("[WRITE] Saved: ", out1)

# ==============================================================================
# FLOWCHART 2: Data Curation + Exposure–Outcome Timeline (legacy preserved)
# ==============================================================================

# ---- Legacy helper (unused in drawing but preserved verbatim) ----
draw_box_score <- function(x, y, width, height, label,
                           col, label_col = "black", cex = 1.0) {
  rect(x - width/2, y - height/2,
       x + width/2, y + height/2,
       col = col, border = "black", lwd = 2.5)
  
  x_left <- x - width/2 + 0.25
  
  if (grepl("\n", label, fixed = TRUE)) {
    lines    <- strsplit(label, "\n", fixed = TRUE)[[1]]
    n_lines  <- length(lines)
    
    line_step    <- 0.24
    total_height <- (n_lines - 1) * line_step
    start_y      <- y + total_height / 2
    
    for (i in seq_len(n_lines)) {
      text(x_left,
           start_y - (i - 1) * line_step,
           lines[i],
           cex  = cex,
           adj  = c(0, 0.5),
           col  = label_col,
           font = 2)
    }
  } else {
    text(x_left, y,
         label,
         cex  = cex,
         adj  = c(0, 0.5),
         col  = label_col,
         font = 2)
  }
}

# ---- Legacy palette (unchanged) ----
col_bg   <- "#FFFFFF"
col_text <- "#2D2D2D"
col_axis <- "#5D5D5D"

col_blue_fill    <- "#E6EEF5"
col_blue_border  <- "#4A6FA5"
col_sage_fill    <- "#E8EDE5"
col_sage_border  <- "#5B8266"
col_gray_fill    <- "#F1F3F4"
col_gray_border  <- "#566573"
col_peach_fill   <- "#F4E6D7"
col_peach_border <- "#9C5900"

col_exp    <- "#4A6FA5"
col_first  <- "#B36A3E"
col_follow <- "#5B8266"

# ---- Output device ----
out2 <- fs::path(OUT_DIR, "flowchart_data_curation.png")

png(file = out2, width = 10, height = 6, units = "in", res = 300)

par(mar = c(0, 0, 0, 0), family = "sans")
plot(1, type = "n", xlim = c(0, 10), ylim = c(0, 9),
     xlab = "", ylab = "", axes = FALSE)

rect(0, 0, 10, 9, col = col_bg, border = NA)

draw_box_curation <- function(x, y, width, height, label,
                              col = "white",
                              header_col = col_text,
                              body_col   = col_text,
                              header_cex = 1.05,
                              body_cex   = 0.95,
                              border_col = "#000000",
                              border_lwd = 2.2) {
  rect(x - width/2, y - height/2,
       x + width/2, y + height/2,
       col = col, border = border_col, lwd = border_lwd)
  
  lines     <- strsplit(label, "\n", fixed = TRUE)[[1]]
  n_lines   <- length(lines)
  line_step <- 0.25
  total_h   <- (n_lines - 1) * line_step
  start_y   <- y + total_h / 2
  
  for (i in seq_len(n_lines)) {
    is_header <- (i == 1)
    text(
      x,
      start_y - (i - 1) * line_step,
      lines[i],
      cex  = if (is_header) header_cex else body_cex,
      adj  = c(0.5, 0.5),
      col  = if (is_header) header_col else body_col,
      font = if (is_header) 2 else 1
    )
  }
}

center_x <- 5

# ---- Source boxes (top row) ----
y_src <- 7.6
w_src <- 2.3
h_src <- 1.3

x_src_lbq     <- 1.8
x_src_rand    <- 4.0
x_src_tracker <- 6.2
x_src_lw      <- 8.4

lab_src_lbq <- paste("HRS LBQ 2008 & 2010", "Social isolation items", sep = "\n")
lab_src_rand <- paste("RAND 2020 file", "1992–2020 demographics", "& harmonized core data", sep = "\n")
lab_src_tracker <- paste("Tracker file", "LBQ eligibility", "& baseline weights", sep = "\n")
lab_src_lw <- paste("Langa-Weir Cognition", "Baseline & follow-up", "cognition scores", sep = "\n")

draw_box_curation(
  x_src_lbq, y_src, w_src, h_src, lab_src_lbq,
  col = col_blue_fill, header_col = col_blue_border, body_col = col_blue_border,
  header_cex = 1.0, body_cex = 0.90, border_col = col_blue_border, border_lwd = 2.2
)

draw_box_curation(
  x_src_rand, y_src, w_src, h_src, lab_src_rand,
  col = col_gray_fill, header_col = col_gray_border, body_col = col_gray_border,
  header_cex = 1.0, body_cex = 0.88, border_col = col_gray_border, border_lwd = 2.2
)

draw_box_curation(
  x_src_tracker, y_src, w_src, h_src, lab_src_tracker,
  col = col_peach_fill, header_col = col_peach_border, body_col = col_peach_border,
  header_cex = 1.0, body_cex = 0.92, border_col = col_peach_border, border_lwd = 2.2
)

draw_box_curation(
  x_src_lw, y_src, w_src, h_src, lab_src_lw,
  col = col_sage_fill, header_col = col_sage_border, body_col = col_sage_border,
  header_cex = 1.0, body_cex = 0.90, border_col = col_sage_border, border_lwd = 2.2
)

# ---- Central analytic dataset box ----
y_main <- 4.4
h_main <- 2.4
w_main <- 7.8

lab_main <- paste(
  "FINAL ANALYTIC PERSON–YEAR DATASET (N = 12,503)",
  "",
  "• LBQ 2008/2010 defines baseline social isolation year",
  "• First cognition measured 2 years after baseline & measured every 2 years",
  "• Excludes proxies, zero-weight LBQ cases, and subjects with missing baseline covariates or cognition",
  "• Follow-up censored at first death or loss-to-follow-up",
  sep = "\n"
)

draw_box_curation(
  center_x, y_main, w_main, h_main, lab_main,
  col = col_blue_fill,
  header_col = "#1A1A1A", body_col = "#1A1A1A",
  header_cex = 1.12, body_cex = 0.90,
  border_col = col_blue_border, border_lwd = 2.4
)

# ---- “Rake” connectors ----
bottom_src_y <- y_src - h_src/2
y_rake       <- 6.3
top_main_y   <- y_main + h_main/2

segments(x_src_lbq,     bottom_src_y, x_src_lbq,     y_rake, lwd = 2.2, col = col_axis)
segments(x_src_rand,    bottom_src_y, x_src_rand,    y_rake, lwd = 2.2, col = col_axis)
segments(x_src_tracker, bottom_src_y, x_src_tracker, y_rake, lwd = 2.2, col = col_axis)
segments(x_src_lw,      bottom_src_y, x_src_lw,      y_rake, lwd = 2.2, col = col_axis)

segments(x_src_lbq, y_rake, x_src_lw, y_rake, lwd = 2.2, col = col_axis)
segments(center_x, y_rake, center_x, top_main_y, lwd = 2.6, col = col_axis)

# ---- Timeline (bottom): TWO SEPARATE ARROW LINES (Sample B vs Sample A) ----
left_edge  <- x_src_lbq - w_src/2
right_edge <- x_src_lw  + w_src/2
arrow_pad  <- 0.25
arrow_end  <- right_edge + arrow_pad

years     <- seq(2006, 2020, by = 2)
x_years   <- seq(left_edge, right_edge, length.out = length(years))
x_of_year <- function(yr) x_years[match(yr, years)]

pt_cex <- 1.12

laneA_y <- 0.95
laneB_y <- 1.85

arrows(left_edge, laneB_y, arrow_end, laneB_y, lwd = 2.8, length = 0.12, col = col_axis)
arrows(left_edge, laneA_y, arrow_end, laneA_y, lwd = 2.8, length = 0.12, col = col_axis)

tick_h <- 0.07
segments(x_years, laneB_y - tick_h, x_years, laneB_y + tick_h, lwd = 1.4, col = col_axis)
segments(x_years, laneA_y - tick_h, x_years, laneA_y + tick_h, lwd = 1.4, col = col_axis)

year_pad <- 0.24
text(x_years, laneB_y + year_pad, labels = years, cex = 0.82, adj = 0.5, col = col_axis)
text(x_years, laneA_y + year_pad, labels = years, cex = 0.82, adj = 0.5, col = col_axis)

label_x   <- left_edge + 0.15
label_pad <- 0.54
text(label_x, laneA_y + label_pad, "HRS Leave Behind Questionnaire Sample A",
     cex = 0.98, font = 2, adj = c(0, 0.5), col = col_axis)
text(label_x, laneB_y + label_pad, "HRS Leave Behind Questionnaire Sample B",
     cex = 0.98, font = 2, adj = c(0, 0.5), col = col_axis)

points(x_of_year(2010), laneA_y, pch = 16, cex = pt_cex, col = col_exp)
points(x_of_year(2012), laneA_y, pch = 16, cex = pt_cex, col = col_first)
points(x_years[years >= 2014], rep(laneA_y, sum(years >= 2014)),
       pch = 16, cex = pt_cex, col = col_follow)

points(x_of_year(2008), laneB_y, pch = 16, cex = pt_cex, col = col_exp)
points(x_of_year(2010), laneB_y, pch = 16, cex = pt_cex, col = col_first)
points(x_years[years >= 2012], rep(laneB_y, sum(years >= 2012)),
       pch = 16, cex = pt_cex, col = col_follow)

legend_y <- 0.55
legend_x <- left_edge + 0.70

legend(
  x         = legend_x,
  y         = legend_y,
  legend    = c("Social isolation baseline", "First outcome measurement", "Follow-up outcome measurement"),
  pch       = 16,
  col       = c(col_exp, col_first, col_follow),
  pt.cex    = 1.02,
  cex       = 0.92,
  bty       = "n",
  horiz     = TRUE,
  x.intersp = 0.85,
  y.intersp = 1.0,
  text.col  = c(col_exp, col_first, col_follow)
)

dev.off()
say("[WRITE] Saved: ", out2)

say("[OK] 04D_create_flowcharts.R complete.")