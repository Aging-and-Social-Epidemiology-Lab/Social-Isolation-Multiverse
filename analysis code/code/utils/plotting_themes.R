# ================================================================================================
# utils/plotting_themes.R
# Consistent plotting themes and color palettes for multiverse analysis
# Source this file in plotting scripts: source(file.path(code_root, "utils", "plotting_themes.R"))
# ================================================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

# ==================
# THEME DEFINITIONS
# ==================

#' Base theme for all multiverse plots
#'
#' Clean, publication-ready theme with minimal clutter
#'
#' @param base_size Base font size
#' @param base_family Font family
#' @return ggplot2 theme object
#' @export
theme_multiverse <- function(base_size = 12, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      # Overall
      plot.title = element_text(size = base_size * 1.2, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size * 0.9, color = "gray40", hjust = 0),
      plot.caption = element_text(size = base_size * 0.8, color = "gray50", hjust = 1),
      
      # Axes
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(size = base_size * 0.9),
      axis.line = element_line(color = "black", size = 0.5),
      axis.ticks = element_line(color = "black"),
      
      # Legend
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size * 0.9),
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = "gray80", size = 0.5),
      legend.key = element_blank(),
      
      # Panel
      panel.grid.major = element_line(color = "gray90", size = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      panel.background = element_rect(fill = "white"),
      
      # Facets
      strip.background = element_rect(fill = "gray95", color = "black", size = 0.5),
      strip.text = element_text(size = base_size * 0.9, face = "bold"),
      
      # Plot margins
      plot.margin = margin(10, 10, 10, 10)
    )
}

#' Theme for presentation slides
#'
#' Larger text, higher contrast for visibility
#'
#' @param base_size Base font size (larger than publication)
#' @export
theme_multiverse_presentation <- function(base_size = 16) {
  theme_multiverse(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size * 1.3, face = "bold"),
      axis.title = element_text(size = base_size * 1.1, face = "bold"),
      axis.text = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      strip.text = element_text(size = base_size, face = "bold"),
      panel.grid.major = element_line(size = 0.5)
    )
}

#' Minimal theme for dense multiverse plots
#'
#' Minimal elements for specification curve plots with many points
#'
#' @export
theme_multiverse_minimal <- function() {
  theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.title = element_text(face = "bold"),
      legend.position = "bottom"
    )
}

# ===============
# COLOR PALETTES
# ===============

#' Color palette for categorical variables
#'
#' Colorblind-friendly palette using viridis/RColorBrewer
#'
#' @param n Number of colors needed
#' @param palette Palette name ("viridis", "plasma", "Set2", "Dark2")
#' @return Character vector of hex colors
#' @export
multiverse_palette <- function(n, palette = "viridis") {
  if (palette %in% c("viridis", "plasma", "inferno", "magma", "cividis")) {
    return(viridisLite::viridis(n, option = palette))
  } else {
    return(RColorBrewer::brewer.pal(min(n, 8), palette))
  }
}

#' Color palette for diverging scales (e.g., harmful vs. beneficial)
#'
#' @param n Number of colors
#' @return Character vector of hex colors
#' @export
multiverse_palette_diverging <- function(n = 11) {
  RColorBrewer::brewer.pal(n, "RdBu")
}

#' Standard colors for demographics
#'
#' @return Named list of color vectors
#' @export
multiverse_colors_demographics <- function() {
  list(
    # Gender (binary)
    gender = c(
      "Male" = "#3B9AB2",    # Teal
      "Female" = "#E57373"   # Coral
    ),
    
    # Race/ethnicity
    race = c(
      "White" = "#4A90E2",
      "Black" = "#E57373",
      "Hispanic" = "#F4C542",
      "Other" = "#95A5A6"
    ),
    
    # Education (ordinal)
    education = c(
      "Less than HS" = "#E74C3C",
      "HS/GED" = "#F39C12",
      "Some college" = "#F1C40F",
      "College+" = "#27AE60"
    ),
    
    # Effect direction
    effect_direction = c(
      "Harmful" = "#E74C3C",     # Red
      "Null" = "#95A5A6",        # Gray
      "Beneficial" = "#27AE60"   # Green
    )
  )
}

#' Get colors for score types
#'
#' @return Named vector of colors for different score operationalizations
#' @export
multiverse_colors_scores <- function() {
  c(
    "continuous" = "#3498DB",  # Blue
    "tertile" = "#9B59B6",     # Purple
    "quartile" = "#E67E22",    # Orange
    "quintile" = "#E74C3C",    # Red
    "median" = "#1ABC9C"       # Teal
  )
}

#' Get colors for literature scores
#'
#' @return Named vector of colors for each literature-based score
#' @export
multiverse_colors_literature <- function() {
  c(
    "Crowe" = "#E74C3C",
    "Lyu" = "#3498DB",
    "PengRoth" = "#2ECC71",
    "Quach" = "#F39C12",
    "Kotwal" = "#9B59B6"
  )
}

# ================
# SCALE FUNCTIONS
# ================

#' Discrete color scale using multiverse palette
#'
#' @param palette Palette name
#' @param ... Additional arguments passed to scale_color_manual
#' @export
scale_color_multiverse <- function(palette = "viridis", ...) {
  function(n) {
    scale_color_manual(values = multiverse_palette(n, palette), ...)
  }
}

#' Discrete fill scale using multiverse palette
#'
#' @param palette Palette name
#' @param ... Additional arguments passed to scale_fill_manual
#' @export
scale_fill_multiverse <- function(palette = "viridis", ...) {
  function(n) {
    scale_fill_manual(values = multiverse_palette(n, palette), ...)
  }
}

# =============
# PLOT HELPERS
# =============

#' Add reference line at zero
#'
#' Common in forest plots and effect plots
#'
#' @param color Line color
#' @param linetype Line type
#' @param size Line size
#' @export
geom_hline_zero <- function(color = "black", linetype = "dashed", size = 0.5) {
  geom_hline(yintercept = 0, color = color, linetype = linetype, size = size)
}

#' Format p-values for plots
#'
#' @param p Numeric vector of p-values
#' @param digits Number of decimal places
#' @param threshold Threshold for "<" notation
#' @return Character vector of formatted p-values
#' @export
format_pvalue <- function(p, digits = 3, threshold = 0.001) {
  ifelse(p < threshold,
         paste0("p<", threshold),
         paste0("p=", format(round(p, digits), nsmall = digits)))
}

#' Format effect sizes with CI
#'
#' @param estimate Point estimate
#' @param lower Lower CI bound
#' @param upper Upper CI bound
#' @param digits Number of decimal places
#' @return Character vector of formatted estimates with CI
#' @export
format_effect_ci <- function(estimate, lower, upper, digits = 2) {
  sprintf("%.*f (%.*f, %.*f)",
          digits, estimate,
          digits, lower,
          digits, upper)
}

#' Create forest plot base
#'
#' Standard forest plot with point estimates and error bars
#'
#' @param data Data frame with columns: estimate, lower, upper, label
#' @param x_var Column name for x-axis (default: "estimate")
#' @param y_var Column name for y-axis labels (default: "label")
#' @param xlab X-axis label
#' @param ylab Y-axis label
#' @param title Plot title
#' @return ggplot object
#' @export
plot_forest <- function(data, x_var = "estimate", y_var = "label",
                        xlab = "Effect Estimate", ylab = NULL, title = NULL) {
  ggplot(data, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, size = 0.5) +
    geom_point(size = 3, shape = 21, fill = "white", color = "black") +
    labs(x = xlab, y = ylab, title = title) +
    theme_multiverse()
}

#' Create specification curve plot base
#'
#' Scatter plot showing effects across many specifications
#'
#' @param data Data frame with columns: spec_id, estimate
#' @param y_var Column for y-axis (default: "estimate")
#' @param color_var Optional column for coloring points
#' @param ylab Y-axis label
#' @param title Plot title
#' @return ggplot object
#' @export
plot_spec_curve <- function(data, y_var = "estimate", color_var = NULL,
                            ylab = "Effect Estimate", title = NULL) {
  p <- ggplot(data, aes(x = seq_along(.data[[y_var]]), y = .data[[y_var]]))
  
  if (!is.null(color_var)) {
    p <- p + geom_point(aes(color = .data[[color_var]]), size = 0.5, alpha = 0.6)
  } else {
    p <- p + geom_point(size = 0.5, alpha = 0.6, color = "black")
  }
  
  p <- p +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    labs(x = "Specification", y = ylab, title = title) +
    theme_multiverse_minimal()
  
  return(p)
}

#' Save plot with standard settings
#'
#' Saves plot to multiple formats with appropriate DPI
#'
#' @param plot ggplot object
#' @param filename Base filename (without extension)
#' @param path Directory to save to
#' @param width Width in inches
#' @param height Height in inches
#' @param formats Vector of formats ("png", "pdf", "svg")
#' @param dpi DPI for raster formats
#' @export
save_plot_multiverse <- function(plot, filename, path = ".",
                                 width = 10, height = 8,
                                 formats = c("png", "pdf"),
                                 dpi = 300) {
  # Create directory if needed
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  }
  
  # Save in each format
  for (fmt in formats) {
    full_path <- file.path(path, paste0(filename, ".", fmt))
    
    ggsave(
      filename = full_path,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi,
      device = fmt
    )
    
    cat("[PLOT] Saved:", full_path, "\n")
  }
  
  invisible(NULL)
}

# ======================
# ECDF PLOTTING HELPERS
# ======================

#' Create ECDF comparison plot
#'
#' @param data Data frame with columns: value, group (optional)
#' @param value_var Column name for values
#' @param group_var Optional column name for grouping
#' @param xlab X-axis label
#' @param ylab Y-axis label
#' @param title Plot title
#' @return ggplot object
#' @export
plot_ecdf_multiverse <- function(data, value_var = "estimate", group_var = NULL,
                                 xlab = "Effect Estimate", ylab = "Cumulative Probability",
                                 title = NULL) {
  p <- ggplot(data, aes(x = .data[[value_var]]))
  
  if (!is.null(group_var)) {
    p <- p + stat_ecdf(aes(color = .data[[group_var]]), geom = "step", size = 1)
  } else {
    p <- p + stat_ecdf(geom = "step", size = 1, color = "black")
  }
  
  p <- p +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    labs(x = xlab, y = ylab, title = title) +
    theme_multiverse()
  
  return(p)
}

# ==================
# FLOWCHART HELPERS 
# ==================

#' Create simple flowchart box
#'
#' Helper for building CONSORT-style flowcharts
#'
#' @param label Box label
#' @param n Sample size to display
#' @return Formatted text string
#' @export
flowchart_box <- function(label, n = NULL) {
  if (!is.null(n)) {
    sprintf("%s\n(n=%s)", label, format(n, big.mark = ","))
  } else {
    label
  }
}

# =======================
# INITIALIZATION MESSAGE
# =======================

if (interactive()) {
  cat("[plotting_themes.R] Loaded successfully\n")
  cat("[plotting_themes.R] Available themes: theme_multiverse(), theme_multiverse_presentation(), theme_multiverse_minimal()\n")
}