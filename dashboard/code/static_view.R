# save_full_lnse_vs_pie_png.R
# Full-data (ALL rows) ln(SE) vs PIE via 2D BINNED DENSITY in DuckDB + ggplot PNG
# + ALSO writes full-data Volcano density: –log10(p) vs Coef

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(ggplot2)
})

# -----------------------------
# CONFIG
# -----------------------------
PARQUET_ROOT <- Sys.getenv(
  "PARQUET_ROOT",
  "/restricted/projectnb/gly-ukb/multiverse/dashboard/lookup_parquet/level_lookup_dataset"
)
PARQUET_GLOB <- file.path(PARQUET_ROOT, "**", "*.parquet")

# Existing SE-vs-PIE density output
OUT_PNG_SE <- Sys.getenv(
  "OUT_PNG_SE",
  "/restricted/projectnb/gly-ukb/multiverse/dashboard/figures and stats/lnse_vs_pie_full_level_expanded_minobs.png"
)

# NEW Volcano density output (to match dashboard volcano plot)
OUT_PNG_VOLCANO <- Sys.getenv(
  "OUT_PNG_VOLCANO",
  "/restricted/projectnb/gly-ukb/multiverse/dashboard/figures and stats/volcano_full_level_expanded_minobs.png"
)

# Binning resolution (increase for smoother, decrease for faster/smaller)
NX <- as.integer(Sys.getenv("NX", "500"))  # bins along Coef
NY <- as.integer(Sys.getenv("NY", "500"))  # bins along Y (ln_SE or neg_log10_p)

# Output size / DPI
W_IN  <- as.numeric(Sys.getenv("W_IN",  "8"))
H_IN  <- as.numeric(Sys.getenv("H_IN",  "7"))
DPI   <- as.integer(Sys.getenv("DPI",  "300"))

# -----------------------------
# DuckDB setup
# -----------------------------
con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

dbExecute(con, "PRAGMA threads=4;")
dbExecute(con, "PRAGMA enable_object_cache=true;")

# View over parquet dataset
view_sql <- sprintf(
  "CREATE OR REPLACE VIEW level_lookup AS
   SELECT *
   FROM read_parquet('%s', hive_partitioning=1);",
  gsub("'", "''", PARQUET_GLOB)
)
dbExecute(con, view_sql)

# Common filter used by dashboard (expanded × min_obs)
BASE_WHERE <- "
WHERE model_type = 'expanded'
  AND cf_scenario = 'min_obs'
  AND Coef IS NOT NULL
  AND se   IS NOT NULL
  AND ln_SE IS NOT NULL
  AND neg_log10_p IS NOT NULL
"

# -----------------------------
# helper: bin + plot for (xcol, ycol) into OUT_PNG
# -----------------------------
make_density_png <- function(xcol, ycol, out_png, xlab = NULL, ylab = NULL) {
  # 1) Ranges
  range_sql <- sprintf("
    SELECT
      MIN(%s) AS xmin,
      MAX(%s) AS xmax,
      MIN(%s) AS ymin,
      MAX(%s) AS ymax,
      COUNT(*) AS n_all
    FROM level_lookup
    %s
  ", xcol, xcol, ycol, ycol, BASE_WHERE)
  
  rng <- dbGetQuery(con, range_sql)
  
  if (!nrow(rng) ||
      !is.finite(rng$xmin) || !is.finite(rng$xmax) ||
      !is.finite(rng$ymin) || !is.finite(rng$ymax) ||
      rng$n_all < 1) {
    stop(sprintf("No valid rows for %s vs %s.", xcol, ycol))
  }
  if (rng$xmax <= rng$xmin) stop(sprintf("Degenerate x range for %s.", xcol))
  if (rng$ymax <= rng$ymin) stop(sprintf("Degenerate y range for %s.", ycol))
  
  xmin <- rng$xmin; xmax <- rng$xmax
  ymin <- rng$ymin; ymax <- rng$ymax
  
  # 2) Bin in DuckDB
  agg_sql <- sprintf("
    WITH base AS (
      SELECT %s AS x, %s AS y
      FROM level_lookup
      %s
    ),
    binned AS (
      SELECT
        LEAST(%d - 1, GREATEST(0,
          CAST(FLOOR((x - %.17g) / (%.17g - %.17g) * %d) AS INTEGER)
        )) AS bx,
        LEAST(%d - 1, GREATEST(0,
          CAST(FLOOR((y - %.17g) / (%.17g - %.17g) * %d) AS INTEGER)
        )) AS by_idx
      FROM base
    )
    SELECT
      bx, by_idx,
      COUNT(*)::BIGINT AS n
    FROM binned
    GROUP BY bx, by_idx
  ", xcol, ycol, BASE_WHERE,
                     NX, xmin, xmax, xmin, NX,
                     NY, ymin, ymax, ymin, NY)
  
  bins <- dbGetQuery(con, agg_sql)
  if (!nrow(bins)) stop("Binning query returned 0 bins (unexpected).")
  
  # 3) Convert indices -> bin centers
  dx <- (xmax - xmin) / NX
  dy <- (ymax - ymin) / NY
  bins$x <- xmin + (bins$bx + 0.5) * dx
  bins$y <- ymin + (bins$by_idx + 0.5) * dy
  bins$log_n <- log1p(bins$n)
  
  # 4) Plot
  p <- ggplot(bins, aes(x = x, y = y, fill = log_n)) +
    geom_raster() +
    scale_fill_viridis_c(option = "plasma", guide = "none") +
    labs(x = xlab %||% NULL, y = ylab %||% NULL) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(),
      axis.ticks = element_line()
    )
  
  ggsave(out_png, plot = p, width = W_IN, height = H_IN, dpi = DPI, bg = "white")
  message(sprintf("[OK] Wrote: %s", out_png))
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# -----------------------------
# 1) SE vs PIE (x=Coef, y=ln_SE)  [existing behavior]
# -----------------------------
make_density_png(
  xcol  = "Coef",
  ycol  = "ln_SE",
  out_png = OUT_PNG_SE,
  xlab = NULL,   # keep axis titles off for the dashboard reference image
  ylab = NULL
)

# -----------------------------
# 2) Volcano (x=Coef, y=neg_log10_p)  [NEW]
# -----------------------------
make_density_png(
  xcol  = "Coef",
  ycol  = "neg_log10_p",
  out_png = OUT_PNG_VOLCANO,
  xlab = NULL,
  ylab = NULL
)