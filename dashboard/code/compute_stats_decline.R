################################################################################
# SCRIPT: compute_global_meta.R
#
# PURPOSE:
#   - Compute exact global universe counts + summary stats for:
#       model_type = expanded
#       cf_scenario = min_obs
#   - Using plot-valid rows:
#       Coef, se, ln_SE, neg_log10_p all NOT NULL
#   - Output a single-row Parquet file (global_meta.parquet)
#     in the same directory as the source file.
################################################################################

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(arrow)
})

# ------------------------------------------------------------------
# PATHS
# ------------------------------------------------------------------

PARQUET_PATH <- "/restricted/projectnb/gly-ukb/multiverse/dashboard/lookup_parquet/decline_lookup_dataset/model_type=expanded/cf_scenario=min_obs/part-0.parquet"

OUT_DIR <- dirname(PARQUET_PATH)
OUT_PATH <- file.path(OUT_DIR, "global_meta.parquet")

# ------------------------------------------------------------------
# CONNECT
# ------------------------------------------------------------------

con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
dbExecute(con, "PRAGMA threads=8;")
dbExecute(con, "PRAGMA enable_object_cache=true;")

# ------------------------------------------------------------------
# SINGLE PASS: counts + summary stats
# ------------------------------------------------------------------

sql <- sprintf("
SELECT
  COUNT(*) AS n_total_plot_valid,
  SUM(CASE WHEN source_file='original' THEN 1 ELSE 0 END) AS n_original_plot_valid,
  SUM(CASE WHEN source_file='litbased' THEN 1 ELSE 0 END) AS n_lit_plot_valid,

  MIN(Coef) AS coef_min,
  MAX(Coef) AS coef_max,
  AVG(Coef) AS coef_mean,
  QUANTILE_CONT(Coef, 0.25) AS coef_q1,
  QUANTILE_CONT(Coef, 0.50) AS coef_median,
  QUANTILE_CONT(Coef, 0.75) AS coef_q3

FROM read_parquet('%s')

WHERE
  Coef IS NOT NULL AND
  se IS NOT NULL AND
  ln_SE IS NOT NULL AND
  neg_log10_p IS NOT NULL
", gsub("'", "''", PARQUET_PATH))

meta_df <- dbGetQuery(con, sql)

# ------------------------------------------------------------------
# WRITE TO PARQUET
# ------------------------------------------------------------------

arrow::write_parquet(meta_df, OUT_PATH)

cat("Global meta written to:\n", OUT_PATH, "\n")

# ------------------------------------------------------------------
# CLEANUP
# ------------------------------------------------------------------

dbDisconnect(con, shutdown = TRUE)