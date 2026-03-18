################################################################################
## SCRIPT: make_level_lookup_samples.R
## PURPOSE:
##   Create 100 reproducible uniform samples (n=200k each) from the plot-valid
##   universe in the LEVEL lookup table, using hash(score_name, seed) ordering.
##
## Sampling strategy (recommended):
##   For seed s:
##     - compute hk = hash(score_name || '|' || s)
##     - ORDER BY hk
##     - LIMIT 200000
##   This acts like a random permutation keyed by seed; each row is equally likely.
################################################################################

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

# -----------------------------
# Paths
# -----------------------------
IN_PARQUET <- "/restricted/projectnb/gly-ukb/multiverse/dashboard/lookup_parquet/decline_lookup_dataset/model_type=expanded/cf_scenario=min_obs/part-0.parquet"

OUT_DIR <- "/restricted/projectnb/gly-ukb/multiverse/dashboard/lookup_parquet/decline_lookup_samples"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Params
# -----------------------------
N_SAMPLES <- 100L
N_PER     <- 200000L

# -----------------------------
# DuckDB setup
# -----------------------------
con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

dbExecute(con, "PRAGMA threads=32;")                 # adjust to your node
dbExecute(con, "PRAGMA enable_object_cache=true;")

# Register source as a view (local parquet)
in_esc <- gsub("'", "''", IN_PARQUET)
dbExecute(con, sprintf("
  CREATE OR REPLACE VIEW src AS
  SELECT *
  FROM read_parquet('%s', hive_partitioning=1);
", in_esc))

# Define the plot-valid frame ONCE (so every sample is from the same universe)
dbExecute(con, "
  CREATE OR REPLACE VIEW plot_valid AS
  SELECT *
  FROM src
  WHERE model_type='expanded'
    AND cf_scenario='min_obs'
    AND score_name IS NOT NULL
    AND Coef IS NOT NULL
    AND se IS NOT NULL
    AND ln_SE IS NOT NULL
    AND neg_log10_p IS NOT NULL;
")

# Optional: sanity check size
n_total <- dbGetQuery(con, "SELECT COUNT(*) AS n FROM plot_valid;")$n[1]
cat(sprintf("Plot-valid universe: %s rows\n", format(n_total, big.mark=",")))

# -----------------------------
# Sampling loop
# -----------------------------
for (s in seq_len(N_SAMPLES)) {
  seed_str <- sprintf("%03d", s)
  out_path <- file.path(OUT_DIR, paste0("sample_", seed_str, ".parquet"))
  out_esc  <- gsub("'", "''", out_path)
  
  # Hash key per seed (deterministic “random” order)
  # UBIGINT makes ORDER BY consistent and fast.
  hk_expr <- sprintf(
    "CAST(hash(score_name || '|' || '%s') AS UBIGINT)",
    seed_str
  )
  
  # COPY query result directly to Parquet (fast; no R data.frame in memory)
  sql <- sprintf("
    COPY (
      WITH
      lit AS (
        SELECT *
        FROM plot_valid
        WHERE source_file = 'litbased'
      ),
      lit_n AS (
        SELECT COUNT(*)::INTEGER AS n_lit FROM lit
      ),
      orig AS (
        SELECT *
        FROM plot_valid
        WHERE source_file = 'original'
        ORDER BY %s
        LIMIT GREATEST(0, %d - (SELECT n_lit FROM lit_n))
      )
      SELECT * FROM lit
      UNION ALL
      SELECT * FROM orig
    )
    TO '%s'
    (FORMAT PARQUET, COMPRESSION ZSTD);
  ", hk_expr, N_PER, out_esc)
  
  cat(sprintf("[%s/%s] Writing %s ... ", s, N_SAMPLES, basename(out_path)))
  t0 <- Sys.time()
  dbExecute(con, sql)
  dt <- difftime(Sys.time(), t0, units = "secs")
  cat(sprintf("done (%.1fs)\n", as.numeric(dt)))
}

cat("All samples written to:\n")
cat(OUT_DIR, "\n")