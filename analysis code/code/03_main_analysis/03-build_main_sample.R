#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/03-build_main_sample.R (SELECTION)
##
## PURPOSE:
##   Mirrors 02D-compute_literature_scores.R's build_ipw_manifest() mechanism,
##   applied independently to build a random validation-run sample for the
##   MAIN analysis (shared by 03A level + 03B decline), rather than reusing
##   the IPW sample.
##
##   This DOES NOT recompute score values — it only SELECTS which score
##   definitions (score_base_id x cutoff) go into the sample, and writes:
##     - sample_scores_meta.rds  (which combos were picked + their item_vars)
##     - manifest_sample.rds     (those picks grouped into chunk-sized tasks)
##   Value computation happens separately in
##   03_main_analysis/03-compute_sample_scores.R (mirrors 05A), which is an
##   ARRAY script that consumes manifest_sample.rds.
##
## IMPORTANT:
##   * SINGLE-NODE / INTERACTIVE SCRIPT (not array) — same pattern as 02D.
##   * Requires Stage 02D to have already run (needs score_index_full_vs_lit.rds).
##   * MAIN_SAMPLE_SEED has NO default and the script hard-stops if unset.
##     This is deliberate: the reason this script exists is that IPW_SEED was
##     previously left unset with a silent NULL fallback, producing a
##     non-reproducible sample. We don't repeat that mistake here.
##
## ENV VARS:
##   MAIN_SAMPLE_CHUNK_SIZE (default 100)     -- mirrors IPW_SCORE_CHUNK_SIZE
##   MAIN_SAMPLE_FRACTION   (default 0.05)    -- mirrors IPW_FRACTION
##   MAIN_SAMPLE_MIN_N      (default 1000)    -- mirrors IPW_MIN_N
##   MAIN_SAMPLE_SEED       (REQUIRED, no default -- unlike IPW_SEED)
##
## NOTE ON NAMING: intentionally "MAIN_SAMPLE_*", not "SAMPLE_*" / "SAMPLE_SEED",
## to avoid colliding with the existing (unrelated, chunk-level, disabled-by-
## default) SAMPLE_N / SAMPLE_SEED validation-subsampling block already present
## inside 03A-analyze_cognitive_level.R / 03B-analyze_cognitive_decline.R.
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(fs)
})

# ------------------------
# Setup: config + helpers
# ------------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

source(file.path(code_root, "utils", "io_helpers.R"))

PATHS  <- load_paths()
PARAMS <- load_params()

log_info("========================================")
log_info("Starting: 03-build_main_sample.R")
log_info("========================================")
print_env_info()

COMPRESS <- "xz"

# --------------------------------
# Env vars (mirrors 02D's block)
# --------------------------------
MAIN_SAMPLE_CHUNK_SIZE <- suppressWarnings(as.integer(Sys.getenv("MAIN_SAMPLE_CHUNK_SIZE", unset = "100")))
if (is.na(MAIN_SAMPLE_CHUNK_SIZE) || MAIN_SAMPLE_CHUNK_SIZE < 1) MAIN_SAMPLE_CHUNK_SIZE <- 100L

MAIN_SAMPLE_FRACTION <- suppressWarnings(as.numeric(Sys.getenv("MAIN_SAMPLE_FRACTION", unset = "0.05")))
if (is.na(MAIN_SAMPLE_FRACTION) || MAIN_SAMPLE_FRACTION <= 0 || MAIN_SAMPLE_FRACTION > 1) MAIN_SAMPLE_FRACTION <- 0.05

MAIN_SAMPLE_MIN_N <- suppressWarnings(as.integer(Sys.getenv("MAIN_SAMPLE_MIN_N", unset = "1000")))
if (is.na(MAIN_SAMPLE_MIN_N) || MAIN_SAMPLE_MIN_N < 1) MAIN_SAMPLE_MIN_N <- 1000L

# Deliberately REQUIRED -- no silent-NULL fallback like IPW_SEED had.
main_sample_seed_raw <- Sys.getenv("MAIN_SAMPLE_SEED", unset = "")
if (!nzchar(main_sample_seed_raw)) {
  stop("[FATAL] MAIN_SAMPLE_SEED is required and has no default. ",
       "Set it explicitly, e.g.:  export MAIN_SAMPLE_SEED=42")
}
MAIN_SAMPLE_SEED <- suppressWarnings(as.integer(main_sample_seed_raw))
if (is.na(MAIN_SAMPLE_SEED)) {
  stop("[FATAL] MAIN_SAMPLE_SEED must be an integer. Got: ", main_sample_seed_raw)
}

log_info("[ENV] MAIN_SAMPLE_CHUNK_SIZE=", MAIN_SAMPLE_CHUNK_SIZE,
         " | MAIN_SAMPLE_FRACTION=", MAIN_SAMPLE_FRACTION,
         " | MAIN_SAMPLE_MIN_N=", MAIN_SAMPLE_MIN_N,
         " | MAIN_SAMPLE_SEED=", MAIN_SAMPLE_SEED)

# ----------------------------------------------
# Paths (all anchored to out_root via get_path)
# NOTE: these paths.yml keys are NEW -- see the paths.yml patch below.
# ----------------------------------------------
score_index_rds <- get_path("stage_02", "score_index_full_vs_lit", PATHS)

sample_dir           <- get_path("stage_02", "sample_scores_dir",     PATHS, create_dir = TRUE)
sample_manifest_file <- get_path("stage_02", "manifest_sample",       PATHS, create_dir = TRUE)
sample_meta_file     <- get_path("stage_02", "sample_scores_meta",    PATHS, create_dir = TRUE)
sample_summary_file  <- get_path("stage_02", "sample_scores_summary", PATHS, create_dir = TRUE)

log_info("[PATH] score_index_full_vs_lit: ", score_index_rds)
log_info("[PATH] sample dir:              ", sample_dir)
log_info("[PATH] sample manifest:         ", sample_manifest_file)
log_info("[PATH] sample meta:             ", sample_meta_file)
log_info("[PATH] sample summary:          ", sample_summary_file)

if (!fs::file_exists(score_index_rds)) {
  stop("[FATAL] score_index_full_vs_lit not found: ", score_index_rds,
       "\n  Run 02D-compute_literature_scores.R first.")
}

# ---------------------------------------------------
# Sample selection + manifest build (mirrors 02D::build_ipw_manifest exactly,
# same mechanism, independent draw -- own seed/fraction, NOT reusing the IPW
# sample identity).
# ---------------------------------------------------
build_main_sample_manifest <- function(score_index_rds, frac, min_n, seed, chunk_size) {
  log_info("[SAMPLE] Building main-analysis sample manifest (meta + manifest only)...")
  
  score_index <- readRDS(score_index_rds)
  data.table::setDT(score_index)
  
  idx_full <- score_index[source_tag == "full"]
  if (!nrow(idx_full)) stop("[FATAL] No FULL scores found in score_index.")
  
  set.seed(as.integer(seed))
  log_info("[SAMPLE] Using seed: ", as.integer(seed))
  
  n_full   <- nrow(idx_full)
  n_target <- max(ceiling(n_full * frac), as.integer(min_n))
  n_target <- min(n_target, n_full)
  
  log_info("[SAMPLE] FULL universe: ", n_full, " scores")
  log_info("[SAMPLE] fraction=", sprintf("%.4f", frac), " | min_n=", min_n, " | target=", n_target)
  
  samp_idx <- sample.int(n_full, size = n_target, replace = FALSE)
  sampled  <- idx_full[samp_idx]
  
  sampled[, sample_row_id   := .I]
  sampled[, sample_chunk_id := ceiling(sample_row_id / as.integer(chunk_size))]
  
  n_chunks <- max(sampled$sample_chunk_id)
  log_info("[SAMPLE] manifest chunks: ", n_chunks, " (chunk size ~", chunk_size, ")")
  
  write_rds_safe(sampled, sample_meta_file, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  
  manifest <- sampled[, .(sample_chunk_id)]
  manifest <- unique(manifest)[order(sample_chunk_id)]
  manifest[, task_index := .I]
  write_rds_safe(manifest, sample_manifest_file, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  
  summary_tbl <- sampled %>%
    as_tibble() %>%
    mutate(
      cutoff  = as.character(cutoff),
      n_items = as.integer(n_items)
    ) %>%
    dplyr::count(cutoff, n_items, name = "n_scores") %>%
    mutate(prop_scores = n_scores / sum(n_scores)) %>%
    arrange(cutoff, n_items)
  
  try(write.csv(summary_tbl, sample_summary_file, row.names = FALSE), silent = TRUE)
  
  log_info("[SAMPLE] Saved meta:     ", sample_meta_file, " (n=", nrow(sampled), ")")
  log_info("[SAMPLE] Saved manifest: ", sample_manifest_file, " (n_chunks=", n_chunks, ")")
  log_info("[SAMPLE] Saved summary:  ", sample_summary_file)
  
  invisible(list(meta = sampled, manifest = manifest, summary = summary_tbl))
}

build_main_sample_manifest(
  score_index_rds = score_index_rds,
  frac       = MAIN_SAMPLE_FRACTION,
  min_n      = MAIN_SAMPLE_MIN_N,
  seed       = MAIN_SAMPLE_SEED,
  chunk_size = MAIN_SAMPLE_CHUNK_SIZE
)

log_info("[RUN] 03-build_main_sample.R complete.")
