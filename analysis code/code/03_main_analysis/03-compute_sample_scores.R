#################################################################################
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 03_main_analysis/03-compute_sample_scores.R (COMPUTATION)
##
## ROLE
##   * ARRAY SCRIPT (SGE qsub -t 1-N).
##   * Mirrors 05A-compute_IPW_scores.R EXACTLY -- same compute_score_for_def(),
##     same row-mean imputation / z-standardization / binary-cutoff logic,
##     copied verbatim -- applied to the scores selected by
##     03-build_main_sample.R instead of the IPW sample.
##   * Computes score values by RECOMPUTING from raw HRS item data, NOT by
##     extracting columns out of Stage 02C's already-materialized FULL chunk
##     files. This is the same design choice 05A makes for IPW, and is what
##     "most closely mimics the IPW process" means operationally.
##   * Each task:
##       1) Resolves its sample_chunk_id via manifest_sample.rds (task_index -> chunk)
##       2) Subsets sample_scores_meta.rds to the scores in that chunk
##       3) Computes standardized scores + 4 binary operationalizations per score
##       4) Writes a single per-chunk output file:
##            sample_scores_chunk_%04d.rds
##
## PIPELINE POSITION
##   * Stage 03: Main Analysis (validation-sample branch)
##   * Inputs:
##       - Stage 02 baseline scoring dataset   (hrs_score_gen.rds)
##       - Stage 03 sample meta (from 03-build_main_sample.R)   (sample_scores_meta.rds)
##       - Stage 03 sample manifest (from 03-build_main_sample.R) (manifest_sample.rds)
##   * Downstream consumers:
##       - A sample-aware variant of 03A/03B that reads these chunks instead of
##         Stage 02C's manifest_full-based chunks (see note at bottom of file).
##
## REQUIRED ENVIRONMENT VARIABLES
##   * Typically set by config/scc_env.sh:
##       - MULTIVERSE_CODE_ROOT, MULTIVERSE_OUT_ROOT, PATHS_YML, PARAMS_YML
##
## ASSUMPTIONS
##   * hrs_score_gen.rds contains hhidpn and all item columns referenced by
##     sample_scores_meta.rds
##   * sample_scores_meta.rds and manifest_sample.rds are outputs of
##     03-build_main_sample.R with schema: score_base_id, cutoff, item_vars,
##     n_items, sample_row_id, sample_chunk_id (meta); sample_chunk_id,
##     task_index (manifest) -- deliberately parallel to ipw_sampled_scores_meta.rds
##     / manifest_ipw.rds's schema.
##   * Row-mean imputation is applied when >= floor(n_items / 2) items are observed
##     (identical rule to 05A / 02C).
##   * Thread safety is enforced (setDTthreads(1); single-thread BLAS)
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(future)
  library(furrr)
  library(parallel)
  library(fs)
})

data.table::setDTthreads(1)

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set. Point it to your code root, e.g.\n",
       "  /restricted/projectnb/gly-ukb/multiverse/code")
}

io_path <- fs::path(code_root, "utils", "io_helpers.R")
if (!fs::file_exists(io_path)) stop("[FATAL] io_helpers.R not found: ", io_path)
source(io_path)

# -----------------------
# Load YAML configurations
# -----------------------
PATHS  <- load_paths()
PARAMS <- load_params()

# -----------------------
# Thread safety
# -----------------------
setup_thread_safety()

# -----------------------
# Within-task parallelism (identical pattern to 05A)
# -----------------------
NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NWORKERS", "")))
if (is.na(NWORKERS) || NWORKERS < 1L) {
  NWORKERS <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", "")))
}
if (is.na(NWORKERS) || NWORKERS < 1L) NWORKERS <- 1L

if (NWORKERS > 1L) {
  .cl <- parallel::makeCluster(NWORKERS)
  future::plan(future::cluster, workers = .cl)
  on.exit({
    try(future::plan(future::sequential), silent = TRUE)
    try(parallel::stopCluster(.cl),       silent = TRUE)
  }, add = TRUE)
} else {
  future::plan(future::sequential)
}

options(
  future.globals.maxSize     = 1000L * 1024L^2,
  future.globals.onReference = "ignore",
  future.rng.onMisuse        = "ignore"
)

log_info("NWORKERS=", NWORKERS)

# -----------------------
# Compression setting
# -----------------------
.compress <- "xz"
if (!is.null(PARAMS$computation$io$compression) && nzchar(PARAMS$computation$io$compression)) {
  .compress <- PARAMS$computation$io$compression
}

# -----------------------
# Resolve paths
# NOTE: stage_02/sample_scores_meta, stage_02/manifest_sample, and
# stage_03/sample_scores_chunks are NEW paths.yml keys -- see the patch below.
# -----------------------
HRS_SCORE_GEN_PATH   <- get_path("stage_02", "hrs_score_gen",        paths = PATHS)
SAMPLE_META_PATH     <- get_path("stage_02", "sample_scores_meta",   paths = PATHS)
SAMPLE_MANIFEST_PATH <- get_path("stage_02", "manifest_sample",      paths = PATHS)
SAMPLE_CHUNKS_DIR    <- get_path("stage_03", "sample_scores_chunks", paths = PATHS, create_dir = TRUE)

log_info("Stage 03 (sample scores) starting.")
log_info("hrs_score_gen:        ", HRS_SCORE_GEN_PATH)
log_info("sample_scores_meta:   ", SAMPLE_META_PATH)
log_info("manifest_sample:      ", SAMPLE_MANIFEST_PATH)
log_info("sample_scores_chunks: ", SAMPLE_CHUNKS_DIR)

# -----------------------
# Validate inputs exist
# -----------------------
if (!fs::file_exists(HRS_SCORE_GEN_PATH)) {
  stop("[FATAL] hrs_score_gen not found: ", HRS_SCORE_GEN_PATH)
}
if (!fs::file_exists(SAMPLE_META_PATH)) {
  stop("[FATAL] sample_scores_meta not found: ", SAMPLE_META_PATH,
       "\n  Run 03-build_main_sample.R first.")
}
if (!fs::file_exists(SAMPLE_MANIFEST_PATH)) {
  stop("[FATAL] manifest_sample not found: ", SAMPLE_MANIFEST_PATH,
       "\n  Run 03-build_main_sample.R first.")
}

# ==============================================================================
# SECTION 1: TASK ROUTING (identical pattern to 05A)
# ==============================================================================

task_id <- get_task_id()
host    <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")

log_info("Host=", host, " | pid=", Sys.getpid(), " | task_id=", task_id)

log_info("Loading sample manifest...")
sample_manifest <- read_rds_safe(SAMPLE_MANIFEST_PATH)
setDT(sample_manifest)

if (!all(c("task_index", "sample_chunk_id") %chin% names(sample_manifest))) {
  stop("[FATAL] manifest_sample.rds must contain columns: task_index, sample_chunk_id")
}

if (task_id > nrow(sample_manifest)) {
  stop("[FATAL] task_id ", task_id, " exceeds manifest size ", nrow(sample_manifest))
}

this_task <- sample_manifest[task_index == task_id]
if (nrow(this_task) != 1L) {
  stop("[FATAL] manifest has ", nrow(this_task), " rows for task_index=", task_id,
       " (expected exactly 1)")
}

sample_chunk_id <- this_task$sample_chunk_id

log_info("task_index=", task_id, " | sample_chunk_id=", sprintf("%04d", sample_chunk_id))

# -----------------------
# Skip-if-complete check (identical pattern to 05A)
# -----------------------
chunk_out_path <- fs::path(
  SAMPLE_CHUNKS_DIR,
  sprintf("sample_scores_chunk_%04d.rds", sample_chunk_id)
)

if (is_valid_rds(chunk_out_path)) {
  log_info("Skipping chunk #", sprintf("%04d", sample_chunk_id),
           " — output already valid: ", basename(chunk_out_path))
  quit(save = "no")
}

# ==============================================================================
# SECTION 2: LOAD DATA
# ==============================================================================

log_info("Loading HRS baseline scoring dataset...")
hrs_base <- read_rds_safe(HRS_SCORE_GEN_PATH)
setDT(hrs_base)

log_info("Loaded hrs_score_gen: ", nrow(hrs_base), " rows | ", ncol(hrs_base), " columns")

log_info("Loading sample scores meta...")
sample_meta <- read_rds_safe(SAMPLE_META_PATH)
setDT(sample_meta)

# Subset meta to this chunk (temp var avoids data.table column-name conflict)
.this_chunk_id <- sample_chunk_id
sample_meta_chunk <- sample_meta[sample_chunk_id == .this_chunk_id]

if (!nrow(sample_meta_chunk)) {
  stop("[FATAL] No sampled scores found for sample_chunk_id=", sample_chunk_id)
}

n_scores <- nrow(sample_meta_chunk)
log_info("Chunk #", sprintf("%04d", sample_chunk_id), " contains ", n_scores, " sampled scores")

# ==============================================================================
# SECTION 3: SCORE COMPUTATION HELPERS
# Identical, copied verbatim from 05A-compute_IPW_scores.R -- same scoring
# math as 02C uses, applied per-score to the raw HRS items rather than reading
# a precomputed column.
# ==============================================================================

q_or_na <- function(x, p) {
  if (all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE))
}

.as_int01 <- function(x) ifelse(is.na(x), NA_integer_, as.integer(x))

derive_binary_cutoffs <- function(std_scores) {
  list(
    tert  = .as_int01(std_scores >= q_or_na(std_scores, 2/3)),
    quart = .as_int01(std_scores >= q_or_na(std_scores, 0.75)),
    quint = .as_int01(std_scores >= q_or_na(std_scores, 0.80)),
    medi  = .as_int01(std_scores >= q_or_na(std_scores, 0.50))
  )
}

compute_score_for_def <- function(df, score_base_id, cutoff, item_vars, n_items) {
  combo <- unlist(strsplit(item_vars, "\\|", fixed = FALSE))
  combo <- combo[nzchar(combo)]
  
  if (!length(combo)) {
    stop("[FATAL] Empty item_vars for score: ", score_base_id)
  }
  
  miss <- setdiff(combo, names(df))
  if (length(miss)) {
    stop("[FATAL] Missing item columns for score ", score_base_id, ": ",
         paste(miss, collapse = ", "))
  }
  
  M <- as.matrix(as.data.frame(df)[, combo, drop = FALSE])
  storage.mode(M) <- "numeric"
  
  nonmiss   <- matrixStats::rowSums2(!is.na(M))
  threshold <- floor(ncol(M) / 2)
  
  row_means <- matrixStats::rowMeans2(M, na.rm = TRUE)
  ok_rows   <- which(nonmiss >= threshold & is.finite(row_means))
  
  if (length(ok_rows)) {
    block  <- M[ok_rows, , drop = FALSE]
    na_idx <- which(is.na(block), arr.ind = TRUE)
    if (nrow(na_idx)) block[na_idx] <- row_means[ok_rows][na_idx[, 1]]
    M[ok_rows, ] <- block
  }
  
  sum_scores <- matrixStats::rowSums2(M)
  sum_scores[nonmiss < threshold] <- NA_real_
  
  m <- suppressWarnings(mean(sum_scores, na.rm = TRUE))
  s <- suppressWarnings(sd(sum_scores,   na.rm = TRUE))
  std_scores <- if (is.finite(m) && is.finite(s) && s > 0) {
    (sum_scores - m) / s
  } else {
    rep(NA_real_, length(sum_scores))
  }
  
  d <- derive_binary_cutoffs(std_scores)
  
  std_col    <- paste0(score_base_id, "_std")
  tert_col   <- paste0(score_base_id, "_tertile_binary")
  quart_col  <- paste0(score_base_id, "_quartile_binary")
  quint_col  <- paste0(score_base_id, "_quintile_binary")
  median_col <- paste0(score_base_id, "_median_binary")
  
  dt <- data.table(hhidpn = df$hhidpn)
  dt[, (std_col)    := std_scores]
  dt[, (tert_col)   := d$tert]
  dt[, (quart_col)  := d$quart]
  dt[, (quint_col)  := d$quint]
  dt[, (median_col) := d$medi]
  
  meta <- data.table(
    score_base_id       = score_base_id,
    cutoff              = cutoff,
    n_items             = n_items,
    item_vars           = item_vars,
    col_std             = std_col,
    col_tertile_binary  = tert_col,
    col_quartile_binary = quart_col,
    col_quintile_binary = quint_col,
    col_median_binary   = median_col
  )
  
  list(data = dt, meta = meta)
}

# ==============================================================================
# SECTION 4: COMPUTE SCORES FOR THIS CHUNK (identical pattern to 05A)
# ==============================================================================

log_info("Computing scores for chunk #", sprintf("%04d", sample_chunk_id),
         " (", n_scores, " scores | NWORKERS=", NWORKERS, ")...")

base_key <- data.table(hhidpn = hrs_base$hhidpn)

.process_one_score_def <- function(i) {
  sbid  <- sample_meta_chunk$score_base_id[i]
  cut   <- sample_meta_chunk$cutoff[i]
  ivars <- sample_meta_chunk$item_vars[i]
  n_it  <- sample_meta_chunk$n_items[i]
  
  res <- tryCatch(
    compute_score_for_def(
      df            = hrs_base,
      score_base_id = sbid,
      cutoff        = cut,
      item_vars     = ivars,
      n_items       = n_it
    ),
    error = function(e) {
      message(sprintf("[WARN][chunk %04d] Score failed: %s — %s",
                      sample_chunk_id, sbid, e$message))
      NULL
    }
  )
  
  if (is.null(res)) return(NULL)
  list(data_col = res$data[, -"hhidpn"], meta_row = res$meta)
}

results_list <- furrr::future_map(
  seq_len(n_scores),
  .process_one_score_def,
  .options = furrr::furrr_options(
    seed    = TRUE,
    packages = c("data.table", "matrixStats"),
    globals = list(
      sample_meta_chunk      = sample_meta_chunk,
      hrs_base               = hrs_base,
      sample_chunk_id        = sample_chunk_id,
      compute_score_for_def  = compute_score_for_def,
      derive_binary_cutoffs  = derive_binary_cutoffs,
      q_or_na                = q_or_na,
      .as_int01               = .as_int01
    )
  )
)

data_list <- lapply(results_list, function(r) if (!is.null(r)) r$data_col else NULL)
meta_list <- lapply(results_list, function(r) if (!is.null(r)) r$meta_row else NULL)

data_list <- Filter(Negate(is.null), data_list)
meta_list <- Filter(Negate(is.null), meta_list)

n_failed <- n_scores - length(data_list)
if (n_failed > 0L) {
  log_warn("[chunk ", sprintf("%04d", sample_chunk_id), "] ",
           n_failed, " / ", n_scores, " scores failed and were skipped")
}
if (!length(data_list)) {
  stop("[FATAL] All scores failed for chunk #", sprintf("%04d", sample_chunk_id),
       " — no output written")
}

# ==============================================================================
# SECTION 5: ASSEMBLE & SAVE (identical pattern to 05A)
# ==============================================================================

log_info("Assembling chunk output...")

scores_dt <- do.call(cbind, c(list(base_key), data_list))
meta_dt   <- rbindlist(meta_list, use.names = TRUE, fill = TRUE)

out_obj <- list(
  scores = scores_dt,
  meta   = meta_dt
)

write_rds_safe(
  obj      = out_obj,
  path     = chunk_out_path,
  compress = .compress,
  validate = TRUE,
  verbose  = TRUE
)

log_info("Saved chunk #", sprintf("%04d", sample_chunk_id), ": ", basename(chunk_out_path))
log_info("  rows (hhidpn)  = ", nrow(scores_dt),
         " | score columns = ", ncol(scores_dt) - 1L)
log_info("  meta rows      = ", nrow(meta_dt))
log_info("Stage 03 (sample scores) complete.")

