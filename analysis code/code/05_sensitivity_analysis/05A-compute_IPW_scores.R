#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
##
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 05_sensitivity_analysis/05A-compute_IPW_scores.R
## DATE    : 17-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • ARRAY SCRIPT (SGE qsub -t 1-N).
##   • Computes baseline IPW-ready score chunks (standardized + 4 binary
##     operationalizations) for the sampled FULL score universe defined by
##     Stage 02D outputs:
##         02_score_generation/ipw_scores/ipw_sampled_scores_meta.rds
##         02_score_generation/ipw_scores/manifest_ipw.rds
##   • Each task:
##       1) Resolves its ipw_chunk_id via manifest_ipw.rds (task_index → chunk)
##       2) Subsets ipw_sampled_scores_meta.rds to the scores in that chunk
##       3) Computes standardized scores + 4 binary operationalizations per score:
##            - score_*_std              (z-standardized continuous)
##            - score_*_tertile_binary   (> 2/3 quantile)
##            - score_*_quartile_binary  (> 75th percentile)
##            - score_*_quintile_binary  (> 80th percentile)
##            - score_*_median_binary    (> 50th percentile)
##       4) Writes a single per-chunk output file:
##               ipw_scores_chunk_%04d.rds
##
## PIPELINE POSITION
##   • Stage 05: Sensitivity Analysis (IPW)
##   • Inputs:
##       - Stage 02 baseline scoring dataset      (hrs_score_gen.rds)
##       - Stage 02D IPW sampled scores meta      (ipw_sampled_scores_meta.rds)
##       - Stage 02D IPW chunk manifest           (manifest_ipw.rds)
##   • Downstream consumers:
##       - 05B-estimate_IPW_weights.R (reads IPW score chunks for weight estimation)
##
## PIPELINE / CONFIG (CENTRALIZED)
##   • config/paths.yml           (raw inputs + stage outputs)
##   • config/analysis_params.yml (optional; compression settings)
##   • code/utils/io_helpers.R    (standardized pathing, I/O, logging)
##
## REQUIRED ENVIRONMENT VARIABLES
##   • Typically set by config/scc_env.sh or ~/.Renviron:
##       - MULTIVERSE_CODE_ROOT   (e.g., /restricted/projectnb/gly-ukb/multiverse/code)
##       - MULTIVERSE_OUT_ROOT    (optional override of paths.yml out_root)
##       - PATHS_YML              (optional override of config/paths.yml location)
##       - PARAMS_YML             (optional override of config/analysis_params.yml)
##
## ARRAY SHAPE (SCC)
##   • Tasks 1..N map to IPW chunks via manifest_ipw.rds
##   • N = nrow(manifest_ipw) = 4,189 chunks
##
## INPUTS (configured via config/paths.yml)
##   • stage_02 / hrs_score_gen              → 02_score_generation/hrs_score_gen.rds
##   • stage_02 / ipw_sampled_scores_meta    → 02_score_generation/ipw_scores/ipw_sampled_scores_meta.rds
##   • stage_02 / manifest_ipw               → 02_score_generation/ipw_scores/manifest_ipw.rds
##
## OUTPUT (configured via config/paths.yml)
##   • stage_05 / ipw_scores_chunks          → 05_sensitivity_analysis/ipw_scores/chunks/
##       - ipw_scores_chunk_%04d.rds
##           $scores : data.table (hhidpn × score columns)
##           $meta   : data.table (one row per score; column name + provenance)
##
## ASSUMPTIONS
##   • hrs_score_gen.rds contains hhidpn and all item columns referenced by
##     ipw_sampled_scores_meta.rds
##   • ipw_sampled_scores_meta.rds and manifest_ipw.rds are Stage 02D outputs with
##     confirmed schema: score_base_id, cutoff, item_vars, n_items, ipw_row_id,
##     ipw_chunk_id (meta); ipw_chunk_id, task_index (manifest)
##   • Row-mean imputation is applied when >= floor(n_items / 2) items are observed
##   • Thread safety is enforced (setDTthreads(1); single-thread BLAS)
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
# Within-task parallelism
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
# -----------------------
HRS_SCORE_GEN_PATH <- get_path("stage_02", "hrs_score_gen",           paths = PATHS)
IPW_META_PATH      <- get_path("stage_02", "ipw_sampled_scores_meta", paths = PATHS)
IPW_MANIFEST_PATH  <- get_path("stage_02", "manifest_ipw",            paths = PATHS)
IPW_CHUNKS_DIR     <- get_path("stage_05", "ipw_scores_chunks",       paths = PATHS, create_dir = TRUE)

log_info("Stage 05A starting.")
log_info("hrs_score_gen:           ", HRS_SCORE_GEN_PATH)
log_info("ipw_sampled_scores_meta: ", IPW_META_PATH)
log_info("manifest_ipw:            ", IPW_MANIFEST_PATH)
log_info("ipw_scores_chunks dir:   ", IPW_CHUNKS_DIR)

# -----------------------
# Validate inputs exist
# -----------------------
if (!fs::file_exists(HRS_SCORE_GEN_PATH)) {
  stop("[FATAL] hrs_score_gen not found: ", HRS_SCORE_GEN_PATH)
}
if (!fs::file_exists(IPW_META_PATH)) {
  stop("[FATAL] ipw_sampled_scores_meta not found: ", IPW_META_PATH)
}
if (!fs::file_exists(IPW_MANIFEST_PATH)) {
  stop("[FATAL] manifest_ipw not found: ", IPW_MANIFEST_PATH)
}

# ==============================================================================
# SECTION 1: TASK ROUTING
# ==============================================================================

task_id <- get_task_id()
host    <- tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")

log_info("Host=", host, " | pid=", Sys.getpid(), " | task_id=", task_id)

# Load manifest and resolve ipw_chunk_id for this task
log_info("Loading IPW manifest...")
ipw_manifest <- read_rds_safe(IPW_MANIFEST_PATH)
setDT(ipw_manifest)

if (!all(c("task_index", "ipw_chunk_id") %chin% names(ipw_manifest))) {
  stop("[FATAL] manifest_ipw.rds must contain columns: task_index, ipw_chunk_id")
}

if (task_id > nrow(ipw_manifest)) {
  stop("[FATAL] task_id ", task_id, " exceeds manifest size ", nrow(ipw_manifest))
}

this_task <- ipw_manifest[task_index == task_id]
if (nrow(this_task) != 1L) {
  stop("[FATAL] manifest has ", nrow(this_task), " rows for task_index=", task_id,
       " (expected exactly 1)")
}

ipw_chunk_id <- this_task$ipw_chunk_id

log_info("task_index=", task_id, " | ipw_chunk_id=", sprintf("%04d", ipw_chunk_id))

# -----------------------
# Skip-if-complete check
# -----------------------
chunk_out_path <- fs::path(
  IPW_CHUNKS_DIR,
  sprintf("ipw_scores_chunk_%04d.rds", ipw_chunk_id)
)

if (is_valid_rds(chunk_out_path)) {
  log_info("Skipping IPW chunk #", sprintf("%04d", ipw_chunk_id),
           " — output already valid: ", basename(chunk_out_path))
  quit(save = "no")
}

# ==============================================================================
# SECTION 2: LOAD DATA
# ==============================================================================

log_info("Loading IPW sampled scores meta...")
ipw_meta <- read_rds_safe(IPW_META_PATH)
setDT(ipw_meta)

# Subset meta to this chunk (use temp variable to avoid data.table column name conflict)
.this_chunk_id <- ipw_chunk_id
ipw_meta_chunk     <- ipw_meta[ipw_chunk_id == .this_chunk_id]

if (!nrow(ipw_meta_chunk)) {
  stop("[FATAL] No sampled scores found for ipw_chunk_id=", ipw_chunk_id)
}

n_scores <- nrow(ipw_meta_chunk)
log_info("IPW chunk #", sprintf("%04d", ipw_chunk_id), " contains ", n_scores, " sampled scores")

log_info("Loading HRS baseline scoring dataset...")
hrs_base <- read_rds_safe(HRS_SCORE_GEN_PATH)
setDT(hrs_base)

log_info("Loaded hrs_score_gen: ", nrow(hrs_base), " rows | ", ncol(hrs_base), " columns")

# ==============================================================================
# SECTION 3: SCORE COMPUTATION HELPERS
# ==============================================================================

# -----------------------
# Safe quantile helper
# -----------------------
q_or_na <- function(x, p) {
  if (all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE))
}

# -----------------------
# Integer 0/1 coercion
# -----------------------
.as_int01 <- function(x) ifelse(is.na(x), NA_integer_, as.integer(x))

# -----------------------
# Binary cutoff derivation
# -----------------------
# Derives 4 binary operationalizations from standardized scores:
#   tertile  (top 1/3):  > 2/3 quantile
#   quartile (top 25%):  > 75th percentile
#   quintile (top 20%):  > 80th percentile
#   median   (top 50%):  > 50th percentile
derive_binary_cutoffs <- function(std_scores) {
  list(
    tert  = .as_int01(std_scores > q_or_na(std_scores, 2/3)),
    quart = .as_int01(std_scores > q_or_na(std_scores, 0.75)),
    quint = .as_int01(std_scores > q_or_na(std_scores, 0.80)),
    medi  = .as_int01(std_scores > q_or_na(std_scores, 0.50))
  )
}

# -----------------------
# Core per-score function
# -----------------------
# Computes standardized score + 4 binary operationalizations for one score definition.
# Applies row-mean imputation when >= floor(n_items / 2) items are observed.
# Returns: list($data = data.table with hhidpn + 5 columns,
#               $meta = data.table with score provenance)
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
  
  # Extract item matrix
  M <- as.matrix(as.data.frame(df)[, combo, drop = FALSE])
  storage.mode(M) <- "numeric"
  
  nonmiss   <- matrixStats::rowSums2(!is.na(M))
  threshold <- floor(ncol(M) / 2)
  
  # Row-mean imputation for rows meeting observability threshold
  row_means <- matrixStats::rowMeans2(M, na.rm = TRUE)
  ok_rows   <- which(nonmiss >= threshold & is.finite(row_means))
  
  if (length(ok_rows)) {
    block  <- M[ok_rows, , drop = FALSE]
    na_idx <- which(is.na(block), arr.ind = TRUE)
    if (nrow(na_idx)) block[na_idx] <- row_means[ok_rows][na_idx[, 1]]
    M[ok_rows, ] <- block
  }
  
  # Sum score (NA if below observability threshold)
  sum_scores              <- matrixStats::rowSums2(M)
  sum_scores[nonmiss < threshold] <- NA_real_
  
  # Z-standardize
  m <- suppressWarnings(mean(sum_scores, na.rm = TRUE))
  s <- suppressWarnings(sd(sum_scores,   na.rm = TRUE))
  std_scores <- if (is.finite(m) && is.finite(s) && s > 0) {
    (sum_scores - m) / s
  } else {
    rep(NA_real_, length(sum_scores))
  }
  
  # Binary operationalizations
  d <- derive_binary_cutoffs(std_scores)
  
  # Output column names
  std_col    <- paste0(score_base_id, "_std")
  tert_col   <- paste0(score_base_id, "_tertile_binary")
  quart_col  <- paste0(score_base_id, "_quartile_binary")
  quint_col  <- paste0(score_base_id, "_quintile_binary")
  median_col <- paste0(score_base_id, "_median_binary")
  
  # Build output data.table (hhidpn + 5 score columns)
  dt <- data.table(hhidpn = df$hhidpn)
  dt[, (std_col)    := std_scores]
  dt[, (tert_col)   := d$tert]
  dt[, (quart_col)  := d$quart]
  dt[, (quint_col)  := d$quint]
  dt[, (median_col) := d$medi]
  
  # Meta row for this score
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
# SECTION 4: COMPUTE SCORES FOR THIS CHUNK
# ==============================================================================

log_info("Computing scores for IPW chunk #", sprintf("%04d", ipw_chunk_id),
         " (", n_scores, " scores | NWORKERS=", NWORKERS, ")...")

base_key <- data.table(hhidpn = hrs_base$hhidpn)

# Worker function: compute one score definition, return list(data_col, meta_row) or NULL
.process_one_score_def <- function(i) {
  sbid  <- ipw_meta_chunk$score_base_id[i]
  cut   <- ipw_meta_chunk$cutoff[i]
  ivars <- ipw_meta_chunk$item_vars[i]
  n_it  <- ipw_meta_chunk$n_items[i]
  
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
                      ipw_chunk_id, sbid, e$message))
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
    packages = c("data.table", "matrixStats"),   # ADD
    globals = list(
      ipw_meta_chunk        = ipw_meta_chunk,
      hrs_base              = hrs_base,
      ipw_chunk_id          = ipw_chunk_id,
      compute_score_for_def = compute_score_for_def,
      derive_binary_cutoffs = derive_binary_cutoffs,  # ADD
      q_or_na               = q_or_na,                # ADD
      .as_int01             = .as_int01               # ADD
    )
  )
)

data_list <- lapply(results_list, function(r) if (!is.null(r)) r$data_col else NULL)
meta_list <- lapply(results_list, function(r) if (!is.null(r)) r$meta_row else NULL)

data_list <- Filter(Negate(is.null), data_list)
meta_list <- Filter(Negate(is.null), meta_list)

n_failed <- n_scores - length(data_list)
if (n_failed > 0L) {
  log_warn("[chunk ", sprintf("%04d", ipw_chunk_id), "] ",
           n_failed, " / ", n_scores, " scores failed and were skipped")
}
if (!length(data_list)) {
  stop("[FATAL] All scores failed for IPW chunk #", sprintf("%04d", ipw_chunk_id),
       " — no output written")
}

# ==============================================================================
# SECTION 5: ASSEMBLE & SAVE
# ==============================================================================

log_info("Assembling chunk output...")

ipw_scores_dt <- do.call(cbind, c(list(base_key), data_list))
meta_dt       <- rbindlist(meta_list, use.names = TRUE, fill = TRUE)

out_obj <- list(
  scores = ipw_scores_dt,
  meta   = meta_dt
)

write_rds_safe(
  obj      = out_obj,
  path     = chunk_out_path,
  compress = .compress,
  validate = TRUE,
  verbose  = TRUE
)

log_info("Saved IPW chunk #", sprintf("%04d", ipw_chunk_id), ": ", basename(chunk_out_path))
log_info("  rows (hhidpn)  = ", nrow(ipw_scores_dt),
         " | score columns = ", ncol(ipw_scores_dt) - 1L)
log_info("  meta rows      = ", nrow(meta_dt))
log_info("Stage 05A complete.")