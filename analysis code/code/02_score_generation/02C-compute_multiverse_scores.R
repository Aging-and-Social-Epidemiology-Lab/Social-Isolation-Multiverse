##################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
## 
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 02C-compute_multiverse_scores.R (FULL, Task Array compatible)
## DATE    : 09-FEB-2026
## AUTHOR  : Dylan Tran
##
## ROLE
##   • ARRAY SCRIPT ONLY (qsub -t ...)
##   • For each task: generates ONE chunk of FULL multiverse scores
##     (monthly OR weekly; manifest maps task -> {cutoff, chunk_id})
##   • Writes per-chunk outputs:
##       - Raw sums  (optional)
##       - Derived   (optional: standardized + top-quantile binaries)
##       - Stats     (always)
##
## IMPORTANT DISTINCTION:
##   • "monthly vs weekly" refers to WHICH ITEMS are used in the score
##     (items_monthly vs items_weekly from params / combo files).
##   • "tertile/quartile/quintile/median binaries" are NOT monthly/weekly cutoffs;
##     they are WITHIN-SCORE distribution cutpoints on the standardized score.
##
## I/O (paths.yml; all RELATIVE to out_root via get_path()):
##   INPUT
##     - stage_02$hrs_score_gen
##     - stage_02$combinations_monthly
##     - stage_02$combinations_weekly
##   OUTPUT
##     - stage_02$scores_full_chunks            (directory)
##     - stage_02$manifest_full                 (file; written if missing)
##     - stage_02$scores_full_dir/stats_chunks  (subdir; created here)
##
## ENV VARS:
##   OUTPUT_MODE: raw | derived | both   (default both)
##   CHUNK_SIZE : combos per chunk       (default 1000)
##################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(dplyr)
  library(tibble)
  library(fs)
})

# -------------------------
# Setup: config + helpers
# -------------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")

source(file.path(code_root, "utils", "io_helpers.R"))

PATHS  <- load_paths()
PARAMS <- load_params()  # optional

log_info("========================================")
log_info("Starting: 02C-compute_multiverse_scores.R")
log_info("========================================")
print_env_info()

# -----
# ENV
# -----
OUTPUT_MODE <- tolower(Sys.getenv("OUTPUT_MODE", unset = "both"))
CHUNK_SIZE  <- suppressWarnings(as.integer(Sys.getenv("CHUNK_SIZE", unset = "1000")))
if (is.na(CHUNK_SIZE) || CHUNK_SIZE < 1) CHUNK_SIZE <- 1000L

COMPRESS <- "xz"

WRITE_RAW     <- OUTPUT_MODE %in% c("raw", "both")
WRITE_DERIVED <- OUTPUT_MODE %in% c("derived", "both")
if (!WRITE_RAW && !WRITE_DERIVED) stop("[FATAL] OUTPUT_MODE must be one of: raw|derived|both")

log_info("[ENV] OUTPUT_MODE=", OUTPUT_MODE,
         " | WRITE_RAW=", WRITE_RAW,
         " | WRITE_DERIVED=", WRITE_DERIVED,
         " | CHUNK_SIZE=", CHUNK_SIZE,
         " | COMPRESS=", COMPRESS)

# ----------------------------------------------
# Paths (all anchored to out_root via get_path)
# ----------------------------------------------
hrs_baseline_file <- get_path("stage_02", "hrs_score_gen", PATHS)

combo_monthly_file <- get_path("stage_02", "combinations_monthly", PATHS)
combo_weekly_file  <- get_path("stage_02", "combinations_weekly",  PATHS)

scores_chunks_dir  <- get_path("stage_02", "scores_full_chunks", PATHS, create_dir = TRUE)
manifest_file      <- get_path("stage_02", "manifest_full", PATHS, create_dir = TRUE)

# We don’t have a dedicated key for stats_chunks in paths.yml.
# Keep it stable under scores_full_dir:
scores_full_dir    <- get_path("stage_02", "scores_full_dir", PATHS, create_dir = TRUE)
stats_chunks_dir   <- fs::path(scores_full_dir, "stats_chunks")
fs::dir_create(stats_chunks_dir, recurse = TRUE)

log_info("[PATH] Baseline score-gen input: ", hrs_baseline_file)
log_info("[PATH] Combos monthly:          ", combo_monthly_file)
log_info("[PATH] Combos weekly:           ", combo_weekly_file)
log_info("[PATH] Score chunks dir:        ", scores_chunks_dir)
log_info("[PATH] Stats chunks dir:        ", stats_chunks_dir)
log_info("[PATH] Manifest file:           ", manifest_file)

# --------
# Helpers
# --------
chunk_list <- function(x, chunk_size = 1000L) {
  if (length(x) == 0) return(list())
  split(x, ceiling(seq_along(x) / chunk_size))
}

q_or_na <- function(x, p) {
  if (all(is.na(x))) NA_real_
  else as.numeric(stats::quantile(x, probs = p, na.rm = TRUE))
}

.as_int01 <- function(x) ifelse(is.na(x), NA_integer_, as.integer(x))

# Derived cutpoints on STANDARDIZED score:
derive_all <- function(std_scores) {
  q3    <- q_or_na(std_scores, 0.75)
  t2    <- q_or_na(std_scores, 2/3)
  qnt80 <- q_or_na(std_scores, 0.80)
  med   <- q_or_na(std_scores, 0.50)
  list(
    q3    = q3,
    t2    = t2,
    qnt80 = qnt80,
    med   = med,
    tert  = .as_int01(std_scores > t2),
    quart = .as_int01(std_scores > q3),
    quint = .as_int01(std_scores > qnt80),
    medi  = .as_int01(std_scores > med)
  )
}

chunk_is_complete <- function(raw_needed, derived_needed, raw_path, derived_path, stats_path) {
  have <- c(
    stats   = is_valid_rds(stats_path),
    raw     = (!raw_needed)     || is_valid_rds(raw_path),
    derived = (!derived_needed) || is_valid_rds(derived_path)
  )
  if (!all(have)) {
    if (!have["stats"])   log_info("[SKIP?] Missing STATS:   ", stats_path)
    if (!have["raw"])     log_info("[SKIP?] Missing RAW:     ", raw_path)
    if (!have["derived"]) log_info("[SKIP?] Missing DERIVED: ", derived_path)
  }
  all(have)
}

# -----------------------
# Load baseline + combos
# -----------------------
log_info("[INFO] Loading baseline scoring dataset...")
hrs_base <- read_rds_safe(hrs_baseline_file, verbose = TRUE)
if (is.null(hrs_base)) stop("[FATAL] Could not read hrs_score_gen.")

setDT(hrs_base)

# QC: key uniqueness
if (anyNA(hrs_base$hhidpn)) stop("[QC] hhidpn has NA.")
if (any(duplicated(hrs_base$hhidpn))) stop("[QC] hhidpn not unique in baseline dataset.")

# QC: Kotwal domains should be 0–2 (as prepared in 02B)
for (v in c("kotwal_hcc","kotwal_sni","kotwal_ces")) {
  if (!v %in% names(hrs_base)) stop("[QC] Baseline missing Kotwal domain: ", v)
  if (!all(na.omit(hrs_base[[v]]) %in% 0:2)) stop("[QC] Kotwal domain not 0–2: ", v)
}

# QC: any *_binary_*/ *_bin variables should be {0,1,NA}
maybe_bin <- grep("(_binary_|_bin$)", names(hrs_base), value = TRUE)
if (length(maybe_bin)) {
  bad_bin <- maybe_bin[!vapply(
    hrs_base[, ..maybe_bin],
    function(x) all(na.omit(x) %in% c(0, 1)),
    logical(1)
  )]
  if (length(bad_bin)) stop("[QC] Non {0,1,NA} in: ", paste(head(bad_bin, 12), collapse = ", "))
}
log_info("[QC] Baseline audits passed.")

log_info("[INFO] Loading FULL combination lists...")
combinations_m_full <- read_rds_safe(combo_monthly_file, verbose = TRUE)
combinations_w_full <- read_rds_safe(combo_weekly_file,  verbose = TRUE)
if (is.null(combinations_m_full) || is.null(combinations_w_full)) {
  stop("[FATAL] Could not read monthly/weekly combinations files.")
}

# -----------------------------------------------------------
# Build (or load) manifest: task_index -> {cutoff, chunk_id}
# -----------------------------------------------------------
build_manifest <- function(combos_m, combos_w, chunk_size) {
  specs <- list(
    monthly = list(combos = combos_m, cutoff = "monthly"),
    weekly  = list(combos = combos_w, cutoff = "weekly")
  )
  for (nm in names(specs)) {
    specs[[nm]]$chunks <- chunk_list(specs[[nm]]$combos, chunk_size = chunk_size)
  }
  
  rows <- list()
  for (nm in names(specs)) {
    chks <- specs[[nm]]$chunks
    if (length(chks)) {
      rows[[nm]] <- data.frame(
        cutoff   = specs[[nm]]$cutoff,
        chunk_id = seq_along(chks),
        stringsAsFactors = FALSE
      )
    }
  }
  
  manifest <- bind_rows(rows$monthly, rows$weekly)
  if (nrow(manifest)) manifest <- tibble::rowid_to_column(manifest, "task_index")
  
  list(specs = specs, manifest = as_tibble(manifest))
}

packed <- NULL
if (is_valid_rds(manifest_file)) {
  log_info("[INFO] Loading existing manifest: ", manifest_file)
  manifest_obj <- readRDS(manifest_file)
  packed <- list(specs = NULL, manifest = manifest_obj)
  packed_specs <- build_manifest(combinations_m_full, combinations_w_full, CHUNK_SIZE)
  packed$specs <- packed_specs$specs
} else {
  log_info("[INFO] Building + saving manifest (CHUNK_SIZE=", CHUNK_SIZE, ")")
  packed <- build_manifest(combinations_m_full, combinations_w_full, CHUNK_SIZE)
  write_rds_safe(packed$manifest, manifest_file, compress = COMPRESS, validate = TRUE, verbose = TRUE)
}

specs    <- packed$specs
manifest <- packed$manifest

log_info("[INFO] Manifest size = ", nrow(manifest))

# ---------------
# Task selection
# ---------------
task_id <- get_task_id()
if (task_id > nrow(manifest)) stop("[FATAL] TASK ", task_id, " > manifest size ", nrow(manifest))

this     <- manifest[task_id, ]
cutoff   <- this$cutoff
chunk_id <- this$chunk_id

log_info("[TASK] task_index=", this$task_index, " | cutoff=", cutoff, " | chunk_id=", sprintf("%04d", chunk_id))

# --------------------------
# Core generator: one chunk
# --------------------------
process_chunk <- function(df, combo_chunk, cutoff_type) {
  # NOTE: df is baseline scoring dataset (one row per hhidpn)
  unique_hhidpn <- df$hhidpn
  
  raw_dt     <- if (WRITE_RAW)     data.table(hhidpn = unique_hhidpn) else NULL
  derived_dt <- if (WRITE_DERIVED) data.table(hhidpn = unique_hhidpn) else NULL
  stats_rows <- vector("list", length(combo_chunk))
  
  for (i in seq_along(combo_chunk)) {
    combo <- combo_chunk[[i]]
    
    # Combo must match columns in df (these are 0/1 isolation indicators, etc.)
    miss <- setdiff(combo, names(df))
    if (length(miss)) stop("[FATAL] Missing columns in baseline df: ", paste(miss, collapse = ", "))
    
    base_name  <- paste(combo, collapse = "_")
    combo_name <- paste0("score_", base_name)
    
    # ------------------------------------------------------------------
    # SCORE CONSTRUCTION (RAW):
    #   - Start from item columns (numeric)
    #   - Row-mean impute missing items IF at least floor(p/2) observed
    #   - Score = row sum
    #   - If fewer than floor(p/2) observed -> score set to NA
    # ------------------------------------------------------------------
    sub_matrix <- as.matrix(df[, ..combo])
    storage.mode(sub_matrix) <- "numeric"
    p <- ncol(sub_matrix)
    
    nonmiss   <- matrixStats::rowSums2(!is.na(sub_matrix))
    threshold <- floor(p / 2)
    
    # Row mean among observed items
    row_means <- matrixStats::rowMeans2(sub_matrix, na.rm = TRUE)
    
    # Eligible rows: enough observed items + finite row mean
    ok_rows <- which(nonmiss >= threshold & is.finite(row_means))
    if (length(ok_rows)) {
      sm     <- sub_matrix[ok_rows, , drop = FALSE]
      na_idx <- which(is.na(sm), arr.ind = TRUE)
      if (nrow(na_idx)) {
        sm[na_idx] <- row_means[ok_rows][na_idx[, 1]]
        sub_matrix[ok_rows, ] <- sm
      }
    }
    
    sum_scores <- matrixStats::rowSums2(sub_matrix)
    sum_scores[nonmiss < threshold] <- NA_real_
    
    # Standardize within this score
    m <- suppressWarnings(mean(sum_scores, na.rm = TRUE))
    s <- suppressWarnings(sd(sum_scores,   na.rm = TRUE))
    std_scores <- if (is.finite(m) && is.finite(s) && s > 0) (sum_scores - m) / s else rep(NA_real_, length(sum_scores))
    
    # Save outputs
    if (WRITE_RAW) {
      raw_dt[, (paste0(combo_name, "_raw")) := list(sum_scores)]
    }
    
    # -----------------------------------------------------------------------
    # DERIVED OPERATIONALIZATIONS (distribution-based on standardized score):
    #   - score_std: standardized continuous
    #   - *_binary: top tertile / quartile / quintile / above median
    # -----------------------------------------------------------------------
    if (WRITE_DERIVED) {
      d <- derive_all(std_scores)
      derived_dt[, (paste0(combo_name, "_std"))             := list(std_scores)]
      derived_dt[, (paste0(combo_name, "_tertile_binary"))  := list(d$tert)]
      derived_dt[, (paste0(combo_name, "_quartile_binary")) := list(d$quart)]
      derived_dt[, (paste0(combo_name, "_quintile_binary")) := list(d$quint)]
      derived_dt[, (paste0(combo_name, "_median_binary"))   := list(d$medi)]
    } else {
      d <- list(q3 = NA_real_, t2 = NA_real_, qnt80 = NA_real_, med = NA_real_)
    }
    
    # Stats rows
    stats_rows[[i]] <- data.table(
      score_base_id = combo_name,        # no "_raw"
      source_tag    = "full",
      cutoff        = cutoff_type,       # "monthly"/"weekly"
      items         = paste(combo, collapse = "|"),
      n_items       = length(combo),
      mean_raw      = m,
      sd_raw        = s,
      q3_std        = d$q3,
      t2_std        = d$t2,
      quint_std     = d$qnt80,
      med_std       = d$med
    )
  }
  
  list(
    raw     = raw_dt,
    derived = derived_dt,
    stats   = rbindlist(stats_rows, use.names = TRUE, fill = TRUE)
  )
}

# ----------------------------
# Output paths for this chunk 
# ----------------------------
raw_path     <- fs::path(scores_chunks_dir, sprintf("%s_full_chunk_%04d_raw.rds",     cutoff, chunk_id))
derived_path <- fs::path(scores_chunks_dir, sprintf("%s_full_chunk_%04d_derived.rds", cutoff, chunk_id))
stats_path   <- fs::path(stats_chunks_dir,  sprintf("%s_full_chunk_%04d_stats.rds",   cutoff, chunk_id))

if (chunk_is_complete(WRITE_RAW, WRITE_DERIVED, raw_path, derived_path, stats_path)) {
  log_info("[INFO] Skipping ", cutoff, " chunk #", sprintf("%04d", chunk_id), " — all outputs valid.")
  quit(save = "no")
}

combo_chunk <- specs[[cutoff]]$chunks[[chunk_id]]
out <- process_chunk(hrs_base, combo_chunk, cutoff_type = cutoff)

if (WRITE_RAW)     write_rds_safe(out$raw,     raw_path,     compress = COMPRESS, validate = TRUE, verbose = TRUE)
if (WRITE_DERIVED) write_rds_safe(out$derived, derived_path, compress = COMPRESS, validate = TRUE, verbose = TRUE)
write_rds_safe(out$stats, stats_path, compress = COMPRESS, validate = TRUE, verbose = TRUE)

log_info("[OK] Completed: ", cutoff, " chunk #", sprintf("%04d", chunk_id))
quit(save = "no")