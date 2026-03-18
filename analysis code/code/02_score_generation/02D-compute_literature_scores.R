##################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
## 
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 02D-compute_literature_scores.R (LIT, STATS, INDEX, IPW Manifest)
## DATE    : 09-FEB-2026
## AUTHOR  : Dylan Tran
##
## PURPOSE:
##   1) Compute baseline literature scores (Crowe, Lyu, Peng-Roth, Quach, Kotwal)
##   2) Combine per-chunk FULL stats into unified score_summary_stats.rds
##   3) Build score index (FULL + LIT) for downstream spec/metadata joins
##   4) Sample FULL scores for IPW analysis and build IPW manifest
##
## IMPORTANT:
##   • SINGLE-NODE / INTERACTIVE SCRIPT (not array)
##   • Assumes Stage 02C FULL score generation has run and wrote stats chunks
##
## CONFIG:
##   • Uses utils/io_helpers.R and config/paths.yml (+ optional analysis_params.yml)
##
## ENV VARS (optional):
##   IPW_SCORE_CHUNK_SIZE (default 100)
##   IPW_FRACTION         (default 0.05)
##   IPW_MIN_N            (default 1000)
##   IPW_SEED             (default unset -> NULL)
################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(stringr)
  library(fs)
  library(matrixStats)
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
log_info("Starting: 02D-compute_literature_scores.R")
log_info("========================================")
print_env_info()

COMPRESS <- "xz"

# Defaults for IPW manifest
IPW_SCORE_CHUNK_SIZE <- suppressWarnings(as.integer(Sys.getenv("IPW_SCORE_CHUNK_SIZE", unset = "100")))
if (is.na(IPW_SCORE_CHUNK_SIZE) || IPW_SCORE_CHUNK_SIZE < 1) IPW_SCORE_CHUNK_SIZE <- 100L

IPW_FRACTION <- suppressWarnings(as.numeric(Sys.getenv("IPW_FRACTION", unset = "0.05")))
if (is.na(IPW_FRACTION) || IPW_FRACTION <= 0 || IPW_FRACTION > 1) IPW_FRACTION <- 0.05

IPW_MIN_N <- suppressWarnings(as.integer(Sys.getenv("IPW_MIN_N", unset = "1000")))
if (is.na(IPW_MIN_N) || IPW_MIN_N < 1) IPW_MIN_N <- 1000L

ipw_seed_raw <- Sys.getenv("IPW_SEED", unset = "")
IPW_SEED <- if (nzchar(ipw_seed_raw)) suppressWarnings(as.integer(ipw_seed_raw)) else NULL
if (!is.null(IPW_SEED) && is.na(IPW_SEED)) IPW_SEED <- NULL

log_info("[ENV] IPW_SCORE_CHUNK_SIZE=", IPW_SCORE_CHUNK_SIZE,
         " | IPW_FRACTION=", IPW_FRACTION,
         " | IPW_MIN_N=", IPW_MIN_N,
         " | IPW_SEED=", ifelse(is.null(IPW_SEED), "NULL", as.character(IPW_SEED)))

# ----------------------------------------------
# Paths (all anchored to out_root via get_path)
# ----------------------------------------------
hrs_baseline_file <- get_path("stage_02", "hrs_score_gen", PATHS)
lit_scores_out <- get_path("stage_02", "scores_literature", PATHS, create_dir = TRUE)
scores_full_dir  <- get_path("stage_02", "scores_full_dir", PATHS, create_dir = TRUE)

# Stats chunks dir (from paths.yml) — written by 02C, read by 02D
stats_chunks_dir <- get_path("stage_02", "scores_full_stats_chunks", PATHS, create_dir = TRUE)

# Combined FULL stats (from paths.yml)
stats_final_file <- get_path("stage_02", "score_summary_stats", PATHS, create_dir = TRUE)

# Unified score index (FULL + LIT) (from paths.yml)
score_index_rds  <- get_path("stage_02", "score_index_full_vs_lit", PATHS, create_dir = TRUE)
score_index_csv  <- get_path("stage_02", "score_index_full_vs_lit_csv", PATHS, create_dir = TRUE)

# IPW
ipw_dir <- get_path("stage_02", "scores_ipw_dir", PATHS, create_dir = TRUE)
ipw_manifest_file <- get_path("stage_02", "manifest_ipw", PATHS, create_dir = TRUE)
ipw_meta_file    <- get_path("stage_02", "ipw_sampled_scores_meta", PATHS, create_dir = TRUE)
ipw_summary_file <- get_path("stage_02", "ipw_sampled_scores_summary", PATHS, create_dir = TRUE)

log_info("[PATH] Baseline score-gen input: ", hrs_baseline_file)
log_info("[PATH] Stats chunks dir:         ", stats_chunks_dir)
log_info("[PATH] Combined stats file:      ", stats_final_file)
log_info("[PATH] Score index (rds/csv):    ", score_index_rds, " | ", score_index_csv)
log_info("[PATH] Lit scores output:        ", lit_scores_out)
log_info("[PATH] IPW dir:                  ", ipw_dir)
log_info("[PATH] IPW meta:                 ", ipw_meta_file)
log_info("[PATH] IPW manifest:             ", ipw_manifest_file)
log_info("[PATH] IPW summary:              ", ipw_summary_file)

# --------------
# Small helpers
# --------------
.as_int01 <- function(x) ifelse(is.na(x), NA_integer_, as.integer(x))

q_or_na <- function(x, p) {
  if (all(is.na(x))) NA_real_ else as.numeric(stats::quantile(x, probs = p, na.rm = TRUE))
}

row_sum_complete <- function(M) {
  ok_all <- rowSums(is.na(M)) == 0L
  s <- rowSums(M)
  s[!ok_all] <- NA_real_
  s
}

# --------------------------------
# 1) Literature score computation
# --------------------------------
compute_literature_scores <- function(hrs_base, out_path) {
  log_info("[LIT] Computing literature scores...")
  
  data.table::setDT(hrs_base)
  
  # ----------------------------------------
  # CROWE: 6 items, prorate if >= 3 observed
  # ----------------------------------------
  score_crowe <- function(df) {
    needed <- c("unmarried","live_alone","any_child_binary_m",
                "any_family_binary_m","any_friend_binary_m","activity_m2")
    stopifnot(all(needed %in% names(df)))
    
    M <- as.matrix(df[, ..needed])
    storage.mode(M) <- "numeric"
    
    nm <- rowSums(!is.na(M))
    row_means <- rowMeans(M, na.rm = TRUE)
    
    ok <- which(nm >= 3 & is.finite(row_means))
    if (length(ok)) {
      block  <- M[ok, , drop = FALSE]
      na_idx <- which(is.na(block), arr.ind = TRUE)
      if (nrow(na_idx)) {
        block[na_idx] <- row_means[ok][na_idx[, 1]]
      }
      M[ok, ] <- block
    }
    
    sums <- rowSums(M)
    sums[nm == 0] <- NA_real_
    
    q80 <- if (all(is.na(sums))) NA_real_ else as.numeric(stats::quantile(sums, 0.80, na.rm = TRUE))
    
    tibble(
      hhidpn             = df$hhidpn,
      crowe_sum          = sums,
      crowe_top_quintile = .as_int01(sums >= q80)  # top 20% = most isolated
    )
  }
  
  # --------------------------------
  # LYU: 5 items, complete-case only
  # --------------------------------
  score_lyu <- function(df) {
    needed <- c("sii_unmarried_or_alone","any_child_binary_m",
                "any_family_binary_m","any_friend_binary_m","activity_m2")
    stopifnot(all(needed %in% names(df)))
    
    M <- as.matrix(df[, ..needed])
    storage.mode(M) <- "numeric"
    
    sums <- row_sum_complete(M)
    
    tibble(
      hhidpn      = df$hhidpn,
      lyu_sum     = sums,
      lyu_iso_ge2 = .as_int01(sums >= 2)
    )
  }
  
  # ---------------------------------------
  # PENG-ROTH: 5 items, complete-case only
  # ---------------------------------------
  score_peng_roth <- function(df) {
    needed <- c("live_w_partner","any_child_binary_m","any_family_binary_m",
                "any_friend_binary_m","activity_m5")
    stopifnot(all(needed %in% names(df)))
    
    M <- cbind(
      df$live_w_partner,
      as.matrix(df[, .(any_child_binary_m, any_family_binary_m, any_friend_binary_m, activity_m5)])
    )
    storage.mode(M) <- "numeric"
    
    sums <- row_sum_complete(M)
    
    tibble(
      hhidpn       = df$hhidpn,
      pengroth_sum = sums
    )
  }
  
  # ------------------------------------------------------------------------
  # QUACH: items are isolation-coded in baseline (1 = disconnected/lacking)
  # Produce both disconnected and connected summaries.
  # ------------------------------------------------------------------------
  score_quach <- function(df) {
    needed <- c("chi_near","fri_near","rel_near","religious_binary_w","volunteer")
    stopifnot(all(needed %in% names(df)))
    
    M <- as.matrix(df[, ..needed])
    storage.mode(M) <- "numeric"
    
    disconnected_sum <- row_sum_complete(M)  # 0-5, higher = MORE disconnected
    connected_sum    <- ifelse(is.na(disconnected_sum), NA_real_, 5 - disconnected_sum)  # 0-5, higher = MORE connected
    
    tibble(
      hhidpn                = df$hhidpn,
      quach_disconnected_sum = disconnected_sum,
      quach_connected_sum    = connected_sum,
      quach_disconnected_le2 = .as_int01(connected_sum <= 2)  # <=2 connections (i.e., >=3 disconnected)
      #AP 3/10: Renamed from quach_isolated_le2conn to quach_disconnected_le2
    )
  }
  
  # ----------------------------------------------------------
  # KOTWAL: 3 domains already prepared in baseline (0-2 each)
  # Here: total 0-6, and isolated if <=2
  # ----------------------------------------------------------
  score_kotwal <- function(df) {
    needed <- c("kotwal_hcc","kotwal_sni","kotwal_ces")
    stopifnot(all(needed %in% names(df)))
    
    M <- as.matrix(df[, ..needed])
    storage.mode(M) <- "numeric"
    
    total <- row_sum_complete(M)
    
    tibble(
      hhidpn         = df$hhidpn,
      kotwal_total   = total,
      kotwal_iso_le2 = .as_int01(total <= 2)
    )
  }
  
  lit_all <- score_crowe(hrs_base) %>%
    left_join(score_lyu(hrs_base),       by = "hhidpn") %>%
    left_join(score_peng_roth(hrs_base), by = "hhidpn") %>%
    left_join(score_quach(hrs_base),     by = "hhidpn") %>%
    left_join(score_kotwal(hrs_base),    by = "hhidpn")
  
  write_rds_safe(lit_all, out_path, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  log_info("[LIT] Saved literature scores: ", out_path,
           " (n=", nrow(lit_all), "; p=", ncol(lit_all), ")")
  
  invisible(lit_all)
}

# -----------------------------
# 2) Combine FULL stats chunks
# -----------------------------
combine_stats_chunks <- function(stats_dir, out_file) {
  log_info("[STATS] Combining per-chunk stats...")
  
  if (!fs::dir_exists(stats_dir)) stop("[FATAL] Stats directory not found: ", stats_dir)
  
  stats_files <- list_files_pattern(
    dir_path = stats_dir,
    pattern  = "^(monthly|weekly)_full_chunk_.*_stats\\.rds$",
    full_names = TRUE
  )
  
  if (!length(stats_files)) stop("[FATAL] No stats files found in: ", stats_dir)
  log_info("[STATS] Found ", length(stats_files), " stats files.")
  
  stats_list <- lapply(stats_files, function(f) {
    tryCatch(readRDS(f), error = function(e) {
      warning("[STATS] Failed to read ", basename(f), ": ", e$message)
      NULL
    })
  })
  stats_list <- Filter(Negate(is.null), stats_list)
  if (!length(stats_list)) stop("[FATAL] No valid stats files could be read.")
  
  stats_combined <- data.table::rbindlist(stats_list, use.names = TRUE, fill = TRUE)
  
  data.table::setDT(stats_combined)
  
  # Force atomic types (prevents list-cols later)
  if ("cutoff" %in% names(stats_combined)) stats_combined[, cutoff := as.character(cutoff)]
  if ("cutoff_type" %in% names(stats_combined)) stats_combined[, cutoff_type := as.character(cutoff_type)]
  if ("n_items" %in% names(stats_combined)) stats_combined[, n_items := as.integer(n_items)]
  if ("item_count" %in% names(stats_combined)) stats_combined[, item_count := as.integer(item_count)]
  if ("score_base_id" %in% names(stats_combined)) stats_combined[, score_base_id := as.character(score_base_id)]
  if ("score_name" %in% names(stats_combined)) stats_combined[, score_name := as.character(score_name)]
  
  # Keep your old “rename to what downstream expects”
  rename_map <- c(
    "score_name"  = "score_base_id",
    "cutoff_type" = "cutoff",
    "item_count"  = "n_items"
  )
  for (old_name in names(rename_map)) {
    new_name <- rename_map[[old_name]]
    if (old_name %in% names(stats_combined)) data.table::setnames(stats_combined, old_name, new_name)
  }
  
  if (!"score_base_id" %in% names(stats_combined)) {
    stop("[FATAL] Combined stats missing score_base_id after renaming.")
  }
  
  data.table::setDT(stats_combined)
  
  # Prefer uniqueness by BOTH id + cutoff to avoid monthly/weekly collisions
  if ("cutoff" %in% names(stats_combined)) {
    data.table::setkey(stats_combined, score_base_id, cutoff)
    stats_combined <- unique(stats_combined, by = c("score_base_id", "cutoff"))
  } else {
    data.table::setkey(stats_combined, score_base_id)
    stats_combined <- unique(stats_combined, by = "score_base_id")
  }
  
  write_rds_safe(stats_combined, out_file, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  log_info("[STATS] Saved combined stats: ", out_file,
           " (n=", nrow(stats_combined), "; p=", ncol(stats_combined), ")")
  
  invisible(stats_combined)
}

# ----------------------------------
# 3) Build score index (FULL + LIT)
# ----------------------------------
build_score_index <- function(stats_file, out_rds, out_csv = NULL) {
  log_info("[INDEX] Building unified score index (FULL + LIT)...")
  
  if (!fs::file_exists(stats_file)) stop("[FATAL] Stats file not found: ", stats_file)
  if (!fs::file_exists(lit_scores_out)) stop("[FATAL] Literature scores file not found: ", lit_scores_out)
  
  stats_full <- readRDS(stats_file)
  data.table::setDT(stats_full)
  
  # Item indicator columns: in your old script you tried to grep from stats_full.
  # But your combined stats file likely does NOT contain per-item columns.
  # So: we keep FULL index from stats metadata only, and store items as a string field.
  # (Downstream joins should use score_base_id / score_name anyway.)
  
  # FULL index (from stats)
  score_index_full <- stats_full %>%
    as_tibble() %>%
    transmute(
      score_base_id = score_base_id,
      source_tag    = "full",
      is_literature = FALSE,
      cutoff        = cutoff,
      item_vars     = if ("items" %in% names(stats_full)) items else NA_character_,
      n_items       = n_items
    )
  
  score_index_full <- score_index_full %>%
    mutate(
      score_base_id = as.character(score_base_id),
      cutoff        = as.character(cutoff),
      n_items       = as.integer(n_items),
      item_vars     = as.character(item_vars)
    )
  
  # LIT definitions from params.yml if available, else fallback to fixed list
  lit_defs <- NULL
  if (!is.null(PARAMS$social_isolation) && !is.null(PARAMS$social_isolation$literature_scores)) {
    lit_defs <- PARAMS$social_isolation$literature_scores
  }
  
  if (!is.null(lit_defs)) {
    score_index_lit <- purrr::imap_dfr(lit_defs, function(def, nm) {
      tibble(
        score_base_id = tolower(nm),
        source_tag    = "lit",
        is_literature = TRUE,
        cutoff        = NA_character_,
        item_vars     = paste(def$items, collapse = ", "),
        n_items       = length(def$items)
      )
    })
  } else {
    # Fallback (matches your old script names)
    score_index_lit <- tibble(
      score_base_id = c("crowe","lyu","pengroth","quach","kotwal"),
      source_tag    = "lit",
      is_literature = TRUE,
      cutoff        = NA_character_,
      item_vars     = c(
        "unmarried, live_alone, any_child_binary_m, any_family_binary_m, any_friend_binary_m, activity_m2",
        "sii_unmarried_or_alone, any_child_binary_m, any_family_binary_m, any_friend_binary_m, activity_m2",
        "live_w_partner, any_child_binary_m, any_family_binary_m, any_friend_binary_m, activity_m5",
        "chi_near, fri_near, rel_near, religious_binary_w, volunteer",
        "kotwal_hcc, kotwal_sni, kotwal_ces"
      ),
      n_items = c(6,5,5,5,3)
    )
  }
  
  score_index <- bind_rows(score_index_full, score_index_lit) %>%
    distinct(score_base_id, cutoff, source_tag, .keep_all = TRUE)
  
  write_rds_safe(score_index, out_rds, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  if (!is.null(out_csv)) {
    try(write.csv(score_index, out_csv, row.names = FALSE), silent = TRUE)
  }
  
  log_info("[INDEX] Saved index: ", out_rds, " (n=", nrow(score_index), "; p=", ncol(score_index), ")")
  invisible(score_index)
}

# ---------------------------------------------------
# 4) IPW sampling + manifest build (meta + manifest)
# ---------------------------------------------------
build_ipw_manifest <- function(score_index_rds, ipw_fraction, ipw_min_n, ipw_seed, ipw_chunk_size) {
  log_info("[IPW] Building IPW sampling manifest (meta + manifest only)...")
  
  if (!fs::file_exists(score_index_rds)) stop("[FATAL] score_index file not found: ", score_index_rds)
  
  score_index <- readRDS(score_index_rds)
  data.table::setDT(score_index)
  
  idx_full <- score_index[source_tag == "full"]
  if (!nrow(idx_full)) stop("[FATAL] No FULL scores found in score_index.")
  
  if (!is.null(ipw_seed)) {
    set.seed(as.integer(ipw_seed))
    log_info("[IPW] Using seed: ", as.integer(ipw_seed))
  }
  
  n_full   <- nrow(idx_full)
  n_target <- max(ceiling(n_full * ipw_fraction), as.integer(ipw_min_n))
  n_target <- min(n_target, n_full)
  
  log_info("[IPW] FULL universe: ", n_full, " scores")
  log_info("[IPW] fraction=", sprintf("%.4f", ipw_fraction), " | min_n=", ipw_min_n, " | target=", n_target)
  
  samp_idx <- sample.int(n_full, size = n_target, replace = FALSE)
  sampled  <- idx_full[samp_idx]
  
  sampled[, ipw_row_id   := .I]
  sampled[, ipw_chunk_id := ceiling(ipw_row_id / as.integer(ipw_chunk_size))]
  
  n_chunks <- max(sampled$ipw_chunk_id)
  log_info("[IPW] IPW manifest chunks: ", n_chunks, " (chunk size ~", ipw_chunk_size, ")")
  
  write_rds_safe(sampled, ipw_meta_file, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  
  manifest <- sampled[, .(ipw_chunk_id)]
  manifest <- unique(manifest)[order(ipw_chunk_id)]
  manifest[, task_index := .I]
  write_rds_safe(manifest, ipw_manifest_file, compress = COMPRESS, validate = TRUE, verbose = TRUE)
  
  summary_tbl <- sampled %>%
    as_tibble() %>%
    mutate(
      cutoff  = as.character(cutoff),
      n_items = as.integer(n_items)
    ) %>%
    dplyr::count(cutoff, n_items, name = "n_scores") %>%
    mutate(prop_scores = n_scores / sum(n_scores)) %>%
    arrange(cutoff, n_items)
  
  try(write.csv(summary_tbl, ipw_summary_file, row.names = FALSE), silent = TRUE)
  
  log_info("[IPW] Saved meta:     ", ipw_meta_file, " (n=", nrow(sampled), ")")
  log_info("[IPW] Saved manifest: ", ipw_manifest_file, " (n_chunks=", n_chunks, ")")
  log_info("[IPW] Saved summary:  ", ipw_summary_file)
  
  invisible(list(meta = sampled, manifest = manifest, summary = summary_tbl))
}

# -------
# Runner
# -------
run_02d <- function(run_lit = TRUE,
                    run_stats = TRUE,
                    run_index = TRUE,
                    run_ipw = TRUE) {
  
  log_info("[RUN] Starting 02D supplemental steps...")
  
  hrs_base <- read_rds_safe(hrs_baseline_file, verbose = TRUE)
  if (is.null(hrs_base)) stop("[FATAL] Could not read hrs_score_gen baseline file.")
  
  if (run_lit) {
    if (!is_valid_rds(lit_scores_out)) {
      compute_literature_scores(hrs_base, lit_scores_out)
    } else {
      log_info("[LIT] Found valid literature file — skipping recompute.")
    }
  } else {
    log_info("[LIT] Skipped.")
  }
  
  if (run_stats) {
    combine_stats_chunks(stats_chunks_dir, stats_final_file)
  } else {
    log_info("[STATS] Skipped.")
  }
  
  if (run_index) {
    build_score_index(stats_final_file, score_index_rds, score_index_csv)
  } else {
    log_info("[INDEX] Skipped.")
  }
  
  if (run_ipw) {
    build_ipw_manifest(
      score_index_rds = score_index_rds,
      ipw_fraction    = IPW_FRACTION,
      ipw_min_n       = IPW_MIN_N,
      ipw_seed        = IPW_SEED,
      ipw_chunk_size  = IPW_SCORE_CHUNK_SIZE
    )
  } else {
    log_info("[IPW] Skipped.")
  }
  
  log_info("[RUN] 02D complete.")
  invisible(TRUE)
}

# By default, run everything when sourced interactively:
if (interactive()) {
  run_02d(run_lit = TRUE, run_stats = TRUE, run_index = TRUE, run_ipw = TRUE)
}