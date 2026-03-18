#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
## 
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 04A-process_results.R
## DATE    : 15-FEB-2026
## AUTHORS : Ruijia Chen, Dylan Tran, Andrew Philips
##
## ROLE
##   • Process and clean Stage 03 main-analysis chunk outputs (Level + Decline)
##     into standardized, analysis-ready result files for plotting and tables.
##
##   • This script:
##       1) Reads ALL chunk result files produced in Stage 03:
##            - FULL multiverse results
##            - Literature-based (LIT) results (if present)
##       2) Standardizes file outputs to a single schema across legacy/new formats:
##            - analysis, model_type, cf_scenario, score_type, source_tag, etc.
##            - delta and se (with SE fill rules when missing)
##       3) Applies validity guards (required fields present + finite delta/se)
##       4) De-duplicates conservatively by specification key
##       5) Writes preprocessed Level/Decline result objects for Stage 04 plotting
##
## PIPELINE / CONFIG (NEW STRUCTURE)
##   • This script uses the centralized pipeline configuration:
##       - config/paths.yml           (stage outputs + directory structure)
##       - config/analysis_params.yml (optional)
##       - code/utils/io_helpers.R    (standardized pathing, I/O, logging)
##
##   • Required environment variables (typically set by config/scc_env.sh):
##       - MULTIVERSE_CODE_ROOT   (e.g., /restricted/projectnb/gly-ukb/multiverse/code)
##       - MULTIVERSE_OUT_ROOT    (optional override of paths.yml out_root)
##       - PATHS_YML              (optional override of config/paths.yml location)
##       - PARAMS_YML             (optional override of config/analysis_params.yml)
##
## INPUTS (configured via config/paths.yml)
##   • Stage 03 directories:
##       - output/03_main_analysis/level_results/
##       - output/03_main_analysis/decline_results/
##
## OUTPUT (configured via config/paths.yml)
##   • Stage 04 processed results:
##       - output/04_results/processed/preprocessed_level.rds
##       - output/04_results/processed/preprocessed_decline.rds
##
##   • Optional QC summary:
##       - output/04_results/tables/effect_estimate_ranges.csv
##
## ASSUMPTIONS
##   • Stage 03 result directories exist and contain chunk-level RDS outputs.
##   • Chunk files follow expected naming conventions (with tolerance for legacy
##     variants) and are readable via readRDS (including .rds.xz legacy files).
##   • Result objects include (or can be mapped to) delta and an SE source:
##       - se, se_theoretical, and/or (contrast_scalar × se_beta).
##   • io_helpers.R is available under code/utils and provides atomic RDS writes.
##
#################################################################################

options(scipen = 999, digits = 4)

suppressPackageStartupMessages({
  library(data.table)
  library(fs)
  library(parallel)
})

data.table::setDTthreads(1)

# -----------------------
# Locate & source helpers
# -----------------------
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set.")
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
# Paths (Stage 03 inputs)
# -----------------------
LEVEL_DIR   <- get_path("stage_03", "level_results",   paths = PATHS, create_dir = FALSE)
DECLINE_DIR <- get_path("stage_03", "decline_results", paths = PATHS, create_dir = FALSE)

# -----------------------
# Paths (Stage 04 outputs)
# -----------------------
OUT_DIR_LEVEL   <- get_path("stage_04", "preprocessed_level",   paths = PATHS, create_dir = TRUE)
OUT_DIR_DECLINE <- get_path("stage_04", "preprocessed_decline", paths = PATHS, create_dir = TRUE)
PROCESSED_DIR   <- get_path("stage_04", "processed_dir",        paths = PATHS, create_dir = TRUE)
RANGES_CSV      <- get_path("stage_04", "effect_ranges",        paths = PATHS, create_dir = TRUE)

# -----------------------
# Parallel read controls
# -----------------------
NWORKERS <- get_n_workers(default = 1)
if (!is.finite(NWORKERS) || NWORKERS < 1L) NWORKERS <- 1L

log_info("Stage 04A starting.")
log_info("Level dir:   ", LEVEL_DIR)
log_info("Decline dir: ", DECLINE_DIR)
log_info("Processed dir: ", PROCESSED_DIR)
log_info("NWORKERS=", NWORKERS)

# -----------------------
# File listing
# -----------------------
list_result_files <- function(dir_path, prefix) {
  if (!fs::dir_exists(dir_path)) {
    log_warn("Directory not found: ", dir_path)
    return(character(0))
  }
  
  # New pipeline writes *.rds (internally compressed); tolerate legacy *.rds.xz too
  pat <- paste0("^", prefix, "_.+_chunk_\\d+\\.rds(\\.xz)?$")
  files <- list.files(dir_path, pattern = pat, full.names = TRUE, ignore.case = TRUE)
  
  # also tolerate slightly different naming (defensive)
  if (!length(files)) {
    pat2 <- paste0("^", prefix, "_.*\\.rds(\\.xz)?$")
    files <- list.files(dir_path, pattern = pat2, full.names = TRUE, ignore.case = TRUE)
  }
  
  files
}

files_level   <- list_result_files(LEVEL_DIR,   "level")
files_decline <- list_result_files(DECLINE_DIR, "decline")

log_info("Found Level files:   ", length(files_level))
log_info("Found Decline files: ", length(files_decline))

# -----------------------
# Read + standardize one file
# -----------------------
standardize_one <- function(path, expected_analysis = c("level", "decline")) {
  expected_analysis <- match.arg(expected_analysis)
  
  obj <- suppressWarnings(read_rds_safe(path, verbose = FALSE))
  if (is.null(obj)) return(NULL)
  
  dt <- tryCatch(as.data.table(obj), error = function(e) NULL)
  if (is.null(dt) || !nrow(dt)) return(NULL)
  
  # -------------------
  # analysis + core tags
  # -------------------
  if (!("analysis_type" %chin% names(dt))) dt[, analysis_type := expected_analysis]
  dt[, analysis_type := as.character(analysis_type)]
  dt[, analysis := analysis_type]
  dt[, analysis_type := NULL]
  
  # source_tag fallback from filename
  if (!("source_tag" %chin% names(dt))) {
    b <- basename(path)
    dt[, source_tag := fifelse(grepl("_lit_", b, ignore.case = TRUE), "lit",
                               fifelse(grepl("_full_", b, ignore.case = TRUE), "full", "full"))]
  } else {
    dt[, source_tag := tolower(as.character(source_tag))]
    dt[is.na(source_tag) | source_tag == "", source_tag := "full"]
    dt[source_tag %chin% c("literature"), source_tag := "lit"]
    dt[source_tag %chin% c("main", "all"), source_tag := "full"]
  }
  
  # cutoff fallback (from filename)
  if (!("cutoff" %chin% names(dt))) {
    b <- basename(path)
    dt[, cutoff := fifelse(grepl("_weekly_", b, ignore.case = TRUE), "weekly",
                           fifelse(grepl("_monthly_", b, ignore.case = TRUE), "monthly",
                                   fifelse(grepl("_baseline_", b, ignore.case = TRUE), "baseline", NA_character_)))]
  } else {
    dt[, cutoff := as.character(cutoff)]
  }
  
  if (!("score_type" %chin% names(dt))) dt[, score_type := NA_character_]
  dt[, score_type := as.character(score_type)]
  dt[source_tag == "lit" & (is.na(score_type) | score_type == ""), score_type := "lit"]
  
  # -------------------
  # delta
  # -------------------
  if ("delta" %chin% names(dt)) {
    dt[, delta := as.numeric(delta)]
  } else if ("delta_level" %chin% names(dt)) {
    dt[, delta := as.numeric(delta_level)]
  } else if ("delta_decline" %chin% names(dt)) {
    dt[, delta := as.numeric(delta_decline)]
  } else {
    dt[, delta := NA_real_]
  }
  
  # -------------------
  # se scaffolding
  # -------------------
  if (!("se" %chin% names(dt))) dt[, se := NA_real_]
  if (!("se_theoretical" %chin% names(dt))) dt[, se_theoretical := NA_real_]
  if (!("se_beta" %chin% names(dt))) {
    if (expected_analysis == "level") {
      dt[, se_beta := fifelse("se_score_main" %chin% names(dt), as.numeric(se_score_main), NA_real_)]
    } else {
      dt[, se_beta := fifelse("se_time_score" %chin% names(dt), as.numeric(se_time_score), NA_real_)]
    }
  }
  
  dt[, se := as.numeric(se)]
  dt[, se_theoretical := as.numeric(se_theoretical)]
  dt[, se_beta := as.numeric(se_beta)]
  
  if ("contrast_scalar" %chin% names(dt)) dt[, contrast_scalar := as.numeric(contrast_scalar)]
  
  # Fill SE:
  # 1) use se_theoretical if finite
  dt[!is.finite(se) & is.finite(se_theoretical), se := se_theoretical]
  
  # 2) fallback: |contrast| * se_beta
  dt[
    !is.finite(se) &
      ("contrast_scalar" %chin% names(dt)) & is.finite(contrast_scalar) &
      is.finite(se_beta),
    se := abs(contrast_scalar) * se_beta
  ]
  
  # -------------------
  # Keep only agreed schema
  # -------------------
  keep <- intersect(c(
    "analysis",
    "task_id",
    "score_name",
    "cutoff",
    "source_tag",
    "score_type",
    "model_type",
    "cf_scenario",
    "delta",
    "se",
    "contrast_scalar",
    "n_ids_sample",
    "score_obs",
    "score_cf_min",
    "score_cf_max",
    "se_beta",
    "se_theoretical"
  ), names(dt))
  
  dt <- dt[, ..keep]
  
  # -------------------
  # Guards
  # -------------------
  dt[, `:=`(
    analysis    = as.character(analysis),
    source_tag  = tolower(as.character(source_tag)),
    model_type  = tolower(as.character(model_type)),
    cf_scenario = tolower(as.character(cf_scenario))
  )]
  
  ok <- is.finite(dt$delta) & is.finite(dt$se) &
    dt$source_tag %chin% c("full", "lit") &
    dt$model_type %chin% c("basic", "expanded") &
    dt$cf_scenario %chin% c("min_obs", "min_max") &
    (dt$score_type %chin% c("continuous","tertile","quartile","quintile","median","lit"))
  
  dt <- dt[ok]
  
  if (!nrow(dt)) return(NULL)
  dt
}

# -----------------------
# Parallel bind (simple)
# -----------------------
bind_all <- function(files, expected_analysis) {
  if (!length(files)) return(data.table())
  
  if (NWORKERS <= 1L || length(files) < 10L) {
    parts <- lapply(files, standardize_one, expected_analysis = expected_analysis)
  } else {
    cl <- parallel::makeCluster(NWORKERS, type = "PSOCK")
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    
    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages({
        library(data.table)
        library(fs)
      })
      data.table::setDTthreads(1)
    })
    
    parallel::clusterExport(
      cl,
      varlist = c("standardize_one", "expected_analysis"),
      envir = environment()
    )
    parallel::clusterExport(
      cl,
      varlist = c("read_rds_safe"),
      envir = parent.env(environment()) # io_helpers env
    )
    
    parts <- parallel::parLapply(cl, files, function(p) standardize_one(p, expected_analysis = expected_analysis))
  }
  
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(data.table())
  
  dt <- rbindlist(parts, use.names = TRUE, fill = TRUE)
  
  # Conservative de-dup: same spec key → keep first
  key_cols <- intersect(c("analysis","cf_scenario","model_type","score_type","source_tag","score_name"), names(dt))
  if (length(key_cols)) {
    setkeyv(dt, key_cols)
    dt <- unique(dt, by = key_cols)
  }
  
  dt[]
}

# -----------------------
# Summaries
# -----------------------
range_summary <- function(dt, label) {
  if (!nrow(dt)) {
    return(data.table(
      dataset = label,
      model_type = c("basic","expanded","basic","expanded"),
      cf_scenario = c("min_obs","min_obs","min_max","min_max"),
      delta_min = NA_real_, delta_max = NA_real_,
      se_min = NA_real_, se_max = NA_real_
    ))
  }
  
  dt[
    ,
    .(
      delta_min = suppressWarnings(min(delta, na.rm = TRUE)),
      delta_max = suppressWarnings(max(delta, na.rm = TRUE)),
      se_min    = suppressWarnings(min(se,    na.rm = TRUE)),
      se_max    = suppressWarnings(max(se,    na.rm = TRUE))
    ),
    by = .(model_type, cf_scenario)
  ][
    ,
    dataset := label
  ][
    ,
    .(dataset, model_type, cf_scenario, delta_min, delta_max, se_min, se_max)
  ]
}

# -----------------------
# Run
# -----------------------
log_info("Processing Level results...")
dt_level <- bind_all(files_level, expected_analysis = "level")
log_info("Level rows kept: ", nrow(dt_level))

log_info("Processing Decline results...")
dt_decline <- bind_all(files_decline, expected_analysis = "decline")
log_info("Decline rows kept: ", nrow(dt_decline))

# Save outputs (atomic + validated)
write_rds_safe(dt_level,   OUT_DIR_LEVEL,   compress = "xz", validate = TRUE, verbose = TRUE)
write_rds_safe(dt_decline, OUT_DIR_DECLINE, compress = "xz", validate = TRUE, verbose = TRUE)

log_info("Saved preprocessed_level:   ", OUT_DIR_LEVEL)
log_info("Saved preprocessed_decline: ", OUT_DIR_DECLINE)

# Range CSV (handy for quick QC / logs; downstream can ignore if not needed)
rng_all <- rbindlist(list(
  range_summary(dt_level,   "Level"),
  range_summary(dt_decline, "Decline")
), use.names = TRUE, fill = TRUE)

fs::dir_create(fs::path_dir(RANGES_CSV), recurse = TRUE)
data.table::fwrite(rng_all, RANGES_CSV)

log_info("Wrote effect range summary: ", RANGES_CSV)
log_info("Stage 04A complete.")