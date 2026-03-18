# ====================================================================================
# utils/io_helpers.R
# Standardized I/O helper functions for the multiverse analysis pipeline
# Source this file in R scripts: source(file.path(code_root, "utils", "io_helpers.R"))
# ====================================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(fs)
})

# ======================
# CONFIGURATION LOADING
# ======================

#' Load paths configuration from YAML
#'
#' @param paths_yml Path to paths.yml file. If NULL, uses PATHS_YML env var.
#' @param out_root Output root directory. If NULL, uses MULTIVERSE_OUT_ROOT env var.
#' @return List with paths configuration
#' @export
load_paths <- function(paths_yml = NULL, out_root = NULL) {
  # Get paths_yml location
  if (is.null(paths_yml)) {
    paths_yml <- Sys.getenv("PATHS_YML", unset = "")
    if (!nzchar(paths_yml)) {
      code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
      if (nzchar(code_root)) {
        paths_yml <- fs::path(code_root, "..", "config", "paths.yml")
      }
    }
  }
  
  if (!nzchar(paths_yml) || !fs::file_exists(paths_yml)) {
    stop("[FATAL] paths.yml not found. Set PATHS_YML env var or pass paths_yml argument.\n",
         "  Looked for: ", paths_yml)
  }
  
  # Load YAML
  paths <- yaml::read_yaml(paths_yml)
  
  # Get output root
  if (is.null(out_root)) {
    out_root <- Sys.getenv("MULTIVERSE_OUT_ROOT", unset = "")
  }
  if (!nzchar(out_root)) {
    out_root <- paths$out_root
  }
  
  # Store metadata
  paths$meta <- list(
    paths_yml = fs::path_abs(paths_yml),
    out_root = fs::path_abs(out_root),
    loaded_at = Sys.time()
  )
  
  return(paths)
}

#' Load analysis parameters from YAML
#'
#' @param params_yml Path to analysis_params.yml. If NULL, uses PARAMS_YML env var.
#' @return List with analysis parameters
#' @export
load_params <- function(params_yml = NULL) {
  # Get params_yml location
  if (is.null(params_yml)) {
    params_yml <- Sys.getenv("PARAMS_YML", unset = "")
    if (!nzchar(params_yml)) {
      code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
      if (nzchar(code_root)) {
        params_yml <- fs::path(code_root, "..", "config", "analysis_params.yml")
      }
    }
  }
  
  if (!nzchar(params_yml) || !fs::file_exists(params_yml)) {
    warning("[WARNING] analysis_params.yml not found: ", params_yml)
    return(list())
  }
  
  params <- yaml::read_yaml(params_yml)
  return(params)
}

#' Get path from configuration
#'
#' Constructs full path from stage and key, handling relative paths correctly
#'
#' @param stage Stage name (e.g., "stage_01", "stage_02")
#' @param key Path key within stage (e.g., "analytic_dataset", "scores_full_dir")
#' @param paths Paths list (from load_paths()). If NULL, loads automatically.
#' @param create_dir Create directory if it doesn't exist?
#' @return Full absolute path
#' @export
#'
#' @examples
#' get_path("stage_01", "analytic_dataset")
#' # "/restricted/projectnb/gly-ukb/multiverse/output/01_data_prep/hrs_analytic.rds"
get_path <- function(stage, key, paths = NULL, create_dir = FALSE) {
  if (is.null(paths)) {
    paths <- load_paths()
  }
  
  # Get relative path from config
  rel_path <- paths$outputs[[stage]][[key]]
  
  if (is.null(rel_path)) {
    stop("[FATAL] Path not found in config: outputs$", stage, "$", key)
  }
  
  # Construct full path
  full_path <- fs::path(paths$meta$out_root, rel_path)
  
  # Create directory if requested
  if (create_dir) {
    dir_path <- fs::path_dir(full_path)
    fs::dir_create(dir_path, recurse = TRUE)
  }
  
  return(fs::path_abs(full_path))
}

#' Get input path from configuration
#'
#' @param key Input key (e.g., "rand_hrs", "fat_2008")
#' @param paths Paths list. If NULL, loads automatically.
#' @return Full absolute path to input file
#' @export
get_input_path <- function(key, paths = NULL) {
  if (is.null(paths)) {
    paths <- load_paths()
  }
  
  input_path <- paths$inputs[[key]]
  
  if (is.null(input_path)) {
    stop("[FATAL] Input path not found in config: inputs$", key)
  }
  
  if (!fs::file_exists(input_path)) {
    warning("[WARNING] Input file does not exist: ", input_path)
  }
  
  return(fs::path_abs(input_path))
}

# =========
# FILE I/O
# =========

#' Read RDS file with error handling
#'
#' @param path Path to RDS file
#' @param verbose Print message when reading?
#' @return R object from RDS file, or NULL if read fails
#' @export
read_rds_safe <- function(path, verbose = TRUE) {
  if (!fs::file_exists(path)) {
    warning("[WARNING] File does not exist: ", path)
    return(NULL)
  }
  
  if (verbose) {
    cat("[I/O] Reading:", path, "\n")
  }
  
  obj <- tryCatch(
    readRDS(path),
    error = function(e) {
      warning("[ERROR] Failed to read RDS: ", path, "\n  Error: ", e$message)
      return(NULL)
    }
  )
  
  return(obj)
}

#' Write RDS file atomically with validation
#'
#' Writes to .tmp file first, then renames to avoid corrupted partial writes.
#' Validates the file is readable after writing.
#'
#' @param obj R object to save
#' @param path Destination path
#' @param compress Compression method ("xz", "gzip", "bzip2", or FALSE)
#' @param validate Validate file is readable after writing?
#' @param verbose Print messages?
#' @export
write_rds_safe <- function(obj, path, compress = "xz", validate = TRUE, verbose = TRUE) {
  # Create directory if needed
  dir_path <- fs::path_dir(path)
  fs::dir_create(dir_path, recurse = TRUE)
  
  # Temporary path
  tmp_path <- paste0(path, ".tmp")
  
  if (verbose) {
    cat("[I/O] Writing:", path, "\n")
  }
  
  # Write to temporary file
  tryCatch(
    saveRDS(obj, tmp_path, compress = compress),
    error = function(e) {
      stop("[FATAL] Failed to write RDS: ", tmp_path, "\n  Error: ", e$message)
    }
  )
  
  # Rename (atomic on most filesystems)
  rename_success <- file.rename(tmp_path, path)
  if (!rename_success) {
    # Fallback: copy then delete
    file.copy(tmp_path, path, overwrite = TRUE)
    file.remove(tmp_path)
  }
  
  # Validate
  if (validate) {
    test_read <- tryCatch(
      readRDS(path),
      error = function(e) NULL
    )
    
    if (is.null(test_read)) {
      stop("[FATAL] Validation failed: wrote unreadable RDS to ", path)
    }
  }
  
  if (verbose) {
    cat("[I/O] Saved successfully:", path, "\n")
  }
  
  invisible(path)
}

#' Check if RDS file exists and is valid
#'
#' @param path Path to check
#' @return TRUE if file exists and is readable, FALSE otherwise
#' @export
is_valid_rds <- function(path) {
  if (!fs::file_exists(path)) {
    return(FALSE)
  }
  
  test_read <- tryCatch(
    readRDS(path),
    error = function(e) NULL
  )
  
  return(!is.null(test_read))
}

#' Read SAS file with error handling
#'
#' @param path Path to SAS file (.sas7bdat)
#' @param verbose Print message when reading?
#' @return Data frame, or NULL if read fails
#' @export
read_sas_safe <- function(path, verbose = TRUE) {
  if (!requireNamespace("haven", quietly = TRUE)) {
    stop("Package 'haven' required to read SAS files")
  }
  
  if (!fs::file_exists(path)) {
    warning("[WARNING] File does not exist: ", path)
    return(NULL)
  }
  
  if (verbose) {
    cat("[I/O] Reading SAS file:", path, "\n")
  }
  
  df <- tryCatch(
    haven::read_sas(path),
    error = function(e) {
      warning("[ERROR] Failed to read SAS: ", path, "\n  Error: ", e$message)
      return(NULL)
    }
  )
  
  return(df)
}

# =====================
# DIRECTORY MANAGEMENT
# =====================

#' Create output directories for a stage
#'
#' @param stage Stage name (e.g., "stage_01")
#' @param paths Paths list. If NULL, loads automatically.
#' @param verbose Print created directories?
#' @export
create_stage_dirs <- function(stage, paths = NULL, verbose = TRUE) {
  if (is.null(paths)) {
    paths <- load_paths()
  }
  
  # Get all paths for this stage
  stage_paths <- paths$outputs[[stage]]
  
  if (is.null(stage_paths)) {
    stop("[FATAL] Stage not found in config: ", stage)
  }
  
  # Create directories for all paths that are directories (end with /)
  # or create parent directory for files
  for (key in names(stage_paths)) {
    rel_path <- stage_paths[[key]]
    full_path <- fs::path(paths$meta$out_root, rel_path)
    
    # If path ends with / or is named *_dir, treat as directory
    if (grepl("_dir$", key) || grepl("/$", rel_path)) {
      fs::dir_create(full_path, recurse = TRUE)
      if (verbose) {
        cat("[DIR] Created:", full_path, "\n")
      }
    } else {
      # Otherwise create parent directory
      dir_path <- fs::path_dir(full_path)
      fs::dir_create(dir_path, recurse = TRUE)
    }
  }
  
  invisible(NULL)
}

#' List files matching pattern in directory
#'
#' @param dir_path Directory to search
#' @param pattern Regex pattern to match
#' @param full_names Return full paths?
#' @param ignore_case Ignore case in pattern matching?
#' @return Character vector of matching files
#' @export
list_files_pattern <- function(dir_path, pattern, full_names = TRUE, ignore_case = TRUE) {
  if (!fs::dir_exists(dir_path)) {
    warning("[WARNING] Directory does not exist: ", dir_path)
    return(character(0))
  }
  
  files <- list.files(
    dir_path,
    pattern = pattern,
    full.names = full_names,
    ignore.case = ignore_case
  )
  
  return(files)
}

# ================
# TASK MANAGEMENT
# ================

#' Get task ID from command line or environment
#'
#' Checks in order: command line arg, SGE_TASK_ID, SLURM_ARRAY_TASK_ID
#'
#' @return Integer task ID, or stops with error if none found
#' @export
get_task_id <- function() {
  # Try command line argument first
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1) {
    task_id <- suppressWarnings(as.integer(args[1]))
    if (!is.na(task_id) && task_id >= 1) {
      return(task_id)
    }
  }
  
  # Try SGE_TASK_ID
  sge_id <- Sys.getenv("SGE_TASK_ID", unset = NA)
  if (!is.na(sge_id) && nzchar(sge_id) && sge_id != "undefined") {
    task_id <- suppressWarnings(as.integer(sge_id))
    if (!is.na(task_id) && task_id >= 1) {
      return(task_id)
    }
  }
  
  # Try SLURM_ARRAY_TASK_ID
  slurm_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA)
  if (!is.na(slurm_id) && nzchar(slurm_id)) {
    task_id <- suppressWarnings(as.integer(slurm_id))
    if (!is.na(task_id) && task_id >= 1) {
      return(task_id)
    }
  }
  
  stop("[FATAL] Cannot determine task ID. Pass as command line arg or set SGE_TASK_ID/SLURM_ARRAY_TASK_ID")
}

#' Get number of workers for parallel processing
#'
#' Checks in order: NWORKERS env var, NSLOTS (SGE), SLURM_CPUS_PER_TASK, detectCores()
#'
#' @param default Default number of workers if none detected
#' @return Integer number of workers
#' @export
get_n_workers <- function(default = 1) {
  # Try explicit NWORKERS
  nw <- suppressWarnings(as.integer(Sys.getenv("NWORKERS", "")))
  if (!is.na(nw) && nw >= 1) {
    return(nw)
  }
  
  # Try NSLOTS (SGE)
  nw <- suppressWarnings(as.integer(Sys.getenv("NSLOTS", "")))
  if (!is.na(nw) && nw >= 1) {
    return(nw)
  }
  
  # Try SLURM_CPUS_PER_TASK
  nw <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "")))
  if (!is.na(nw) && nw >= 1) {
    return(nw)
  }
  
  # Fallback to detectCores (with safety limit)
  if (requireNamespace("parallel", quietly = TRUE)) {
    nw <- parallel::detectCores()
    if (!is.na(nw) && nw >= 1) {
      return(min(nw, 16))  # Cap at 16 to be safe
    }
  }
  
  return(default)
}

# ========
# LOGGING
# ========

#' Print timestamped log message
#'
#' @param level Log level ("INFO", "WARNING", "ERROR", "DEBUG")
#' @param ... Message components (will be pasted together)
#' @export
log_msg <- function(level = "INFO", ...) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  message <- paste0(..., collapse = "")
  cat(sprintf("[%s] %s - %s\n", level, timestamp, message))
}

#' Shortcut for info-level log
#' @export
log_info <- function(...) log_msg("INFO", ...)

#' Shortcut for warning-level log
#' @export
log_warn <- function(...) log_msg("WARNING", ...)

#' Shortcut for error-level log
#' @export
log_error <- function(...) log_msg("ERROR", ...)

#' Shortcut for debug-level log
#' @export
log_debug <- function(...) log_msg("DEBUG", ...)

# ==================
# ENVIRONMENT SETUP
# ==================

#' Set up thread safety environment variables
#'
#' Prevents CPU oversubscription by forcing single-threaded BLAS/LAPACK
#'
#' @export
setup_thread_safety <- function() {
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    BLAS_NUM_THREADS = "1",
    LAPACK_NUM_THREADS = "1"
  )
  invisible(NULL)
}

#' Print environment summary
#'
#' @export
print_env_info <- function() {
  cat("============================================================================\n")
  cat("R ENVIRONMENT INFO\n")
  cat("============================================================================\n")
  cat("R version:   ", R.version.string, "\n", sep = "")
  cat("Platform:    ", R.version$platform, "\n", sep = "")
  cat("Hostname:    ", Sys.info()["nodename"], "\n", sep = "")
  cat("User:        ", Sys.info()["user"], "\n", sep = "")
  cat("----------------------------------------------------------------------------\n")
  cat("MULTIVERSE_CODE_ROOT: ", Sys.getenv("MULTIVERSE_CODE_ROOT", "[not set]"), "\n", sep = "")
  cat("MULTIVERSE_OUT_ROOT:  ", Sys.getenv("MULTIVERSE_OUT_ROOT", "[not set]"), "\n", sep = "")
  cat("NWORKERS:             ", get_n_workers(), "\n", sep = "")
  cat("============================================================================\n")
}

# =======================
# INITIALIZATION MESSAGE
# =======================

# Automatic setup on source
setup_thread_safety()

# Print message if interactive
if (interactive()) {
  cat("[io_helpers.R] Loaded successfully\n")
  cat("[io_helpers.R] Thread safety: ENABLED\n")
}