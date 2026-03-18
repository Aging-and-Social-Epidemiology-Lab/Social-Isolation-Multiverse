#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
## 
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 02A-generate_combinations.R
## DATE    : 09-FEB-2026
## AUTHORS : Ruijia Chen, Dylan Tran
##
## ROLE
##   • Generate RDS files containing STRING-ONLY score *definitions* (no scoring)
##     for:
##       (A) FULL multiverse combinations (monthly cutoff; weekly cutoff)
##       (B) A unified set of literature-based combinations (for bookkeeping/index)
##
##   • This script does NOT compute any score values. It only enumerates
##     non-empty subsets (combinations) of item-name strings that downstream
##     scripts will interpret.
##
## PIPELINE POSITION
##   • Stage 02: Score Generation
##   • Downstream consumers:
##       - 02B-prepare_scoring_data.R
##       - 02C-compute_multiverse_scores.R
##       - 02D-compute_literature_scores.R
##
## CONFIG / I-O CONTRACT (NEW)
##   • Uses centralized config:
##       - config/paths.yml        (inputs + stage outputs)
##       - config/analysis_params.yml (optional)
##   • Requires env vars (recommended via config/scc_env.sh or ~/.Renviron):
##       - MULTIVERSE_CODE_ROOT
##       - MULTIVERSE_OUT_ROOT  (optional if paths.yml out_root is correct)
##       - PATHS_YML            (optional; defaults to ../config/paths.yml from code_root)
##
## OUTPUTS (paths.yml)
##   • stage_02:
##       - combinations_monthly   -> outputs/stage_02$combinations_monthly
##       - combinations_weekly    -> outputs/stage_02$combinations_weekly
##       - combinations_literature-> outputs/stage_02$combinations_literature
##
##################################################################################

options(scipen = 999)
options(digits = 4)

# Load required libraries
library(dplyr)
library(tidyr)
library(purrr)

# Log helper function
log_message <- function(level, message) {
  cat(sprintf("[%s] %s - %s\n", level, Sys.time(), message))
}


##############
## 0) PATHS ##
##############
# Get code root from environment
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set. Source config/scc_env.sh or set in ~/.Renviron")
}

# Load I/O helpers
source(file.path(code_root, "utils", "io_helpers.R"))

# Load configuration (paths.yml + optional params)
PATHS  <- load_paths()
PARAMS <- load_params()  # Optional for this script

# Print environment info (helpers)
log_info("========================================")
log_info("Starting: 02A-generate_combinations.R")
log_info("========================================")
log_info("Hostname: ", Sys.info()["nodename"])
log_info("Code root: ", code_root)
log_info("Output root: ", PATHS$meta$out_root)

# Resolve output paths from config
combo_dir <- get_path("stage_02", "combinations_dir", paths = PATHS)
fs::dir_create(combo_dir, recurse = TRUE)

monthly_combos_path_full <- get_path("stage_02", "combinations_monthly",    paths = PATHS)
weekly_combos_path_full  <- get_path("stage_02", "combinations_weekly",     paths = PATHS)
lit_based_combos_path    <- get_path("stage_02", "combinations_literature", paths = PATHS)


################################
## FULL MULTIVERSE item lists ##
################################
# Monthly Cutoff (FULL)
social_isolation_items_m_full <- PARAMS$social_isolation$items_monthly

# Weekly Cutoff (FULL)
social_isolation_items_w_full <- PARAMS$social_isolation$items_weekly


################################################################################
# LITERATURE-BASED DEFINITIONS          
# ------------------------------------------------------------------------------
# Notes:
# - CROWE & LYU use a 2-item activity composite :  activity_m2
# - PENG–ROTH uses a 5-item activity composite  :  activity_m5
# - QUACH uses weekly religion + volunteering (QUACH_VOLUNTEER) and *_near items
#
# - KOTWAL is DOMAIN-based (HCC/SNI/CES). We list the baseline subscale columns
#   we will create in 02D so they appear in the unified index; the final Kotwal
#   score is computed in 02D from these domains
################################################################################
social_isolation_items_lit_based <- list(
  Crowe = c(
    "unmarried", "live_alone",
    "any_child_binary_m", "any_family_binary_m", "any_friend_binary_m",
    "activity_m2"
  ),
  Lyu = c(
    "sii_unmarried_or_alone",
    "any_child_binary_m", "any_family_binary_m", "any_friend_binary_m",
    "activity_m2"
  ),
  PengRoth = c(
    "live_w_partner",
    "any_child_binary_m", "any_family_binary_m", "any_friend_binary_m",
    "activity_m5"
  ),
  Quach = c(
    "chi_near", "fri_near", "rel_near",
    "religious_binary_w",
    "QUACH_VOLUNTEER"
  ),
  Kotwal = c(  # domain subscales created in 01B; combined into the Kotwal score in 01C
    "kotwal_hcc", "kotwal_sni", "kotwal_ces"
  )
)


###########################
## Generate combinations ##
###########################
log_info("INFO", "Generating FULL MULTIVERSE combinations...")

# Monthly
combinations_m_full <- unlist(
  lapply(seq_along(social_isolation_items_m_full),
         function(k) combn(social_isolation_items_m_full, k, simplify = FALSE)),
  recursive = FALSE
)

# Weekly
combinations_w_full <- unlist(
  lapply(seq_along(social_isolation_items_w_full),
         function(k) combn(social_isolation_items_w_full, k, simplify = FALSE)),
  recursive = FALSE
)
log_info("INFO", "FULL combinations complete.")

# One unified list for literature-based combinations (across all studies)
# This is for bookkeeping / index only; actual LIT scoring is custom in 02D
log_info("INFO", "Generating unified LITERATURE-BASED combinations...")

# helper to produce all non-empty subsets of a character vector
all_subsets <- function(vec) {
  unlist(lapply(seq_along(vec), function(k) combn(vec, k, simplify = FALSE)), recursive = FALSE)
}

# build per-study, then flatten to one list and dedupe
combinations_lit_based <- social_isolation_items_lit_based %>%
  map(all_subsets) %>%
  unlist(recursive = FALSE) %>%
  # de-duplicate identical combos across studies
  { unique(lapply(., function(x) sort(unname(x)))) } %>%
  # turn back into plain character vectors
  lapply(unname)
log_info("INFO", sprintf("Literature-based combinations: %d total", length(combinations_lit_based)))


##################
## Save outputs ##
##################
# Save FULL
log_msg("INFO", "Saving FULL combinations to RDS...")
write_rds_safe(combinations_m_full, monthly_combos_path_full, compress = "xz", validate = TRUE, verbose = TRUE)
write_rds_safe(combinations_w_full, weekly_combos_path_full,  compress = "xz", validate = TRUE, verbose = TRUE)
log_msg("INFO", sprintf("Monthly FULL → %s", monthly_combos_path_full))
log_msg("INFO", sprintf("Weekly  FULL → %s", weekly_combos_path_full))

# Save unified LIT-BASED list
log_msg("INFO", "Saving unified LITERATURE-BASED combinations to RDS...")
write_rds_safe(combinations_lit_based, lit_based_combos_path, compress = "xz", validate = TRUE, verbose = TRUE)
log_msg("INFO", sprintf("LIT-BASED     → %s", lit_based_combos_path))

log_msg("INFO", "Script completed successfully!")