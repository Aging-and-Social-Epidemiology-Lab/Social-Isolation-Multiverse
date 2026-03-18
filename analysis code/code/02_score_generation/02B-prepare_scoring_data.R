##################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
## 
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 02B-prepare_scoring_data.R
## DATE    : 09-FEB-2026
## AUTHORS : Dylan Tran
##
## ROLE
##   • Prepare analysis-ready scoring inputs from the Stage 01 analytic dataset by:
##       1) Standardizing cognition (cog_z) using the first cognition year mean/SD
##       2) Recoding social isolation indicators for FULL multiverse scoring
##          (monthly and weekly cutoffs)
##       3) Creating literature-specific composites used by 02D
##       4) Computing Kotwal domain subscales (HCC, SNI, CES) with proration
##       5) Saving baseline, longitudinal, and lagged datasets for downstream use
##
## PIPELINE POSITION
##   • Stage 02: Score Generation
##   • Inputs:
##       - Stage 01 analytic dataset (censored person–year panel)
##   • Downstream consumers:
##       - 02C-compute_multiverse_scores.R
##       - 02D-compute_literature_scores.R
##       - 03_main_analysis/ scripts (via cleaned long + lagged datasets)
##
## CONFIG / I-O CONTRACT (NEW)
##   • Uses centralized config:
##       - config/paths.yml
##       - config/analysis_params.yml (optional)
##   • Requires env vars (recommended via config/scc_env.sh or ~/.Renviron):
##       - MULTIVERSE_CODE_ROOT
##       - PATHS_YML (optional; defaults to ../config/paths.yml from code_root)
##
## OUTPUTS (paths.yml)
##   • stage_01:
##       - analytic_dataset -> outputs/stage_01$analytic_dataset
##       - hrs_clean        -> outputs/stage_01$hrs_clean
##       - hrs_clean_lag    -> outputs/stage_01$hrs_clean_lag
##   • stage_02 (optional / recommended to add):
##       - hrs_baseline_score_gen -> outputs/stage_02$hrs_baseline_score_gen
##         (if missing, this script falls back to:
##           out_root/02_score_generation/hrs_baseline_score_gen.rds)
##
## KEY PATCHES (18-JAN-2026 V2):
##   - Fixed contact frequency variables: BLANK/NA now treated as "no contact" (code 6)
##   - Implemented proration for any_child/family/friend composites (≥2 of 3 modes)
##   - CRITICAL FIX: Changed activity composite logic from OR (pmax) to AND (rowSums)
##     * activity_m2/w2: Now requires BOTH sports/social AND non-religious lacking
##     * activity_m5/w5: Now requires ALL 5 activities lacking for isolation
##       ** This aligns with literature definitions and reduces inflated isolation rates
## 
## ISOLATION CODING CONVENTION:
##   All variables coded as: 1 = ISOLATED (lack of contact/engagement)
##                           0 = NOT ISOLATED (has contact/engagement)
##################################################################################

# ---- Setup --------------------
options(scipen = 999, digits = 4)
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(furrr)
  library(yaml)
  library(fs)
})

# -----------------------------
# Centralized config + helpers
# -----------------------------
# Expect these to be set via ~/.Renviron (or equivalent) BEFORE RStudio starts
readRenviron(".Renviron")  # Make sure this dotfile is saved in whatever your working directory is

# Get code root from environment
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set. Source config/scc_env.sh or set in ~/.Renviron")
}

# Load I/O helpers (logging + safe read/write + config readers)
source(file.path(code_root, "utils", "io_helpers.R"))

# Load configuration (paths.yml)
PATHS  <- load_paths()
PARAMS <- load_params()  # Optional for this script

log_info("========================================")
log_info("Starting: 02B-prepare_scoring_data.R")
log_info("========================================")
log_info("Hostname: ", Sys.info()["nodename"])
log_info("Code root: ", code_root)
log_info("Output root: ", PATHS$meta$out_root)

# ------------------------------
# Paths from paths.yml (aligned)
# ------------------------------
# INPUT: Stage 01 cleaned dataset (person–year panel, censored)
INPUT_FILE <- get_path("stage_01", "hrs_cleaned", PATHS)

# OUTPUTS (always resolved under out_root)
OUTPUT_LONG <- get_path("stage_02", "hrs_analytic",        PATHS, create_dir = TRUE)
OUTPUT_LAG  <- get_path("stage_02", "hrs_analytic_lagged", PATHS, create_dir = TRUE)
OUTPUT_BASE <- get_path("stage_02", "hrs_score_gen",       PATHS, create_dir = TRUE)

# Ensure output dirs exist
dir_create(path_dir(OUTPUT_BASE))
dir_create(path_dir(OUTPUT_LONG))
dir_create(path_dir(OUTPUT_LAG))


###########################################################
## SECTION 1: LOAD DATA AND STANDARDIZE COGNITIVE SCORES ##
###########################################################
log_info("Loading dataset...")
hrs <- readRDS(INPUT_FILE)

log_info("Standardizing cognitive function scores to baseline mean/SD...")
baseline_stats <- hrs %>%
  filter(year == first_year_cog) %>%
  summarise(
    mean_baseline = mean(cogtot27_imp, na.rm = TRUE),
    sd_baseline   = sd(cogtot27_imp, na.rm = TRUE)
  )

hrs <- hrs %>%
  mutate(cog_z = (cogtot27_imp - baseline_stats$mean_baseline) / baseline_stats$sd_baseline)

log_info(paste0("  Mean = ", round(baseline_stats$mean_baseline, 2),
                ", SD = ", round(baseline_stats$sd_baseline, 2)))


#################################################################
## SECTION 2: VALIDATE REQUIRED COLUMNS FROM UPSTREAM CLEANING ##
#################################################################
log_info("Validating required columns from 01-build_analytic_dataset.R...")

required_cols <- c(
  # Contact frequency (LBQ)
  "chi_meet", "chi_phone", "chi_email",
  "fam_meet", "fam_phone", "fam_email",
  "fri_meet", "fri_phone", "fri_email",
  "has_children", "has_family", "has_friends",
  
  # Activities (LBQ + CORE)
  "charity", "edu_act", "sport_social", "non_religious", "religious",
  
  # Proximity and living arrangement
  "chi_near", "fri_near", "rel_near", "unmarried", "live_alone", "live_w_partner",
  
  # Neighbors and volunteering
  "cntct_neighb", "QUACH_VOLUNTEER",
  
  # Kotwal-specific
  "marital", "hhres", "KOTWAL_VOLUNTEERING", "unmarried_kotwal"
)

missing_cols <- setdiff(required_cols, names(hrs))
if (length(missing_cols)) {
  stop("[FATAL] Missing required columns: ", paste(missing_cols, collapse = ", "))
}
log_info("  All required columns present.")


##########################################################
## SECTION 3: PRESERVE RAW VARIABLES FOR KOTWAL DOMAINS ##
##########################################################
# Kotwal domains require specific raw values before directional recoding.
# We preserve these as *_raw variables before any transformations.
log_info("Preserving raw variables for Kotwal domain computation...")

#####RC added this to address Mary's Comments 
hrs <- hrs %>%
  mutate(
    chi_near = if_else(chi_near %in% c(8, 9), NA_real_, chi_near),
    fri_near = if_else(fri_near %in% c(8, 9), NA_real_, fri_near),
    rel_near = if_else(rel_near %in% c(8, 9), NA_real_, rel_near)
  )


hrs <- hrs %>%
  mutate(
    # Preserve raw proximity/living/activity variables
    chi_near_raw            = chi_near,
    fri_near_raw            = fri_near,
    rel_near_raw            = rel_near,
    marital_raw             = marital,
    hhres_raw               = hhres,
    religious_raw           = religious,
    non_religious_raw       = non_religious,
    KOTWAL_VOLUNTEERING_RAW = KOTWAL_VOLUNTEERING
  )


###################################################################################
## SECTION 4: NORMALIZE BLANK/NA VALUES TO "NO CONTACT/PROXIMITY/NO ACTIVITY"
## ---------------------------------------------------------------------
## HRS codes "no children/family/friends" as BLANK/NA (inapplicable).
## For social isolation measurement, BLANK/NA should be treated as:
##   - Contact frequency (LBQ 1–6): code 6 ("less than once per year or never")
##   - Proximity (1–5):            code 5 ("No")
##
## NEW (09-FEB-2026 PATCH):
## For activity frequency items, BLANK/NA is also treated as "no activity"
## to align with the same measurement logic (inapplicable -> no participation):
##   - Non-religious activities (LLB001C–F 1–6): code 6 ("NOT IN THE LAST MONTH")
##   - Religious attendance (LB082 1–5):         code 5 ("NOT AT ALL")
##
## IMPORTANT:
##   - DK/RF codes are NOT the same as BLANK/INAP.
##   - For religious attendance (LB082), DK=8 and RF=9 MUST remain NA
##     (otherwise they'd be incorrectly treated as isolated via numeric thresholds)
####################################################################################
log_info("Normalizing BLANK/NA to 'no contact/no activity' (and guarding DK/RF)...")

#####RC added this to address Mary's Comments 

hrs <- hrs %>%
  mutate(
    # ----------------------------
    # CONTACT FREQUENCY (LBQ 1–6)
    # ----------------------------
    # Screener = 5 (no ties) → 6 (no contact); otherwise NA = true missing
    chi_meet_eff = case_when(
      has_children == 5 ~ 6,
      is.na(chi_meet)   ~ NA_real_,
      TRUE              ~ chi_meet
    ),
    chi_phone_eff = case_when(
      has_children == 5 ~ 6,
      is.na(chi_phone)  ~ NA_real_,
      TRUE              ~ chi_phone
    ),
    chi_email_eff = case_when(
      has_children == 5 ~ 6,
      is.na(chi_email)  ~ NA_real_,
      TRUE              ~ chi_email
    ),
    
    fam_meet_eff = case_when(
      has_family == 5   ~ 6,
      is.na(fam_meet)   ~ NA_real_,
      TRUE              ~ fam_meet
    ),
    fam_phone_eff = case_when(
      has_family == 5   ~ 6,
      is.na(fam_phone)  ~ NA_real_,
      TRUE              ~ fam_phone
    ),
    fam_email_eff = case_when(
      has_family == 5   ~ 6,
      is.na(fam_email)  ~ NA_real_,
      TRUE              ~ fam_email
    ),
    
    fri_meet_eff = case_when(
      has_friends == 5  ~ 6,
      is.na(fri_meet)   ~ NA_real_,
      TRUE              ~ fri_meet
    ),
    fri_phone_eff = case_when(
      has_friends == 5  ~ 6,
      is.na(fri_phone)  ~ NA_real_,
      TRUE              ~ fri_phone
    ),
    fri_email_eff = case_when(
      has_friends == 5  ~ 6,
      is.na(fri_email)  ~ NA_real_,
      TRUE              ~ fri_email
    ),
    
    # ----------------
    # PROXIMITY (1–5)
    # ----------------
    # Screener = 5 (no ties) → 5 ("No nearby"); otherwise NA = true missing
    chi_near_raw_eff = case_when(
      has_children == 5    ~ 5,
      is.na(chi_near_raw)  ~ NA_real_,
      TRUE                 ~ chi_near_raw
    ),
    fri_near_raw_eff = case_when(
      has_friends == 5     ~ 5,
      is.na(fri_near_raw)  ~ NA_real_,
      TRUE                 ~ fri_near_raw
    ),
    rel_near_raw_eff = case_when(
      has_family == 5      ~ 5,
      is.na(rel_near_raw)  ~ NA_real_,
      TRUE                 ~ rel_near_raw
    ),
    
    # -----------------------------------------
    # NON-RELIGIOUS ACTIVITIES (LLB001C–F 1–6)
    # -----------------------------------------
    # NO screener skip; INAP = LBQ non-receipt only.
    # Activity items have explicit "not in last month" (code 6).
    # NA = true missing → keep as NA (do NOT convert to 6).
    
    # ---------------------------------------------
    # RELIGIOUS ATTENDANCE (LB082 1–5, plus DK/RF)
    # ---------------------------------------------
    # NO screener skip; INAP = LBQ non-receipt → keep as NA.
    # DK=8 and RF=9 → NA (do NOT treat as valid responses).
    religious_eff = case_when(
      religious %in% c(8, 9)  ~ NA_real_,
      TRUE                    ~ as.numeric(religious)
    ),
    
    # -----------------------------
    # Aliases for downstream code
    # -----------------------------
    chi_near_eff = chi_near_raw_eff,
    fri_near_eff = fri_near_raw_eff,
    rel_near_eff = rel_near_raw_eff
  )

log_info("  Normalization complete: BLANK->'no'; DK/RF preserved as NA where applicable.")



###################################################################################
## SECTION 5: BINARIZE CONTACT FREQUENCY AND ACTIVITY VARIABLES
## --------------------------------------------------------------------------------
## Convert contact frequency and activity engagement to binary isolation indicators
##
## NOTE ON INTERPRETATION:
##   All binaries are coded: 1 = ISOLATED (lack of contact/engagement)
##                           0 = NOT ISOLATED
##
## CONTACT FREQUENCY (LBQ 1–6):
##   - MONTHLY: code >= 4  (every few months or less)      -> isolated
##   - WEEKLY : code >= 3  (once/twice per month or less)  -> isolated
##
## NON-RELIGIOUS ACTIVITIES (LLB001C–F 1–6):
##   - MONTHLY: code == 6  ("NOT IN THE LAST MONTH")       -> isolated
##            (implemented as >=6 for safety; valid values are 1–6)
##   - WEEKLY : code >= 4  (several times/month or less)   -> isolated
##
## RELIGIOUS ATTENDANCE (LB082 1–5):
##   - MONTHLY: code >= 4  (one or more times/year / not at all) -> isolated
##   - WEEKLY : code >= 3  (2-3/month or less)                    -> isolated
##
## IMPORTANT:
##   We use *_eff variables here so BLANK/NA is already converted to "no engagement"
##   and DK/RF (LB082 8/9) are preserved as NA.
###################################################################################
log_info("Binarizing contact frequency and activity variables...")

hrs <- hrs %>%
  mutate(
    # ---- MONTHLY CONTACT THRESHOLD (>=4 = isolated) ----
    chi_meet_binary_m  = if_else(chi_meet_eff  >= 4, 1, 0, missing = NA_real_),
    chi_phone_binary_m = if_else(chi_phone_eff >= 4, 1, 0, missing = NA_real_),
    chi_email_binary_m = if_else(chi_email_eff >= 4, 1, 0, missing = NA_real_),
    
    fam_meet_binary_m  = if_else(fam_meet_eff  >= 4, 1, 0, missing = NA_real_),
    fam_phone_binary_m = if_else(fam_phone_eff >= 4, 1, 0, missing = NA_real_),
    fam_email_binary_m = if_else(fam_email_eff >= 4, 1, 0, missing = NA_real_),
    
    fri_meet_binary_m  = if_else(fri_meet_eff  >= 4, 1, 0, missing = NA_real_),
    fri_phone_binary_m = if_else(fri_phone_eff >= 4, 1, 0, missing = NA_real_),
    fri_email_binary_m = if_else(fri_email_eff >= 4, 1, 0, missing = NA_real_),
    
    # ---- WEEKLY CONTACT THRESHOLD (>=3 = isolated) ----
    chi_meet_binary_w  = if_else(chi_meet_eff  >= 3, 1, 0, missing = NA_real_),
    chi_phone_binary_w = if_else(chi_phone_eff >= 3, 1, 0, missing = NA_real_),
    chi_email_binary_w = if_else(chi_email_eff >= 3, 1, 0, missing = NA_real_),
    
    fam_meet_binary_w  = if_else(fam_meet_eff  >= 3, 1, 0, missing = NA_real_),
    fam_phone_binary_w = if_else(fam_phone_eff >= 3, 1, 0, missing = NA_real_),
    fam_email_binary_w = if_else(fam_email_eff >= 3, 1, 0, missing = NA_real_),
    
    fri_meet_binary_w  = if_else(fri_meet_eff  >= 3, 1, 0, missing = NA_real_),
    fri_phone_binary_w = if_else(fri_phone_eff >= 3, 1, 0, missing = NA_real_),
    fri_email_binary_w = if_else(fri_email_eff >= 3, 1, 0, missing = NA_real_),
    
    # ---- RELIGIOUS ATTENDANCE (LB082) ----
    # Use religious_eff to avoid misclassifying DK/RF (8/9) as isolated.
    religious_binary_m = if_else(religious_eff >= 4, 1, 0, missing = NA_real_),
    religious_binary_w = if_else(religious_eff >= 3, 1, 0, missing = NA_real_),
    
    # ---- NON-RELIGIOUS ACTIVITIES (LLB001C–F) ----
    # Use *_eff so BLANK/INAP is treated as "not in last month" (6).
    charity_binary_m       = if_else(charity       >= 6, 1, 0, missing = NA_real_),
    edu_act_binary_m       = if_else(edu_act       >= 6, 1, 0, missing = NA_real_),
    sport_social_binary_m  = if_else(sport_social  >= 6, 1, 0, missing = NA_real_),
    non_religious_binary_m = if_else(non_religious >= 6, 1, 0, missing = NA_real_),
    
    charity_binary_w       = if_else(charity       >= 4, 1, 0, missing = NA_real_),
    edu_act_binary_w       = if_else(edu_act       >= 4, 1, 0, missing = NA_real_),
    sport_social_binary_w  = if_else(sport_social  >= 4, 1, 0, missing = NA_real_),
    non_religious_binary_w = if_else(non_religious >= 4, 1, 0, missing = NA_real_)
  )

log_info("  Binarization complete (using *_eff normalized inputs).")


###########################################################################
## SECTION 6: CREATE COMPOSITE "ANY CONTACT" VARIABLES WITH PRORATION
## ------------------------------------------------------------------------
## Combine multiple contact modes (meet/phone/email) per relationship type
## LOGIC: Isolated (1) ONLY if lacking contact through ALL available modes
## Proration rule: Require ≥2 of 3 contact modes to be non-missing
###########################################################################
log_info("Creating composite 'any contact' variables with proration...")

hrs <- hrs %>%
  mutate(
    # ---- MONTHLY COMPOSITES ----
    # Count valid contact modes per relationship type
    chi_n_valid_m = (!is.na(chi_meet_binary_m)) + (!is.na(chi_phone_binary_m)) + (!is.na(chi_email_binary_m)),
    fam_n_valid_m = (!is.na(fam_meet_binary_m)) + (!is.na(fam_phone_binary_m)) + (!is.na(fam_email_binary_m)),
    fri_n_valid_m = (!is.na(fri_meet_binary_m)) + (!is.na(fri_phone_binary_m)) + (!is.na(fri_email_binary_m)),
    
    # Count how many modes show isolation per relationship type
    chi_isolated_sum_m = rowSums(cbind(chi_meet_binary_m, chi_phone_binary_m, chi_email_binary_m), na.rm = TRUE),
    fam_isolated_sum_m = rowSums(cbind(fam_meet_binary_m, fam_phone_binary_m, fam_email_binary_m), na.rm = TRUE),
    fri_isolated_sum_m = rowSums(cbind(fri_meet_binary_m, fri_phone_binary_m, fri_email_binary_m), na.rm = TRUE),
    
    # Create composites: Isolated (1) ONLY if ALL available modes show isolation
    any_child_binary_m  = case_when(
      chi_n_valid_m < 2 ~ NA_real_,  # Need ≥2 modes for reliability
      chi_isolated_sum_m == chi_n_valid_m ~ 1,  # ALL modes isolated
      TRUE ~ 0  # At least one mode has contact
    ),
    
    any_family_binary_m = case_when(
      fam_n_valid_m < 2 ~ NA_real_,
      fam_isolated_sum_m == fam_n_valid_m ~ 1,
      TRUE ~ 0
    ),
    
    any_friend_binary_m = case_when(
      fri_n_valid_m < 2 ~ NA_real_,
      fri_isolated_sum_m == fri_n_valid_m ~ 1,
      TRUE ~ 0
    ),
    
    # ---- WEEKLY COMPOSITES ----
    chi_n_valid_w = (!is.na(chi_meet_binary_w)) + (!is.na(chi_phone_binary_w)) + (!is.na(chi_email_binary_w)),
    fam_n_valid_w = (!is.na(fam_meet_binary_w)) + (!is.na(fam_phone_binary_w)) + (!is.na(fam_email_binary_w)),
    fri_n_valid_w = (!is.na(fri_meet_binary_w)) + (!is.na(fri_phone_binary_w)) + (!is.na(fri_email_binary_w)),
    
    chi_isolated_sum_w = rowSums(cbind(chi_meet_binary_w, chi_phone_binary_w, chi_email_binary_w), na.rm = TRUE),
    fam_isolated_sum_w = rowSums(cbind(fam_meet_binary_w, fam_phone_binary_w, fam_email_binary_w), na.rm = TRUE),
    fri_isolated_sum_w = rowSums(cbind(fri_meet_binary_w, fri_phone_binary_w, fri_email_binary_w), na.rm = TRUE),
    
    any_child_binary_w  = case_when(
      chi_n_valid_w < 2 ~ NA_real_,
      chi_isolated_sum_w == chi_n_valid_w ~ 1,
      TRUE ~ 0
    ),
    
    any_family_binary_w = case_when(
      fam_n_valid_w < 2 ~ NA_real_,
      fam_isolated_sum_w == fam_n_valid_w ~ 1,
      TRUE ~ 0
    ),
    
    any_friend_binary_w = case_when(
      fri_n_valid_w < 2 ~ NA_real_,
      fri_isolated_sum_w == fri_n_valid_w ~ 1,
      TRUE ~ 0
    )
  )

log_info("  Composite variables created with 'lacks ALL modes' logic.")


##################################################################
## SECTION 7: CREATE LIVING ARRANGEMENT AND PROXIMITY VARIABLES ##
##################################################################
log_info("Creating living arrangement and proximity variables...")

hrs <- hrs %>%
  mutate(
    # Living arrangement (1 = isolated)
    unmarried      = if_else(is.na(unmarried),      NA, if_else(unmarried == 1, 1, 0)),
    live_alone     = if_else(is.na(live_alone),     NA, if_else(live_alone == 1, 1, 0)),
    live_w_partner = if_else(is.na(live_w_partner), NA, if_else(live_w_partner == 5, 1, 0)), # reverse coded
    
    # Proximity (1 = no nearby contacts = isolated)
    # Use *_eff versions that treat BLANK as "No"
    chi_near = if_else(is.na(chi_near_eff), NA, if_else(chi_near_eff == 5, 1, 0)),
    fri_near = if_else(is.na(fri_near_eff), NA, if_else(fri_near_eff == 5, 1, 0)),
    rel_near = if_else(is.na(rel_near_eff), NA, if_else(rel_near_eff == 5, 1, 0)),
    
    # Neighbors contact (1 = low/no contact = isolated)
    cntct_neighb_binary_m = if_else(cntct_neighb > 4, 1, 0, missing = NA_real_),
    cntct_neighb_binary_w = if_else(cntct_neighb > 2, 1, 0, missing = NA_real_),
    cntct_neighb_m = cntct_neighb_binary_m,  # Alias for FULL multiverse
    cntct_neighb_w = cntct_neighb_binary_w,
    
    # Volunteer (1 = did NOT volunteer = isolated)
    volunteer = case_when(
      QUACH_VOLUNTEER == 1 ~ 0L,   # Volunteered → not isolated
      QUACH_VOLUNTEER == 0 ~ 1L,   # Did not volunteer → isolated
      TRUE                 ~ NA_integer_
    )
  )

log_info("  Living/proximity variables created.")


###############################################################
## SECTION 8: CREATE LITERATURE-SPECIFIC COMPOSITE VARIABLES ##
###############################################################
log_info("Creating literature-specific composite variables...")

hrs <- hrs %>%
  mutate(
    # ---- CROWE & LYU: Activity composite (2 items) ----
    # Isolated only if lacks BOTH sports/social AND non-religious groups
    activity_n_valid_m2 = (!is.na(sport_social_binary_m)) + (!is.na(non_religious_binary_m)),
    activity_m2 = case_when(
      activity_n_valid_m2 < 2 ~ NA_real_,  # Need both items present
      (sport_social_binary_m == 1 & non_religious_binary_m == 1) ~ 1,  # Lacks BOTH = isolated
      TRUE ~ 0  # Has at least one = not isolated
    ),
    
    activity_n_valid_w2 = (!is.na(sport_social_binary_w)) + (!is.na(non_religious_binary_w)),
    activity_w2 = case_when(
      activity_n_valid_w2 < 2 ~ NA_real_,
      (sport_social_binary_w == 1 & non_religious_binary_w == 1) ~ 1,  # Lacks BOTH
      TRUE ~ 0
    ),
    
    # ---- PENG-ROTH: Activity composite (5 items) ----
    # Isolated only if lacks ALL 5 activities
    # Count how many activities person is isolated from
    activity_n_valid_m5 = (!is.na(charity_binary_m)) + (!is.na(edu_act_binary_m)) +
      (!is.na(sport_social_binary_m)) + (!is.na(non_religious_binary_m)) +
      (!is.na(religious_binary_m)),
    activity_sum_m5 = rowSums(cbind(charity_binary_m, edu_act_binary_m, sport_social_binary_m,
                                    non_religious_binary_m, religious_binary_m), na.rm = TRUE),
    activity_m5 = case_when(
      activity_n_valid_m5 < 3 ~ NA_real_,  # Need ≥3 of 5 for reliability
  #RC commented out to address Mary's comments 
   #   activity_n_valid_m5 < 5 ~ NA_real_,  # For "lacks ALL" logic, actually need all 5 present
      activity_sum_m5 == 5 ~ 1,  # Lacks ALL 5 activities = isolated
      TRUE ~ 0  # Has at least one activity = not isolated
    ),
    
    activity_n_valid_w5 = (!is.na(charity_binary_w)) + (!is.na(edu_act_binary_w)) +
      (!is.na(sport_social_binary_w)) + (!is.na(non_religious_binary_w)) +
      (!is.na(religious_binary_w)),
    activity_sum_w5 = rowSums(cbind(charity_binary_w, edu_act_binary_w, sport_social_binary_w,
                                    non_religious_binary_w, religious_binary_w), na.rm = TRUE),
    activity_w5 = case_when(
      activity_n_valid_w5 < 3 ~ NA_real_,
      activity_n_valid_w5 < 5 ~ NA_real_,
      activity_sum_w5 == 5 ~ 1,  # Lacks ALL 5
      TRUE ~ 0
    ),
    
    # ---- LYU: Unmarried OR alone (combined binary) ----
    sii_unmarried_or_alone = case_when(
      is.na(unmarried) & is.na(live_alone) ~ NA_real_,
      TRUE ~ if_else(unmarried == 1 | live_alone == 1, 1, 0, missing = NA_real_)
    )
  )

log_info("  Literature composites complete.")


###########################################################################
## SECTION 9: COMPUTE KOTWAL DOMAIN SUBSCALES (HCC, SNI, CES)
## ------------------------------------------------------------------------
## Kotwal uses 3 domain subscales, each scored 0-2, combined into 0-6 total
## Proration: Allow ≥2 of 3 components per subscale, rescale to full range
###########################################################################
log_info("Computing Kotwal domain subscales with proration...")

# Helper function: Convert LBQ contact frequency (1-6) to 0/1/2 intensity scale
lbq_contact_to_012 <- function(x) {
  case_when(
    is.na(x)        ~ NA_real_,
    x %in% c(1, 2)  ~ 2,   # ≥weekly (high contact)
    x == 3          ~ 1,   # Monthly (medium contact)
    x %in% c(4,5,6) ~ 0,   # <monthly (low/no contact)
    TRUE            ~ NA_real_
  )
}

# ---- HCC (Household and Core Contacts): 0-2 points ----
hrs <- hrs %>%
  mutate(
    # Component 1: Partner present (0/1)
    ##RC added this to address Mary's comment
    partner_present = as.integer(unmarried_kotwal==0),
    
    # Component 2: Household size (0=alone, 1=2 people, 2=3+ people)
    hhsize_0to2 = case_when(
      is.na(hhres_raw) ~ NA_integer_,
      hhres_raw <= 1   ~ 0L,
      hhres_raw == 2   ~ 1L,
      hhres_raw >= 3   ~ 2L
    ),
    
    # Component 3: Child nearby (0=no, 1=yes)
    child_near_0to1 = case_when(
      is.na(chi_near_raw_eff) ~ NA_integer_,
      chi_near_raw_eff == 5   ~ 0L,  # No nearby child
      TRUE                    ~ 1L   # Has nearby child
    ),
    
    # Count valid components
    hcc_n_valid = (!is.na(partner_present)) + (!is.na(hhsize_0to2)) + (!is.na(child_near_0to1)),
    
    # Sum components (treating NA as 0 via rowSums na.rm=TRUE)
    kotwal_hcc_raw_sum = rowSums(cbind(partner_present, hhsize_0to2, child_near_0to1), na.rm = TRUE),
    
    # Prorate to full scale if ≥2 of 3 components available
    kotwal_hcc_raw = case_when(
      hcc_n_valid < 2  ~ NA_real_,                 # Insufficient data
      hcc_n_valid == 2 ~ kotwal_hcc_raw_sum * 1.5, # 2/3 available: multiply by 3/2
      hcc_n_valid == 3 ~ kotwal_hcc_raw_sum,       # All 3 available: use raw sum
      TRUE             ~ NA_real_
    ),
    
    # Rescale to 0-2 using Kotwal thresholds
    kotwal_hcc = case_when(
      is.na(kotwal_hcc_raw) ~ NA_real_,
      kotwal_hcc_raw < 1    ~ 0,
      kotwal_hcc_raw < 2    ~ 1,
      kotwal_hcc_raw >= 2   ~ 2
    )
  )

# ---- SNI (Social Network Interaction): 0-2 points ----
hrs <- hrs %>%
  mutate(
    # Convert each contact mode to 0/1/2 scale
    # PATCH: Use *_eff (BLANK/NA -> 6) to ensure proper logic for isolation
    chi_meet_012  = lbq_contact_to_012(chi_meet_eff),
    chi_phone_012 = lbq_contact_to_012(chi_phone_eff),
    chi_email_012 = lbq_contact_to_012(chi_email_eff),
    
    fam_meet_012  = lbq_contact_to_012(fam_meet_eff),
    fam_phone_012 = lbq_contact_to_012(fam_phone_eff),
    fam_email_012 = lbq_contact_to_012(fam_email_eff),
    
    fri_meet_012  = lbq_contact_to_012(fri_meet_eff),
    fri_phone_012 = lbq_contact_to_012(fri_phone_eff),
    fri_email_012 = lbq_contact_to_012(fri_email_eff),
    
    # Take max across contact modes per relationship type
    sni_child_cat  = pmax(chi_meet_012, chi_phone_012, chi_email_012, na.rm = TRUE),
    sni_family_cat = pmax(fam_meet_012, fam_phone_012, fam_email_012, na.rm = TRUE),
    sni_friend_cat = pmax(fri_meet_012, fri_phone_012, fri_email_012, na.rm = TRUE),
    
    # Handle Inf from all-NA rows
    sni_child_cat  = if_else(is.infinite(sni_child_cat),  NA_real_, sni_child_cat),
    sni_family_cat = if_else(is.infinite(sni_family_cat), NA_real_, sni_family_cat),
    sni_friend_cat = if_else(is.infinite(sni_friend_cat), NA_real_, sni_friend_cat),
    
    # Count valid relationship types
    sni_n_valid = (!is.na(sni_child_cat) & is.finite(sni_child_cat)) +
      (!is.na(sni_family_cat) & is.finite(sni_family_cat)) +
      (!is.na(sni_friend_cat) & is.finite(sni_friend_cat)),
    
    # Sum relationship contact scores
    kotwal_sni_raw_sum = rowSums(cbind(sni_child_cat, sni_family_cat, sni_friend_cat), na.rm = TRUE),
    
    # Prorate to full scale if ≥2 of 3 relationship types available
    kotwal_sni_raw = case_when(
      sni_n_valid < 2  ~ NA_real_,
      sni_n_valid == 2 ~ kotwal_sni_raw_sum * 1.5,
      sni_n_valid == 3 ~ kotwal_sni_raw_sum,
      TRUE             ~ NA_real_
    ),
    
    # Rescale to 0-2 using Kotwal thresholds
    kotwal_sni = case_when(
      is.na(kotwal_sni_raw) ~ NA_real_,
      kotwal_sni_raw <= 2   ~ 0,
      kotwal_sni_raw <= 4   ~ 1,
      kotwal_sni_raw >= 5   ~ 2
    )
  )


# ---- CES (Community Engagement Scale): 0-2 points ----
# Use *_eff versions so BLANK/INAP is treated as "no engagement" consistently,
# and ensure religious DK/RF (8/9) remains NA via religious_eff handling above
hrs <- hrs %>%
  mutate(
    # Component 1: Volunteering (0=none, 1=<50hrs, 2=≥50hrs)
    ces_volunteer_012 = case_when(
      is.na(KOTWAL_VOLUNTEERING_RAW)                  ~ NA_real_,
      as.character(KOTWAL_VOLUNTEERING_RAW) == "None" ~ 0,
      as.character(KOTWAL_VOLUNTEERING_RAW) == "<50"  ~ 1,
      as.character(KOTWAL_VOLUNTEERING_RAW) == "≥50"  ~ 2,
      TRUE ~ NA_real_
    ),
    
    # Component 2: Non-religious community groups (LLB001F 1–6)
    # Using non_religious_eff (BLANK -> 6).
    ces_comm_012 = case_when(
      is.na(non_religious)        ~ NA_real_,
      non_religious %in% c(1,2,3) ~ 2,  # at least weekly
      non_religious %in% c(4,5)   ~ 1,  # few times/month to monthly
      non_religious == 6          ~ 0,  # not in last month
      TRUE ~ NA_real_
    ),
    
    # Component 3: Religious services (LB082 1–5, DK/RF -> NA)
    # Using religious_eff (BLANK -> 5; DK/RF -> NA).
    ces_relig_012 = case_when(
      is.na(religious_eff)      ~ NA_real_,
      religious_eff %in% c(1,2) ~ 2,  # weekly+
      religious_eff %in% c(3,4) ~ 1,  # 2-3/month or 1+/year
      religious_eff == 5        ~ 0,  # not at all
      TRUE ~ NA_real_
    ),
    
    # Count valid components
    ces_n_valid = (!is.na(ces_volunteer_012)) + (!is.na(ces_comm_012)) + (!is.na(ces_relig_012)),
    
    # Sum components
    kotwal_ces_raw_sum = rowSums(cbind(ces_volunteer_012, ces_comm_012, ces_relig_012), na.rm = TRUE),
    
    # Prorate to full scale if ≥2 of 3 components available
    kotwal_ces_raw = case_when(
      ces_n_valid < 2  ~ NA_real_,
      ces_n_valid == 2 ~ kotwal_ces_raw_sum * 1.5,
      ces_n_valid == 3 ~ kotwal_ces_raw_sum,
      TRUE             ~ NA_real_
    ),
    
    # Rescale to 0-2 using Kotwal thresholds
    kotwal_ces = case_when(
      is.na(kotwal_ces_raw) ~ NA_real_,
      kotwal_ces_raw <= 2   ~ 0,
      kotwal_ces_raw <= 4   ~ 1,
      kotwal_ces_raw >= 5   ~ 2
    )
  )

log_info("  Kotwal domains computed (HCC, SNI, CES with proration).")


##############################################################
## SECTION 10: FILTER TO BASELINE AND SAVE BASELINE DATASET ##
##############################################################
log_info("Filtering to baseline observations...")
hrs_baseline <- hrs %>%
  filter(as.integer(year) == as.integer(base_social_isolation_yr))

log_info(paste0("  Baseline N = ", nrow(hrs_baseline)))

# Remove extraneous columns from baseline
hrs_baseline <- hrs_baseline %>%
  select(-any_of(c(
    # Raw contact/activity variables (already binarized)
    "chi_meet", "chi_phone", "chi_email", "fam_meet", "fam_phone", "fam_email",
    "fri_meet", "fri_phone", "fri_email", "charity", "edu_act", "sport_social",
    "non_religious", "religious",
    # Baseline covariates (redundant)
    "cogtot27_imp", "base_marital", "base_phy", "base_smoke", "base_hlt",
    "base_lone_3", "base_lone_11", "agey_b", "bmi", "race_origin", "hispanic",
    "obese_cat", "obese_bin", "depress", "marital", "dead", "lost",
    "csmoke", "phy", "hlt", "adl_score", "base_obese_bin", "base_obese_cat", "conde"
  )))

saveRDS(hrs_baseline, OUTPUT_BASE)
log_info(paste0("  Baseline dataset saved: ", OUTPUT_BASE))


##########################################################
## SECTION 11: PREPARE LONGITUDINAL DATASET FOR LMM/IPW ##
##########################################################
log_info("Preparing longitudinal dataset for LMM/IPW analysis...")

# Remove extraneous columns from longitudinal data
hrs_clean <- hrs %>%
  select(-any_of(c(
    # Raw variables (keep only processed versions)
    "unmarried", "live_alone", "chi_meet", "chi_phone", "chi_email",
    "fam_meet", "fam_phone", "fam_email", "fri_meet", "fri_phone", "fri_email",
    "charity", "edu_act", "sport_social", "non_religious", "religious",
    # Baseline-specific variables
    "base_marital", "base_phy", "base_smoke", "base_hlt", "base_lone_3", "base_lone_11",
    # Intermediate binary variables (keep composites only)
    "chi_meet_binary_m", "chi_phone_binary_m", "chi_email_binary_m",
    "fam_meet_binary_m", "fam_phone_binary_m", "fam_email_binary_m",
    "fri_meet_binary_m", "fri_phone_binary_m", "fri_email_binary_m",
    "chi_meet_binary_w", "chi_phone_binary_w", "chi_email_binary_w",
    "fam_meet_binary_w", "fam_phone_binary_w", "fam_email_binary_w",
    "fri_meet_binary_w", "fri_phone_binary_w", "fri_email_binary_w",
    "religious_binary_m", "religious_binary_w",
    "charity_binary_m", "charity_binary_w",
    "edu_act_binary_m", "edu_act_binary_w",
    "sport_social_binary_m", "sport_social_binary_w",
    "non_religious_binary_m", "non_religious_binary_w",
    # Misc
    "agey_b", "bmi", "race_origin", "hispanic", "obese_cat", "obese_bin",
    "marital", "csmoke", "phy", "base_obese_bin", "base_obese_cat"
  )))

# Validate required columns for LMM/IPW
required_lmm_cols <- c(
  "hhidpn", "year", "cog_z", "first_year_cog", "base_social_isolation_yr",
  "base_age", "gender", "race", "educat", "base_conde", "base_bmi", "base_adl", "base_depress",
  "depress", "adl_score", "hlt", "conde", "dead01", "lost01"
)

missing_lmm_cols <- setdiff(required_lmm_cols, names(hrs_clean))
if (length(missing_lmm_cols)) {
  stop("[FATAL] hrs_clean missing required LMM columns: ", paste(missing_lmm_cols, collapse = ", "))
}

# Enforce data types
hrs_clean <- hrs_clean %>%
  mutate(
    year   = suppressWarnings(as.integer(year)),
    gender = as.factor(gender),
    race   = as.factor(race),
    educat = as.factor(educat),
    dead01 = as.integer(dead01),
    lost01 = as.integer(lost01),
    # Numeric aliases for legacy IPW code
    dead   = dead01,
    lost   = lost01
  )

if (any(!is.finite(hrs_clean$year))) {
  stop("[FATAL] Non-finite 'year' values detected after coercion.")
}

saveRDS(hrs_clean, OUTPUT_LONG)
log_info(paste0("  Longitudinal dataset saved: ", OUTPUT_LONG))


##########################################################
## SECTION 12: CREATE LAGGED DATASET FOR IPW ESTIMATION ##
##########################################################
log_info("Creating lagged dataset for IPW...")

hrs_clean_lag <- hrs_clean %>%
  arrange(hhidpn, year) %>%
  group_by(hhidpn) %>%
  mutate(
    depress_lag   = dplyr::lag(depress,   1),
    adl_score_lag = dplyr::lag(adl_score, 1),
    hlt_lag       = dplyr::lag(hlt,       1),
    conde_lag     = dplyr::lag(conde,     1),
    dead_lag      = dplyr::lag(dead,      1),
    lost_lag      = dplyr::lag(lost,      1)
  ) %>%
  ungroup()

# Validate parity with hrs_clean
if (!identical(hrs_clean$hhidpn, hrs_clean_lag$hhidpn) ||
    !identical(hrs_clean$year, hrs_clean_lag$year) ||
    nrow(hrs_clean) != nrow(hrs_clean_lag)) {
  stop("[FATAL] Lagged dataset lost parity with hrs_clean (keys/order/rows differ).")
}

saveRDS(hrs_clean_lag, OUTPUT_LAG)
log_info(paste0("  Lagged dataset saved: ", OUTPUT_LAG))

###################
## FINAL SUMMARY ##
###################
log_info("02B PROCESSING COMPLETE")
log_info(paste0("Baseline dataset:    ", nrow(hrs_baseline), " rows × ", ncol(hrs_baseline), " cols"))
log_info(paste0("Longitudinal dataset: ", nrow(hrs_clean), " rows × ", ncol(hrs_clean), " cols"))
log_info(paste0("Lagged dataset:       ", nrow(hrs_clean_lag), " rows × ", ncol(hrs_clean_lag), " cols"))