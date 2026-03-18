#################################################################################
## =========================================
## BOSTON UNIVERSITY SCHOOL OF PUBLIC HEALTH
## DEPARTMENT OF EPIDEMIOLOGY
## =========================================
## 
## PROJECT : Multiverse Analysis of Social Isolation Exposure Operationalizations
##           in the Health & Retirement Study (HRS) for Cognitive Level & Decline
## SCRIPT  : 01-build_analytic_dataset.R
## DATE    : 09-FEB-2026
## AUTHORS : Ruijia Chen, Dylan Tran, Andrew Philips
##
## ROLE
##   • Build a cleaned, person–year HRS dataset for social isolation multiverse
##     analyses and IPW/g-computation pipelines.
##
##   • Starting from:
##       1) RAND HRS 1992–2020 longitudinal file (wide, SAS)
##       2) 2008 and 2010 HRS “fat” files (LBQ + social activity items)
##       3) Langa–Weir imputed cognition file (wide, 1995–2020)
##       4) Tracker file (trk2022) with weights / eligibility
##
##   • This script:
##       1) Reshapes key RAND variables wide → long (person–year panel)
##       2) Derives core social isolation and social activity items
##           - 22 baseline social isolation components (children/family/friends/
##             proximity/volunteering/social activities/etc.)
##       3) Merges in Langa–Weir cognition (cogtot27_imp, etc.)
##       4) Applies baseline LBQ-based eligibility using tracker weights
##       5) Recodes covariates (age, gender, race, education, BMI, ADL, etc.)
##       6) Defines baseline year and first cognition year per person
##       7) Drops proxy baseline respondents and those with incomplete baseline
##          covariates / first-year cognition
##       8) Derives volunteering variables for Kotwal/Quach literature-based
##          score definitions
##       9) Constructs baseline covariate prefixes (base_*)
##      10) Censors follow-up at first death or loss-to-follow-up and drops
##          unused/raw variables
##
## PIPELINE / CONFIG (NEW STRUCTURE)
##   • This script now uses the centralized pipeline configuration:
##       - config/paths.yml          (raw inputs + stage outputs)
##       - config/analysis_params.yml (optional)
##       - code/utils/io_helpers.R   (standardized pathing, I/O, logging)
##
##   • Required environment variables (typically set by config/scc_env.sh):
##       - MULTIVERSE_CODE_ROOT   (e.g., /restricted/projectnb/gly-ukb/multiverse/code)
##       - MULTIVERSE_OUT_ROOT    (optional override of paths.yml out_root)
##       - PATHS_YML              (optional override of config/paths.yml location)
##       - PARAMS_YML             (optional override of config/analysis_params.yml)
##
## OUTPUT (UPDATED)
##   • Stage 01 output (configured via config/paths.yml):
##       - output/01_data_prep/hrs_cleaned.rds
##
##     A person–year analytic dataset (hrs_final_censored) with:
##       - One row per hhidpn × year (post-LBQ baseline)
##       - Cleaned core covariates and baseline covariates (base_*)
##       - Social isolation items + volunteering variables for lit-based scores
##       - Langa–Weir cognitive outcomes
##       - Dead/lost flags, plus censoring at first event
##
## ASSUMPTIONS
##   • File paths referenced by config/paths.yml exist and are accessible on SCC
##   • RAND file variable names match
##   • LBQ completion flags are r9lbcomp / r10lbcomp (RAND)
##   • Langa–Weir file uses hhid/pn with year-coded suffixes (…1995, …1998, etc.)
##   • Tracker file is trk2022v2 and includes lwgtr (2008) and mwgtr (2010)
##
#################################################################################

options(scipen = 999)
suppressPackageStartupMessages({
  library(tidyr)
  library(haven)
  library(dplyr)
  library(stringr)
  library(tidyselect)
  library(yaml)
  library(fs)
})


##############
## 0) PATHS ##
##############
# Expect these to be set via ~/.Renviron (or equivalent) BEFORE RStudio starts
readRenviron(".Renviron")  # Make sure this dotfile is saved in whatever your working directory is

# Get code root from environment
code_root <- Sys.getenv("MULTIVERSE_CODE_ROOT", unset = "")
if (!nzchar(code_root)) {
  stop("[FATAL] MULTIVERSE_CODE_ROOT not set. Source scc_env.sh or set in ~/.Renviron")
}

# Load I/O helpers
source(file.path(code_root, "utils", "io_helpers.R"))

# Load configuration
PATHS <- load_paths()
PARAMS <- load_params()  # Optional for this script

# Create Stage 01 directories (safe no-op if already present)
create_stage_dirs("stage_01", PATHS, verbose = TRUE)

# Define input paths (from config/paths.yml)
rand_hrs_path   <- get_input_path("rand_hrs", PATHS)
hrs_2008_path   <- get_input_path("fat_2008", PATHS)
hrs_2010_path   <- get_input_path("fat_2010", PATHS)
langa_path      <- get_input_path("langa", PATHS)
tracker_path    <- get_input_path("tracker", PATHS)

# Define output path
OUTPUT_CLEANED <- get_path("stage_01", "hrs_cleaned", PATHS, create_dir = TRUE)

# Print environment info
log_info("========================================")
log_info("Starting: 01-build_analytic_dataset.R")
log_info("========================================")
log_info("Hostname: ", Sys.info()["nodename"])
log_info("Code root: ", code_root)
log_info("Output root: ", PATHS$meta$out_root)
print_env_info()
log_info("[CONFIG] PATHS_YML: ", PATHS$meta$paths_yml)
log_info("[INPUT]  rand_hrs:  ", rand_hrs_path)
log_info("[INPUT]  fat_2008:  ", hrs_2008_path)
log_info("[INPUT]  fat_2010:  ", hrs_2010_path)
log_info("[INPUT]  langa:     ", langa_path)
log_info("[INPUT]  tracker:   ", tracker_path)
log_info("[OUTPUT] analytic:  ", OUTPUT_CLEANED)


##########################################################################
## 1) READ RAND HRS LONGITUDINAL FILE & FILTER LBQ-ELIGIBLE RESPONDENTS ##
##########################################################################
# Read in RAND FAT File (SAS)
hrs_wd <- read_sas_safe(rand_hrs_path)

# Lowercase names and create hhidpn
names(hrs_wd) <- tolower(names(hrs_wd))
hrs_wd$hhidpn <- as.character(hrs_wd$rahhidpn)

# Keep only respondents who completed LBQ in 2008 or 2010
hrs_wd <- hrs_wd %>%
  filter(r9lbcomp == 1 | r10lbcomp == 1)

# Drop spouse-level variables (names starting with 's')
hrs_wd <- hrs_wd %>%
  select(-starts_with("s"))

# Base demographic block (wide)
base <- hrs_wd[, c(
  "hhidpn", "ragender", "racohbyr", "rahispan", "raracem", "rabmonth", "rabyear",
  "rabdate", "rabplace", "radmonth", "radyear", "raddate", "rafeduc", "rameduc",
  "raeduc", "raedyrs", "raedegrm", "rarelig"
)]


#####################################################################
## 2) BUILD LONG PERSON–YEAR COVARIATE PANEL FROM RAND (CORE + HH) ##
#####################################################################
hrs_wd_cov <- hrs_wd %>%
  select(
    hhidpn,
    ends_with(c("hhres", "child")),
    matches("^r\\d+lbcomp$"),
    starts_with("r") & ends_with(
      c(
        "proxy", "iwstat", "age_y", "agey_b", "mrct", "shlt", "deprex", "depres",
        "cesd", "hibpe", "diabe", "cancre", "lunge", "lungf", "hearte", "stroke",
        "psyche", "psychf", "arthre", "sleepe", "drink", "smokev", "smoken",
        "vigact", "vgactf", "vgactx", "vigactn", "vigctp", "conde", "bmi", "adlf",
        "nsscre", "slfmem", "imrc20", "dlrc", "dlr10", "dlrc20", "cesd", "ser7",
        "bwc20", "mo", "mstat", "iwstat", "walkra", "dressa", "batha", "eata",
        "beda", "toilta", "lblonely3", "lblonely11"
      )
    )
  )

# Wide → long for respondent-level RAND variables (prefix r#)
hrs_long_cov <- hrs_wd_cov %>%
  pivot_longer(
    cols = starts_with("r"),
    names_to = c("time", ".value"),
    names_pattern = "^r(\\d+)(.*)$"
  )

# Household size / children (h#hhres/h#child) → long
hrs_wd_h <- hrs_wd_cov %>%
  select(hhidpn, ends_with(c("hhres", "child")))

hrs_long_h <- hrs_wd_h %>%
  pivot_longer(
    cols = -hhidpn,
    names_to = c("time", ".value"),
    names_pattern = "^h(\\d+)(.*)$"
  )

# Interview status (inw#) pivot to long format
hrs_inw <- hrs_wd %>% select(hhidpn, starts_with("inw"))
long_inw <- hrs_inw %>%
  pivot_longer(
    cols  = starts_with("inw"),
    names_to = "time",
    names_pattern = "inw(\\d+)",
    values_to = "inw"
  ) %>%
  select(hhidpn, time, inw)

# Merge: RAND long covariates + interview status + HH/children
hrs_long_cov_df <- hrs_long_cov %>%
  left_join(long_inw, by = c("hhidpn", "time")) %>%
  left_join(hrs_long_h,  by = c("hhidpn", "time"))

# Attach base demographics
hrs_long_df <- hrs_long_cov_df %>%
  left_join(base, by = "hhidpn") %>%
  mutate(
    time = as.numeric(time),
    year = as.character(1990 + (time * 2))
  )


###################################################################
## 3) READ 2008 AND 2010 FAT FILES (LBQ + SOCIAL ACTIVITY ITEMS) ##
###################################################################
# Read in 2008 & 2010 FAT files (SAS)
hrs_2008 <- read_sas_safe(hrs_2008_path)
hrs_2010 <- read_sas_safe(hrs_2010_path)

# Ensure lowercase variable names
names(hrs_2008) <- tolower(names(hrs_2008))
names(hrs_2010) <- tolower(names(hrs_2010))

# Ensure HHIDPN character
hrs_2008$hhidpn <- as.character(hrs_2008$rahhidpn)
hrs_2010$hhidpn <- as.character(hrs_2010$rahhidpn)


###############################################################
## 4) CORE SOCIAL ISOLATION COMPONENTS (CONTACT & PROXIMITY) ##
###############################################################
# Unmarried & living alone from RAND/CORE
hrs_long_df <- hrs_long_df %>%
  mutate(
    unmarried = ifelse(
      is.na(mstat), NA,
      ifelse(mstat %in% c(1, 2), 0, 1)
    ),
    # Kotwal-specific: only mstat=1 (married, spouse present) counts as married
    # mstat=2 (married, spouse absent) treated as unmarried since absent spouse
    # does not contribute to household contacts subscale
    unmarried_kotwal = ifelse(
      is.na(mstat), NA,
      ifelse(mstat == 1, 0, 1)
    ),
    ##RC added this to address Mary's comments 
    unmarried_kotwal = ifelse(
      is.na(mstat), NA,
      ifelse(mstat == 1, 0, 1)
    ),
    live_alone = ifelse(
      is.na(hhres), NA,
      ifelse(hhres <= 1, 1, 0)
    )
  )

# Merge base (hhidpn) with fat files (2008/2010) for LBQ items
base <- base %>% mutate(hhidpn = as.character(hhidpn))

social_df <- base %>%
  left_join(hrs_2008, by = "hhidpn") %>%
  left_join(hrs_2010, by = "hhidpn")

# Contact items 2008/2010 coalesced
social_df <- social_df %>%
  mutate(
    chi_meet_08  = llb009a,
    chi_phone_08 = llb009b,
    chi_email_08 = llb009c,
    fam_meet_08  = llb013a,
    fam_phone_08 = llb013b,
    fam_email_08 = llb013c,
    fri_meet_08  = llb017a,
    fri_phone_08 = llb017b,
    fri_email_08 = llb017c,
    chi_meet_10  = mlb009a,
    chi_phone_10 = mlb009b,
    chi_email_10 = mlb009c,
    fam_meet_10  = mlb013a,
    fam_phone_10 = mlb013b,
    fam_email_10 = mlb013c,
    fri_meet_10  = mlb017a,
    fri_phone_10 = mlb017b,
    fri_email_10 = mlb017c,
    
    # Number of close relationships (counts)... not used downstream
    chi_close_n_08 = llb010,
    fam_close_n_08 = llb014,
    fri_close_n_08 = llb018,
    chi_close_n_10 = mlb010,
    fam_close_n_10 = mlb014,
    fri_close_n_10 = mlb018,
    
    # Additional items
    live_w_partner_8  = llb004,
    live_w_partner_10 = mlb004,
    chi_near_8        = le012,
    chi_near_10       = me012,
    fri_near_8        = lf175,
    fri_near_10       = mf175,
    rel_near_8        = lf174,
    rel_near_10       = mf174,
    cntct_neighb_8    = lf177,
    cntct_neighb_10   = mf177,
    religious08       = lb082,
    religious10       = mb082,
    
    # have children/family/friend
    has_children_08 = llb007,
    has_children_10 = mlb007,
    has_family_08   = llb011,
    has_family_10   = mlb011,
    has_friends_08  = llb015,
    has_friends_10  = mlb015
  ) %>%
  mutate(
    chi_meet  = coalesce(chi_meet_08,  chi_meet_10),
    chi_phone = coalesce(chi_phone_08, chi_phone_10),
    chi_email = coalesce(chi_email_08, chi_email_10),
    fam_meet  = coalesce(fam_meet_08,  fam_meet_10),
    fam_phone = coalesce(fam_phone_08, fam_phone_10),
    fam_email = coalesce(fam_email_08, fam_email_10),
    fri_meet  = coalesce(fri_meet_08,  fri_meet_10),
    fri_phone = coalesce(fri_phone_08, fri_phone_10),
    fri_email = coalesce(fri_email_08, fri_email_10),
    
    chi_close_n = coalesce(chi_close_n_08, chi_close_n_10),
    fam_close_n = coalesce(fam_close_n_08, fam_close_n_10),
    fri_close_n = coalesce(fri_close_n_08, fri_close_n_10),
    #NEW: Have children, family, friend
    has_children   = coalesce(has_children_08, has_children_10),
    has_family     = coalesce(has_family_08, has_family_10),
    has_friends    = coalesce(has_friends_08, has_friends_10)
  ) %>%
  mutate(
    religious      = coalesce(religious08, religious10),
    live_w_partner = coalesce(live_w_partner_8, live_w_partner_10),
    chi_near       = coalesce(chi_near_8, chi_near_10),
    fri_near       = coalesce(fri_near_8, fri_near_10),
    rel_near       = coalesce(rel_near_8, rel_near_10),
    cntct_neighb   = coalesce(cntct_neighb_8, cntct_neighb_10)
  )


##########################################################
## 5) SOCIAL ACTIVITY VARIABLES (CHARITY, GROUPS, ETC.) ##
##########################################################
social_df <- social_df %>%
  mutate(
    charity_08        = llb001c,
    edu_act_08        = llb001d,
    sport_social_08   = llb001e,
    nonreligious_08   = llb001f,
    charity_10        = mlb001d,
    edu_act_10        = mlb001e,
    sport_social_10   = mlb001f,
    nonreligious_10   = mlb001g
  ) %>%
  mutate(
    charity       = coalesce(charity_08, charity_10),
    edu_act       = coalesce(edu_act_08, edu_act_10),
    sport_social  = coalesce(sport_social_08, sport_social_10),
    non_religious = coalesce(nonreligious_08, nonreligious_10)
  )

# Keep 19 key SI items (Unmarried & Living alone in CORE... Volunteering done downstream... total 22 SI items)
social_isolation_df <- social_df %>%
  select(
    hhidpn,
    chi_meet, chi_phone, chi_email,
    fam_meet, fam_phone, fam_email,
    fri_meet, fri_phone, fri_email,
    has_children, has_family,  has_friends, 
    charity, edu_act, sport_social, non_religious, religious,
    live_w_partner, chi_near, fri_near, rel_near, cntct_neighb
  )

social_isolation_df$hhidpn <- as.character(social_isolation_df$hhidpn)
hrs_long_df$hhidpn         <- as.character(hrs_long_df$hhidpn)

# Merge SI items onto person–year RAND panel
hrs_long_social_df <- hrs_long_df %>%
  left_join(social_isolation_df, by = "hhidpn") %>%
  mutate(year = as.character(year))


######################################################
## 6) MERGE LANGA–WEIR (COG) INTO PERSON–YEAR PANEL ##
######################################################
# Auto-detect format: .rds or .sas7bdat
if (grepl("\\.rds$", langa_path, ignore.case = TRUE)) {
  langa <- readRDS(langa_path)
} else {
  langa <- read_sas_safe(langa_path)
}
langa <- langa %>%
  rename_all(tolower) %>%
  pivot_longer(
    cols = -c(hhid, pn),
    names_to = c(".value", "year"),
    names_pattern = "(.*?)(\\d{4})$"
  )

langa$year   <- as.character(langa$year)
langa$hhidpn <- as.character(paste0(langa$hhid, langa$pn))

hrs_all <- hrs_long_social_df %>%
  left_join(langa, by = c("hhidpn", "year"))


#############################################################
## 7) TRACKER WEIGHTS: DROP BASELINE ZERO-WEIGHT LBQ CASES ##
#############################################################
tracker <- read_sas_safe(tracker_path)
names(tracker) <- tolower(names(tracker))
tracker$hhidpn <- paste0(tracker$hhid, tracker$pn)

hrs_merge <- hrs_wd %>%
  left_join(tracker, by = "hhidpn")

# Weight 0 in LBQ-eligible year means ineligible (nursing home / deceased / etc.)
drop2008 <- hrs_merge %>%
  filter(r9lbcomp == 1 & lwgtr == 0) %>%
  pull(hhidpn)

drop2010 <- hrs_merge %>%
  filter(r10lbcomp == 1 & mwgtr == 0) %>%
  pull(hhidpn)

idsweight0baseSI <- c(drop2008, drop2010)

hrs_all <- hrs_all %>%
  filter(!(hhidpn %in% idsweight0baseSI))


############################################################
## 8) RECODE COVARIATES, EVENTS, AND DERIVE ADL COMPOSITE ##
############################################################
all_df <- hrs_all

hrs_all <- hrs_all %>%
  mutate(
    age = agey_b,
    gender = factor(
      ragender,
      levels = c(1, 2),
      labels = c("Male", "Female")
    ),
    race_origin = factor(
      raracem,
      levels = c(1, 2, 3),
      labels = c("White/Caucasian", "Black/African American", "Other")
    ),
    hispanic = factor(
      rahispan,
      levels = c(0, 1),
      labels = c("Non-Hispanic", "Hispanic")
    ),
    # Combine raeduc categories 2 → 3
    raeduc = ifelse(raeduc == 2, 3, raeduc),
    educat = factor(
      raeduc,
      levels = c(1, 3, 4, 5),
      labels = c(
        "Lower than high-school",
        "High-school graduate/GED",
        "Some college",
        "College and above"
      )
    ),
    # BMI categories (obese_cat + obese_bin)
    obese_cat = ifelse(
      bmi >= 0 & bmi < 18.5, "underweight",
      ifelse(bmi >= 18.5 & bmi < 25, "healthy weight",
             ifelse(bmi >= 25 & bmi < 30, "overweight",
                    ifelse(bmi >= 30, "obese", NA)
             )
      )
    ),
    obese_bin = ifelse(
      bmi >= 0 & bmi < 30, "Not obese",
      ifelse(bmi >= 30, "Obese", NA)
    ),
    depress = cesd,
    fedu    = rafeduc,
    medu    = rameduc,
    marital = case_when(
      mstat %in% c(1, 2, 3) ~ "Married/Partnered",
      mstat %in% c(4, 5, 6) ~ "Separated/Divorced",
      mstat == 7            ~ "Widowed",
      mstat == 8            ~ "Never married",
      TRUE                  ~ as.character(mstat)
    ),
    iwstat_cat = case_when(
      iwstat == 0 ~ "Inap",
      iwstat == 1 ~ "Resp, alive",
      iwstat == 4 ~ "NR, alive",
      iwstat == 5 ~ "NR, died this wave",
      iwstat == 6 ~ "NR, died previous wave",
      iwstat == 7 ~ "NR, dropped from sample",
      iwstat == 9 ~ "NR, DK if alive or died",
      TRUE        ~ as.character(iwstat)
    )
  ) %>%
  group_by(hhidpn) %>%
  arrange(hhidpn, year) %>%
  mutate(
    dead = case_when(iwstat %in% c(5, 6) ~ 1, TRUE ~ 0),
    lost = case_when(iwstat %in% c(4, 7, 9) ~ 1, TRUE ~ 0)
    # (Dead/lost NOT propagated forward here; censoring handled later)
  ) %>%
  ungroup() %>%
  mutate(
    race = ifelse(
      hispanic == "Hispanic", "Hispanic",
      ifelse(
        race_origin == "White/Caucasian" & hispanic == "Non-Hispanic", "Non-Hispanic White",
        ifelse(
          race_origin == "Black/African American" & hispanic == "Non-Hispanic", "Non-Hispanic Black",
          "Other"
        )
      )
    ),
    race = factor(
      race,
      levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic", "Other")
    ),
    csmoke = dplyr::recode(smoken, `0` = "No", `1` = "Yes"),
    phy = factor(
      vgactx,
      levels = c(1, 2, 3, 4, 5),
      labels = c("Every day", "> 1 per week", "1 per week", "1-3 per month", "Never")
    )
  ) %>%
  mutate(
    hlt = factor(
      shlt,
      levels = c(1, 2, 3, 4, 5),
      labels = c("Excellent", "Very Good", "Good", "Fair", "Poor")
    ),
    walk   = walkra,
    dress  = dressa,
    bath   = batha,
    eat    = eata,
    bed    = beda,
    toilet = toilta
  ) %>%
  mutate(
    adl_non_missing = rowSums(!is.na(select(., walk, dress, bath, eat, bed, toilet))),
    adl_row_mean    = rowMeans(select(., walk, dress, bath, eat, bed, toilet), na.rm = TRUE),
    adl_score = if_else(
      adl_non_missing >= 3,
      rowSums(
        select(., walk, dress, bath, eat, bed, toilet) %>%
          mutate(across(everything(), ~ if_else(is.na(.), adl_row_mean, .))),
        na.rm = TRUE
      ),
      NA_real_
    )
  )


##############################################################################
## 9) DEFINE BASELINE SI YEAR AND FIRST COG YEAR, DROP PROXIES / INCOMPLETE ##
##############################################################################
person_base <- hrs_all %>%
  group_by(hhidpn) %>%
  summarise(
    base_social_isolation_yr = case_when(
      any(time == 9  & lbcomp == 1, na.rm = TRUE) ~ 2008,
      any(time == 10 & lbcomp == 1, na.rm = TRUE) ~ 2010,
      TRUE ~ NA_real_
    ),
    first_year_cog = case_when(
      base_social_isolation_yr == 2008 ~ 2010,
      base_social_isolation_yr == 2010 ~ 2012,
      TRUE ~ NA_real_
    ),
    .groups = "drop"
  )

hrs_all2 <- hrs_all %>%
  left_join(person_base, by = "hhidpn")

# Drop baseline proxies (at LBQ baseline year)
proxy_baseline_ids <- hrs_all2 %>%
  filter(as.integer(year) == as.integer(base_social_isolation_yr) & proxy.x == 1) %>%
  pull(hhidpn) %>%
  unique()

hrs_all2 <- hrs_all2 %>%
  filter(!hhidpn %in% proxy_baseline_ids)

# Keep only those with complete baseline covariates
complete_baseline_ids <- hrs_all2 %>%
  filter(as.integer(year) == as.integer(base_social_isolation_yr)) %>%
  filter(complete.cases(age, gender, race, educat, conde, bmi, adl_score, depress)) %>%
  pull(hhidpn) %>%
  unique()

hrs_all2 <- hrs_all2 %>%
  filter(hhidpn %in% complete_baseline_ids)

# Keep those with non-missing first-year cognition
complete_cog_firstyearcog_ids <- hrs_all2 %>%
  filter(as.integer(year) == as.integer(first_year_cog)) %>%
  filter(complete.cases(cogtot27_imp)) %>%
  pull(hhidpn) %>%
  unique()

hrs_all2 <- hrs_all2 %>%
  filter(hhidpn %in% complete_cog_firstyearcog_ids)


###################################################################
## 10) VOLUNTEER VARIABLE FOR KOTWAL & QUACH SCORES (CORE ITEMS) ##
###################################################################

# Rebuild per-person LBQ completion flags (wide) from long lbcomp/time
lbq_flags <- hrs_all2 %>%
  group_by(hhidpn) %>%
  summarise(
    r9lbcomp  = as.integer(any(time == 9  & lbcomp == 1, na.rm = TRUE)),
    r10lbcomp = as.integer(any(time == 10 & lbcomp == 1, na.rm = TRUE)),
    .groups = "drop"
  )

hrs_all2 <- hrs_all2 %>%
  left_join(lbq_flags, by = "hhidpn")

# Choose LBQ year strictly prior to first_year_cog
lbq_choice <- hrs_all2 %>%
  distinct(hhidpn, first_year_cog, r9lbcomp, r10lbcomp) %>%
  mutate(
    lbq_year_choice = case_when(
      r9lbcomp == 1 & r10lbcomp == 1 ~
        dplyr::case_when(
          2010 < first_year_cog ~ 2010,
          2008 < first_year_cog ~ 2008,
          TRUE ~ NA_real_
        ),
      r10lbcomp == 1 & (2010 < first_year_cog) ~ 2010,
      r9lbcomp  == 1 & (2008 < first_year_cog) ~ 2008,
      TRUE ~ NA_real_
    )
  ) %>%
  select(hhidpn, lbq_year_choice)

# Pull core volunteering items (lg086/lg195/lg197 or mg086/mg195/mg197)
#    where '086' is ANY volunteering, '195' is follow-up (IF 086=='YES') for MORE/LESS than 100 hours,
#    and '197' is follow-up (IF 195=='≥100 hours') for MORE/LESS than 200 hours of volunteering.
vol_src <- lbq_choice %>%
  left_join(
    hrs_2008 %>% select(hhidpn, lg086, lg195, lg197),
    by = "hhidpn"
  ) %>%
  left_join(
    hrs_2010 %>% select(hhidpn, mg086, mg195, mg197),
    by = "hhidpn"
  ) %>%
  mutate(
    v086 = case_when(
      lbq_year_choice == 2008 ~ lg086,
      lbq_year_choice == 2010 ~ mg086,
      TRUE ~ NA_real_
    ),
    v195 = case_when(
      lbq_year_choice == 2008 ~ lg195,
      lbq_year_choice == 2010 ~ mg195,
      TRUE ~ NA_real_
    ),
    v197 = case_when(
      lbq_year_choice == 2008 ~ lg197,
      lbq_year_choice == 2010 ~ mg197,
      TRUE ~ NA_real_
    ),
    # 086: any volunteering (1=Yes, 5=No)
    v086_any = case_when(
      v086 == 1 ~ 1L,
      v086 == 5 ~ 0L,
      TRUE      ~ NA_integer_
    ),
    # Kotwal: 0=None, 1=<50 hours, 2=≥50 hours
    KOTWAL_VOLUNTEERING_NUM = case_when(
      v086_any == 0 ~ 0L,
      v086_any == 1 & v195 %in% c(3, 5)                ~ 2L,
      v086_any == 1 & v195 == 1 & v197 %in% c(3, 5)    ~ 2L,
      v086_any == 1 & v195 == 1 & v197 == 1            ~ 1L,
      TRUE                                             ~ NA_integer_
    ),
    KOTWAL_VOLUNTEERING = factor(
      KOTWAL_VOLUNTEERING_NUM,
      levels = c(0, 1, 2),
      labels = c("None", "<50", "≥50"),
      ordered = TRUE
    ),
    # Quach: volunteer yes/no from 086
    QUACH_VOLUNTEER = case_when(
      v086_any == 1 ~ 1L,
      v086_any == 0 ~ 0L,
      TRUE          ~ NA_integer_
    )
  ) %>%
  select(hhidpn, lbq_year_choice, KOTWAL_VOLUNTEERING, QUACH_VOLUNTEER)

hrs_all2 <- hrs_all2 %>%
  left_join(vol_src, by = "hhidpn")


################################################################
## 11) BASELINE COVARIATES (base_*) & POST-LBQ ANALYTIC PANEL ##
################################################################
base_df <- hrs_all2 %>%
  filter(as.integer(year) == as.integer(base_social_isolation_yr)) %>%
  rename(
    base_age       = age,
    base_obese_cat = obese_cat,
    base_obese_bin = obese_bin,
    base_depress   = depress,
    base_marital   = marital,
    base_bmi       = bmi,
    base_conde     = conde,
    base_phy       = phy,
    base_smoke     = csmoke,
    base_hlt       = hlt,
    base_adl       = adl_score,
    base_lone_3    = lblonely3,
    base_lone_11   = lblonely11,
    base_educat    = educat
  ) %>%
  select(starts_with("base_"), hhidpn, -base_social_isolation_yr)

all_df_v2 <- hrs_all2 %>%
  left_join(base_df, by = "hhidpn") %>%
  mutate(time = age - base_age)

all_df_v2 <- all_df_v2 %>%
  mutate(year = as.integer(year))

hrs_post_lbq <- all_df_v2 %>%
  filter(year >= base_social_isolation_yr)


###############################
## 12) DROP UNUSED VARIABLES ##
###############################
vars_to_drop <- c(
  "ragender", "racohbyr", "rahispan", "raracem", "rabmonth", "rabyear", "rabdate",
  "rabplace", "radmonth", "radyear", "raddate", "rafeduc", "rameduc", "raeduc",
  "raedyrs", "raedegrm", "rarelig",
  paste0("h", 1:15, "hhres"), paste0("h", 1:15, "child"),
  "mstat", "mrct", "iwstat", "shlt", "depres", "cesd", "deprex", "vigact",
  "vgactf", "vgactx", "smokev", "smoken", "drink", "nsscre", "sleepe", "hibpe",
  "diabe", "cancre", "lunge", "lungf", "hearte", "stroke", "psyche", "psychf",
  "arthre", "imrc20", "dlrc20", "slfmem", "fdlrc", "adlr10", "ser7", "bwc20",
  "mo", "fser7", "fbwc20", "fmo", "dlrc", "pmbmi", "walkra", "dressa", "batha",
  "eata", "beda", "toilta", "sadlf", "lblonely3", "lblonely11", "inw", "child",
  "hhid", "pn", "imrc_imp", "dlrc_imp", "ser7_imp", "bwc20_imp", "numiadl_imp",
  "memoryp_imp", "imparate_imp", "cogfunction", "fser7_imp", "fbwc20_imp",
  "fimrc_imp", "fdlrc_imp", "fnumiadl_imp", "fmemoryp_imp", "fimparate_imp",
  "intrview", "cogivewmode",
  "walk", "dress", "bath", "eat", "bed", "toilet", "adl_non_missing",
  "adl_row_mean", "fedu", "medu", "iwstat_cat",
  # 26-OCT-2025: QOL / LBQ helpers
  "race_origin", "hispanic", "r9lbcomp", "r10lbcomp", "lbq_year_choice",
  "proxy.x", "proxy.y"
)

vars_to_drop <- unique(vars_to_drop[nzchar(vars_to_drop)])

hrs_cleaned <- hrs_post_lbq %>%
  select(-any_of(vars_to_drop))


###############################################################
## 13) FINAL FACTOR TRANSFORMS, EVENT FLAGS, CENSORING, SAVE ##
###############################################################
hrs_final <- hrs_cleaned %>%
  mutate(
    gender         = factor(gender),
    race           = factor(race),
    educat         = factor(educat),
    marital        = factor(marital),
    obese_bin      = factor(obese_bin),
    obese_cat      = factor(obese_cat),
    csmoke         = factor(csmoke),
    dead           = factor(dead, levels = c("0", "1"), labels = c("Alive", "Dead")),
    lost           = factor(lost, levels = c("0", "1"), labels = c("Observed", "Lost")),
    base_obese_bin = factor(base_obese_bin),
    base_obese_cat = factor(base_obese_cat),
    base_depress   = as.numeric(base_depress),
    base_marital   = factor(base_marital),
    base_smoke     = factor(base_smoke),
    year           = suppressWarnings(as.numeric(as.character(year)))
  ) %>%
  mutate(
    dead01 = case_when(
      as.character(dead) == "Dead"  ~ 1L,
      as.character(dead) == "Alive" ~ 0L,
      TRUE                          ~ NA_integer_
    ),
    lost01 = case_when(
      as.character(lost) == "Lost"      ~ 1L,
      as.character(lost) == "Observed"  ~ 0L,
      TRUE                              ~ NA_integer_
    )
  )

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) min(x) else NA_real_
}

death_years <- hrs_final %>%
  group_by(hhidpn) %>%
  summarise(death_year = safe_min(year[dead01 == 1L]), .groups = "drop")

lost_years <- hrs_final %>%
  group_by(hhidpn) %>%
  summarise(lost_year = safe_min(year[lost01 == 1L]), .groups = "drop")

hrs_final_censored <- hrs_final %>%
  left_join(death_years, by = "hhidpn") %>%
  left_join(lost_years,  by = "hhidpn") %>%
  mutate(
    censor_year = pmin(death_year, lost_year, na.rm = TRUE),
    censor_year = ifelse(is.infinite(censor_year), NA_real_, censor_year)
  ) %>%
  group_by(hhidpn) %>%
  filter(is.na(censor_year) | year <= censor_year) %>%
  ungroup()

write_rds_safe(hrs_final_censored, OUTPUT_CLEANED, compress = "xz", validate = TRUE, verbose = TRUE)
cat("[OK] 01-build_analytic_dataset.R complete. Saved:\n   ", OUTPUT_CLEANED, "\n")