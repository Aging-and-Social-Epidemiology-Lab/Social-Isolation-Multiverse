################################################################################
## SCRIPT: build_level_lookup_parquet.R
## PURPOSE:
##   - Read preprocessed_level.rds (your source of truth)
##   - Apply your EXACT lookup logic (unchanged)
##   - Write a PARTITIONED Parquet dataset for DuckDB/Shiny
##     partitions: model_type × cf_scenario  (so 4 “dashboards”)
##
## Fixes applied (no logic changes):
##   1) Remove full-table copy: dt <- results_level (instead of copy())
##   2) Avoid as.data.frame() huge copy: use arrow_table(dt)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(arrow)   # write_dataset / Parquet
})

# -----------------------------
# Inputs / outputs
# -----------------------------
level_path <- "/restricted/projectnb/gly-ukb/multiverse/output/04_results/processed/preprocessed_level.rds"

# Pick where the Parquet dataset should live
parquet_root <- "/restricted/projectnb/gly-ukb/multiverse/dashboard/lookup_parquet/level_lookup_dataset"
dir.create(parquet_root, recursive = TRUE, showWarnings = FALSE)

cat("[INFO] Loading preprocessed LEVEL data...\n")
results_level <- readRDS(level_path)
setDT(results_level)

# Keep only the needed columns (your original)
results_level <- results_level[, .(
  score_name, score_type, model_type, cf_scenario,
  delta, se, source_tag
)]
gc()

cat("[INFO] Computing derived stats...\n")
results_level <- results_level[!is.na(delta) & !is.na(se)]
results_level[, `:=`(
  Coef        = delta,
  SE          = se,
  p_value     = 2 * pnorm(abs(delta / se), lower.tail = FALSE),
  ln_SE       = log(se),
  neg_log10_p = -log10(2 * pnorm(abs(delta / se), lower.tail = FALSE)),
  is_binary   = score_type %in% c("tertile","quartile","quintile","median"),
  source_file = fifelse(source_tag == "lit", "litbased", "original")
)]
gc()

# ------------------------------------------------------------------
# Apply your lookup logic EXACTLY, but do it ONCE (not chunked to RDS)
# ------------------------------------------------------------------
cat("[INFO] Applying lookup fields...\n")

# FIX #1: do NOT duplicate the whole table
dt <- results_level

# -------------------------
# Explicit cutoff flag
# -------------------------
dt[, score_cutoff := fcase(
  grepl("_w_", score_name), "Weekly",
  grepl("_m_", score_name), "Monthly",
  default = "none"
)]

# -------------------------
# Marital / household
# -------------------------
dt[, marital_status   := fifelse(grepl("unmarried",       score_name), "Included", "Excluded")]
dt[, living_alone     := fifelse(grepl("live_alone",      score_name), "Included", "Excluded")]
dt[, living_w_partner := fifelse(grepl("live_w_partner",  score_name), "Included", "Excluded")]

# -------------------------
# Proximity (near) items
# -------------------------
dt[, child_near    := fifelse(grepl("chi_near", score_name), "Included", "Excluded")]
dt[, friend_near   := fifelse(grepl("fri_near", score_name), "Included", "Excluded")]
dt[, relative_near := fifelse(grepl("rel_near", score_name), "Included", "Excluded")]

# -------------------------
# Volunteering
# -------------------------
dt[, volunteer := fifelse(grepl("volunteer", score_name), "Included", "Excluded")]

# -------------------------
# Contact frequency (child/family/friends)
# -------------------------
dt[, contact_child := fifelse(grepl("chi_.*_binary_w", score_name), "Weekly",
                              fifelse(grepl("chi_.*_binary_m", score_name), "Monthly", "none"))]
dt[, contact_family := fifelse(grepl("fam_.*_binary_w", score_name), "Weekly",
                               fifelse(grepl("fam_.*_binary_m", score_name), "Monthly", "none"))]
dt[, contact_friends := fifelse(grepl("fri_.*_binary_w", score_name), "Weekly",
                                fifelse(grepl("fri_.*_binary_m", score_name), "Monthly", "none"))]

# -------------------------
# Mode indicators (do NOT collapse)
# -------------------------
dt[, chi_meet  := grepl("chi_meet_binary_",  score_name)]
dt[, chi_phone := grepl("chi_phone_binary_", score_name)]
dt[, chi_email := grepl("chi_email_binary_", score_name)]

dt[, fam_meet  := grepl("fam_meet_binary_",  score_name)]
dt[, fam_phone := grepl("fam_phone_binary_", score_name)]
dt[, fam_email := grepl("fam_email_binary_", score_name)]

dt[, fri_meet  := grepl("fri_meet_binary_",  score_name)]
dt[, fri_phone := grepl("fri_phone_binary_", score_name)]
dt[, fri_email := grepl("fri_email_binary_", score_name)]

# -------------------------
# Group participation frequency
# -------------------------
dt[, group_charity := fifelse(grepl("charity_binary_w", score_name), "Weekly",
                              fifelse(grepl("charity_binary_m", score_name), "Monthly", "none"))]
dt[, group_education := fifelse(grepl("edu_act_binary_w", score_name), "Weekly",
                                fifelse(grepl("edu_act_binary_m", score_name), "Monthly", "none"))]
dt[, group_sport_social := fifelse(grepl("sport_social_binary_w", score_name), "Weekly",
                                   fifelse(grepl("sport_social_binary_m", score_name), "Monthly", "none"))]
dt[, group_non_religious := fifelse(grepl("non_religious_binary_w", score_name), "Weekly",
                                    fifelse(grepl("non_religious_binary_m", score_name), "Monthly", "none"))]
dt[, group_religious := fifelse(grepl("(?<!non_)religious_binary_w", score_name, perl = TRUE), "Weekly",
                                fifelse(grepl("(?<!non_)religious_binary_m", score_name, perl = TRUE), "Monthly", "none"))]

# -------------------------
# Neighbor contact frequency
# -------------------------
dt[, neighbor_contact := fifelse(grepl("cntct_neighb_w", score_name), "Weekly",
                                 fifelse(grepl("cntct_neighb_m", score_name), "Monthly", "none"))]

# -------------------------
# Group participation types present (comma-separated list)
# -------------------------
dt[, group_participation := apply(.SD, 1, function(x) {
  types_present <- c(
    charity       = grepl("charity_binary_",        x[["score_name"]]),
    education     = grepl("edu_act_binary_",        x[["score_name"]]),
    sport_social  = grepl("sport_social_binary_",   x[["score_name"]]),
    non_religious = grepl("non_religious_binary_",  x[["score_name"]]),
    religious     = grepl("(?<!non_)religious_binary_", x[["score_name"]], perl = TRUE)
  )
  sel <- names(types_present)[types_present]
  if (length(sel) == 0) "none" else paste(sel, collapse = ",")
}), .SDcols = "score_name"]

# ------------------------------------------------------------------
# Write partitioned Parquet
#   Partitions = model_type × cf_scenario
# ------------------------------------------------------------------
cat("[INFO] Writing partitioned Parquet dataset...\n")
cat("[INFO] Output root:\n  ", parquet_root, "\n", sep = "")

# FIX #2: avoid as.data.frame() full copy; build Arrow table directly
tab <- arrow::arrow_table(dt)

arrow::write_dataset(
  tab,
  path = parquet_root,
  format = "parquet",
  partitioning = c("model_type", "cf_scenario"),
  existing_data_behavior = "overwrite"  # overwrite old dataset safely
)

cat("[OK] Done.\n")
cat("[OK] Parquet dataset written under:\n  ", parquet_root, "\n", sep = "")
cat("[OK] Example partitions look like:\n")
cat("  model_type=expanded/cf_scenario=min_obs/\n")
cat("  model_type=expanded/cf_scenario=min_max/\n")
cat("  model_type=basic/cf_scenario=min_obs/\n")
cat("  model_type=basic/cf_scenario=min_max/\n")

# Optional: quick sanity counts by partition
cat("[INFO] Sanity check counts by (model_type, cf_scenario):\n")
print(dt[, .N, by = .(model_type, cf_scenario)][order(model_type, cf_scenario)])
