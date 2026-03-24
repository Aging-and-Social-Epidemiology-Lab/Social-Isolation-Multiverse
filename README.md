INTO THE SOCIAL ISOLATION MULTIVERSE
Replication Code and Interactive Dashboard

==================================================

OVERVIEW

This repository contains the replication code and interactive dashboard for:

Into the Social Isolation Multiverse: Evaluating How Operational Definitions Influence Estimates of a Hypothetical Social Isolation Intervention on Cognitive Aging

==================================================

REPOSITORY STRUCTURE

The repository contains two main components:

- code/ : analysis pipeline scripts
- dashboard/ :
  - code/ : dashboard data preparation scripts
  - shiny_app_level/ : Shiny app for cognitive level results
  - shiny_app_decline/ : Shiny app for cognitive decline results

==================================================

DATA AVAILABILITY

All analyses use data from the Health and Retirement Study (HRS), a nationally representative longitudinal study of U.S. adults aged 50 and older.

- HRS data are available upon application: https://hrs.isr.umich.edu
- Researchers must obtain the same HRS data releases to reproduce results
- This repository contains code only (no individual-level data)

==================================================

SOFTWARE REQUIREMENTS

Analyses were conducted in R (version 4.4.0) on a shared computing cluster.

Required packages include:
- tidyverse
- shiny
- arrow
- lme4
- survey

==================================================

PART 1: ANALYSIS PIPELINE

The analysis pipeline is organized into numbered stages. Run stages in order.

PIPELINE STRUCTURE

code/
├── 01_data_prep/
│   └── 01-build_analytic_dataset.R
│
├── 02_score_generation/
│   ├── 02A-generate_score_combos.R
│   ├── 02B-prepare_scoring_data.R
│   ├── 02C-compute_multiverse_scores.R
│   └── 02D-compute_literature_scores.R
│
├── 03_main_analysis/
│   ├── main_analysis_config.R
│   ├── main_analysis_helpers.R
│   ├── 03A-analyze_cognitive_level.R
│   ├── 03B-analyze_cognitive_decline.R
│   └── 03C-check_results.R
│
├── 04_results/
│   ├── 04A-process_results.R
│   ├── 04B-plot_main_results.R
│   ├── 04C-extract_and_tables.R
│   └── 04D-create_flowcharts.R
│
├── 05_sensitivity_analysis/
│   ├── 05A-compute_IPW_scores.R
│   ├── 05B-estimate_IPW_weights.R
│   ├── 05C-analyze_IPW_weighted.R
│   ├── 05D-process_IPW_results.R
│   └── 05E-generate_IPW_figures.R
│
├── 06_specification_analysis/
│   ├── 06A-analyze_specifications.R
│   └── 06B-specification_analysis_figures.R
│
└── utils/
    ├── io_helpers.R
    └── plotting_themes.R

--------------------------------------------------

ANALYSIS WORKFLOW

1. Run 01-build_analytic_dataset.R
2. Run all scripts in 02_score_generation/
3. Run 03A and 03B, then 03C-check_results.R
4. Run 04_results/
5. Run 05_sensitivity_analysis/
6. Run 06_specification_analysis/

==================================================

PART 2: INTERACTIVE DASHBOARD

dashboard/

- code/ :
  - compute_stats.R
  - compute_stats_decline.R
  - lookup_parquet_level.R
  - lookup_parquet_level.sh
  - lookup_parquet_decline.R
  - lookup_parquet_decline.sh
  - random_samples.R
  - random_sampled_decline.R
  - static_view.R
  - static_view_decline.R

- shiny_app_level/
- shiny_app_decline/

--------------------------------------------------

RUNNING THE DASHBOARD (BROWSER)

Level:
https://aphil.shinyapps.io/level-dashboard/

Decline:
https://aphil.shinyapps.io/decline-dashboard/

--------------------------------------------------

RUNNING LOCALLY

shiny::runApp("dashboard/shiny_app_level")
shiny::runApp("dashboard/shiny_app_decline")

==================================================

CONFIGURATION SYSTEM

config/paths.yml
config/analysis_params.yml
config/scc_env.sh

==================================================

CONTACT

For questions about code or dashboard, contact the corresponding author.

HRS data:
https://hrs.isr.umich.edu
