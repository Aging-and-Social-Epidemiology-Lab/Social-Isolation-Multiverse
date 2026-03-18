# app.R
# Dashboard: DECLINE results (expanded × min_obs) queried from disk via DuckDB (Parquet)
# ------------------------------------------------------------------------------
# UPDATED (this revision):
# - Removes the Meeting frequency cut-off filter entirely
# - Keeps Volunteer work under Community Engagement as a simple:
#     All specifications / Included / Excluded
#   (NOT governed by group_participation)
# - Keeps precomputed samples in S3 + sample chooser/button
# - Keeps global_meta.parquet startup summary behavior
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(shiny)
  library(plotly)
  library(dplyr)
  library(duckdb)
  library(DBI)
  library(base64enc)
})

# -----------------------------
# CONFIG
# -----------------------------

# Precomputed meta (1-row parquet)
META_URL <- Sys.getenv(
  "META_URL",
  "https://multiverse-dashboard-bucket.s3.us-east-2.amazonaws.com/decline/stats/global_meta_decline.parquet"
)

# Precomputed samples root (folder)
SAMPLE_ROOT_URL <- Sys.getenv(
  "SAMPLE_ROOT_URL",
  "https://multiverse-dashboard-bucket.s3.us-east-2.amazonaws.com/decline/samples"
)

# Static reference images (full multiverse densities)
STATIC_BG_PNG <- "www/lnse_vs_pie_full_decline_expanded_minobs.png"
STATIC_BG_PNG_VOLCANO <- "www/volcano_full_decline_expanded_minobs.png"

# -----------------------------
# DuckDB helpers
# -----------------------------
open_db <- function() {
  con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  dbExecute(con, "PRAGMA threads=4;")
  dbExecute(con, "PRAGMA enable_object_cache=true;")
  con
}

ensure_httpfs <- function(con) {
  try(dbExecute(con, "INSTALL httpfs;"), silent = TRUE)
  dbExecute(con, "LOAD httpfs;")
}

read_meta <- function(con, meta_url) {
  ensure_httpfs(con)
  u <- gsub("'", "''", meta_url)
  dbGetQuery(con, sprintf("SELECT * FROM read_parquet('%s');", u))
}

sql_escape <- function(x) gsub("'", "''", x)

img_uri_png <- function(path) {
  paste0("data:image/png;base64,", base64enc::base64encode(path))
}

sample_url <- function(root_url, sample_id_int) {
  sid <- sprintf("%03d", as.integer(sample_id_int))
  paste0(root_url, "/sample_", sid, ".parquet")
}

# Create/replace a VIEW named level_sample that points at the chosen sample parquet
load_sample_view <- function(con, sample_parquet_url) {
  ensure_httpfs(con)
  u <- gsub("'", "''", sample_parquet_url)
  
  dbExecute(con, sprintf("
    CREATE OR REPLACE TEMP VIEW level_sample AS
    SELECT *
    FROM read_parquet('%s');
  ", u))
}

# -----------------------------
# PALETTE (for legend + plots)
# -----------------------------
palette <- c(
  continuous = "#1f78b4",
  tertile    = "#33a02c",
  quartile   = "#e31a1c",
  quintile   = "#ff7f00",
  median     = "#6a3d9a",
  lit        = "#000000"
)

# -----------------------------
# UI
# -----------------------------
ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      /* Buttons row: Load + Reset side-by-side, equal width (Load first) */
      .btn-row{
        display:flex;
        gap:10px;
        align-items:stretch;
        margin-top:8px;
      }
      .btn-row .btn-col{
        flex: 1 1 0;
      }
      .btn-row .btn-col .btn{
        width:100%;
      }
    "))
  ),
  
  titlePanel("Social Isolation Multiverse Browser: Decline"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      style = "padding-left: 8px; padding-right: 8px;",
      
      checkboxInput(
        "always_show_lit",
        "Always show literature-based (regardless of filters)",
        value = TRUE
      ),
      
      # Sample chooser
      numericInput(
        "sample_id",
        "Sample file (1-100)",
        value = 1,
        min = 1,
        max = 100,
        step = 1,
        width = "100%"
      ),
      
      # Load + Reset (side-by-side, same size; Load first)
      tags$div(
        class = "btn-row",
        tags$div(class = "btn-col", actionButton("load_sample", "Load")),
        tags$div(class = "btn-col", actionButton("reset", "Reset filters"))
      ),
      
      hr(),
      
      tags$div(
        tags$b("Fixed: "),
        tags$code("model_type = expanded"),
        tags$span("  |  "),
        tags$code("cf_scenario = min_obs")
      ),
      hr(),
      
      selectInput(
        "source_file", "Data source:",
        choices = c(
          "All specifications" = "All",
          "Original" = "original",
          "Literature-based" = "litbased"
        ),
        selected = "All"
      ),
      
      selectInput(
        "score_type",
        "Composite score type:",
        choices = c(
          "All specifications" = "All",
          "Continuous" = "continuous",
          "Tertile" = "tertile",
          "Quartile" = "quartile",
          "Quintile" = "quintile",
          "Median" = "median",
          "Literature-based" = "lit"
        ),
        selected = "All"
      ),
      hr(),
      
      tabsetPanel(
        tabPanel(
          "Marital & Household",
          selectInput(
            "marital_status", "Marital status:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "living_alone", "Living alone:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "living_w_partner", "Live with spouse/partner:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          )
        ),
        
        tabPanel(
          "Proximity",
          selectInput(
            "child_near", "Having any child live nearby:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "friend_near", "Having any friends nearby:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "relative_near", "Having any relatives nearby:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          )
        ),
        
        tabPanel(
          "Contact Frequency",
          selectInput(
            "contact_child", "Child contact frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "contact_family", "Relatives contact frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "contact_friends", "Friends contact frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "neighbor_contact", "Neighbor contact frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          )
        ),
        
        tabPanel(
          "Contact Mode",
          selectInput(
            "chi_meet", "Child: in-person",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "chi_phone", "Child: phone",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "chi_email", "Child: email",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          hr(),
          selectInput(
            "fam_meet", "Relatives: in-person",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "fam_phone", "Relatives: phone",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "fam_email", "Relatives: email",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          hr(),
          selectInput(
            "fri_meet", "Friends: in-person",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "fri_phone", "Friends: phone",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          selectInput(
            "fri_email", "Friends: email",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          )
        ),
        
        tabPanel(
          "Community Engagement",
          selectInput(
            "volunteer", "Volunteer work:",
            choices = c(
              "All specifications" = "All",
              "Include" = "Included",
              "Exclude" = "Excluded"
            ),
            selected = "All"
          ),
          
          selectInput(
            "group_charity", "Charity frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "group_education", "Education or Training course frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "group_sport_social", "Sport/Social/Other club frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "group_non_religious", "Non-religious organizations frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          ),
          selectInput(
            "group_religious", "Religious services frequency:",
            choices = c(
              "All specifications" = "All",
              "Weekly" = "Weekly",
              "Monthly" = "Monthly",
              "Exclude" = "none"
            ),
            selected = "All"
          )
        )
      ),
      
      hr(),
      
      fluidRow(
        column(
          6,
          numericInput("n_points", "No. Definitions", value = 50000, min = 10000, step = 10000, width = "100%")
        ),
        column(
          6,
          numericInput("rng_seed", "Seed", value = 1, min = 0, step = 1, width = "100%")
        )
      )
    ),
    
    mainPanel(
      width = 9,
      fluidRow(
        column(
          12,
          textOutput("n_matches"),
          verbatimTextOutput("delta_stats")
        )
      ),
      fluidRow(
        column(
          9,
          tabsetPanel(
            id = "main_tab",
            tabPanel("SE vs PIE", plotlyOutput("plot_se", height = "650px")),
            tabPanel("Volcano", plotlyOutput("plot_volcano", height = "650px"))
          )
        ),
        column(
          3,
          tags$div(
            style = "padding-left:20px; border-left:1px solid #ccc; height:650px; overflow-y:auto;",
            tags$h4("Legend"),
            tags$strong("Score type:"), tags$br(),
            tags$span(style = paste0("display:inline-block;width:12px;height:12px;background:", palette[["continuous"]], ";margin-right:6px;")),
            "Continuous", tags$br(),
            tags$span(style = paste0("display:inline-block;width:12px;height:12px;background:", palette[["tertile"]], ";margin-right:6px;")),
            "Binary: Top tertile = isolated", tags$br(),
            tags$span(style = paste0("display:inline-block;width:12px;height:12px;background:", palette[["quartile"]], ";margin-right:6px;")),
            "Binary: Top quartile = isolated", tags$br(),
            tags$span(style = paste0("display:inline-block;width:12px;height:12px;background:", palette[["quintile"]], ";margin-right:6px;")),
            "Binary: Top quintile = isolated", tags$br(),
            tags$span(style = paste0("display:inline-block;width:12px;height:12px;background:", palette[["median"]], ";margin-right:6px;")),
            "Binary: Above median = isolated", tags$br(),
            tags$br(),
            tags$strong("Source:"), tags$br(),
            tags$span("◯", style = "font-size:16px;color:black;margin-right:6px;"), "Original", tags$br(),
            tags$span("✖", style = "font-size:16px;color:black;margin-right:6px;"), "Literature-based",
            tags$hr(style = "margin:12px 0;"),
            
            tags$div(
              style = "font-size:12px; color:#555; margin-bottom:6px;",
              "Reference: Full Multiverse (all scores)"
            ),
            
            conditionalPanel(
              condition = "input.main_tab == 'SE vs PIE'",
              tags$img(
                src = img_uri_png(STATIC_BG_PNG),
                style = "width:100%; height:auto; display:block;"
              )
            ),
            
            conditionalPanel(
              condition = "input.main_tab == 'Volcano'",
              tags$img(
                src = img_uri_png(STATIC_BG_PNG_VOLCANO),
                style = "width:100%; height:auto; display:block;"
              )
            )
          )
        )
      )
    )
  )
)

# -----------------------------
# Server
# -----------------------------
server <- function(input, output, session) {
  
  con <- open_db()
  ensure_httpfs(con)
  
  # ---- load meta once (1-row parquet over https)
  meta <- read_meta(con, META_URL)
  if (nrow(meta) != 1) stop("global_meta.parquet did not return exactly 1 row.")
  
  # expected columns in meta (must match your precompute script)
  META_N_TOTAL <- as.integer(meta$n_total_plot_valid[1])
  META_N_ORIG  <- as.integer(meta$n_original_plot_valid[1])
  META_N_LIT   <- as.integer(meta$n_lit_plot_valid[1])
  
  # load default sample (001) on startup
  current_sample_url <- reactiveVal(sample_url(SAMPLE_ROOT_URL, 1L))
  default_u <- sample_url(SAMPLE_ROOT_URL, 1L)
  load_sample_view(con, default_u)
  
  onStop(function() {
    try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
  })
  
  # Button to load chosen sample file
  observeEvent(input$load_sample, {
    sid <- as.integer(input$sample_id)
    sid <- max(1L, min(100L, sid))
    u <- sample_url(SAMPLE_ROOT_URL, sid)
    load_sample_view(con, u)
    current_sample_url(u)
    showNotification(paste0("Loaded sample ", sprintf("%03d", sid), "."), type = "message", duration = 2)
  }, ignoreInit = TRUE)
  
  observeEvent(input$reset, {
    updateSelectInput(session, "source_file", selected = "All")
    updateSelectInput(session, "score_type", selected = "All")
    
    updateSelectInput(session, "marital_status", selected = "All")
    updateSelectInput(session, "living_alone", selected = "All")
    updateSelectInput(session, "living_w_partner", selected = "All")
    
    updateSelectInput(session, "child_near", selected = "All")
    updateSelectInput(session, "friend_near", selected = "All")
    updateSelectInput(session, "relative_near", selected = "All")
    
    updateSelectInput(session, "contact_child", selected = "All")
    updateSelectInput(session, "contact_family", selected = "All")
    updateSelectInput(session, "contact_friends", selected = "All")
    updateSelectInput(session, "neighbor_contact", selected = "All")
    
    updateSelectInput(session, "volunteer", selected = "All")
    
    updateSelectInput(session, "group_charity", selected = "All")
    updateSelectInput(session, "group_education", selected = "All")
    updateSelectInput(session, "group_sport_social", selected = "All")
    updateSelectInput(session, "group_non_religious", selected = "All")
    updateSelectInput(session, "group_religious", selected = "All")
    
    updateSelectInput(session, "chi_meet", selected = "All")
    updateSelectInput(session, "chi_phone", selected = "All")
    updateSelectInput(session, "chi_email", selected = "All")
    updateSelectInput(session, "fam_meet", selected = "All")
    updateSelectInput(session, "fam_phone", selected = "All")
    updateSelectInput(session, "fam_email", selected = "All")
    updateSelectInput(session, "fri_meet", selected = "All")
    updateSelectInput(session, "fri_phone", selected = "All")
    updateSelectInput(session, "fri_email", selected = "All")
    
    updateNumericInput(session, "n_points", value = 50000)
    updateNumericInput(session, "rng_seed", value = 1)
    updateCheckboxInput(session, "always_show_lit", value = TRUE)
  })
  
  build_where <- reactive({
    wh <- c(
      "model_type = 'expanded'",
      "cf_scenario = 'min_obs'"
    )
    
    if (!is.null(input$source_file) && input$source_file != "All") {
      wh <- c(wh, sprintf("source_file = '%s'", sql_escape(input$source_file)))
    }
    
    if (!is.null(input$score_type) && input$score_type != "All") {
      wh <- c(wh, sprintf("score_type = '%s'", sql_escape(input$score_type)))
    }
    
    if (!is.null(input$marital_status) && input$marital_status != "All")
      wh <- c(wh, sprintf("marital_status = '%s'", sql_escape(input$marital_status)))
    if (!is.null(input$living_alone) && input$living_alone != "All")
      wh <- c(wh, sprintf("living_alone = '%s'", sql_escape(input$living_alone)))
    if (!is.null(input$living_w_partner) && input$living_w_partner != "All")
      wh <- c(wh, sprintf("living_w_partner = '%s'", sql_escape(input$living_w_partner)))
    
    if (!is.null(input$child_near) && input$child_near != "All")
      wh <- c(wh, sprintf("child_near = '%s'", sql_escape(input$child_near)))
    if (!is.null(input$friend_near) && input$friend_near != "All")
      wh <- c(wh, sprintf("friend_near = '%s'", sql_escape(input$friend_near)))
    if (!is.null(input$relative_near) && input$relative_near != "All")
      wh <- c(wh, sprintf("relative_near = '%s'", sql_escape(input$relative_near)))
    
    if (!is.null(input$contact_child) && input$contact_child != "All")
      wh <- c(wh, sprintf("contact_child = '%s'", sql_escape(input$contact_child)))
    if (!is.null(input$contact_family) && input$contact_family != "All")
      wh <- c(wh, sprintf("contact_family = '%s'", sql_escape(input$contact_family)))
    if (!is.null(input$contact_friends) && input$contact_friends != "All")
      wh <- c(wh, sprintf("contact_friends = '%s'", sql_escape(input$contact_friends)))
    if (!is.null(input$neighbor_contact) && input$neighbor_contact != "All")
      wh <- c(wh, sprintf("neighbor_contact = '%s'", sql_escape(input$neighbor_contact)))
    
    if (!is.null(input$volunteer) && input$volunteer != "All")
      wh <- c(wh, sprintf("volunteer = '%s'", sql_escape(input$volunteer)))
    
    if (!is.null(input$group_charity) && input$group_charity != "All")
      wh <- c(wh, sprintf("group_charity = '%s'", sql_escape(input$group_charity)))
    if (!is.null(input$group_education) && input$group_education != "All")
      wh <- c(wh, sprintf("group_education = '%s'", sql_escape(input$group_education)))
    if (!is.null(input$group_sport_social) && input$group_sport_social != "All")
      wh <- c(wh, sprintf("group_sport_social = '%s'", sql_escape(input$group_sport_social)))
    if (!is.null(input$group_non_religious) && input$group_non_religious != "All")
      wh <- c(wh, sprintf("group_non_religious = '%s'", sql_escape(input$group_non_religious)))
    if (!is.null(input$group_religious) && input$group_religious != "All")
      wh <- c(wh, sprintf("group_religious = '%s'", sql_escape(input$group_religious)))
    
    if (!is.null(input$chi_meet)  && input$chi_meet  != "All")
      wh <- c(wh, sprintf("chi_meet  = %s", ifelse(input$chi_meet  == "Included", "TRUE", "FALSE")))
    if (!is.null(input$chi_phone) && input$chi_phone != "All")
      wh <- c(wh, sprintf("chi_phone = %s", ifelse(input$chi_phone == "Included", "TRUE", "FALSE")))
    if (!is.null(input$chi_email) && input$chi_email != "All")
      wh <- c(wh, sprintf("chi_email = %s", ifelse(input$chi_email == "Included", "TRUE", "FALSE")))
    
    if (!is.null(input$fam_meet)  && input$fam_meet  != "All")
      wh <- c(wh, sprintf("fam_meet  = %s", ifelse(input$fam_meet  == "Included", "TRUE", "FALSE")))
    if (!is.null(input$fam_phone) && input$fam_phone != "All")
      wh <- c(wh, sprintf("fam_phone = %s", ifelse(input$fam_phone == "Included", "TRUE", "FALSE")))
    if (!is.null(input$fam_email) && input$fam_email != "All")
      wh <- c(wh, sprintf("fam_email = %s", ifelse(input$fam_email == "Included", "TRUE", "FALSE")))
    
    if (!is.null(input$fri_meet)  && input$fri_meet  != "All")
      wh <- c(wh, sprintf("fri_meet  = %s", ifelse(input$fri_meet  == "Included", "TRUE", "FALSE")))
    if (!is.null(input$fri_phone) && input$fri_phone != "All")
      wh <- c(wh, sprintf("fri_phone = %s", ifelse(input$fri_phone == "Included", "TRUE", "FALSE")))
    if (!is.null(input$fri_email) && input$fri_email != "All")
      wh <- c(wh, sprintf("fri_email = %s", ifelse(input$fri_email == "Included", "TRUE", "FALSE")))
    
    paste(wh, collapse = " AND ")
  })
  
  # True when every filter is "All" (robust during initialization)
  no_filters_selected <- reactive({
    if (is.null(input$source_file) || is.null(input$score_type)) return(TRUE)
    
    is_all <- function(x) !is.null(x) && identical(x, "All")
    
    ok <- TRUE
    ok <- ok && is_all(input$source_file)
    ok <- ok && is_all(input$score_type)
    
    ok <- ok && is_all(input$marital_status)
    ok <- ok && is_all(input$living_alone)
    ok <- ok && is_all(input$living_w_partner)
    
    ok <- ok && is_all(input$child_near)
    ok <- ok && is_all(input$friend_near)
    ok <- ok && is_all(input$relative_near)
    
    ok <- ok && is_all(input$contact_child)
    ok <- ok && is_all(input$contact_family)
    ok <- ok && is_all(input$contact_friends)
    ok <- ok && is_all(input$neighbor_contact)
    
    ok <- ok && is_all(input$volunteer)
    ok <- ok && is_all(input$group_charity)
    ok <- ok && is_all(input$group_education)
    ok <- ok && is_all(input$group_sport_social)
    ok <- ok && is_all(input$group_non_religious)
    ok <- ok && is_all(input$group_religious)
    
    ok <- ok && is_all(input$chi_meet)
    ok <- ok && is_all(input$chi_phone)
    ok <- ok && is_all(input$chi_email)
    ok <- ok && is_all(input$fam_meet)
    ok <- ok && is_all(input$fam_phone)
    ok <- ok && is_all(input$fam_email)
    ok <- ok && is_all(input$fri_meet)
    ok <- ok && is_all(input$fri_phone)
    ok <- ok && is_all(input$fri_email)
    
    ok
  })
  
  # Filtered count WITHIN THE SAMPLE, optionally plus litbased
  filtered_count <- reactive({
    current_sample_url()
    where_sql <- build_where()
    
    if (isTRUE(input$always_show_lit)) {
      sql <- paste0(
        "SELECT COUNT(*) AS n_filtered
         FROM level_sample
         WHERE (", where_sql, " AND Coef IS NOT NULL)
            OR (source_file='litbased' AND Coef IS NOT NULL)"
      )
    } else {
      sql <- paste0(
        "SELECT COUNT(*) AS n_filtered
         FROM level_sample
         WHERE ", where_sql, "
           AND Coef IS NOT NULL"
      )
    }
    
    as.integer(dbGetQuery(con, sql)$n_filtered[1])
  })
  
  # Pull up to n_points FROM THE SAMPLE
  query_df <- reactive({
    current_sample_url()
    where_sql <- build_where()
    n <- as.integer(input$n_points)
    seed <- as.integer(input$rng_seed)
    
    hk_expr <- sprintf(
      "CAST(hash(score_name || '|' || score_type || '|' || source_file || '|' || '%s') AS UBIGINT)",
      sql_escape(as.character(seed))
    )
    
    if (isTRUE(input$always_show_lit)) {
      sql <- paste0(
        "WITH
         lit AS (
           SELECT score_name, score_type, source_file, Coef, se AS SE, ln_SE, neg_log10_p
           FROM level_sample
           WHERE source_file='litbased'
             AND Coef IS NOT NULL
             AND se IS NOT NULL
             AND ln_SE IS NOT NULL
             AND neg_log10_p IS NOT NULL
         ),
         lit_n AS (SELECT COUNT(*)::INTEGER AS n_lit FROM lit),
         rest AS (
           SELECT
             score_name, score_type, source_file, Coef, se AS SE, ln_SE, neg_log10_p,
             ", hk_expr, " AS hk
           FROM level_sample
           WHERE source_file <> 'litbased'
             AND ", where_sql, "
             AND Coef IS NOT NULL
             AND se IS NOT NULL
             AND ln_SE IS NOT NULL
             AND neg_log10_p IS NOT NULL
           ORDER BY hk
           LIMIT GREATEST(0, ", n, " - (SELECT n_lit FROM lit_n))
         )
         SELECT score_name, score_type, source_file, Coef, SE, ln_SE, neg_log10_p FROM lit
         UNION ALL
         SELECT score_name, score_type, source_file, Coef, SE, ln_SE, neg_log10_p FROM rest"
      )
    } else {
      sql <- paste0(
        "SELECT
           score_name,
           score_type,
           source_file,
           Coef,
           se AS SE,
           ln_SE,
           neg_log10_p
         FROM level_sample
         WHERE ", where_sql, "
           AND Coef IS NOT NULL
           AND se IS NOT NULL
           AND ln_SE IS NOT NULL
           AND neg_log10_p IS NOT NULL
         ORDER BY ", hk_expr, "
         LIMIT ", n
      )
    }
    
    dbGetQuery(con, sql)
  })
  
  # Delta summary:
  # - If no filters: use META (full universe, plot-valid)
  # - Else: compute from level_sample (within chosen sample)
  delta_stats <- reactive({
    current_sample_url()
    if (no_filters_selected()) {
      return(data.frame(
        n_rows     = META_N_TOTAL,
        n_original = META_N_ORIG,
        n_lit      = META_N_LIT,
        coef_min   = meta$coef_min[1],
        coef_mean  = meta$coef_mean[1],
        coef_q1    = meta$coef_q1[1],
        coef_med   = meta$coef_median[1],
        coef_q3    = meta$coef_q3[1],
        coef_max   = meta$coef_max[1]
      ))
    }
    where_sql <- build_where()
    
    if (isTRUE(input$always_show_lit)) {
      sql <- paste0(
        "SELECT
           COUNT(*) AS n_rows,
           SUM(CASE WHEN source_file='original' THEN 1 ELSE 0 END) AS n_original,
           SUM(CASE WHEN source_file='litbased' THEN 1 ELSE 0 END) AS n_lit,
           MIN(Coef) AS coef_min,
           AVG(Coef) AS coef_mean,
           QUANTILE_CONT(Coef, 0.25) AS coef_q1,
           QUANTILE_CONT(Coef, 0.50) AS coef_med,
           QUANTILE_CONT(Coef, 0.75) AS coef_q3,
           MAX(Coef) AS coef_max
         FROM level_sample
         WHERE (", where_sql, " AND Coef IS NOT NULL)
            OR (source_file='litbased' AND Coef IS NOT NULL)"
      )
    } else {
      sql <- paste0(
        "SELECT
           COUNT(*) AS n_rows,
           SUM(CASE WHEN source_file='original' THEN 1 ELSE 0 END) AS n_original,
           SUM(CASE WHEN source_file='litbased' THEN 1 ELSE 0 END) AS n_lit,
           MIN(Coef) AS coef_min,
           AVG(Coef) AS coef_mean,
           QUANTILE_CONT(Coef, 0.25) AS coef_q1,
           QUANTILE_CONT(Coef, 0.50) AS coef_med,
           QUANTILE_CONT(Coef, 0.75) AS coef_q3,
           MAX(Coef) AS coef_max
         FROM level_sample
         WHERE ", where_sql, "
           AND Coef IS NOT NULL"
      )
    }
    
    dbGetQuery(con, sql)
  })
  
  # ONLY show "Rows (plotted): N"
  output$n_matches <- renderText({
    n_plotted <- nrow(query_df())
    paste0("Rows (plotted): ", format(as.integer(n_plotted), big.mark=","))
  })
  
  output$delta_stats <- renderText({
    s <- delta_stats()
    if (!nrow(s)) return("")
    
    n_total   <- META_N_TOTAL
    n_plotted <- nrow(query_df())
    
    n_filtered <- if (no_filters_selected()) META_N_TOTAL else filtered_count()
    
    n_rows_i <- as.integer(s$n_rows[1])
    n_org_i  <- as.integer(s$n_original[1])
    n_lit_i  <- as.integer(s$n_lit[1])
    
    pct_filter_of_total <- if (n_total > 0) 100 * n_filtered / n_total else 0
    pct_plot_of_total   <- if (n_total > 0) 100 * n_plotted  / n_total else 0
    pct_plot_of_filter  <- if (n_filtered > 0) 100 * n_plotted / n_filtered else 0
    
    paste0(
      "Delta summary:\n",
      "Rows (filtered): ", format(n_rows_i, big.mark=","),
      " | Original: ", format(n_org_i, big.mark=","),
      " | Lit: ", format(n_lit_i, big.mark=","), "\n",
      "Mean: ", sprintf("%0.4f", s$coef_mean),
      "  Median: ", sprintf("%0.4f", s$coef_med),
      "  Min: ", sprintf("%0.4f", s$coef_min),
      "  Max: ", sprintf("%0.4f", s$coef_max),
      "  Q1: ", sprintf("%0.4f", s$coef_q1),
      "  Q3: ", sprintf("%0.4f", s$coef_q3), "\n\n",
      "Total universe: ", format(as.integer(n_total), big.mark=","), "\n",
      "Filtered: ", format(as.integer(n_filtered), big.mark=","),
      " (", sprintf("%0.2f", pct_filter_of_total), "% of total)\n",
      "Plotted: ", format(as.integer(n_plotted), big.mark=","),
      " (", sprintf("%0.2f", pct_plot_of_total), "% of total; ",
      sprintf("%0.2f", pct_plot_of_filter), "% of filtered)"
    )
  })
  
  output$plot_se <- renderPlotly({
    df <- query_df()
    if (!nrow(df)) return(plot_ly() %>% layout(title = "No data matches current filters"))
    
    plot_ly() %>%
      add_trace(
        data = df %>% filter(source_file == "original"),
        x = ~Coef, y = ~ln_SE, type = "scattergl", mode = "markers",
        color = ~score_type, colors = palette,
        marker = list(symbol = "circle", size = 7, opacity = 0.75),
        text = ~paste0(
          "<b>Score:</b> ", score_name, "<br>",
          "<b>Type:</b> ", score_type, "<br>",
          "<b>Source:</b> ", source_file, "<br>",
          "<b>PIE:</b> ", round(Coef, 3), "  <b>SE:</b> ", round(SE, 3)
        ),
        hoverinfo = "text",
        showlegend = FALSE
      ) %>%
      add_trace(
        data = df %>% filter(source_file == "litbased"),
        x = ~Coef, y = ~ln_SE, type = "scattergl", mode = "markers",
        color = ~score_type, colors = palette,
        marker = list(symbol = "x", size = 10, line = list(color = "black", width = 1), opacity = 0.9),
        text = ~paste0(
          "<b>Score:</b> ", score_name, "<br>",
          "<b>Type:</b> ", score_type, "<br>",
          "<b>Source:</b> ", source_file, "<br>",
          "<b>PIE:</b> ", round(Coef, 3), "  <b>SE:</b> ", round(SE, 3)
        ),
        hoverinfo = "text",
        showlegend = FALSE
      ) %>%
      layout(
        title = "ln(SE) vs Population Intervention Effect",
        xaxis = list(title = "Population Intervention Effect (Coef)"),
        yaxis = list(title = "ln(SE)")
      )
  })
  
  output$plot_volcano <- renderPlotly({
    df <- query_df()
    if (!nrow(df)) return(plot_ly() %>% layout(title = "No data matches current filters"))
    
    ymax <- max(df$neg_log10_p, na.rm = TRUE)
    xmin <- min(df$Coef, na.rm = TRUE)
    xmax <- max(df$Coef, na.rm = TRUE)
    
    plot_ly() %>%
      add_trace(
        data = df %>% filter(source_file == "original"),
        x = ~Coef, y = ~neg_log10_p, type = "scattergl", mode = "markers",
        color = ~score_type, colors = palette,
        marker = list(symbol = "circle", size = 7, opacity = 0.75),
        text = ~paste0(
          "<b>Score:</b> ", score_name, "<br>",
          "<b>Type:</b> ", score_type, "<br>",
          "<b>Source:</b> ", source_file, "<br>",
          "<b>PIE:</b> ", round(Coef, 3), "  <b>SE:</b> ", round(SE, 3)
        ),
        hoverinfo = "text",
        showlegend = FALSE
      ) %>%
      add_trace(
        data = df %>% filter(source_file == "litbased"),
        x = ~Coef, y = ~neg_log10_p, type = "scattergl", mode = "markers",
        color = ~score_type, colors = palette,
        marker = list(symbol = "x", size = 10, line = list(color = "black", width = 1), opacity = 0.9),
        text = ~paste0(
          "<b>Score:</b> ", score_name, "<br>",
          "<b>Type:</b> ", score_type, "<br>",
          "<b>Source:</b> ", source_file, "<br>",
          "<b>PIE:</b> ", round(Coef, 3), "  <b>SE:</b> ", round(SE, 3)
        ),
        hoverinfo = "text",
        showlegend = FALSE
      ) %>%
      layout(
        title = "Volcano: –log10(p) vs Effect",
        xaxis = list(title = "Population Intervention Effect (Coef)"),
        yaxis = list(title = "–log10(p)"),
        shapes = list(
          list(type = "line", x0 = 0, x1 = 0, y0 = 0, y1 = ymax,
               line = list(dash = "dash", color = "black")),
          list(type = "line", x0 = xmin, x1 = xmax, y0 = -log10(0.05), y1 = -log10(0.05),
               line = list(dash = "dash", color = "black"))
        )
      )
  })
}

shinyApp(ui, server)