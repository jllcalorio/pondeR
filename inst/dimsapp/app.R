# pondeR DIMS app: quality checks and preprocessing of direct-infusion mass spectrometry
# (DIMS) metabolomics data with dimsprepr, without writing code.
# Start it with pondeR::run_dims_app(). It shares its code with the pondeR app in ../app:
# the files in ../app/R are loaded first (the DIMS specs are in specs.R, the preprocessing
# helpers in workflow.R), then this file adds the DIMS pages.

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(pondeR)
})

APP_DIR <- normalizePath(file.path("..", "app"), mustWork = TRUE)
for (f in list.files(file.path(APP_DIR, "R"), pattern = "[.]R$", full.names = TRUE)) source(f, local = TRUE)
addResourcePath("pondeR-www", file.path(APP_DIR, "www"))
options(shiny.maxRequestSize = 500 * 1024^2)
ALLOW_RDS <- !isFALSE(getShinyOption("pondeR.allow_rds", TRUE))

# ---- Pages -------------------------------------------------------------------------------

dims_home <- function() {
  div(class = "container-xxl py-3",
    div(class = "hero mb-3",
      h1(class = "h3 mb-1", "DIMS metabolomics: check, preprocess, compare"),
      p(class = "text-muted mb-3",
        "Quality checks and preprocessing of direct-infusion mass spectrometry data with ", ext_link(DIMS_REPO, "dimsprepr"),
        ", following the QComics recommendations. Every step is logged and written to an R script.")),
    do.call(bslib::layout_column_wrap, c(list(width = "180px", fill = FALSE, class = "mb-3"), list(
      step_tile(1, "Load data", "Raw intensities and the sample information.", "data"),
      step_tile(2, "Check the raw data", "Missing values, QC charts, markers, outliers.", "analyze"),
      step_tile(3, "Preprocess", "Filter, correct drift, normalize, transform, scale; compare methods.", "prep"),
      step_tile(4, "Check the result", "Drift, QC precision, PCA and distributions, before and after.", "analyze"),
      step_tile(5, "Export", "Processed data, Excel, report, and the result for the pondeR app.", "results"),
      step_tile(6, "Replicate", "Log, R script and data fingerprint.", "log")))),
    uiOutput("home_status"),
    h2(class = "h5 mt-4 mb-0", "Quality checks"),
    lapply(unique(vapply(DIMS_SPECS, `[[`, "", "group")), function(g) tagList(
      div(class = "group-title", g),
      do.call(bslib::layout_column_wrap, c(list(width = "280px", fill = FALSE, heights_equal = "row"),
        unname(lapply(Filter(function(s) s$group == g, DIMS_SPECS), analysis_tile)))))))
}

map_ui <- function() {
  tagList(
    p(class = "text-muted small", "Which columns hold the sample information? Every other column is a feature (raw intensities). ",
      "The quality checks and the preprocessing use these columns; the defaults follow the Metabolomics / DIMS template."),
    div(class = "map-grid", lapply(MAP_SPEC$inputs, input_widget, ns = NS("map"))),
    uiOutput("map_summary"))
}

prep_page <- function() {
  bslib::layout_sidebar(fillable = FALSE,
    sidebar = bslib::sidebar(width = 380, title = "Preprocessing",
      radioButtons("di_src", NULL, c("Preprocess the loaded data" = "run", "Open a saved result (.rds)" = "rds")),
      conditionalPanel("input.di_src == 'run'", spec_options_ui(DI_SPEC, "Run preprocessing")),
      conditionalPanel("input.di_src == 'rds'", uiOutput("rds_ui"))),
    uiOutput("dims_main"))
}

dims_intro <- function(has_data) {
  bslib::card(
    bslib::card_header(icon("flask"), " Preprocess the raw intensities"),
    bslib::card_body(
      p(code("dimsprepr::run_DIpreprocess()"), " runs every step in order: zeros become missing values; conditioning QCs, ",
        "outliers and failed injections are removed; blank contaminants and features with too many missing values are filtered; ",
        "signal drift and batch effects are corrected with the QC injections; imprecise features are removed by their QC RSD; ",
        "then the data are normalized, imputed, transformed, filtered by variance and scaled."),
      p("Choose several normalizations or transformations to run every combination, compare them, and keep the best one. ",
        "Then check the result on the Quality checks page (Before and after preprocessing) and export it on the Results page."),
      note_box(strong("Data layout. "), DI_SPEC$data_note, " The sample information columns are set on the Data page (Sample information)."),
      if (!has_data) div(class = "alert alert-light border mt-3 mb-0", icon("circle-info"), " Load data on the Data page first.")))
}

dims_help <- function() {
  step_rows <- data.frame(
    Step = c("Zeros as missing", "Conditioning QCs, outliers", "Failed injections", "Replicates", "Blanks", "Missing values",
             "Drift and batch correction", "QC precision (RSD)", "Normalization", "Imputation", "Transformation",
             "Variance filter", "Scaling"),
    `What it does` = c("Zero intensities are treated as not detected.",
                       "Removes the first QC injections of each batch and the samples you name (More options).",
                       "Removes samples with far more missing values than the rest of their group (IQR rule).",
                       "Optionally averages the technical replicates of each subject.",
                       "With blank labels: removes contaminant features, then the blanks.",
                       "Removes features missing in more than the set proportion (within groups: the 80% rule).",
                       "Corrects intensity drift along the run and between batches with the pooled QCs (QC-RSC, GAM, LOESS) or ComBat.",
                       "Removes features whose QC relative standard deviation is at or above the limit (30% by default).",
                       "Removes dilution differences between samples: median, sum, PQN or sample factors.",
                       "Fills the remaining missing values (e.g. one fifth of the feature minimum).",
                       "Makes the intensities less skewed and their variance stable: log, glog, root, CLR or VSN.",
                       "Removes the features that vary least among the study samples.",
                       "Two scaled copies: for PCA and tests (auto scaling by default) and for PLS-DA (Pareto)."),
    check.names = FALSE)
  checks <- do.call(rbind, lapply(DIMS_SPECS, function(s) data.frame(Check = s$title, When = s$group, Shows = s$desc)))
  bslib::navset_pill_list(id = "help_tabs", widths = c(3, 9), well = FALSE,
    bslib::nav_panel("Quick start", value = "start", div(class = "help-content",
      h3("Quick start"),
      tags$ol(
        tags$li(strong("Data: "), "upload the raw data (one row per injection) or load the Metabolomics / DIMS template; on the ",
                strong("Sample information"), " tab, check which columns hold the sample ID, group, QC labels, batch and injection order."),
        tags$li(strong("Quality checks, raw data: "), "missing values, QC control charts, quality markers and the QC PCA show failed ",
                "injections, drift and outliers before anything is changed."),
        tags$li(strong("Preprocess: "), "choose the methods and run. Choose several normalizations or transformations to compare them."),
        tags$li(strong("Quality checks, before and after: "), "did drift correction tighten the QCs? How many features are precise enough?"),
        tags$li(strong("Results: "), "the Excel workbook and the report; on the Preprocess page, the processed data and the result ",
                "(.rds) for the pondeR app."),
        tags$li(strong("Log: "), "the R script repeats everything from the data file.")),
      note_box(icon("arrow-right"), " Analyse the result in the pondeR app (", code("pondeR::run_app()"), "): ",
               "Data > Open a DIMS result (.rds), then 'Analyse: DIMS preprocessing result' in PCA, PLS-DA, fold change and more."))),
    bslib::nav_panel("Data layout", value = "data", div(class = "help-content",
      h3("Data layout"),
      p("One table, one row per injection (samples, pooled QCs and blanks): the sample information first, then one column per ",
        "feature with raw intensities (numbers; empty or 0 when not detected)."),
      html_table(TEMPLATES$omics$dict),
      p(class = "small text-muted mt-2", "Columns that are neither features nor standard sample information (age, sex, a normalization ",
        "factor) go under 'Other sample information'."))),
    bslib::nav_panel("Quality checks", value = "checks", div(class = "help-content",
      h3("Quality checks"), html_table(checks),
      p(class = "small text-muted mt-2", "The raw-data checks can also be run on a stage of the preprocessing result ",
        "('Data' option). Based on QComics (González-Domínguez et al., 2024, Analytical Chemistry 96:1064)."))),
    bslib::nav_panel("Preprocessing", value = "prep", div(class = "help-content",
      h3("The preprocessing steps, in order"), html_table(step_rows),
      h4("Comparing methods"),
      p("Each normalization is combined with each transformation (and each scaling). The Preprocess page lists the combinations; ",
        "choose one under 'Combination to use' to see its tables and plots, run the checks on it and export it. The .rds file keeps all of them."))),
    bslib::nav_panel("Results and files", value = "files", div(class = "help-content",
      h3("Results and files"),
      tags$ul(
        tags$li(strong("Preprocessing result (.rds): "), "for the pondeR app (Data > Open a DIMS result) or R (", code("readRDS()"), ")."),
        tags$li(strong("Processed data: "), "one stage as CSV, or every stage in one Excel file, with the sample information."),
        tags$li(strong("Excel workbook (Results): "), "every check and preprocessing run with its settings, tables, plots and R code."),
        tags$li(strong("Report (Results): "), "the same on one web page that opens in any browser and prints to PDF."),
        tags$li(strong("Figures: "), "plot options in each sidebar, Customize above each plot, and downloads as PNG, TIFF, JPEG, PDF or SVG (600 dpi unless changed).")))),
    bslib::nav_panel("Replication and the log", value = "replicate", replicate_help()),
    bslib::nav_panel("About & citation", value = "about", div(class = "help-content",
      h3("About"),
      p("This app runs ", ext_link(DIMS_REPO, "dimsprepr"), " (preprocessing and quality checks) with the app framework of ",
        ext_link(APP_REPO, "pondeR"), ", and writes the code for you."),
      h4("How to cite"),
      p("Please cite dimsprepr and pondeR (", code('citation("dimsprepr")'), ", ", code('citation("pondeR")'),
        ") and the methods you use; the reference pages of each function list them."),
      h4("Software"), uiOutput("about_versions"),
      h4("Issues"),
      tags$ul(tags$li(ext_link(paste0(DIMS_REPO, "/issues"), "dimsprepr issues"), ": preprocessing and the checks."),
              tags$li(ext_link(paste0(APP_REPO, "/issues"), "pondeR issues"), ": the app.")))))
}

ui <- page_navbar(
  title = tags$span(class = "app-brand", icon("flask"), "pondeR DIMS"),
  id = "nav", window_title = "pondeR DIMS", theme = app_theme(),
  fillable = c("data", "analyze", "prep", "results"),
  header = app_head("pondeR-www/"),
  nav_panel("Home", value = "home", icon = icon("house"), dims_home()),
  nav_panel("Data", value = "data", icon = icon("table"), data_page(templates = "omics", map = map_ui())),
  nav_panel("Quality checks", value = "analyze", icon = icon("magnifying-glass-chart"), analyze_page(DIMS_SPECS, "Check", "Run check")),
  nav_panel("Preprocess", value = "prep", icon = icon("flask"), prep_page()),
  nav_panel(results_title(), value = "results", icon = icon("file-excel"), results_page()),
  nav_panel("Log", value = "log", icon = icon("clipboard-list"), log_page()),
  nav_spacer(),
  nav_panel("Help & About", value = "help", icon = icon("circle-question"), dims_help())
)

# ---- Server --------------------------------------------------------------------------------

server <- function(input, output, session) {
  rv <- session_values()
  map <- reactive(map_values(function(id) input[[NS("map", id)]]))
  ctx <- function(sp) {
    m <- map()
    list(data = rv$data, di = rv$di, qc = rv$qc, map = m,
         settings = if (identical(sp$group, "Raw data")) map_settings(m))
  }
  h <- core_server(input, output, session, rv, DIMS_SPECS, ctx, app = "pondeR DIMS app", prefix = "pondeR_DIMS")
  spec_server(MAP_SPEC, rv, on_run = function(v) NULL)   # fills the sample information pickers
  if (!requireNamespace("dimsprepr", quietly = TRUE))
    showNotification(tagList(strong("The dimsprepr package is not installed. "), "Install it, then restart the app: ",
                             tags$code('remotes::install_github("jllcalorio/dimsprepr")')), type = "error", duration = NULL)

  # after loading data: check the sample information
  observeEvent(h$loaded(), nav_select("data_tabs", "map"), ignoreInit = TRUE)
  output$map_summary <- renderUI({
    d <- rv$data
    if (is.null(d)) return(NULL)
    m <- map()
    feats <- setdiff(names(d), map_cols(m))
    bad <- feats[!vapply(d[feats], is.numeric, TRUE)]
    g <- if (length(m$group)) table(as.character(d[[m$group]]))
    qc <- sum(g[names(g) %in% m$qc])
    tagList(
      div(class = paste("alert py-2", if (length(bad) || !length(m$group)) "alert-warning" else "alert-success"),
        if (!length(m$group)) "Choose the group column."
        else tagList(
          strong(sprintf("%d injections: %d QC, %d blank, %d study samples", nrow(d), qc, sum(g[names(g) %in% m$blank]),
                         nrow(d) - qc - sum(g[names(g) %in% m$blank]))),
          sprintf(" (groups: %s). ", paste(setdiff(names(g), c(m$qc, m$blank)), collapse = ", ")),
          strong(sprintf("%d feature columns", length(feats))),
          if (length(bad)) sprintf(", of which %d are not numeric (%s): add them to 'Other sample information'.",
                                   length(bad), paste(utils::head(bad, 5), collapse = ", "))
          else ", all numeric.")),
      if (!length(m$qc)) div(class = "alert alert-light border py-2 small", icon("circle-info"),
                             " No QC labels: QC-based drift correction and the QC checks need them."))
  })

  # ---- Preprocessing ------------------------------------------------------------------------
  di_status <- function(run, sel) {
    di <- di_select(run$obj, sel)
    sprintf("%d samples x %d features", nrow(di$data_nonpls), ncol(di$data_nonpls))
  }
  set_di <- function(run, label, block_title = "DIMS preprocessing") {
    rec <- tryCatch(di_record(run), error = function(e) e)
    if (inherits(rec, "error")) return(h$fail("The preprocessing result could not be shown", rec))
    rv$n <- rv$n + 1
    id <- sprintf("A%02d", rv$n)
    full <- c(rec, list(id = id, spec = "dims", title = block_title, funs = "dimsprepr::run_DIpreprocess",
                        data_label = rv$data_label %||% label, time = h$now(), source = label))
    rv$results[[id]] <- full
    rv$di_rec <- full
    rv$di_run <- run
    rv$di_sel <- rec$selected
    rv$di <- di_select(run$obj, rec$selected)
    rv$di_label <- label
    rv$qc <- rv$di$parameters$qc_types %||% c("QC", "SQC", "EQC")
    h$add_block(new_block("dims", id, block_title, rec$code, info = paste(label, "-", di_status(run, rec$selected))))
    h$add_log(block_title, sprintf("%s %s: %s", id, label, di_status(run, rec$selected)))
  }
  spec_server(DI_SPEC, rv, on_run = function(v) {
    run <- tryCatch(withProgress(message = "DIMS preprocessing", detail = "This can take a minute.", value = 0.3,
                                 run_dims(v, rv$data, map())), error = function(e) e)
    if (inherits(run, "error")) {
      rv$errors$dims <- conditionMessage(run)
      return(h$add_log("Preprocessing failed", conditionMessage(run)))
    }
    rv$errors$dims <- NULL
    set_di(run, paste(rv$data_label, "(preprocessed)"))
  })
  output$rds_ui <- renderUI({
    if (!ALLOW_RDS) return(div(class = "alert alert-light border small", "Opening .rds files is turned off on this server."))
    tagList(fileInput("rds", NULL, accept = ".rds", placeholder = "A saved run_DIpreprocess() result"),
            div(class = "form-text", icon("shield-halved"), " Only open .rds files you trust: R objects can contain code."))
  })
  observeEvent(input$rds, {
    req(ALLOW_RDS)
    f <- input$rds
    obj <- tryCatch(readRDS(f$datapath), error = function(e) e)
    if (inherits(obj, "error") || !is_di(obj))
      return(h$fail("Not a preprocessing result", "The .rds file does not hold a dimsprepr::run_DIpreprocess() result."))
    multi <- inherits(obj, "run_DIpreprocess_multi")
    code <- c(sprintf("# Saved preprocessing result: %s, in the working directory (file MD5 %s)", f$name, unname(tools::md5sum(f$datapath))),
              sprintf('%s <- readRDS("%s")', if (multi) "di_all" else "di", f$name))
    set_di(list(obj = obj, multi = multi, code = code, messages = character(), warnings = character(),
                settings = data.frame(Setting = "File", Value = f$name)), f$name, "DIMS preprocessing result (opened)")
  })
  observeEvent(input$di_comb, {
    run <- rv$di_run
    req(run, run$multi, !identical(input$di_comb, rv$di_sel))
    sel <- input$di_comb
    rec <- tryCatch(di_record(run, sel), error = function(e) e)
    if (inherits(rec, "error")) return(h$fail("The combination could not be used", rec))
    full <- utils::modifyList(rv$di_rec, rec[c("tables", "plots", "code", "warnings", "selected", "steps", "plot_src", "code_head")])
    full$env <- rec$env
    full$notes <- rec$notes
    rv$di_rec <- full
    if (!is.null(rv$results[[full$id]])) rv$results[[full$id]] <- full
    rv$di_sel <- sel
    rv$di <- run$obj[[sel]]
    h$add_block(new_block("dims", paste0(full$id, "-", sel), paste("Use preprocessing combination", sel),
                          sprintf('di <- di_all[["%s"]]', sel)))
    h$add_log("Combination chosen", sprintf("%s: %s (%s)", full$id, sel, di_status(run, sel)))
  })
  output$di_download <- downloadHandler(function() sprintf("dimsprepr_result_%s.rds", h$stamp()), function(file) {
    saveRDS(rv$di_run$obj, file)
    h$add_log("Result saved (.rds)", rv$di_label)
  })
  output$stage_csv <- downloadHandler(function() sprintf("dims_%s_%s.csv", input$stage_pick, h$stamp()), function(file) {
    utils::write.csv(di_stage(rv$di, input$stage_pick), file, row.names = FALSE, na = "")
    h$add_log("Processed data saved", sprintf("%s (%s), CSV", input$stage_pick, rv$di_sel %||% "di"))
  })
  output$stage_xlsx <- downloadHandler(function() sprintf("dims_processed_data_%s.xlsx", h$stamp()), function(file) {
    withProgress(message = "Writing the processed data...", value = 0.3, stages_workbook(file, rv$di))
    h$add_log("Processed data saved", sprintf("every stage (%s), Excel", rv$di_sel %||% "di"))
  })
  observeEvent(input$di_check, {
    updateSelectizeInput(session, "analysis", selected = "ba_rsd")
    nav_select("nav", "analyze")
  })

  output$dims_main <- renderUI({
    if (!requireNamespace("dimsprepr", quietly = TRUE))
      return(div(class = "alert alert-warning", strong("The dimsprepr package is not installed. "),
                 "Install it, then restart the app: ", tags$code('remotes::install_github("jllcalorio/dimsprepr")')))
    err <- rv$errors$dims
    run <- rv$di_run
    tagList(
      if (!is.null(err)) div(class = "alert alert-danger", strong("Preprocessing could not run: "), err),
      if (is.null(run)) dims_intro(!is.null(rv$data))
      else {
        di <- rv$di
        dims <- di$dimensions
        tagList(
          layout_column_wrap(width = "200px", fill = FALSE, class = "mb-3 dims-boxes",
            value_box("Samples", sprintf("%d -> %d", dims$Samples[1], nrow(di$data_nonpls)), showcase = icon("vials"), theme = "primary", showcase_layout = "top right"),
            value_box("Features", sprintf("%d -> %d", dims$Features[1], ncol(di$data_nonpls)), showcase = icon("chart-line"), showcase_layout = "top right"),
            value_box("Failed injections removed", length(di$samples_removed), showcase = icon("ban"), showcase_layout = "top right"),
            value_box("Run time", sprintf("%.1f s", attr(run$obj, "elapsed_seconds") %||% di$elapsed_seconds %||% NA), showcase = icon("stopwatch"), showcase_layout = "top right")),
          card(card_body(fillable = FALSE, class = "d-flex flex-wrap align-items-end gap-3",
            if (run$multi) div(selectInput("di_comb", "Combination to use", di_ok(run$obj), selected = rv$di_sel), class = "mb-n3"),
            div(class = "small text-muted flex-grow-1", rv$di_label, br(),
                "The checks, the processed data and the .rds file use this result."),
            downloadButton("di_download", "Save the result (.rds)", class = "btn-outline-primary"),
            actionButton("di_check", "Check the result", icon = icon("magnifying-glass-chart"), class = "btn-primary"))),
          card(card_header(icon("table"), " Processed data"),
            card_body(fillable = FALSE, class = "d-flex flex-wrap align-items-end gap-3",
              div(class = "mb-n3", selectInput("stage_pick", "Stage", di_stages(di), width = "320px")),
              downloadButton("stage_csv", "This stage (.csv)", class = "btn-outline-primary"),
              downloadButton("stage_xlsx", "Every stage (.xlsx)", class = "btn-outline-primary"),
              span(class = "small text-muted", "With the sample information. 'Final NONPLS' is what PCA and the tests use."))),
          result_ui(rv$di_rec, "dm", session, h$fig))
      })
  })

  # ---- Home ---------------------------------------------------------------------------------
  output$home_status <- renderUI({
    d <- rv$data
    layout_column_wrap(width = "230px", fill = FALSE,
      value_box("Data", if (is.null(d)) "Not loaded" else sprintf("%d x %d", nrow(d), ncol(d)),
                if (!is.null(d)) span(class = "small", rv$data_label) else actionLink("home_data", "Load data"),
                showcase = icon("table"), theme = if (is.null(d)) "light" else "primary"),
      value_box("Preprocessing", if (is.null(rv$di)) "Not run" else sprintf("%d x %d", nrow(rv$di$data_nonpls), ncol(rv$di$data_nonpls)),
                span(class = "small", if (is.null(rv$di)) "Preprocess page" else rv$di_sel %||% "samples x features"),
                showcase = icon("flask"), theme = if (is.null(rv$di)) "light" else "primary"),
      value_box("Results", length(rv$results), span(class = "small", "checks and preprocessing runs"),
                showcase = icon("file-excel"), theme = if (length(rv$results)) "primary" else "light"))
  })
}

shinyApp(ui, server)
