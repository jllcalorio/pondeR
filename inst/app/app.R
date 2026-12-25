# pondeR app: data analysis with pondeR without writing code.
# Start it with pondeR::run_app(). The files in R/ are loaded automatically:
#   helpers.R  reading data, fingerprint, templates, code generation, Excel, report
#   specs.R    the analyses: inputs, the calls they make, what they show (and the DIMS app's)
#   workflow.R DIMS preprocessing results, data changes, the R script and the log
#   widgets.R  input widgets, the analysis module, the result view
#   server.R   server logic shared with the DIMS app (../dimsapp, pondeR::run_dims_app())
#   pages.R    page layouts and help text

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(pondeR)
})

options(shiny.maxRequestSize = 200 * 1024^2)
ALLOW_RDS <- !isFALSE(getShinyOption("pondeR.allow_rds", TRUE))

ui <- page_navbar(
  title = tags$span(class = "app-brand", icon("chart-simple"), "pondeR"),
  id = "nav", window_title = "pondeR", theme = app_theme(),
  # pages with a sidebar fill the window, so the sidebar and the main area scroll separately
  fillable = c("data", "analyze", "results"),
  header = app_head(),
  nav_panel("Home", value = "home", icon = icon("house"), home_page()),
  nav_panel("Data", value = "data", icon = icon("table"), data_page(rds = TRUE)),
  nav_panel("Analyze", value = "analyze", icon = icon("chart-column"), analyze_page(SPECS)),
  nav_panel(results_title(), value = "results", icon = icon("file-excel"), results_page()),
  nav_panel("Log", value = "log", icon = icon("clipboard-list"), log_page()),
  nav_spacer(),
  nav_panel("Help & About", value = "help", icon = icon("circle-question"), help_page())
)

server <- function(input, output, session) {
  rv <- session_values()
  h <- core_server(input, output, session, rv, SPECS, ctx = function(sp) list(data = rv$data, di = rv$di, qc = rv$qc))

  # ---- A DIMS preprocessing result (.rds) from the DIMS app ----------------------------------
  di_status <- function(di) sprintf("%d samples x %d features", nrow(di$data_nonpls), ncol(di$data_nonpls))
  output$rds_ui <- renderUI({
    if (!ALLOW_RDS) return(div(class = "alert alert-light border small", "Opening .rds files is turned off on this server."))
    tagList(fileInput("rds", NULL, accept = ".rds", placeholder = "A saved run_DIpreprocess() result"),
            div(class = "form-text mt-n2 mb-2", "Made with the DIMS app (", code("pondeR::run_dims_app()"), ") or in R. ",
                icon("shield-halved"), " Only open .rds files you trust: R objects can contain code."))
  })
  observeEvent(input$rds, {
    req(ALLOW_RDS)
    f <- input$rds
    obj <- tryCatch(readRDS(f$datapath), error = function(e) e)
    if (inherits(obj, "error") || !is_di(obj))
      return(h$fail("Not a preprocessing result", "The .rds file does not hold a dimsprepr::run_DIpreprocess() result."))
    multi <- inherits(obj, "run_DIpreprocess_multi")
    if (multi && !length(di_ok(obj))) return(h$fail("Not a usable preprocessing result", "Every method combination in the file failed."))
    rv$di_run <- list(obj = obj, multi = multi)
    rv$di_sel <- if (multi) di_ok(obj)[1]
    rv$di <- di_select(obj, rv$di_sel)
    rv$di_label <- f$name
    rv$qc <- rv$di$parameters$qc_types %||% c("QC", "SQC", "EQC")
    rv$nd <- rv$nd + 1
    h$add_block(new_block("dims", paste0("D", rv$nd), "DIMS preprocessing result (opened)",
      c(sprintf("# Saved preprocessing result: %s, in the working directory (file MD5 %s)", f$name, unname(tools::md5sum(f$datapath))),
        sprintf('%s <- readRDS("%s")', if (multi) "di_all" else "di", f$name),
        if (multi) sprintf('di <- di_all[["%s"]]', rv$di_sel)),
      info = paste(f$name, "-", di_status(rv$di))))
    h$add_log("DIMS result opened", sprintf("%s: %s", f$name, di_status(rv$di)))
    for (sp in Filter(function(s) isTRUE(s$di), SPECS)) updateRadioButtons(session, NS(sp$id, "src"), selected = "di")
    showNotification(sprintf("Opened %s: %s. Analyses that accept it are set to use it.", f$name, di_status(rv$di)), type = "message")
  })
  output$di_box <- renderUI({
    di <- rv$di
    if (is.null(di)) return(NULL)
    run <- rv$di_run
    div(class = "alert alert-info d-flex flex-wrap align-items-center gap-3 py-2",
      icon("flask"),
      div(class = "flex-grow-1", strong("DIMS preprocessing result: "), rv$di_label, " (", di_status(di), "). ",
          span(class = "small", "Analyses with 'Analyse: DIMS preprocessing result' use it.")),
      if (isTRUE(run$multi)) div(class = "mb-n3", selectInput("di_comb", NULL, di_ok(run$obj), selected = rv$di_sel, width = "260px")))
  })
  observeEvent(input$di_comb, {
    run <- rv$di_run
    req(run, run$multi, !identical(input$di_comb, rv$di_sel))
    rv$di_sel <- input$di_comb
    rv$di <- run$obj[[input$di_comb]]
    rv$nd <- rv$nd + 1
    h$add_block(new_block("dims", paste0("D", rv$nd), paste("Use preprocessing combination", input$di_comb),
                          sprintf('di <- di_all[["%s"]]', input$di_comb)))
    h$add_log("Combination chosen", sprintf("%s (%s)", input$di_comb, di_status(rv$di)))
  })

  # ---- Home ---------------------------------------------------------------------------------
  output$home_status <- renderUI({
    d <- rv$data
    layout_column_wrap(width = "230px", fill = FALSE,
      value_box("Data", if (is.null(d)) "Not loaded" else sprintf("%d x %d", nrow(d), ncol(d)),
                if (!is.null(d)) span(class = "small", rv$data_label) else actionLink("home_data", "Load data"),
                showcase = icon("table"), theme = if (is.null(d)) "light" else "primary"),
      value_box("DIMS preprocessing result", if (is.null(rv$di)) "None" else sprintf("%d x %d", nrow(rv$di$data_nonpls), ncol(rv$di$data_nonpls)),
                span(class = "small", if (is.null(rv$di)) "Optional: from the DIMS app" else rv$di_sel %||% rv$di_label),
                showcase = icon("flask"), theme = if (is.null(rv$di)) "light" else "primary"),
      value_box("Results", length(rv$results), span(class = "small", "in the Excel workbook and the report"),
                showcase = icon("file-excel"), theme = if (length(rv$results)) "primary" else "light"))
  })
}

shinyApp(ui, server)
