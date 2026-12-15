# pondeR app: data analysis with pondeR (and dimsprepr) without writing code.
# Start it with pondeR::run_app(). The files in R/ are loaded automatically:
#   helpers.R  reading data, fingerprint, templates, code generation, Excel
#   specs.R    the analyses: inputs, the calls they make, what they show
#   workflow.R DIMS preprocessing, data changes, the R script and the log
#   widgets.R  input widgets, the analysis module, the result view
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
  fillable = c("data", "dims", "analyze", "results"),
  header = tagList(
    useBusyIndicators(),
    tags$head(tags$link(rel = "icon", type = "image/svg+xml", href = "favicon.svg"),
              tags$link(rel = "stylesheet", href = "app.css"), tags$script(src = "app.js"))),
  nav_panel("Home", value = "home", icon = icon("house"), home_page()),
  nav_panel("Data", value = "data", icon = icon("table"), data_page()),
  nav_panel("DIMS preprocessing", value = "dims", icon = icon("flask"), dims_page()),
  nav_panel("Analyze", value = "analyze", icon = icon("chart-column"), analyze_page()),
  nav_panel(tags$span("Results", textOutput("n_results", inline = TRUE,
                                            container = function(...) tags$span(class = "badge rounded-pill text-bg-primary ms-1", ...))),
            value = "results", icon = icon("file-excel"), results_page()),
  nav_panel("Log", value = "log", icon = icon("clipboard-list"), log_page()),
  nav_spacer(),
  nav_panel("Help & About", value = "help", icon = icon("circle-question"), help_page())
)

server <- function(input, output, session) {
  rv <- reactiveValues(
    data = NULL, data_label = NULL, md5 = NULL, src = NULL, rd = NULL,     # data
    di = NULL, di_run = NULL, di_rec = NULL, di_sel = NULL, di_label = NULL, # DIMS preprocessing
    qc = c("QC", "SQC", "EQC"),
    blocks = list(), results = list(), n = 0, nd = 0, nc = 0,               # script blocks, results
    log = data.frame(Time = character(), Event = character(), Details = character()),
    errors = list(), shown = list())

  now <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  stamp <- function() format(Sys.time(), "%Y%m%d-%H%M")
  add_log <- function(event, details = "") {
    rv$log <- rbind(isolate(rv$log), data.frame(Time = now(), Event = event, Details = details))
  }
  add_block <- function(b) rv$blocks <- c(isolate(rv$blocks), list(b))
  fail <- function(what, e) {
    msg <- if (inherits(e, "condition")) conditionMessage(e) else as.character(e)
    showNotification(tagList(strong(what), br(), msg), type = "error", duration = 12)
    add_log(what, msg)
    invisible(FALSE)
  }
  add_log("App started", sprintf("pondeR %s, dimsprepr %s, %s", pkg_version("pondeR"), pkg_version("dimsprepr"), R.version.string))

  # ---- Navigation --------------------------------------------------------------------------
  observeEvent(input$goto_page, nav_select("nav", input$goto_page))
  observeEvent(input$goto_analysis, {
    updateSelectizeInput(session, "analysis", selected = input$goto_analysis)
    nav_select("nav", "analyze")
  })
  observeEvent(input$analysis, nav_select("opts", input$analysis))
  observeEvent(input$goto_results, nav_select("nav", "results"))
  observeEvent(input$goto_data, nav_select("nav", "data"))
  observeEvent(input$dims_tpl, { nav_select("nav", "data"); nav_select("data_tabs", "templates") })

  # ---- Data ------------------------------------------------------------------------------------
  na_codes <- function() unique(c("", trimws(strsplit(input$na %||% "", ",")[[1]])))

  # src: kind ("file", "url" or "tpl"), path, name (written in the code), label
  load_data <- function(src, sheet = NULL, defaults = FALSE) {
    rd <- tryCatch(
      if (defaults) read_data(src$path, src$name, sheet = sheet)
      else read_data(src$path, src$name, sheet = sheet, sep = input$sep, dec = input$dec, na = na_codes()),
      error = function(e) e)
    if (inherits(rd, "error")) return(fail("The data could not be read", rd))
    md5 <- fingerprint(rd$data)
    rv$nd <- rv$nd + 1
    blk <- new_block("data", paste0("D", rv$nd), paste("Data:", src$label), data_code(rd, src, md5),
                     info = c(paste("Source:", src$where), sprintf("%d rows x %d columns; fingerprint %s", nrow(rd$data), ncol(rd$data), md5)))
    b <- rv$blocks
    # nothing was done with the previous data: replace them in the script
    if (length(b) && identical(b[[length(b)]]$type, "data")) b[[length(b)]] <- blk else b <- c(b, list(blk))
    rv$blocks <- b
    rv$data <- rd$data; rv$rd <- rd; rv$src <- src; rv$md5 <- md5; rv$data_label <- src$label
    updateSelectInput(session, "sheet", choices = rd$sheets %||% character(0), selected = rd$sheet)
    add_log("Data loaded", sprintf("%s: %d rows x %d columns (fingerprint %s)", src$label, nrow(rd$data), ncol(rd$data), md5))
    showNotification(sprintf("Loaded %s: %d rows, %d columns.", src$label, nrow(rd$data), ncol(rd$data)), type = "message")
    invisible(TRUE)
  }

  observeEvent(input$file, {
    f <- input$file
    load_data(list(kind = "file", path = f$datapath, name = f$name, label = f$name, where = paste("file", f$name)))
  })
  observeEvent(input$load_url, {
    req(nzchar(trimws(input$url)))
    dl <- tryCatch(withProgress(message = "Downloading the data...", download_data(input$url)), error = function(e) e)
    if (inherits(dl, "error")) return(fail("The link could not be loaded", dl))
    host <- sub("^https://([^/]+).*$", "\\1", dl$url)
    load_data(list(kind = "url", path = dl$path, name = as.name("data_file"), url = dl$url, ext = dl$ext,
                   label = paste0(if (grepl("docs.google.com", host, fixed = TRUE)) "Google Sheet" else host, " (link)"),
                   where = dl$url))
  })
  load_template <- function(id) {
    nm <- paste0(template_file(id), ".csv")
    load_data(list(kind = "tpl", id = id, path = template_csv(id), name = nm, label = nm,
                   where = sprintf("template '%s'", TEMPLATES[[id]]$title)), defaults = TRUE)
  }
  observeEvent(input$load_tpl, load_template(input$tpl))
  observeEvent(input$sheet, {
    req(rv$rd, rv$src, nzchar(input$sheet))
    if (!identical(input$sheet, rv$rd$sheet)) load_data(rv$src, input$sheet)
  }, ignoreInit = TRUE)
  observeEvent(input$reload, {
    if (is.null(rv$src)) return(showNotification("Load data first.", type = "warning"))
    load_data(rv$src, input$sheet)
  })

  show_template <- function(id) {
    tp <- TEMPLATES[[id]]
    ex <- utils::head(tp$make(), 6)
    showModal(modalDialog(title = tp$title, size = "xl", easyClose = TRUE,
      p(tp$desc), h6("First rows"), html_table(ex), h6(class = "mt-3", "Columns"), html_table(tp$dict),
      footer = tagList(downloadButton(paste0("tplcsvm_", id), "CSV", class = "btn-outline-secondary"),
                       downloadButton(paste0("tplxlsxm_", id), "Excel", class = "btn-outline-secondary"),
                       actionButton(paste0("tplusem_", id), "Load this template", class = "btn-primary"),
                       modalButton("Close"))))
  }
  for (id in names(TEMPLATES)) local({
    id <- id
    csv <- downloadHandler(function() paste0(template_file(id), ".csv"), function(file) template_csv(id, file))
    xlsx <- downloadHandler(function() paste0(template_file(id), ".xlsx"), function(file) template_xlsx(id, file))
    output[[paste0("tplcsv_", id)]] <- csv
    output[[paste0("tplcsvm_", id)]] <- csv
    output[[paste0("tplxlsx_", id)]] <- xlsx
    output[[paste0("tplxlsxm_", id)]] <- xlsx
    observeEvent(input[[paste0("tplview_", id)]], show_template(id))
    use <- function() { removeModal(); if (isTRUE(load_template(id))) nav_select("data_tabs", "preview") }
    observeEvent(input[[paste0("tpluse_", id)]], use())
    observeEvent(input[[paste0("tplusem_", id)]], use())
  })

  check <- reactive(if (!is.null(rv$data)) data_check(rv$data))

  output$data_boxes <- renderUI({
    d <- rv$data
    if (is.null(d)) return(div(class = "alert alert-light border", icon("circle-info"),
                               " No data yet: upload a file, paste a link or load a template (left)."))
    issues <- sum(nzchar(check()$Notes))
    layout_column_wrap(width = "210px", fill = FALSE, class = "mb-3 data-boxes",
      value_box("Data", span(class = "value-sm", rv$data_label), showcase = icon("file-lines"), theme = "primary",
                showcase_layout = "top right"),
      value_box("Rows x columns", sprintf("%s x %s", format(nrow(d), big.mark = ","), format(ncol(d), big.mark = ",")),
                showcase = icon("table-cells"), showcase_layout = "top right"),
      value_box("Missing cells", sprintf("%.1f%%", 100 * mean(is.na(d))), showcase = icon("circle-half-stroke"),
                showcase_layout = "top right"),
      value_box("Columns with notes", issues, actionLink("goto_vars", if (issues) "See Variables & checks" else "No problems found"),
                showcase = icon(if (issues) "triangle-exclamation" else "circle-check"),
                theme = if (issues) "warning" else "success", showcase_layout = "top right"))
  })
  observeEvent(input$goto_vars, nav_select("data_tabs", "vars"))

  output$data_preview_ui <- renderUI({
    if (is.null(rv$data)) return(p(class = "text-muted", "The data will appear here."))
    tagList(if (ncol(rv$data) > 200) p(class = "small text-muted", sprintf("Showing the first 200 of %d columns.", ncol(rv$data))),
            DT::DTOutput("data_preview"))
  })
  output$data_preview <- DT::renderDT({
    d <- rv$data
    req(d)
    if (ncol(d) > 200) d <- d[, 1:200]
    DT::datatable(d, rownames = FALSE, filter = "top", selection = "none", class = "compact stripe hover",
                  fillContainer = FALSE, options = list(pageLength = 15, lengthMenu = c(15, 50, 100), scrollX = TRUE))
  }, server = TRUE)

  output$data_check <- DT::renderDT({
    ck <- check()
    req(ck)
    DT::formatStyle(dt_table(ck, page = 25), "Notes", target = "row",
                    backgroundColor = DT::styleEqual("", "transparent", default = "#FFF4E5"))
  })

  observe(updateSelectizeInput(session, "conv_cols", choices = names(rv$data), selected = character(0)))

  do_prep <- function(cl, what) {
    r <- tryCatch(apply_prep(rv$data, cl), error = function(e) e)
    if (inherits(r, "error")) return(fail("The data could not be changed", r))
    na_new <- sum(is.na(r$data)) - sum(is.na(rv$data))
    md5 <- fingerprint(r$data)
    rv$nc <- rv$nc + 1
    add_block(new_block("prep", paste0("C", rv$nc), paste("Data change:", what),
                        c(fmt_call(cl), sprintf('check_data(data, "%s")', md5)), info = paste("fingerprint", md5)))
    rv$data <- r$data
    rv$md5 <- md5
    add_log("Data changed", paste0(what, if (na_new > 0) sprintf(" (%d values became missing)", na_new)))
    if (na_new > 0) showNotification(sprintf("%d values could not be converted and are now missing.", na_new),
                                     type = "warning", duration = 10)
  }
  observeEvent(input$conv_apply, {
    req(rv$data, length(input$conv_cols))
    to <- c(factor = "categorical", numeric = "numeric", character = "text")[[input$conv_to]]
    do_prep(prep_call(input$conv_to, input$conv_cols), sprintf("%s made %s", paste(input$conv_cols, collapse = ", "), to))
  })
  output$trim_ui <- renderUI({
    ck <- check()
    n <- if (!is.null(ck)) sum(grepl("leading/trailing spaces", ck$Notes)) else 0
    if (!n) return(NULL)
    div(class = "alert alert-warning d-flex align-items-center gap-2 py-2", icon("scissors"),
        sprintf("%d text column(s) have values with leading or trailing spaces, which split categories.", n),
        actionButton("trim", "Remove the spaces", class = "btn-sm btn-warning ms-auto"))
  })
  observeEvent(input$trim, do_prep(prep_call("trim"), "spaces removed from text values"))

  # ---- DIMS preprocessing --------------------------------------------------------------------
  di_status <- function(run, sel) {
    di <- di_select(run$obj, sel)
    sprintf("%d samples x %d features", nrow(di$data_nonpls), ncol(di$data_nonpls))
  }
  set_di <- function(run, label, block_title = "DIMS preprocessing") {
    rec <- tryCatch(di_record(run), error = function(e) e)
    if (inherits(rec, "error")) return(fail("The preprocessing result could not be shown", rec))
    rv$n <- rv$n + 1
    id <- sprintf("A%02d", rv$n)
    full <- c(rec, list(id = id, spec = "dims", title = block_title, funs = "dimsprepr::run_DIpreprocess",
                        data_label = rv$data_label %||% label, time = now(), source = label))
    rv$results[[id]] <- full
    rv$di_rec <- full
    rv$di_run <- run
    rv$di_sel <- rec$selected
    rv$di <- di_select(run$obj, rec$selected)
    rv$di_label <- label
    rv$qc <- rv$di$parameters$qc_types %||% c("QC", "SQC", "EQC")
    add_block(new_block("dims", id, block_title, rec$code, info = paste(label, "-", di_status(run, rec$selected))))
    add_log(block_title, sprintf("%s %s: %s", id, label, di_status(run, rec$selected)))
    for (sp in Filter(function(s) isTRUE(s$di), SPECS)) updateRadioButtons(session, NS(sp$id, "src"), selected = "di")
  }
  spec_server(DI_SPEC, rv, on_run = function(v) {
    run <- tryCatch(withProgress(message = "DIMS preprocessing", detail = "This can take a minute.", value = 0.3,
                                 run_dims(v, rv$data)), error = function(e) e)
    if (inherits(run, "error")) {
      rv$errors$dims <- conditionMessage(run)
      return(add_log("Preprocessing failed", conditionMessage(run)))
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
      return(fail("Not a preprocessing result", "The .rds file does not hold a dimsprepr::run_DIpreprocess() result."))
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
    if (inherits(rec, "error")) return(fail("The combination could not be used", rec))
    full <- utils::modifyList(rv$di_rec, rec[c("tables", "plots", "code", "warnings", "selected", "steps", "plot_src", "code_head")])
    full$env <- rec$env
    full$notes <- rec$notes
    rv$di_rec <- full
    if (!is.null(rv$results[[full$id]])) rv$results[[full$id]] <- full
    rv$di_sel <- sel
    rv$di <- run$obj[[sel]]
    add_block(new_block("dims", paste0(full$id, "-", sel), paste("Use preprocessing combination", sel),
                        sprintf('di <- di_all[["%s"]]', sel)))
    add_log("Combination chosen", sprintf("%s: %s (%s)", full$id, sel, di_status(run, sel)))
  })
  output$di_download <- downloadHandler(function() sprintf("dimsprepr_result_%s.rds", stamp()),
                                        function(file) saveRDS(rv$di_run$obj, file))
  observeEvent(input$di_analyze, nav_select("nav", "analyze"))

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
          card(card_body(class = "d-flex flex-wrap align-items-end gap-3",
            if (run$multi) div(selectInput("di_comb", "Combination to analyse", di_ok(run$obj), selected = rv$di_sel),
                               class = "mb-n3"),
            div(class = "small text-muted flex-grow-1", rv$di_label, br(),
                "Analyses use this result when 'Analyse' is set to 'DIMS preprocessing result'."),
            downloadButton("di_download", "Save the result (.rds)", class = "btn-outline-primary"),
            actionButton("di_analyze", "Analyse it", icon = icon("arrow-right"), class = "btn-primary"))),
          result_ui(rv$di_rec, "dm", session, fig))
      })
  })

  # ---- Analyses -----------------------------------------------------------------------------------
  error_hint <- function(msg) {
    if (grepl("missing values", msg, ignore.case = TRUE))
      "Raw omics data with missing values: run DIMS preprocessing (it imputes them), then set 'Analyse' to 'DIMS preprocessing result'."
    else if (grepl("Load data first|no DIMS", msg)) NULL
    else "Check the options and the column types (Data > Variables & checks); see Help > Troubleshooting."
  }
  run_one <- function(sp, v) {
    n <- rv$n + 1
    ctx <- list(data = rv$data, di = rv$di, qc = rv$qc)
    res <- tryCatch(withProgress(message = sp$title, detail = "Running...", value = 0.3, run_analysis(sp, v, ctx, n)),
                    error = function(e) e)
    if (inherits(res, "error")) {
      rv$errors[[sp$id]] <- conditionMessage(res)
      return(add_log("Analysis failed", sprintf("%s: %s", sp$title, conditionMessage(res))))
    }
    rv$errors[[sp$id]] <- NULL
    rv$n <- n
    id <- sprintf("A%02d", n)
    on_di <- identical(res$values$src, "di")
    rec <- c(res, list(id = id, spec = sp$id, title = sp$title, funs = paste(sp$funs, collapse = ", "),
                       data_label = if (on_di) rv$di_label else rv$data_label, time = now(),
                       source = if (on_di) "DIMS preprocessing result" else "Data table"))
    rv$results[[id]] <- rec
    rv$shown[[sp$id]] <- id
    add_block(new_block("analysis", id, sp$title, rec$code, result = id))
    add_log("Analysis", sprintf("%s %s on %s: %d table(s), %d plot(s)%s", id, sp$title, rec$data_label,
                                length(rec$tables), length(rec$plots),
                                if (length(rec$warnings)) sprintf(", %d warning(s)", length(rec$warnings)) else ""))
  }
  for (sp in SPECS) local({
    sp <- sp
    spec_server(sp, rv, on_run = function(v) run_one(sp, v))
  })

  output$an_main <- renderUI({
    sp <- SPECS[[input$analysis %||% names(SPECS)[1]]]
    req(sp)
    err <- rv$errors[[sp$id]]
    rid <- rv$shown[[sp$id]]
    res <- if (!is.null(rid)) rv$results[[rid]]
    tagList(
      analysis_header(sp, res),
      if (!is.null(err)) div(class = "alert alert-danger", strong("The analysis could not run: "), err,
                             if (!is.null(h <- error_hint(err))) div(class = "small mt-1", h)),
      if (is.null(res)) analysis_intro(sp, !is.null(rv$data), !is.null(rv$di))
      else result_ui(res, "an", session, fig))
  })
  observeEvent(input$an_load_example, load_template(SPECS[[input$analysis]]$template))

  # ---- Results ------------------------------------------------------------------------------------------
  output$n_results <- renderText(if (length(rv$results)) length(rv$results) else "")
  res_df <- reactive({
    r <- rv$results
    data.frame(ID = names(r), Analysis = vapply(r, `[[`, "", "title"),
               Data = vapply(r, function(x) x$data_label %||% "", ""), `Run at` = vapply(r, `[[`, "", "time"),
               Tables = vapply(r, function(x) length(x$tables), 0L), Plots = vapply(r, function(x) length(x$plots), 0L),
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  output$res_table <- DT::renderDT({
    df <- res_df()
    DT::datatable(df, rownames = FALSE, class = "compact hover", fillContainer = FALSE,
                  selection = list(mode = "single", selected = if (nrow(df)) nrow(df)),
                  options = list(dom = if (nrow(df) > 10) "ftip" else "t", pageLength = 10, ordering = FALSE,
                                 language = list(emptyTable = "No results yet: run an analysis on the Analyze page.")))
  })
  sel_res <- reactive({
    ids <- names(rv$results)
    i <- input$res_table_rows_selected
    if (length(i) && i <= length(ids)) ids[i] else if (length(ids)) ids[length(ids)]
  })
  output$res_actions <- renderUI({
    id <- sel_res()
    if (is.null(id)) return(span(class = "small text-muted", "Results appear here after each run."))
    div(class = "d-flex align-items-center gap-2",
        actionButton("res_remove", paste("Remove", id), icon = icon("trash-can"), class = "btn-sm btn-outline-danger"),
        span(class = "small text-muted", "Select a row to view a result below. Removed analyses are left out of the Excel file and the R script."))
  })
  output$res_view <- renderUI({
    id <- sel_res()
    req(id)
    res <- rv$results[[id]]
    tagList(h2(class = "h5 mt-2", res$id, "-", res$title, span(class = "small text-muted ms-2", res$data_label)),
            result_ui(res, "rs", session, fig))
  })
  observeEvent(input$res_remove, {
    id <- sel_res()
    req(id)
    rv$results[[id]] <- NULL
    add_log("Result removed", id)
  })
  observeEvent(input$res_clear, {
    req(length(rv$results))
    showModal(modalDialog(title = "Remove all results?",
      "They are left out of the Excel file and the R script (data steps and preprocessing stay in the script).",
      footer = tagList(modalButton("Cancel"), actionButton("res_clear_ok", "Remove all", class = "btn-danger"))))
  })
  observeEvent(input$res_clear_ok, {
    rv$results <- list()
    removeModal()
    add_log("Results removed", "all")
  })

  script <- reactive(build_script(rv$blocks, keep = names(rv$results)))
  output$xl_download <- downloadHandler(
    filename = function() sprintf("pondeR_results_%s.xlsx", stamp()),
    content = function(file) {
      withProgress(message = "Writing the Excel workbook...", value = 0.3, {
        about <- data.frame(Item = c("Created", "Software", "Data", "Data fingerprint (MD5)", "Results", "To replicate"),
          Value = c(now(), sprintf("pondeR app (pondeR %s, dimsprepr %s, %s)", pkg_version("pondeR"), pkg_version("dimsprepr"), R.version.string),
                    rv$data_label %||% "(none)", rv$md5 %||% "", length(rv$results),
                    "Run the code on the 'R script' sheet in the folder that holds the data file(s)."))
        write_workbook(file, rv$results, script = script(), log = rv$log, check = check(),
                       overview = if (!is.null(rv$data)) data_overview(rv$data, rv$md5),
                       data = if (isTRUE(input$xl_data)) rv$data, about = about,
                       dpi = as.numeric(fig()$dpi), width = fig()$width, height = fig()$height)
      })
      add_log("Excel saved", sprintf("%d result(s)", length(rv$results)))
    })

  # ---- Figures: settings shared by Analyze and Results, Customize, downloads -----------------------------
  fig <- reactive(list(format = input$fig_fmt_rs %||% "png", dpi = as.numeric(input$fig_dpi_rs %||% 600),
                       width = input$fig_w_rs, height = input$fig_h_rs))
  for (k in c("fmt", "dpi", "w", "h")) local({
    k <- k
    for (pair in list(c("an", "rs"), c("rs", "an"))) local({
      from <- paste0("fig_", k, "_", pair[1])
      to <- paste0("fig_", k, "_", pair[2])
      observeEvent(input[[from]], {
        val <- input[[from]]
        if (identical(val, input[[to]]) || (length(val) && length(input[[to]]) && is.na(val) && is.na(input[[to]]))) return()
        if (k %in% c("w", "h")) updateNumericInput(session, to, value = val) else updateSelectInput(session, to, selected = val)
      }, ignoreInit = TRUE, ignoreNULL = FALSE)
    })
  })

  find_rec <- function(id) rv$results[[id]] %||% (if (identical(rv$di_rec$id, id)) rv$di_rec)
  cz <- reactiveVal(NULL)
  observeEvent(input$plot_customize, {
    e <- input$plot_customize
    rec <- find_rec(e$res)
    req(rec)
    plot <- e$plot %||% (if (!is.null(e$sel)) input[[e$sel]]) %||% names(rec$plots)[1]
    if (is.null(rec$plot_src[[plot]])) return(showNotification("This plot cannot be customized.", type = "warning"))
    cz(list(id = e$res, plot = plot))
    showModal(plot_customize_ui(rec, plot))
  })
  observeEvent(input$cz_apply, {
    ctx <- cz()
    rec <- find_rec(ctx$id)
    req(rec)
    args <- customize_args(rec, ctx$plot, function(a) input[[paste0("cz__", a)]])
    size <- if (!is.na(input$cz_w %||% NA) && !is.na(input$cz_h %||% NA)) c(input$cz_w, input$cz_h)
    new <- tryCatch(withProgress(message = "Redrawing the plot...", value = 0.4, replot(rec, ctx$plot, args, size)),
                    error = function(e) e)
    if (inherits(new, "error")) return(showNotification(paste("The plot could not be redrawn:", conditionMessage(new)),
                                                        type = "error", duration = 10))
    if (!is.null(rv$results[[ctx$id]])) rv$results[[ctx$id]] <- new
    if (identical(rv$di_rec$id, ctx$id)) rv$di_rec <- new
    obj <- rec$plot_src[[ctx$plot]]$obj
    if (length(args)) {
      if (identical(new$spec, "dims")) {
        # later steps may rely on the preprocessing as it was: add the new plot call to the script
        add_block(new_block("dims", paste0(ctx$id, "-plot"), paste("Plot customized:", ctx$plot),
                            fmt_call(new$steps[[obj]], obj)))
      } else {
        b <- rv$blocks
        k <- which(vapply(b, function(x) identical(x$id, ctx$id), TRUE))
        if (length(k)) { b[[k]]$code <- new$code; rv$blocks <- b }
      }
    }
    what <- c(if (length(args)) paste(names(args), collapse = ", "), if (!identical(size, attr(rec$plots[[ctx$plot]], "user_size"))) "size")
    add_log("Plot customized", sprintf("%s %s: %s", ctx$id, ctx$plot, if (length(what)) paste(what, collapse = ", ") else "no change"))
    removeModal()
  })

  output$plots_all <- downloadHandler(
    filename = function() sprintf("pondeR_plots_%s.zip", stamp()),
    content = function(file) {
      items <- unlist(lapply(rv$results, function(r) lapply(names(r$plots), function(nm)
        list(name = paste(r$id, nm), plot = r$plots[[nm]]))), recursive = FALSE)
      if (!length(items)) stop("There are no plots yet.")
      f <- fig()
      withProgress(message = sprintf("Saving %d plot(s)...", length(items)), value = 0.3,
                   zip_plots(items, file, f$format, f$width, f$height, f$dpi))
      add_log("Plots saved", sprintf("%d plot(s), %s at %g dpi", length(items), toupper(f$format), f$dpi))
    })

  # ---- Log ---------------------------------------------------------------------------------------------
  output$log_table <- DT::renderDT({
    lg <- rv$log
    DT::datatable(lg[rev(seq_len(nrow(lg))), , drop = FALSE], rownames = FALSE, selection = "none",
                  class = "compact stripe", fillContainer = FALSE,
                  options = list(pageLength = 25, dom = "ftip", ordering = FALSE))
  })
  output$log_download <- downloadHandler(function() sprintf("pondeR_log_%s.txt", stamp()), function(file) {
    writeLines(enc2utf8(log_text(rv$log, rv$blocks, rv$results)), file, useBytes = TRUE)
    add_log("Log saved", "")
  })
  output$script_text <- renderText(paste(script(), collapse = "\n"))
  output$script_download <- downloadHandler(function() sprintf("pondeR_script_%s.R", stamp()), function(file) {
    writeLines(enc2utf8(script()), file, useBytes = TRUE)
    add_log("R script saved", "")
  })
  output$check_overview <- renderUI({
    if (is.null(rv$data)) return(p(class = "text-muted", "Load data to see the check."))
    html_table(data_overview(rv$data, rv$md5))
  })
  output$check_table <- DT::renderDT({ req(check()); dt_table(check(), page = 15) })
  output$fp_result <- renderUI({
    fp <- tolower(trimws(input$fp_compare %||% ""))
    if (!nzchar(fp)) return(NULL)
    if (is.null(rv$md5)) return(p(class = "text-muted", "Load data first."))
    if (identical(fp, rv$md5))
      div(class = "alert alert-success mb-0", icon("circle-check"), " Identical: the data loaded now are the same data.")
    else div(class = "alert alert-danger mb-0", icon("circle-xmark"),
             sprintf(" Different: the data loaded now have the fingerprint %s. ", rv$md5),
             "Compare the Data check of both data sets, or the fingerprint recorded after each data change in the log.")
  })

  # ---- Home and About ---------------------------------------------------------------------------------
  output$home_status <- renderUI({
    d <- rv$data
    layout_column_wrap(width = "230px", fill = FALSE,
      value_box("Data", if (is.null(d)) "Not loaded" else sprintf("%d x %d", nrow(d), ncol(d)),
                if (!is.null(d)) span(class = "small", rv$data_label) else actionLink("home_data", "Load data"),
                showcase = icon("table"), theme = if (is.null(d)) "light" else "primary"),
      value_box("DIMS preprocessing", if (is.null(rv$di)) "None" else sprintf("%d x %d", nrow(rv$di$data_nonpls), ncol(rv$di$data_nonpls)),
                span(class = "small", if (is.null(rv$di)) "Optional, for metabolomics" else rv$di_sel %||% "samples x features"),
                showcase = icon("flask"), theme = if (is.null(rv$di)) "light" else "primary"),
      value_box("Results", length(rv$results), span(class = "small", "in the Excel workbook"),
                showcase = icon("file-excel"), theme = if (length(rv$results)) "primary" else "light"))
  })
  observeEvent(input$home_data, nav_select("nav", "data"))
  output$about_versions <- renderUI({
    pk <- c("pondeR", "dimsprepr", "shiny", "bslib", "DT", "gt", "gtsummary", "ggplot2", "openxlsx", "readxl")
    html_table(data.frame(Software = c("R", pk), Version = c(paste(R.version$major, R.version$minor, sep = "."),
                                                                vapply(pk, pkg_version, "")), check.names = FALSE))
  })
}

shinyApp(ui, server)
