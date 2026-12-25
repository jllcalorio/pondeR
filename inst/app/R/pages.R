# Page layouts and help text of the app (UI only; the server is in app.R).

APP_REPO <- "https://github.com/jllcalorio/pondeR"
DIMS_REPO <- "https://github.com/jllcalorio/dimsprepr"
DOCS <- "https://jllcalorio.github.io/pondeR/reference/"

app_theme <- function() {
  bslib::bs_theme(
    version = 5, primary = "#2C6E91", secondary = "#6C757D", success = "#4B8B65", info = "#5B8DB8",
    warning = "#C97A26", danger = "#B84A4A", "border-radius" = "0.5rem", "font-size-base" = "0.95rem",
    base_font = bslib::font_collection("system-ui", "-apple-system", "Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif"),
    code_font = bslib::font_collection("SFMono-Regular", "Menlo", "Consolas", "Liberation Mono", "monospace"))
}

# Inline tags without the white space htmltools puts around a tag, so that
# punctuation right after one stays in place ("press Run." not "press Run .")
nows <- function(x) { x$.noWS <- "outside"; x }
strong <- function(...) nows(tags$strong(...))
code <- function(...) nows(tags$code(...))
ext_link <- function(href, ...) nows(tags$a(href = href, target = "_blank", rel = "noopener", ...))
mail_link <- function(address) nows(tags$a(href = paste0("mailto:", address), address))
fun_links <- function(funs) {
  links <- lapply(funs, function(f) {
    if (grepl("::", f, fixed = TRUE)) code(f)
    else ext_link(paste0(DOCS, f, ".html"), code(f))
  })
  # separate the links: ", " between them
  utils::head(unlist(lapply(links, function(l) list(l, ", ")), recursive = FALSE), -1)
}
note_box <- function(...) div(class = "note-box", ...)
goto <- function(input_id, value) sprintf("Shiny.setInputValue('%s', '%s', {priority: 'event'}); return false;", input_id, value)

# Styles, scripts and icon of the page; the DIMS app serves them under "www/"
app_head <- function(prefix = "") tagList(
  useBusyIndicators(),
  tags$head(tags$link(rel = "icon", type = "image/svg+xml", href = paste0(prefix, "favicon.svg")),
            tags$link(rel = "stylesheet", href = paste0(prefix, "app.css")), tags$script(src = paste0(prefix, "app.js"))))
results_title <- function() tags$span("Results", textOutput("n_results", inline = TRUE,
  container = function(...) tags$span(class = "badge rounded-pill text-bg-primary ms-1", ...)))

spec_choices <- function(specs = SPECS) {
  groups <- unique(vapply(specs, `[[`, "", "group"))
  lapply(stats::setNames(groups, groups), function(g) {
    s <- Filter(function(x) x$group == g, specs)
    stats::setNames(vapply(s, `[[`, "", "id"), vapply(s, `[[`, "", "title"))
  })
}

# ---- Home -------------------------------------------------------------------------------

analysis_tile <- function(sp) {
  tags$a(class = "card analysis-tile", href = "#", onclick = goto("goto_analysis", sp$id),
    div(class = "card-body",
      div(class = "tile-icon", icon(sp$icon)),
      div(h6(class = "mb-1", sp$title), p(class = "small text-muted mb-0 tile-desc", sp$desc))))
}

step_tile <- function(n, title, text, page) {
  tags$a(class = "card step-tile", href = "#", onclick = goto("goto_page", page),
    div(class = "card-body", span(class = "step-n", n), h6(class = "mb-1", title), p(class = "small text-muted mb-0", text)))
}

home_page <- function() {
  groups <- lapply(stats::setNames(SPEC_GROUPS, SPEC_GROUPS), function(g) Filter(function(x) x$group == g, SPECS))
  div(class = "container-xxl py-3",
    div(class = "hero mb-3",
      h1(class = "h3 mb-1", "Statistical analysis, a little bit easier"),
      p(class = "text-muted mb-3",
        "Load your data, choose an analysis, and export every result to one Excel workbook, ",
        "with a log and an R script that reproduce it.")),
    do.call(bslib::layout_column_wrap, c(list(width = "190px", fill = FALSE, class = "mb-3"), list(
      step_tile(1, "Load data", "CSV, Excel or a Google Sheets link, or a template.", "data"),
      step_tile(2, "Preprocess", "Metabolomics: the DIMS app, then open its result here.", "data"),
      step_tile(3, "Analyse", paste(length(SPECS), "analyses with sensible defaults."), "analyze"),
      step_tile(4, "Export", "All results in one Excel workbook.", "results"),
      step_tile(5, "Replicate", "Log, R script and data fingerprint.", "log")))),
    uiOutput("home_status"),
    h2(class = "h5 mt-4 mb-0", "Choose an analysis"),
    lapply(names(groups), function(g) tagList(
      div(class = "group-title", g),
      do.call(bslib::layout_column_wrap, c(list(width = "280px", fill = FALSE, heights_equal = "row"),
                                           unname(lapply(groups[[g]], analysis_tile)))))))
}

# ---- Data -----------------------------------------------------------------------------------

templates_ui <- function(ids = names(TEMPLATES)) {
  tiles <- lapply(ids, function(id) {
    tp <- TEMPLATES[[id]]
    used <- vapply(Filter(function(s) identical(s$template, id), SPECS), `[[`, "", "title")
    bslib::card(
      bslib::card_header(tp$title),
      bslib::card_body(p(class = "small mb-1", tp$desc),
        if (length(used)) p(class = "small text-muted mb-0", strong("Example for: "), paste(used, collapse = ", "))),
      bslib::card_footer(class = "d-flex flex-wrap gap-1",
        actionButton(paste0("tplview_", id), "Quick view", icon = icon("eye"), class = "btn-sm btn-outline-secondary"),
        downloadButton(paste0("tplcsv_", id), "CSV", class = "btn-sm btn-outline-secondary"),
        downloadButton(paste0("tplxlsx_", id), "Excel", class = "btn-sm btn-outline-secondary"),
        actionButton(paste0("tpluse_", id), "Load", icon = icon("arrow-right"), class = "btn-sm btn-primary ms-auto")))
  })
  tagList(
    p(class = "text-muted",
      "Each template shows the layout the analyses expect: one row per observation, column names in the first row. ",
      "Download one, replace the values with your own (keep or rename the columns), and upload it. ",
      "The Excel version has a Dictionary sheet describing each column."),
    do.call(bslib::layout_column_wrap, c(list(width = "330px", fill = FALSE), tiles)))
}

#' The Data page. rds: offer opening a DIMS preprocessing result; templates:
#' the templates offered; map: a "Sample information" tab (the DIMS app)
data_page <- function(rds = FALSE, templates = names(TEMPLATES), map = NULL) {
  tpl <- stats::setNames(templates, vapply(TEMPLATES[templates], `[[`, "", "title"))
  bslib::layout_sidebar(fillable = FALSE,
    sidebar = bslib::sidebar(width = 330, title = "Load data",
      radioButtons("src_type", NULL, c("Upload a file" = "file", "Paste a link" = "url", "Use a template" = "tpl",
                                       if (rds) c("Open a DIMS result (.rds)" = "rds"))),
      conditionalPanel("input.src_type == 'file'",
        fileInput("file", NULL, accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls"),
                  buttonLabel = "Browse...", placeholder = "CSV, TSV or Excel file"),
        div(class = "form-text mt-n2 mb-2", "Column names in the first row; one row per observation.")),
      conditionalPanel("input.src_type == 'url'",
        textInput("url", NULL, placeholder = "https://docs.google.com/spreadsheets/d/..."),
        div(class = "form-text mt-n2 mb-2",
            "Google Sheets: Share > General access > 'Anyone with the link'. ",
            "Other links must point directly to a CSV or Excel file."),
        actionButton("load_url", "Load link", icon = icon("link"), class = "btn-primary w-100")),
      conditionalPanel("input.src_type == 'tpl'",
        selectInput("tpl", NULL, tpl),
        actionButton("load_tpl", "Load template", icon = icon("table"), class = "btn-primary w-100")),
      if (rds) conditionalPanel("input.src_type == 'rds'", uiOutput("rds_ui")),
      bslib::accordion(open = FALSE, class = "mt-2",
        bslib::accordion_panel("Reading options", icon = icon("gear"),
          selectInput("sheet", "Excel sheet", choices = NULL),
          selectInput("sep", "Separator (text files)", c("Detect" = "auto", "Comma" = ",", "Semicolon" = ";", "Tab" = "\t", "Pipe" = "|")),
          selectInput("dec", "Decimal mark", c("Detect" = "auto", "Point (1.5)" = ".", "Comma (1,5)" = ",")),
          textInput("na", tip_label("Also treat as missing", "Empty cells are always missing. Add other codes separated by commas, e.g. NA, -99, ."), "NA"),
          actionButton("reload", "Read again", icon = icon("rotate"), class = "btn-outline-primary w-100")))),
    uiOutput("data_boxes"),
    if (rds) uiOutput("di_box"),
    do.call(bslib::navset_card_underline, Filter(Negate(is.null), list(id = "data_tabs",
      bslib::nav_panel("Preview", value = "preview", icon = icon("table"), uiOutput("data_preview_ui")),
      if (!is.null(map)) bslib::nav_panel("Sample information", value = "map", icon = icon("tags"), map),
      bslib::nav_panel("Variables & checks", value = "vars", icon = icon("list-check"),
        uiOutput("trim_ui"),
        div(class = "row g-2 align-items-end mb-2 conv-row",
          div(class = "col-md-6", selectizeInput("conv_cols", "Change the type of", choices = NULL, multiple = TRUE, width = "100%",
                                                 options = list(placeholder = "Choose columns", plugins = list("remove_button")))),
          div(class = "col-md-4", selectInput("conv_to", "to", c("Categorical (factor)" = "factor", "Numeric" = "numeric", "Text" = "character"), width = "100%")),
          div(class = "col-md-2", actionButton("conv_apply", "Apply", class = "btn-primary w-100 mb-3"))),
        p(class = "small text-muted", "One row per column. Rows with notes are highlighted. Type changes are logged and written to the R script."),
        DT::DTOutput("data_check")),
      bslib::nav_panel("Templates", value = "templates", icon = icon("file-arrow-down"), templates_ui(templates))))))
}

# ---- Analyze -------------------------------------------------------------------------------------

analyze_page <- function(specs = SPECS, label = "Analysis", run_label = "Run analysis") {
  bslib::layout_sidebar(fillable = FALSE,
    sidebar = bslib::sidebar(width = 380, title = NULL, class = "analysis-sidebar",
      selectizeInput("analysis", label, choices = spec_choices(specs), selected = names(specs)[1], width = "100%"),
      do.call(bslib::navset_hidden, c(list(id = "opts"),
        unname(lapply(specs, function(sp) bslib::nav_panel_hidden(sp$id, spec_options_ui(sp, run_label)))))),
      bslib::accordion(open = FALSE, class = "mt-2",
        bslib::accordion_panel("Figure downloads", icon = icon("image"), fig_settings_ui("an")))),
    uiOutput("an_main"))
}

analysis_header <- function(sp, res = NULL) {
  div(class = "analysis-header mb-3",
    div(class = "d-flex align-items-start gap-3",
      div(class = "tile-icon tile-icon-lg", icon(sp$icon)),
      div(class = "flex-grow-1",
        div(class = "small text-uppercase text-muted", sp$group),
        h2(class = "h4 mb-1", sp$title),
        p(class = "mb-1", sp$desc),
        div(class = "small text-muted", "Functions: ", fun_links(sp$funs))),
      if (!is.null(res))
        div(class = "text-end small text-nowrap",
          span(class = "badge text-bg-primary", res$id), br(),
          span(class = "text-muted", title = res$time, substr(res$time, 12, 19)), br(),
          actionLink("goto_results", "In Results", icon = icon("arrow-right")))))
}

#' Shown before an analysis is run: its data layout, and the first rows of
#' the loaded data (the example data when nothing is loaded)
analysis_intro <- function(sp, data = NULL, data_label = NULL, di = NULL, di_label = NULL) {
  tp <- TEMPLATES[[sp$template]]
  ex <- utils::head(data %||% tp$make(), 5)
  wide <- ncol(ex) > 12
  if (wide) ex <- ex[, 1:12]
  bslib::card(
    bslib::card_header(icon("circle-info"), " Before you run it"),
    bslib::card_body(
      note_box(strong("Data layout. "), sp$data_note),
      if (is.null(data) && !(isTRUE(sp$di) && !is.null(di)))
        div(class = "alert alert-light border", icon("table"), " No data loaded. ",
            nows(actionLink("an_load_example", sprintf("Load the example data (%s)", tp$title))), " or go to the ",
            nows(actionLink("goto_data", "Data page")), "."),
      if (isTRUE(sp$di) && !is.null(di))
        div(class = "alert alert-info py-2", icon("flask"), " DIMS preprocessing result: ", strong(di_label),
            sprintf(" (%d samples x %d features). Choose 'Analyse: DIMS preprocessing result' to use it.",
                    nrow(di$data_nonpls), ncol(di$data_nonpls))),
      if (!is.null(data))
        h6(icon("table"), " Your data: ", data_label,
           span(class = "small text-muted fw-normal", sprintf(" (%s rows x %s columns%s)", format(nrow(data), big.mark = ","),
                                                             format(ncol(data), big.mark = ","), if (wide) "; first 12 shown" else "")))
      else h6("Example: ", tp$title),
      html_table(ex),
      p(class = "small text-muted mt-2 mb-0",
        "Set the options on the left and press ", strong("Run analysis"), ". Each run is added to Results; ",
        "running it again with other options adds a new result.")))
}

# ---- Results ---------------------------------------------------------------------------------------

results_page <- function() {
  bslib::layout_sidebar(fillable = FALSE,
    sidebar = bslib::sidebar(width = 320, title = "Downloads",
      h6(icon("image"), " Figures"),
      fig_settings_ui("rs"),
      downloadButton("plots_all", "All plots of every result (.zip)", class = "btn-outline-primary w-100", icon = icon("file-zipper")),
      hr(),
      h6(icon("file-excel"), " Excel workbook"),
      p(class = "small", "One workbook with every result: a contents sheet, one sheet per analysis (settings, tables, ",
        "plots and R code), the data check, the R script and the log. Its plots use the figure resolution and size above; ",
        "at 600 dpi a workbook with many plots is large and takes longer."),
      bslib::input_switch("xl_data", "Include the data as a sheet", TRUE),
      downloadButton("xl_download", "Download Excel workbook", class = "btn-primary w-100"),
      hr(),
      h6(icon("file-lines"), " Report"),
      p(class = "small", "One web page with every result: settings, tables, plots, notes and R code. ",
        "It opens in any browser and prints to PDF."),
      downloadButton("report_download", "Download report (.html)", class = "btn-outline-primary w-100"),
      hr(),
      actionButton("res_clear", "Remove all results", icon = icon("trash"), class = "btn-sm btn-outline-danger w-100")),
    bslib::card(fill = FALSE, bslib::card_header("Results of this session"),
                bslib::card_body(fillable = FALSE, DT::DTOutput("res_table")),
                bslib::card_footer(uiOutput("res_actions"))),
    uiOutput("res_view"))
}

# ---- Log ---------------------------------------------------------------------------------------------

log_page <- function() {
  bslib::navset_card_underline(id = "log_tabs",
    bslib::nav_panel("Activity", value = "activity", icon = icon("clock-rotate-left"),
      div(class = "d-flex gap-2 align-items-center mb-2",
        downloadButton("log_download", "Download log (.txt)", class = "btn-sm btn-primary"),
        span(class = "small text-muted", "Every step with its time: data loaded and changed, preprocessing, analyses, exports.")),
      DT::DTOutput("log_table")),
    bslib::nav_panel("R script", value = "script", icon = icon("code"),
      div(class = "d-flex gap-2 align-items-center mb-2",
        downloadButton("script_download", "Download R script (.R)", class = "btn-sm btn-primary"),
        copy_button("script_text"),
        span(class = "small text-muted", "Repeats the session from the data file: put it next to the data and run it.")),
      verbatimTextOutput("script_text")),
    bslib::nav_panel("Data check", value = "check", icon = icon("stethoscope"),
      bslib::layout_columns(col_widths = c(5, 7),
        div(h6("Current data"), uiOutput("check_overview")),
        bslib::card(bslib::card_header("Compare a fingerprint"),
          p(class = "small", "Paste the fingerprint from a log, an R script or an Excel file to check that the data ",
            "loaded now are the same (same column names and order, column types and values)."),
          textInput("fp_compare", NULL, placeholder = "32 characters, e.g. b28b4b9b...", width = "100%"),
          uiOutput("fp_result"))),
      h6(class = "mt-3", "Columns"),
      DT::DTOutput("check_table")),
    bslib::nav_panel("How to replicate", value = "how", icon = icon("repeat"), replicate_help()))
}

replicate_help <- function() {
  div(class = "help-content",
    p("Everything done in the app is recorded twice: in the ", strong("log"), " (what was done, when, with which settings) ",
      "and in the ", strong("R script"), " (the code that does it again). The data file is the only other thing needed."),
    tags$ol(
      tags$li("Save the R script (this page) and keep the data file(s) it names. The Excel workbook holds both too ",
              "(sheets 'R script' and, optionally, 'Data')."),
      tags$li("Put the script and the data in one folder, open R (Positron, RStudio or R), make that folder the working directory ",
              "and run the whole script."),
      tags$li(code("check_data()"), " in the script compares the data with the fingerprint recorded in the app. ",
              "'Data check passed' means the data are identical; a warning means they differ, so results may differ."),
      tags$li("Compare the results with the Excel workbook.")),
    note_box(strong("Quality check by someone else. "),
             "Send the log (or the workbook) and the data. They can run the script, or load the data in this app and paste the ",
             "fingerprint on the Data check tab. A matching fingerprint shows they analyse exactly the same data."),
    p(class = "small text-muted",
      "Data from a Google Sheets link are downloaded again by the script, so later edits to the sheet show up as a failed check. ",
      "Template data: save the template as CSV from the Data page (Templates) next to the script. ",
      "Analyses removed from Results are left out of the script; data changes and preprocessing are always kept, because later steps use them."))
}

# ---- Help & About ------------------------------------------------------------------------------------

help_page <- function() {
  dict <- function(id) html_table(TEMPLATES[[id]]$dict)
  bslib::navset_pill_list(id = "help_tabs", widths = c(3, 9), well = FALSE,
    bslib::nav_panel("Quick start", value = "start", div(class = "help-content",
      h3("Quick start"),
      tags$ol(
        tags$li(strong("Data: "), "upload a CSV or Excel file, paste a Google Sheets link, or load a template. Check the ",
                strong("Variables & checks"), " tab: each column's type, missing values and likely problems."),
        tags$li(strong("Metabolomics (DIMS): "), "preprocess the raw intensities in the DIMS app (", code("pondeR::run_dims_app()"),
                "), then open its result (.rds) on the Data page."),
        tags$li(strong("Analyze: "), "pick an analysis, choose the columns, press Run. Every run is kept in Results."),
        tags$li(strong("Results: "), "view any run again, remove what you don't need, and download one Excel workbook."),
        tags$li(strong("Log: "), "download the log and the R script that reproduces the session.")),
      note_box(icon("circle-info"), " Column names are kept exactly as in your file, so the names in the results, the ",
               "Excel workbook and the R script match your data. Names with spaces or symbols work; the R code writes them ",
               "in backticks or quotes."))),
    bslib::nav_panel("Preparing your data", value = "data", div(class = "help-content",
      h3("Preparing your data"),
      tags$ul(
        tags$li("One table per file (or per sheet), ", strong("one row per observation"), " (participant, sample, injection or time point), one column per variable."),
        tags$li("Column names in the first row: unique and not empty. No merged cells, totals or notes below the data."),
        tags$li("Missing values: leave the cell empty or write NA (other codes such as -99 can be set under Reading options)."),
        tags$li("Numbers as numbers, with one decimal mark throughout. Numbers stored as text are flagged on the Variables & checks tab."),
        tags$li("Categories spelled consistently ('Male' and 'male ' are different categories; the check flags this and can remove extra spaces)."),
        tags$li("Numeric codes for categories (0/1, 1/2/3) can be changed to categorical on the Variables & checks tab."),
        tags$li(strong("Repeated measures"), " (paired tests, mixed models): long format, one row per subject and time point, with a subject ID column."),
        tags$li(strong("Omics and microbiome"), ": sample information first, then one column per feature or taxon.")),
      h4("Templates"),
      p("The Data page has a template for each kind of data, with a Dictionary of its columns. For example:"),
      h5(TEMPLATES$clinical$title), dict("clinical"),
      h5(TEMPLATES$omics$title), dict("omics"))),
    bslib::nav_panel("Choosing an analysis", value = "choose", div(class = "help-content",
      h3("Choosing an analysis"),
      html_table(data.frame(
        `Your question` = c("Describe the sample, by group (Table 1)", "Do groups differ in a numeric outcome?",
                            "Are two categorical variables related?", "Are the categories of one variable equally common?",
                            "How are numeric variables correlated?", "Does a correlation differ between two groups?",
                            "Which variables predict a numeric outcome?", "Which variables predict a yes/no outcome?",
                            "Many predictors, few observations?", "Change over time, repeated measures?",
                            "Counts or proportions over time on the same units?", "Counts or proportions in a blocked experiment?",
                            "How long until an event, by group?",
                            "Couples or other pairs?", "How well does a marker separate two groups?",
                            "Overall structure, outliers, groups in many variables?", "Which features separate the groups?",
                            "Microbiome community differences?", "Content validity of a questionnaire?", "Child growth (WHO z-scores)?"),
        Analysis = c("Summary table", "Compare groups", "Association of categorical variables", "One-sample proportions",
                     "Correlation matrix", "Compare correlations between two groups", "Linear regression",
                     "Logistic regression", "Penalized regression", "Linear mixed-effects models",
                     "Repeated counts over time (GEE)", "Blocked experiment: counts (GLMM)", "Time to event (survival)",
                     "Dyadic data (APIM)", "ROC curves (AUC)", "PCA, dendrogram, group-mean heatmap",
                     "PLS-DA / OPLS-DA, fold change and volcano plot, LEfSe", "PCoA and PERMANOVA, relative abundance",
                     "CVI and CVR", "Child growth z-scores"), check.names = FALSE)),
      p(class = "small text-muted mt-2", "Tests are chosen automatically where possible (normality and variance checks); ",
        "the choice is reported in the results and can be overridden under the analysis options."))),
    bslib::nav_panel("DIMS / metabolomics", value = "dims", div(class = "help-content",
      h3("DIMS metabolomics with dimsprepr"),
      p("Preprocessing has its own app: in R, run ", code("pondeR::run_dims_app()"), ". It checks the raw data (missing values, ",
        "QC control charts, quality markers, QC PCA and outliers), preprocesses them with dimsprepr, compares the result before and ",
        "after (drift, QC precision, PCA, mean-SD, distributions), and saves the processed data, an Excel workbook, a report and the R script."),
      tags$ol(
        tags$li("In the DIMS app: load the raw data, set the sample information, check, preprocess, and save the result (.rds)."),
        tags$li("Here, on the Data page: choose ", strong("Open a DIMS result (.rds)"), "."),
        tags$li("On the Analyze page, choose ", strong("Analyse: DIMS preprocessing result"), ". QC samples are left out automatically.")),
      tags$ul(
        tags$li("Several normalizations or transformations: every combination is kept; choose the one to analyse on the Data page."),
        tags$li("The result keeps the standard sample information only. Other covariates (age, sex) are not kept: analyse the data table to use them."),
        tags$li("Analyses use the preprocessed data the functions expect: scaled data for PCA and tests, Pareto-scaled data for PLS-DA, normalized data for fold changes."),
        tags$li("Save the result as .rds to continue later, in the app or in R (", code("readRDS()"), ")."),
        tags$li("Only open .rds files you trust: R objects can contain code.")))),
    bslib::nav_panel("Results and Excel", value = "excel", div(class = "help-content",
      h3("Results and the Excel workbook"),
      tags$ul(
        tags$li(strong("Contents: "), "what the file is, the data fingerprint, and a linked list of the analyses."),
        tags$li(strong("One sheet per analysis: "), "the settings in plain words, every table with its notes, messages and warnings, the plots, and the R code."),
        tags$li(strong("Data check: "), "a summary of each column of the data and the fingerprint."),
        tags$li(strong("Data "), "(optional), ", strong("R script "), "and ", strong("Log"), ".")),
      p(strong("Report (.html): "), "the same results on one web page (settings, tables, plots, notes, R code) that opens in ",
        "any browser and prints to PDF. Long tables show their first 200 rows; the workbook has them all."),
      p(strong("Run again with these settings "), "(Results, above the list): sends the settings of a result back to its ",
        "analysis on the Analyze page, plot options included, to change one thing and run it again."),
      p("Plots are inserted as images at the figure resolution and size (below). Tables keep full precision ",
        "(the app shows 4 significant digits)."),
      h4("Figures"),
      tags$ul(
        tags$li(strong("All plots "), "(in Plot options): theme, font size and family, and the angle of the x- and ",
                "y-axis labels in degrees (45 for group names on the x axis unless changed; 90 makes them vertical)."),
        tags$li(strong("Plot options "), "(in the options of each analysis): every setting of the plot ",
                "functions, such as titles, labels, font sizes, colours, theme and legend. Hover over the info icon of an option ",
                "for its help text. They apply when you run the analysis."),
        tags$li(strong("Customize "), "(above each plot): change one plot afterwards, including its size. When one call makes ",
                "several plots (e.g. one per outcome), its options change all of them."),
        tags$li(strong("Downloads: "), "each plot, all plots of a result, or all plots of the session (zip), as PNG, TIFF, ",
                "JPEG, PDF or SVG. Resolution (600 dpi unless changed) and size are set on the Analyze and Results pages; ",
                "both show the same settings."),
        tags$li("Plot options and customizations are part of the R code, so the replication script draws the same plots.")))),
    bslib::nav_panel("Replication and the log", value = "replicate", replicate_help()),
    bslib::nav_panel("Troubleshooting", value = "trouble", div(class = "help-content",
      h3("Troubleshooting"),
      tags$dl(
        tags$dt("The Google Sheets link returns a web page"),
        tags$dd("Share the sheet: Share > General access > 'Anyone with the link' (Viewer). Or download it as Excel and upload the file."),
        tags$dt("Numbers are read as text"),
        tags$dd("Set the decimal mark (Reading options) or remove units and symbols from the cells; then change the type on Variables & checks."),
        tags$dt("A column is greyed out in a picker"),
        tags$dd("It is already chosen in another role of the analysis (e.g. as a predictor). Remove it there, or use the ",
                "arrows button on a chosen predictor to move it to 'Adjust for' (and back)."),
        tags$dt("A column is missing from a picker"),
        tags$dd("Pickers list columns of the right type: numeric columns for outcomes, categorical columns (and numeric columns with up to 10 values) for groups. Change the type on Variables & checks."),
        tags$dt("'Data contains missing values'"),
        tags$dd("PCA and PLS-DA need complete data. For omics data, preprocess them in the DIMS app (it imputes missing values) and analyse its result."),
        tags$dt("'This analysis needs the package(s) ...'"),
        tags$dd("Some analyses use optional packages. Run the install.packages() command shown, then restart the app."),
        tags$dt("An analysis takes long"),
        tags$dd("Permutation tests, cross-validation and models per feature take time with many features. Reduce permutations or features."),
        tags$dt("Something else"),
        tags$dd("See the warnings and messages of the analysis (under its R code), and open an issue (Issues & contact).")))),
    bslib::nav_panel("Issues & contact", value = "issues", div(class = "help-content",
      h3("Issues, suggestions and contact"),
      p("Found a bug, a confusing message or a missing analysis? Please open an issue:"),
      tags$ul(
        tags$li(ext_link(paste0(APP_REPO, "/issues"), "pondeR issues"), ": the app and the analyses."),
        tags$li(ext_link(paste0(DIMS_REPO, "/issues"), "dimsprepr issues"), ": DIMS preprocessing.")),
      note_box(strong("Please include: "), "what you did and what you expected, the log (.txt) and the R script from the Log page, ",
               "and, if you can share it, a small version of the data (or a template with the same layout)."),
      p("Contact: John Lennon L. Calorio, ", mail_link("jllcalorio@gmail.com"), "."))),
    bslib::nav_panel("About & citation", value = "about", div(class = "help-content",
      h3("About"),
      p(strong("pondeR"), " makes statistical analysis a little bit easier: publication-ready tables and figures with minimal code. ",
        "This app runs the pondeR functions (and dimsprepr for DIMS preprocessing) without writing code, and writes the code for you."),
      h4("How to cite"),
      p("Please cite the package (see ", code('citation("pondeR")'), " in R) and the methods you use; the reference pages of ",
        "each function list the methods' references."),
      tags$ul(tags$li(paste0("Calorio JLL. pondeR: Making Statistical Analysis a Little Bit Easier. R package version ", pkg_version("pondeR"), ". "),
                      ext_link(APP_REPO, APP_REPO))),
      h4("Software"),
      uiOutput("about_versions"),
      h4("Author"),
      div(class = "author-info",
        p(strong("John Lennon L. Calorio")),
        p(icon("github"), " ", ext_link("https://github.com/jllcalorio/", "github.com/jllcalorio")),
        p(icon("linkedin"), " ", ext_link("https://linkedin.com/in/caloriojohnlennon/", "linkedin.com/in/caloriojohnlennon")),
        p(icon("graduation-cap"), " ", ext_link("https://scholar.google.com/citations?user=5rBOxykAAAAJ&hl=en", "Google Scholar")),
        p(icon("instagram"), " ", ext_link("https://instagram.com/johnlennoncalorio/", "instagram.com/johnlennoncalorio")),
        p(icon("envelope"), " ", mail_link("jllcalorio@gmail.com"))),
      p(class = "text-muted small", "Code released under the MIT License."))))
}
