# Shiny pieces built from the specs: the input widgets of an analysis, the
# module that fills its column pickers and runs it, and the view of a result
# (tables, plots, settings and R code).

# ---- Inputs ----------------------------------------------------------------------------

tip_label <- function(label, tip = NULL) {
  if (is.null(tip)) return(label)
  tagList(label, bslib::tooltip(icon("circle-info", class = "text-muted small ms-1"), tip, placement = "right"))
}

# A `when` condition as JavaScript for conditionalPanel() (inputs of the module)
js_when <- function(w) {
  paste(vapply(names(w), function(k) {
    val <- w[[k]]
    if (is.logical(val)) sprintf("input.%s === %s", k, tolower(as.character(val[1])))
    else sprintf("[%s].indexOf(String(input.%s)) >= 0", paste0("'", val, "'", collapse = ", "), k)
  }, ""), collapse = " && ")
}

input_widget <- function(i, ns) {
  id <- ns(i$id)
  lab <- tip_label(i$label, i$tip)
  remove <- list(plugins = list("remove_button"))
  w <- switch(i$type,
    col = , lvl = selectizeInput(id, lab, choices = NULL, multiple = TRUE, options = c(list(
      placeholder = i$placeholder %||% if (isTRUE(i$multiple)) "Choose one or more" else if (isTRUE(i$required)) "Choose" else "None"),
      if (!isTRUE(i$multiple)) list(maxItems = 1), remove)),
    num = numericInput(id, lab, value = if (!is.na(i$value)) i$value, min = i$min, max = i$max, step = i$step),
    sel = selectizeInput(id, lab, choices = i$choices, selected = i$selected, multiple = isTRUE(i$multiple),
                         options = if (isTRUE(i$multiple)) remove),
    chk = bslib::input_switch(id, lab, value = isTRUE(i$value)),
    txt = textInput(id, lab, value = i$value, placeholder = i$placeholder))
  if (is.null(i$when)) w else conditionalPanel(js_when(i$when), w, ns = ns)
}

#' Options panel of an analysis: data source, main options, "More options"
#' and the Run button
spec_options_ui <- function(sp, run_label = "Run analysis") {
  ns <- NS(sp$id)
  basic <- Filter(function(i) !isTRUE(i$adv), sp$inputs)
  adv <- Filter(function(i) isTRUE(i$adv), sp$inputs)
  tagList(
    if (isTRUE(sp$di))
      radioButtons(ns("src"), tip_label("Analyse", "A DIMS preprocessing result is analysed with its own sample information; its QC samples are left out automatically."),
                   c("Data table" = "data", "DIMS preprocessing result" = "di")),
    lapply(basic, input_widget, ns = ns),
    if (length(adv) || isTRUE(sp$seed))
      bslib::accordion(open = FALSE, class = "mb-3 more-options",
        bslib::accordion_panel("More options", icon = icon("sliders"),
          lapply(adv, input_widget, ns = ns),
          if (isTRUE(sp$seed))
            numericInput(ns("seed"), tip_label("Random seed", "Makes cross-validation, permutations and resampling reproducible."),
                         123, min = 1, step = 1))),
    actionButton(ns("run"), run_label, icon = icon("play"), class = "btn-primary w-100 mt-1"))
}

#' Fills the column and level pickers of an analysis from the current data
#' (or dimsprepr result) and calls on_run(values) when Run is pressed
spec_server <- function(sp, rv, on_run) {
  moduleServer(sp$id, function(input, output, session) {
    src <- reactive(if (isTRUE(sp$di) && identical(input$src, "di")) "di" else "data")
    frames <- reactive(pick_frames(src(), rv$data, rv$di))
    cols <- Filter(function(i) i$type == "col", sp$inputs)
    observe({
      fr <- frames()
      for (i in cols) {
        ch <- col_choices(fr[[i$from]], i$kind)
        flat <- unlist(ch, use.names = FALSE)
        cur <- intersect(isolate(input[[i$id]]), flat)
        sel <- if (length(cur)) cur else default_for(i, flat)
        if (length(flat) > 1000)
          updateSelectizeInput(session, i$id, choices = flat, selected = sel %||% character(0), server = TRUE)
        else updateSelectizeInput(session, i$id, choices = ch, selected = sel %||% character(0))
      }
    })
    for (i in Filter(function(i) i$type == "lvl", sp$inputs)) local({
      i <- i
      observe({
        lv <- col_levels(frames()$meta, input[[i$of]], if (src() == "di") rv$qc)
        cur <- intersect(isolate(input[[i$id]]), lv)
        sel <- if (length(cur)) cur else default_for(i, lv)
        updateSelectizeInput(session, i$id, choices = lv, selected = sel %||% character(0))
      })
    })
    observeEvent(input$run, {
      ids <- unique(c(vapply(sp$inputs, `[[`, "", "id"), "seed"))
      v <- stats::setNames(lapply(ids, function(id) input[[id]]), ids)
      v$src <- src()
      on_run(v)
    })
  })
}

# ---- Tables -------------------------------------------------------------------------------

# Numbers rounded to 4 significant digits for display (the Excel file keeps all)
disp_df <- function(df) {
  for (j in seq_along(df)) {
    x <- df[[j]]
    if (is.numeric(x) && any(abs(x - round(x)) > 0, na.rm = TRUE)) df[[j]] <- signif(x, 4)
    else if (is.logical(x)) df[[j]] <- ifelse(x, "TRUE", "FALSE")  # as in R and Excel, not true/false
  }
  df
}

dt_table <- function(df, page = 10, ...) {
  attr(df, "notes") <- NULL
  DT::datatable(disp_df(df), rownames = FALSE, selection = "none", class = "compact stripe hover", fillContainer = FALSE,
                options = list(pageLength = page, scrollX = TRUE, autoWidth = FALSE,
                               dom = if (nrow(df) > page) "ftip" else "t"), ...)
}

# Small tables as plain HTML (templates, settings)
html_table <- function(df, class = "table table-sm table-striped small mb-0") {
  div(class = "table-responsive", tags$table(class = class,
    tags$thead(tags$tr(lapply(names(df), tags$th))),
    tags$tbody(lapply(seq_len(nrow(df)), function(r)
      tags$tr(lapply(df[r, , drop = TRUE], function(x) tags$td(if (is.na(x)) "" else format(x))))))))
}

copy_button <- function(target) {
  tags$button(type = "button", class = "btn btn-sm btn-outline-secondary",
              onclick = sprintf("copyText('%s', this)", target), icon("copy"), " Copy")
}

# ---- Result view ---------------------------------------------------------------------------

#' Cards for one result: notes and warnings, tables (gt or DT), plots, and
#' its settings and R code. Outputs are registered under ids made of
#' `pfx` and the result id, so the same result can be shown on two pages.
result_ui <- function(res, pfx, session) {
  output <- session$output
  input <- session$input
  oid <- function(...) paste(pfx, res$id, ..., sep = "_")
  out <- list()
  if (length(res$notes))
    out <- c(out, list(div(class = "alert alert-info d-flex gap-2", icon("lightbulb"), div(lapply(res$notes, div)))))
  if (length(res$warnings))
    out <- c(out, list(div(class = "alert alert-warning",
                           strong(icon("triangle-exclamation"), " Warnings from the analysis"),
                           tags$ul(class = "mb-0 mt-1", lapply(res$warnings, tags$li)))))
  tabs <- res$tables
  if (!is.null(res$gt)) {
    g <- res$gt
    output[[oid("gt")]] <- renderUI(htmltools::as.tags(g))
    out <- c(out, list(bslib::card(full_screen = TRUE, bslib::card_header(names(tabs)[1]),
                                   bslib::card_body(uiOutput(oid("gt"))))))
    tabs <- tabs[-1]
  }
  out <- c(out, lapply(seq_along(tabs), function(k) {
    df <- tabs[[k]]
    id <- oid("t", k)
    output[[id]] <- DT::renderDT(dt_table(df))
    notes <- attr(df, "notes")
    bslib::card(full_screen = TRUE,
      bslib::card_header(names(tabs)[k], span(class = "text-muted small ms-2", sprintf("%d row%s", nrow(df), if (nrow(df) == 1) "" else "s"))),
      bslib::card_body(fillable = FALSE, DT::DTOutput(id)),
      if (length(notes)) bslib::card_footer(class = "small text-muted", lapply(notes, div)))
  }))
  plots <- res$plots
  if (length(plots)) {
    nms <- names(plots) %||% rep("", length(plots))
    nms <- ifelse(nzchar(nms), nms, paste("Plot", seq_along(plots)))
    if (length(plots) <= 4) {
      out <- c(out, lapply(seq_along(plots), function(k) {
        id <- oid("p", k)
        sz <- attr(plots[[k]], "size") %||% c(7, 5)
        output[[id]] <- renderPlot(draw_plot(plots[[k]]), res = 96)
        bslib::card(full_screen = TRUE, bslib::card_header(nms[k]),
                    plotOutput(id, height = sprintf("%dpx", round(92 * sz[2]))))
      }))
    } else {
      # many plots: one at a time
      sid <- oid("psel")
      id <- oid("p")
      output[[id]] <- renderPlot({
        k <- match(input[[sid]] %||% nms[1], nms)
        draw_plot(plots[[if (is.na(k)) 1 else k]])
      }, res = 96)
      sz <- attr(plots[[1]], "size") %||% c(7, 5)
      out <- c(out, list(bslib::card(full_screen = TRUE,
        bslib::card_header(class = "d-flex align-items-center gap-2", sprintf("Plots (%d)", length(plots)),
                           div(class = "ms-auto plot-picker", selectInput(sid, NULL, nms, width = "320px"))),
        plotOutput(id, height = sprintf("%dpx", round(92 * sz[2]))))))
    }
  }
  set <- res$settings
  code_id <- oid("code")
  out <- c(out, list(bslib::card(
    bslib::card_header("Settings and R code"),
    bslib::card_body(bslib::layout_columns(col_widths = c(5, 7),
      div(h6("Settings"), if (!is.null(set) && nrow(set))
        tags$table(class = "table table-sm settings-table small",
                   tags$tbody(lapply(seq_len(nrow(set)), function(r) tags$tr(tags$th(set$Setting[r]), tags$td(set$Value[r])))))
        else p(class = "text-muted small", "Defaults.")),
      div(div(class = "d-flex align-items-center mb-2", h6(class = "mb-0 me-auto", "R code"), copy_button(code_id)),
          tags$pre(id = code_id, class = "r-code", paste(res$code, collapse = "\n")),
          if (length(res$messages))
            tags$details(class = "small", tags$summary(sprintf("Messages from the functions (%d)", length(res$messages))),
                         tags$pre(class = "r-code small", paste(res$messages, collapse = "\n")))))))))
  do.call(tagList, out)
}
