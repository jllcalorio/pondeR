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

# A plot option as a widget, showing `value`
opt_widget <- function(o, id, value = o$default) {
  lab <- tip_label(o$label, o$tip)
  switch(o$type,
    chk = bslib::input_switch(id, lab, isTRUE(value)),
    num = numericInput(id, lab, value = if (length(value) == 1 && !is.na(value)) value, step = "any"),
    theme = if (is.null(o$default)) selectInput(id, lab, c("Each plot's own" = "", THEMES), value %||% "")
            else selectInput(id, lab, unique(c(THEMES, value %||% "nature")), value %||% "nature"),
    sel = selectInput(id, lab, unique(c(o$choices, value)), value %||% o$choices[1]),
    textInput(id, lab, paste(value %||% "", collapse = ", "), placeholder = if (is.null(o$default)) "automatic"))
}

# The "Plot options" of an analysis: every plot, then each plot function.
# `values` (list(.all = list(theme = ...), ...)) overrides the defaults shown.
plot_opts_ui <- function(specs, ns, values = list()) {
  panel <- function(f) {
    title <- if (f == ".all") "All plots" else paste0(sub(".*::", "", f), "()")
    bslib::accordion_panel(title, value = opt_key(f),
      div(class = "opt-grid", lapply(specs[[f]], function(o)
        opt_widget(o, ns(opt_id(f, o$arg)), if (o$arg %in% names(values[[f]])) values[[f]][[o$arg]] else o$default))))
  }
  tagList(
    p(class = "small text-muted mb-2", "Applied when you run the analysis, and written into its R code. ",
      "Each plot can also be changed on its own afterwards (Customize, above the plot)."),
    do.call(bslib::accordion, c(list(open = if (".all" %in% names(specs)) "all" else FALSE, multiple = TRUE, class = "plot-opts"),
                                unname(lapply(names(specs), panel)))))
}

#' Options panel of an analysis: data source, main options, "More options",
#' "Plot options" and the Run button
spec_options_ui <- function(sp, run_label = "Run analysis") {
  ns <- NS(sp$id)
  basic <- Filter(function(i) !isTRUE(i$adv), sp$inputs)
  adv <- Filter(function(i) isTRUE(i$adv), sp$inputs)
  has_plots <- length(spec_plot_calls(sp)) > 0
  tagList(
    if (isTRUE(sp$di))
      radioButtons(ns("src"), tip_label("Analyse", "A DIMS preprocessing result is analysed with its own sample information; its QC samples are left out automatically."),
                   c("Data table" = "data", "DIMS preprocessing result" = "di")),
    lapply(basic, input_widget, ns = ns),
    excl_def(sp, ns),
    if (length(adv) || isTRUE(sp$seed) || has_plots)
      bslib::accordion(open = FALSE, multiple = TRUE, class = "mb-3 more-options",
        if (length(adv) || isTRUE(sp$seed))
          bslib::accordion_panel("More options", icon = icon("sliders"),
            lapply(adv, input_widget, ns = ns),
            if (isTRUE(sp$seed))
              numericInput(ns("seed"), tip_label("Random seed", "Makes cross-validation, permutations and resampling reproducible."),
                           123, min = 1, step = 1)),
        # drawn when first opened (it can hold dozens of widgets)
        if (has_plots) bslib::accordion_panel("Plot options", icon = icon("palette"), uiOutput(ns("plot_opts")))),
    actionButton(ns("run"), run_label, icon = icon("play"), class = "btn-primary w-100 mt-1"))
}

# Pickers that cannot share a column, for app.js (greys out taken columns and
# draws the buttons that move a column to another picker)
excl_def <- function(sp, ns) {
  if (!length(sp$excl)) return(NULL)
  lab <- function(id) Filter(function(i) i$id == id, sp$inputs)[[1]]$label
  sw <- sp$swap
  tags$script(type = "application/json", class = "excl-def", jsonlite::toJSON(list(
    ids = I(ns(sp$excl)),
    swap = if (length(sw)) stats::setNames(as.list(ns(unname(sw))), ns(names(sw))) else list(),
    labels = if (length(sw)) stats::setNames(lapply(unname(sw), lab), ns(unname(sw))) else list()), auto_unbox = TRUE))
}

# The values of a result back in the widgets of its analysis (values as
# run_analysis() kept them); plot options are drawn with them when opened
restore_values <- function(session, sp, v) {
  for (i in sp$inputs) {
    x <- v[[i$id]]
    switch(i$type,
      col = , lvl = , sel = updateSelectizeInput(session, i$id, selected = x %||% character(0)),
      num = updateNumericInput(session, i$id, value = x %||% ""),
      chk = bslib::update_switch(i$id, value = isTRUE(x), session = session),
      txt = updateTextInput(session, i$id, value = paste(x %||% "", collapse = ", ")))
  }
  if (isTRUE(sp$di)) updateRadioButtons(session, "src", selected = v$src %||% "data")
  if (isTRUE(sp$seed) && !is.null(v$seed)) updateNumericInput(session, "seed", value = v$seed)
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
    po <- plot_opt_specs(spec_plot_calls(sp))
    po_vals <- reactiveVal(list())   # plot options of a result being run again
    output$plot_opts <- renderUI(plot_opts_ui(po, session$ns, po_vals()))
    observeEvent(rv$restore, {
      r <- rv$restore
      if (!identical(r$spec, sp$id)) return()
      restore_values(session, sp, r$values)
      po_vals(r$values$plot_opts %||% list())
    })
    observeEvent(input$run, {
      ids <- unique(c(vapply(sp$inputs, `[[`, "", "id"), "seed"))
      v <- stats::setNames(lapply(ids, function(id) input[[id]]), ids)
      v$src <- src()
      v$plot_opts <- plot_opt_values(po, function(id) input[[id]])
      on_run(v)
    })
  })
}

# ---- Figures -----------------------------------------------------------------------------

#' Format, resolution and size of downloaded figures (and of the plots in the
#' Excel workbook). The same inputs, suffixed "an" and "rs", sit on the
#' Analyze and Results pages and are kept in step by the app.
fig_settings_ui <- function(sfx) {
  id <- function(k) paste0("fig_", k, "_", sfx)
  tagList(
    bslib::layout_columns(col_widths = c(6, 6), class = "mb-0",
      selectInput(id("fmt"), "Format", FIG_FORMATS, "png"),
      selectInput(id("dpi"), tip_label("Resolution", "For PNG, TIFF and JPEG files and the plots in the Excel workbook. PDF and SVG are vector formats."),
                  c("150 dpi" = 150, "300 dpi" = 300, "600 dpi" = 600, "1200 dpi" = 1200), 600)),
    bslib::layout_columns(col_widths = c(6, 6), class = "mb-0",
      numericInput(id("w"), "Width (in)", NULL, 1, 30, 0.5),
      numericInput(id("h"), "Height (in)", NULL, 1, 30, 0.5)),
    p(class = "small text-muted", "Empty width and height: each plot's own size (a size set with Customize always wins)."))
}

#' The Customize dialog of one plot: its size and the options of the call
#' that made it, showing their current values
plot_customize_ui <- function(rec, plot) {
  pc <- plot_call(rec, plot)
  sz <- attr(rec$plots[[plot]], "user_size")
  own <- attr(rec$plots[[plot]], "size") %||% c(7, 5)
  modalDialog(title = tagList(icon("palette"), " Customize: ", plot), size = "l", easyClose = TRUE,
    if (pc$shared > 1)
      div(class = "alert alert-info small py-2", icon("circle-info"),
          sprintf(" These options belong to the call that makes %d plots of this result, so they change all of them.", pc$shared)),
    h6("Size"),
    bslib::layout_columns(col_widths = c(3, 3, 6),
      numericInput("cz_w", "Width (in)", if (length(sz)) sz[1], 1, 30, 0.5),
      numericInput("cz_h", "Height (in)", if (length(sz)) sz[2], 1, 30, 0.5),
      p(class = "small text-muted mt-4", sprintf("Empty: the size of all figures, or the plot's own size (%g x %g in).", own[1], own[2]))),
    if (length(pc$options)) tagList(
      h6(class = "mt-2", "Options of ", code(paste0(sub(".*::", "", pc$fun), "()"))),
      div(class = "opt-grid opt-grid-wide",
          lapply(pc$options, function(o) opt_widget(o, paste0("cz__", o$arg),
                                                    if (o$arg %in% names(pc$values)) pc$values[[o$arg]] else o$default))))
    else p(class = "text-muted small", "This plot has no further options."),
    footer = tagList(modalButton("Cancel"), actionButton("cz_apply", "Apply", icon = icon("check"), class = "btn-primary")))
}

# ---- Tables -------------------------------------------------------------------------------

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
result_ui <- function(res, pfx, session, fig = NULL) {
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
    names(plots) <- nms
    fig <- fig %||% function() list(format = "png", dpi = 600)
    save_one <- function(p, file) {
      f <- isolate(fig())
      sz <- plot_size(p, f$width, f$height)
      save_plot(p, file, f$format %||% "png", sz[1], sz[2], as.numeric(f$dpi %||% 600))
    }
    ext <- function() isolate(fig())$format %||% "png"
    dl_name <- function(nm) paste0(file_safe(paste(res$id, nm)), ".", ext())
    output[[oid("dlall")]] <- downloadHandler(
      filename = function() paste0(res$id, "_plots.zip"),
      content = function(file) {
        f <- isolate(fig())
        withProgress(message = "Saving the plots...", value = 0.3,
          zip_plots(lapply(nms, function(nm) list(name = paste(res$id, nm), plot = plots[[nm]])), file,
                    f$format %||% "png", f$width, f$height, as.numeric(f$dpi %||% 600)))
      })
    # Customize opens a dialog in the app (input$plot_customize); `sel` names the picker of many plots
    custom_btn <- function(nm = NULL, sel = NULL) {
      js <- jsonlite::toJSON(list(res = res$id, plot = nm, sel = sel), auto_unbox = TRUE, null = "null")
      tags$button(type = "button", class = "btn btn-sm btn-outline-secondary",
                  onclick = sprintf("Shiny.setInputValue('plot_customize', Object.assign(%s, {nonce: Math.random()}), {priority: 'event'})", js),
                  icon("palette"), " Customize")
    }
    can_custom <- function(nm) !is.null(res$plot_src[[nm]])
    px <- function(p) sprintf("%dpx", round(92 * (attr(p, "user_size") %||% attr(p, "size") %||% c(7, 5))[2]))
    dl_all <- if (length(plots) > 1)
      downloadButton(oid("dlall"), "All plots (.zip)", class = "btn-sm btn-outline-primary", icon = icon("file-zipper"))
    if (length(plots) <= 4) {
      out <- c(out, lapply(seq_along(plots), function(k) {
        id <- oid("p", k)
        output[[id]] <- renderPlot(draw_plot(plots[[k]]), res = 96)
        output[[oid("dl", k)]] <- downloadHandler(function() dl_name(nms[k]), function(file) save_one(plots[[k]], file))
        bslib::card(full_screen = TRUE,
          bslib::card_header(class = "d-flex align-items-center gap-2 flex-wrap", span(class = "me-auto", nms[k]),
            if (can_custom(nms[k])) custom_btn(nms[k]),
            downloadButton(oid("dl", k), "Download", class = "btn-sm btn-outline-secondary"),
            if (k == 1) dl_all),
          plotOutput(id, height = px(plots[[k]])))
      }))
    } else {
      # many plots: one at a time
      sid <- oid("psel")
      id <- oid("p")
      current <- function() { nm <- input[[sid]] %||% nms[1]; if (nm %in% nms) nm else nms[1] }
      output[[id]] <- renderPlot(draw_plot(plots[[current()]]), res = 96)
      output[[oid("dl")]] <- downloadHandler(function() dl_name(isolate(current())),
                                             function(file) save_one(plots[[isolate(current())]], file))
      out <- c(out, list(bslib::card(full_screen = TRUE,
        bslib::card_header(class = "d-flex align-items-center gap-2 flex-wrap", sprintf("Plots (%d)", length(plots)),
          div(class = "ms-auto plot-picker", selectInput(sid, NULL, nms, width = "300px")),
          if (any(vapply(nms, can_custom, TRUE))) custom_btn(sel = sid),
          downloadButton(oid("dl"), "Download", class = "btn-sm btn-outline-secondary"), dl_all),
        plotOutput(id, height = px(plots[[1]])))))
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
