# The session's workflow without Shiny: DIMS preprocessing runs, changes made
# to the data, the blocks of the replication script, the script and the log.
# Tested in tests/testthat/test-app.R.

pkg_version <- function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "not installed"
}

# ---- Data -------------------------------------------------------------------------

#' Code that reads the data, as written in the script. `src` describes where
#' the data came from: kind "file", "url" or "tpl", the file name, the URL.
data_code <- function(rd, src, md5) {
  pre <- switch(src$kind,
    url = c(paste("url <-", deparse(src$url)),
            sprintf('data_file <- tempfile(fileext = ".%s")', src$ext),
            'utils::download.file(url, data_file, mode = "wb")'),
    tpl = sprintf('# Example data: in the app, Data > Templates > "%s" > CSV saves %s',
                  TEMPLATES[[src$id]]$title, src$name),
    sprintf("# Data file: %s, in the working directory%s", src$name,
            if (!is.null(rd$sheet)) sprintf(' (sheet "%s")', rd$sheet) else ""))
  c(pre, fmt_steps(rd$code), sprintf('check_data(data, "%s")', md5))
}

#' A change made on the Data page, as one R call: column types or trimming
#' spaces. The call is run on the data and written to the script.
prep_call <- function(action, cols = NULL) {
  sub <- call("[", quote(data), as.call(c(list(as.name("c")), as.list(cols))))
  switch(action,
    factor = call("<-", sub, call("lapply", sub, quote(factor))),
    numeric = call("<-", sub, call("lapply", sub, quote(function(x) as.numeric(as.character(x))))),
    character = call("<-", sub, call("lapply", sub, quote(as.character))),
    trim = quote(data[] <- lapply(data, function(x) if (is.character(x)) trimws(x) else x)),
    stop("Unknown change: ", action))
}

apply_prep <- function(data, cl) {
  env <- new.env(parent = globalenv())
  env$data <- data
  out <- run_steps(list(cl), env)
  list(data = env$data, warnings = out$warnings)
}

# ---- DIMS preprocessing --------------------------------------------------------------

#' Run dimsprepr::run_DIpreprocess() with the Preprocess page settings `v` and
#' the sample information `map` (map_values()). The result is called `di`, or
#' `di_all` when several method combinations are compared.
run_dims <- function(v, data, map) {
  if (!requireNamespace("dimsprepr", quietly = TRUE))
    stop("DIMS preprocessing needs the dimsprepr package: ",
         'remotes::install_github("jllcalorio/dimsprepr")', call. = FALSE)
  if (is.null(data)) stop("Load data first (Data page).", call. = FALSE)
  po <- v$plot_opts
  v <- resolve_values(DI_SPEC, v[names(v) != "plot_opts"])
  v$plot_opts <- po
  for (i in DI_SPEC$inputs)
    if (isTRUE(i$required) && is.null(v[[i$id]])) stop("Please choose: ", i$label, call. = FALSE)
  steps <- DI_SPEC$build(v, list(data = data, map = map))
  multi <- max(lengths(v[c("norm", "trans", "scale_np", "scale_p")])) > 1
  target <- if (multi) "di_all" else "di"
  names(steps)[names(steps) == "res"] <- target
  env <- new.env(parent = globalenv())
  env$data <- data
  out <- run_steps(steps, env)
  obj <- get(target, envir = env)
  ok <- if (multi) di_ok(obj) else if (is.null(obj$error)) "di"
  if (!length(ok)) stop("Preprocessing failed: ", obj[["error"]] %||% obj[[1]]$error %||% "unknown error", call. = FALSE)
  list(obj = obj, multi = multi, code = fmt_steps(steps), messages = out$messages,
       warnings = out$warnings, settings = rbind(map_settings(map), settings_table(DI_SPEC, v)), values = v)
}

is_di <- function(x) inherits(x, c("run_DIpreprocess", "run_DIpreprocess_multi"))

# Combinations of a multi result that worked
di_ok <- function(obj) names(obj)[vapply(obj, function(r) is.list(r) && is.null(r$error), TRUE)]

di_select <- function(obj, sel = NULL) {
  if (!inherits(obj, "run_DIpreprocess_multi")) return(obj)
  obj[[sel %||% di_ok(obj)[1]]]
}

di_overview <- function(obj) {
  do.call(rbind, lapply(names(obj), function(nm) {
    r <- obj[[nm]]
    ok <- is.null(r$error)
    data.frame(Combination = nm, Samples = if (ok) nrow(r$data_nonpls) else NA_integer_,
               Features = if (ok) length(r$features_final) else NA_integer_,
               Status = if (ok) "OK" else paste("Failed:", r$error), stringsAsFactors = FALSE)
  }))
}

di_tables <- function(di) {
  val <- vapply(di$parameters, function(x) {
    if (is.null(x) || !length(x)) "(none)"
    else if (is.list(x)) paste(names(x), vapply(x, function(e) paste(format(e), collapse = ", "), ""),
                               sep = " = ", collapse = "; ")
    else paste(format(x), collapse = ", ")
  }, "")
  tables(`Samples and features after each step` = as_df(di$dimensions),
         `Tracked features` = if (NROW(di$track)) as_df(di$track),
         `Samples removed (failed injections)` = if (length(di$samples_removed))
           data.frame(Sample = as.character(unlist(di$samples_removed))),
         `Features drift correction could not correct` = if (length(di$uncorrected_features))
           data.frame(Feature = as.character(di$uncorrected_features)),
         Parameters = data.frame(Parameter = names(val), Value = unname(val), stringsAsFactors = FALSE))
}

# The data of each stage of a preprocessing result, with its sample information
DI_STAGES <- c("Final NONPLS (PCA, tests)" = "data_nonpls", "Final PLS (PLS-DA)" = "data_pls",
               "Transformed" = "data_transformed", "Normalized and imputed" = "data_imputed",
               "Normalized" = "data_normalized", "Drift-corrected" = "data_corrected",
               "Missing-value filtered" = "data_missing_filtered", "Raw" = "data_raw",
               "Final NONPLS, merged replicates" = "data_nonpls_merged", "Final PLS, merged replicates" = "data_pls_merged")
di_stages <- function(di) DI_STAGES[vapply(DI_STAGES, function(s) NROW(di[[s]]) > 0, TRUE)]
di_stage <- function(di, stage) {
  x <- as.data.frame(di[[stage]], check.names = FALSE)
  md <- di[[if (grepl("_merged$", stage)) "metadata_merged" else "metadata"]]
  md <- md[setdiff(names(md), "Group_")]
  i <- match(rownames(x), rownames(md))
  if (anyNA(i)) {
    if (NROW(md) != nrow(x)) return(x)
    i <- seq_len(nrow(x))
  }
  out <- cbind(md[i, , drop = FALSE], x)
  rownames(out) <- NULL
  out
}
# Every stage as a sheet of one workbook
stages_workbook <- function(file, di) {
  wb <- openxlsx::createWorkbook()
  st <- di_stages(di)
  for (k in seq_along(st)) {
    sh <- substr(names(st)[k], 1, 31)   # fixed names, valid in Excel
    openxlsx::addWorksheet(wb, sh)
    openxlsx::writeData(wb, sh, di_stage(di, st[[k]]), headerStyle = openxlsx::createStyle(textDecoration = "bold"))
    openxlsx::freezePane(wb, sh, firstRow = TRUE)
  }
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  tidy_xlsx(file)
}

#' Before/after plots of the preprocessing result `di`, with their code (only
#' the plots that could be drawn are kept)
di_plots <- function(di, opts = NULL) {
  calls <- list(
    di_plot_drift = if (!identical(di$parameters$drift_method, "none")) mk("dimsprepr::plot_beforeafter", quote(di)),
    di_plot_dist = call("$", mk("dimsprepr::plot_dist_beforeafter", quote(di)), quote(plot_combined)))
  titles <- c(di_plot_drift = "Drift and batch correction: before and after",
              di_plot_dist = "Distributions per sample and feature: before and after")
  calls <- apply_plot_opts(Filter(Negate(is.null), calls), opts)
  env <- new.env(parent = globalenv())
  env$di <- di
  out <- list(plots = list(), steps = list(), warnings = character(), env = env)
  for (nm in names(calls)) {
    r <- tryCatch(run_steps(calls[nm], env), error = function(e) e)
    p <- if (!inherits(r, "error")) get(nm, envir = env)
    if (inherits(r, "error") || !is_drawable(p)) {
      out$warnings <- c(out$warnings, paste0(titles[[nm]], ": ",
                                             if (inherits(r, "error")) conditionMessage(r) else "nothing to draw"))
      next
    }
    attr(p, "size") <- c(9, 6)
    out$plots[[titles[[nm]]]] <- p
    out$steps[[nm]] <- calls[[nm]]
  }
  out$plot_src <- lapply(stats::setNames(names(out$steps), titles[names(out$steps)]), function(nm) list(obj = nm, path = list()))
  out
}

di_record <- function(run, sel = NULL) {
  if (run$multi) sel <- sel %||% di_ok(run$obj)[1]
  di <- di_select(run$obj, sel)
  pl <- di_plots(di, run$values$plot_opts)
  head <- c(run$code, if (run$multi) sprintf('di <- di_all[["%s"]]', sel))
  list(tables = c(if (run$multi) list(`Method combinations` = di_overview(run$obj)), di_tables(di)),
       plots = pl$plots, code = c(head, fmt_steps(pl$steps)),
       notes = if (run$multi) sprintf("Combination shown: %s (set under 'Combination to use' on the Preprocess page).", sel),
       messages = run$messages, warnings = c(run$warnings, pl$warnings), settings = run$settings,
       selected = sel, steps = pl$steps, env = pl$env, plot_src = pl$plot_src, code_head = head)
}

#' The call that made plot `plot` of a result, its function and its options
plot_call <- function(rec, plot) {
  src <- rec$plot_src[[plot]]
  if (is.null(src)) return(NULL)
  cl <- rec$steps[[src$obj]]
  f <- step_fun(cl)
  list(obj = src$obj, call = cl, fun = f, options = plot_options(f), values = call_values(cl),
       shared = sum(vapply(rec$plot_src, function(s) identical(s$obj, src$obj), TRUE)))
}

#' The arguments changed in the Customize dialog: get(arg) returns a
#' widget's value. An argument set back to its default is removed (NULL).
customize_args <- function(rec, plot, get) {
  pc <- plot_call(rec, plot)
  args <- list()
  for (o in pc$options) {
    raw <- get(o$arg)
    if (is.null(raw)) next
    x <- opt_parse(o, raw)
    old <- if (o$arg %in% names(pc$values)) pc$values[[o$arg]] else o$default
    if (opt_same(x, old)) next
    args[o$arg] <- list(if (opt_same(x, o$default)) NULL else x)
  }
  args
}

#' Re-makes plot `plot` of a result with other arguments for the call that
#' made it (NULL removes an argument), then refreshes every plot that call
#' makes and the R code. `size` (inches, or NULL for automatic) is the
#' plot's own size. Returns the updated result; it is unchanged on error.
replot <- function(rec, plot, args = list(), size = attr(rec$plots[[plot]], "user_size")) {
  src <- rec$plot_src[[plot]]
  if (is.null(src)) stop("This plot cannot be customized.", call. = FALSE)
  if (length(args)) {
    steps <- rec$steps
    i <- match(src$obj, names(steps))
    steps[[i]] <- set_args(steps[[i]], args)
    # a copy, so a failed call leaves the result as it was
    env <- list2env(as.list(rec$env, all.names = TRUE), parent = parent.env(rec$env))
    # after set.seed(): run again from the seed, so the app and the script agree
    from <- if (any(!nzchar(names(steps)[seq_len(i)]))) 1 else i
    run_steps(steps[from:length(steps)], env)
    new_plots <- rec$plots
    for (nm in names(rec$plot_src)) {
      s <- rec$plot_src[[nm]]
      if (is.null(s) || !identical(s$obj, src$obj)) next
      p <- get_in(env[[s$obj]], s$path)
      if (!is_drawable(p)) stop("The new call did not return the same kind of plot.", call. = FALSE)
      for (a in c("size", "user_size")) attr(p, a) <- attr(rec$plots[[nm]], a)
      new_plots[[nm]] <- p
    }
    rec$plots <- new_plots
    rec$steps <- steps
    rec$env <- env
    rec$code <- c(rec$code_head, fmt_steps(steps))
    # the settings table (shown, and written to Excel and the log) records the change
    lab <- sprintf("Customized (%s): %s", sub(".*::", "", step_fun(steps[[i]])), vapply(names(args), opt_label, ""))
    val <- vapply(args, function(x) if (is.null(x)) "(default)" else paste(x, collapse = ", "), "")
    set <- rec$settings %||% data.frame(Setting = character(), Value = character())
    rec$settings <- rbind(set[!set$Setting %in% lab, , drop = FALSE],
                          data.frame(Setting = lab, Value = unname(val), stringsAsFactors = FALSE))
  }
  attr(rec$plots[[plot]], "user_size") <- size
  rec
}

# ---- Replication script and log -----------------------------------------------------------

#' One block of the script: data loaded ("data"), a change to the data
#' ("prep"), DIMS preprocessing ("dims") or an analysis ("analysis", left out
#' when its result is removed from Results)
new_block <- function(type, id, title, code, result = NULL, info = NULL, time = Sys.time()) {
  list(type = type, id = id, title = title, code = code, result = result, info = info,
       time = format(time, "%Y-%m-%d %H:%M:%S"))
}

script_header <- function(time = Sys.time()) c(
  "# R script written by the pondeR app. It repeats the steps and analyses done in the app.",
  sprintf("# Created %s with %s, pondeR %s, dimsprepr %s.", format(time, "%Y-%m-%d %H:%M"),
          R.version.string, pkg_version("pondeR"), pkg_version("dimsprepr")),
  "#",
  "# To replicate: put this script in the folder that holds the data file(s) named",
  "# below, make that folder the working directory (RStudio or Positron: Session >",
  "# Set Working Directory), and run the whole script. check_data() confirms that",
  "# the data are identical to the data used in the app.",
  "")

build_script <- function(blocks, keep = character(), time = Sys.time()) {
  body <- unlist(lapply(blocks, function(b) {
    if (identical(b$type, "analysis") && !b$result %in% keep) return(NULL)
    c(sprintf("# ---- %s: %s (%s) ----", b$id, b$title, b$time), b$code, "")
  }))
  c(script_header(time), "library(pondeR)", "",
    "# Fingerprint (MD5) of a data frame, to confirm the data are unchanged", FINGERPRINT_SRC, "",
    body %||% "# Nothing done yet.")
}

#' The log as plain text: how to replicate, the data used (with fingerprints),
#' the results with their settings, and every action with its time
log_text <- function(log, blocks, results, time = Sys.time()) {
  line <- strrep("-", 72)
  data_lines <- unlist(lapply(Filter(function(b) b$type %in% c("data", "prep", "dims"), blocks), function(b)
    c(sprintf("%s  %s  %s", b$id, b$time, b$title), if (length(b$info)) paste0("    ", b$info))))
  res_lines <- unlist(lapply(results, function(r) {
    s <- r$settings
    c(sprintf("%s  %s  %s", r$id, r$time, r$title), sprintf("    Data: %s", r$data_label),
      sprintf("    Functions: %s", r$funs),
      if (!is.null(s) && nrow(s)) sprintf("    %s: %s", s$Setting, s$Value),
      if (length(r$warnings)) sprintf("    Warning: %s", r$warnings), "")
  }))
  act <- if (!is.null(log) && nrow(log)) sprintf("%s  %-20s %s", log$Time, log$Event, log$Details)
  c("pondeR app log", line,
    sprintf("Saved: %s", format(time, "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("%s; pondeR %s; dimsprepr %s", R.version.string, pkg_version("pondeR"), pkg_version("dimsprepr")),
    "", "HOW TO REPLICATE", line,
    "1. Use the same data file(s), listed under DATA below.",
    "2. Run the R script saved from the Log page in the folder that holds the data.",
    "   check_data() in the script confirms the data are identical (same fingerprint).",
    "3. Or load the data in the app and compare the fingerprint (Log > Data check).",
    "", "DATA AND PREPROCESSING", line, data_lines %||% "(none)",
    "", "RESULTS", line, res_lines %||% "(none)",
    "", "ACTIVITY", line, act %||% "(none)")
}
