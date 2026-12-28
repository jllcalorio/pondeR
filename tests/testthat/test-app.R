# Tests for the point-and-click app in inst/app (pondeR::run_app()).
#
# The app's non-Shiny code (helpers.R, specs.R, workflow.R) is sourced into an
# environment, so most tests run without starting Shiny. The last test drives
# the app's server with shiny::testServer(). In Positron or RStudio:
#   devtools::test(filter = "app")
# The analysis tests are skipped on CRAN; each one is skipped when a package
# it needs is not installed.

app_dir <- function() {
  d <- system.file("app", package = "pondeR")
  if (!nzchar(d)) d <- test_path("..", "..", "inst", "app")
  d
}

# The app's helpers, sourced once per test run (NULL when the app is missing)
load_app <- local({
  env <- NULL
  function() {
    if (is.null(env) && dir.exists(file.path(app_dir(), "R"))) {
      e <- new.env(parent = globalenv())
      for (f in c("helpers.R", "specs.R", "workflow.R"))
        sys.source(file.path(app_dir(), "R", f), envir = e, keep.source = FALSE)
      env <<- e
    }
    env
  }
})
app <- function() {
  skip_if_not_installed("readxl")
  a <- load_app()
  skip_if(is.null(a), "The app folder (inst/app) was not found.")
  a
}

tpl_data <- function(a, id) a$read_data(a$template_csv(id), paste0(id, ".csv"))$data

# Settings for a test run: the app's defaults, exactly what a user gets by
# loading the example data and pressing Run without changing anything
test_values <- function(a, sp, ctx, src = "data") a$input_defaults(sp, ctx, src)

# An analysis as the app stores it in Results
as_record <- function(a, sp, r, n) {
  c(r, list(id = sprintf("A%02d", n), spec = sp$id, title = sp$title, funs = paste(sp$funs, collapse = ", "),
            data_label = "test data", time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), source = "Data table"))
}

# ---- Data ---------------------------------------------------------------------------

test_that("templates read back with their column names, from CSV and Excel alike", {
  a <- app()
  for (id in names(a$TEMPLATES)) {
    made <- a$TEMPLATES[[id]]$make()
    csv <- tpl_data(a, id)
    expect_identical(names(csv), names(made), info = id)
    expect_identical(dim(csv), dim(made), info = id)
    xl <- a$read_data(a$template_xlsx(id, withr::local_tempfile(fileext = ".xlsx")), "t.xlsx")$data
    expect_identical(a$fingerprint(xl), a$fingerprint(csv), info = id)
  }
})

test_that("read_data guesses separators, keeps names as written, and its code reads the same data", {
  a <- app()
  dir <- withr::local_tempdir()
  writeLines(c("Sample ID;Body mass (kg);Group", "S1;70,5;A", "S2;80,25;B", "S3;;A"),
             file.path(dir, "semi.csv"))
  rd <- a$read_data(file.path(dir, "semi.csv"), "semi.csv")
  expect_identical(names(rd$data), c("Sample ID", "Body mass (kg)", "Group"))
  expect_equal(rd$data[["Body mass (kg)"]], c(70.5, 80.25, NA))
  withr::local_dir(dir)
  env <- new.env(parent = globalenv())
  a$run_steps(rd$code, env)
  expect_identical(a$fingerprint(env$data), a$fingerprint(rd$data))
})

test_that("the fingerprint sees values, column order, types and factor levels", {
  a <- app()
  d <- data.frame(id = c("a", "b", "c"), x = c(1L, 2L, 3L), g = c("u", "v", "u"))
  f0 <- a$fingerprint(d)
  expect_match(f0, "^[0-9a-f]{32}$")
  d_dbl <- d; d_dbl$x <- as.numeric(d_dbl$x)
  expect_identical(a$fingerprint(d_dbl), f0)          # CSV integers = Excel doubles
  d_val <- d; d_val$x[2] <- 5L
  expect_false(identical(a$fingerprint(d_val), f0))
  expect_false(identical(a$fingerprint(d[, c(2, 1, 3)]), f0))
  d_fac <- d; d_fac$g <- factor(d_fac$g)
  expect_false(identical(a$fingerprint(d_fac), f0))
  d_lev <- d_fac; d_lev$g <- factor(d_lev$g, levels = c("v", "u"))
  expect_false(identical(a$fingerprint(d_lev), a$fingerprint(d_fac)))
  expect_message(a$check_data(d, f0), "Data check passed")
  expect_warning(a$check_data(d_val, f0), "differ")
})

test_that("data checks flag likely problems", {
  a <- app()
  d <- data.frame(id = sprintf("S%02d", 1:12), num_txt = as.character(1:12), sp = c(" a", rep("b", 11)),
                  one = 1, stringsAsFactors = FALSE)
  ck <- a$data_check(d)
  notes <- stats::setNames(ck$Notes, ck$Column)
  expect_match(notes[["num_txt"]], "numbers stored as text")
  expect_match(notes[["sp"]], "spaces")
  expect_match(notes[["one"]], "only one value")
  expect_identical(ck$`Most frequent`[ck$Column == "id"], "(all values different)")
})

# ---- Generated code --------------------------------------------------------------------

test_that("generated calls leave out defaults and stay valid R", {
  a <- app()
  skip_if_not_installed("dimsprepr")
  # a vector default that is not a list of choices is kept when it differs
  expect_identical(deparse(a$mk("dimsprepr::run_DIpreprocess", x = quote(d), qc_types = "QC")),
                   'dimsprepr::run_DIpreprocess(x = d, qc_types = "QC")')
  expect_identical(deparse(a$mk("dimsprepr::run_DIpreprocess", x = quote(d), qc_types = c("QC", "SQC", "EQC"))),
                   "dimsprepr::run_DIpreprocess(x = d)")
  # match.arg() choices: the first one is the default
  expect_false(grepl("test_type_continuous", deparse1(a$mk("pondeR::run_summarytable", data = quote(d),
                                                          test_type_continuous = "auto"))))
  long <- list(
    quote(dimsprepr::plot_dist_beforeafter(di, group_by = "feature")$plot_combined),
    quote(data[c("Smoker", "Diabetes", "Sex", "Group", "A_long_column_name")] <-
            lapply(data[c("Smoker", "Diabetes", "Sex", "Group", "A_long_column_name")], factor)),
    a$mk("pondeR::run_summarytable", data = quote(data), summarize_what = c("Sex", "Age", "BMI", "SBP", "Glucose",
         "Cholesterol", "Smoker", "Diabetes"), split_by = "Group"))
  for (cl in long) {
    txt <- a$fmt_call(cl, "a_fairly_long_object_name")
    expect_silent(parse(text = txt))
    lines <- strsplit(txt, "\n")[[1]]
    # no bracket alone on a line, except the one that closes the call
    expect_false(any(grepl("^\\s*[])]+,?\\s*$", lines[-length(lines)])))
  }
})

# ---- Analyses ---------------------------------------------------------------------------

# One test per analysis
for (id in names(load_app()$SPECS)) local({
  id <- id
  test_that(paste("analysis", id, "runs on its template and its code is valid R"), {
    skip_on_cran()
    a <- app()
    sp <- a$SPECS[[id]]
    for (p in sp$needs) skip_if_not_installed(p)
    ctx <- list(data = tpl_data(a, sp$template))
    r <- a$run_analysis(sp, test_values(a, sp, ctx), ctx, 1)
    expect_gt(length(r$tables) + length(r$plots) + length(r$gt), 0)
    for (t in r$tables) expect_s3_class(t, "data.frame")
    expect_true(all(vapply(r$plots, a$is_drawable, TRUE)))
    # every plot can be customized: the call that made it is known
    expect_false(any(vapply(r$plot_src, is.null, TRUE)))
    expect_silent(parse(text = paste(r$code, collapse = "\n")))
    expect_s3_class(r$settings, "data.frame")
  })
})

# ---- Plot options, Customize and figure files ---------------------------------------------

test_that("untouched plot options change nothing", {
  a <- app()
  # what each widget shows untouched
  shown <- function(o) if (o$type %in% c("txt", "strs", "nums")) paste(o$default %||% "", collapse = ", ")
                       else if (o$type == "num" && is.null(o$default)) NA
                       else if (o$type == "theme" && is.null(o$default)) "" else o$default
  dims <- c(list(a$DI_SPEC), a$DIMS_SPECS)
  for (sp in c(a$SPECS, if (requireNamespace("dimsprepr", quietly = TRUE)) dims)) {
    specs <- a$plot_opt_specs(a$spec_plot_calls(sp))
    ids <- unlist(lapply(names(specs), function(f) lapply(specs[[f]], function(o) a$opt_id(f, o$arg))))
    vals <- stats::setNames(unlist(lapply(specs, function(s) lapply(s, shown)), recursive = FALSE), ids)
    expect_length(a$plot_opt_values(specs, function(id) vals[[id]]), 0)
  }
})

test_that("plot options reach the code, and one plot can be re-made with other options", {
  skip_on_cran()
  a <- app()
  sp <- a$SPECS$diff
  ctx <- list(data = tpl_data(a, "clinical"))
  v <- test_values(a, sp, ctx)
  v$plot_opts <- list(.all = list(base_size = 13), plot_diff = list(plot_title = "Groups"))
  r <- a$run_analysis(sp, v, ctx, 1)
  expect_true(any(grepl("base_size = 13", r$code)) && any(grepl('plot_title = "Groups"', r$code)))
  expect_true(any(grepl("Plot option", r$settings$Setting)))
  nm <- names(r$plots)[1]
  args <- a$customize_args(r, nm, function(arg) if (arg == "plot_type") "violin" else NULL)
  expect_identical(args, list(plot_type = "violin"))
  r2 <- a$replot(r, nm, args, size = c(6, 4))
  expect_true(any(grepl('plot_type = "violin"', r2$code)) && any(grepl("base_size = 13", r2$code)))
  expect_identical(attr(r2$plots[[nm]], "user_size"), c(6, 4))
  expect_true("Customized (plot_diff): Plot type" %in% r2$settings$Setting)
  expect_false(any(grepl("violin", r$code)))                       # the original is unchanged
  # back to the default: the argument leaves the call
  r3 <- a$replot(r2, nm, a$customize_args(r2, nm, function(arg) if (arg == "plot_type") "boxplot" else NULL))
  expect_false(any(grepl("plot_type", r3$code)))
})

test_that("figures save in every format, and a zip holds every plot", {
  a <- app()
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point()
  for (fmt in a$FIG_FORMATS) {
    f <- withr::local_tempfile(fileext = paste0(".", fmt))
    a$save_plot(p, f, fmt, 3, 2, 100)
    expect_gt(file.size(f), 0)
  }
  z <- a$zip_plots(list(list(name = "A01 plot", plot = p), list(name = "A01 plot", plot = p)),
                   withr::local_tempfile(fileext = ".zip"), dpi = 72)
  expect_identical(utils::unzip(z, list = TRUE)$Name, c("A01_plot.png", "A01_plot_1.png"))
  attr(p, "size") <- c(9, 6)
  expect_identical(a$plot_size(p), c(9, 6))
  expect_identical(a$plot_size(p, 5, 4), c(5, 4))
  attr(p, "user_size") <- c(3, 3)
  expect_identical(a$plot_size(p, 5, 4), c(3, 3))
})

test_that("the angles of all plots start empty when the plots start from different angles", {
  a <- app()
  all <- a$plot_opt_specs(a$spec_plot_calls(a$SPECS$diff))$.all
  expect_null(all$x_angle$default)           # plot_diff: 0, or 45 for long group names
  expect_identical(all$y_angle$default, 0)
})

test_that("pickers that cannot share a column are real column pickers of their analysis", {
  a <- app()
  for (sp in Filter(function(s) length(s$excl), a$SPECS)) {
    cols <- vapply(Filter(function(i) i$type == "col", sp$inputs), `[[`, "", "id")
    expect_true(all(sp$excl %in% cols), info = sp$id)
    expect_true(all(c(names(sp$swap), sp$swap) %in% sp$excl), info = sp$id)
  }
  expect_identical(a$SPECS$linreg$swap, c(feat = "conf", conf = "feat"))
})

test_that("an analysis that cannot run says why", {
  a <- app()
  sp <- a$SPECS$summary
  expect_error(a$run_analysis(sp, list(), list(data = NULL)), "Load data first")
  ctx <- list(data = tpl_data(a, "clinical"))
  expect_error(a$run_analysis(sp, list(src = "di"), ctx), "no DIMS preprocessing result")
})

test_that("penalized regression without a test set reports cross-validated performance", {
  skip_on_cran()
  for (p in c("glmnet", "caret")) skip_if_not_installed(p)
  a <- app()
  sp <- a$SPECS$regreg
  ctx <- list(data = tpl_data(a, "clinical"))
  v <- utils::modifyList(test_values(a, sp, ctx), list(feat = c("Age", "BMI", "Glucose"), train = 1))
  r <- a$run_analysis(sp, v, ctx, 1)
  expect_true(any(grepl("train_percent = 1", r$code)))
  expect_true(all(c("Best model: performance (cross-validation)", "Predictions (cross-validation)") %in% names(r$tables)))
  expect_false(any(grepl("test set", names(r$tables))))
})

# ---- DIMS preprocessing -------------------------------------------------------------------

test_that("DIMS preprocessing runs, its result feeds the analyses, and combinations can be chosen", {
  skip_on_cran()
  skip_if_not_installed("dimsprepr")
  a <- app()
  data <- tpl_data(a, "omics")
  mv <- a$input_defaults(a$MAP_SPEC, list(data = data))
  m <- a$map_values(function(id) mv[[id]])
  expect_identical(c(m$sample, m$group, m$qc, m$inj), c("Sample", "Group", "QC", "InjectionSequence"))
  v <- a$input_defaults(a$DI_SPEC, list(data = data))
  run <- a$run_dims(v, data, m)
  expect_true(a$is_di(run$obj))
  expect_false(run$multi)
  expect_true(any(grepl('qc_types = "QC"', run$code)))
  expect_true("Group" %in% run$settings$Setting)            # the sample information is recorded
  rec <- a$di_record(run)
  expect_gt(length(rec$tables), 0)
  expect_false(any(grepl("Distributions", rec$warnings)))   # every DIMS plot was drawn
  expect_length(rec$plots, 2)
  ctx <- list(data = data, di = run$obj, qc = "QC")
  # every analysis that accepts a dimsprepr result, with its defaults
  # (mixed models need repeated subjects, which the example does not have)
  for (sp in Filter(function(s) isTRUE(s$di) && s$id != "mixed", a$SPECS)) {
    if (!all(vapply(sp$needs, requireNamespace, TRUE, quietly = TRUE))) next
    r <- a$run_analysis(sp, test_values(a, sp, ctx, "di"), ctx, 1)
    expect_gt(length(r$tables) + length(r$plots), 0, label = sp$id)
  }
  # two normalizations to compare: one result per combination
  # every quality check: the raw data (sample information from the Data page) and the result
  dctx <- c(ctx, list(map = m))
  for (sp in a$DIMS_SPECS) {
    r <- a$run_analysis(sp, test_values(a, sp, dctx), dctx, 1)
    expect_gt(length(r$plots), 0, label = sp$id)
    expect_false(any(vapply(r$plot_src, is.null, TRUE)), label = sp$id)   # each plot can be customized
  }
  if (!is.null(a$DIMS_SPECS$qc_pca)) {   # dimsprepr after 1.0.1
    qv <- utils::modifyList(test_values(a, a$DIMS_SPECS$qc_pca, dctx), list(stage = "data_imputed"))
    expect_true(any(grepl("di$data_imputed", a$run_analysis(a$DIMS_SPECS$qc_pca, qv, dctx, 2)$code, fixed = TRUE)))
  }
  expect_error(a$run_analysis(a$DIMS_SPECS$ba_dist, list(), list(data = data, map = m)), "Preprocess the data first")
  # the processed data of every stage, with the sample information
  st <- a$di_stage(run$obj, "data_nonpls")
  expect_identical(names(st)[1:2], c("Sample", "Group"))
  expect_identical(nrow(st), nrow(run$obj$data_nonpls))
  xl <- withr::local_tempfile(fileext = ".xlsx")
  a$stages_workbook(xl, run$obj)
  expect_identical(openxlsx::getSheetNames(xl), names(a$di_stages(run$obj)))
  # two normalizations to compare: one result per combination
  v$norm <- c("median", "pqn_global")
  run2 <- a$run_dims(v, data, m)
  expect_true(run2$multi)
  expect_setequal(a$di_ok(run2$obj), c("median_log10", "pqn_global_log10"))
  rec2 <- a$di_record(run2, "pqn_global_log10")
  expect_identical(rec2$selected, "pqn_global_log10")
  expect_true('di <- di_all[["pqn_global_log10"]]' %in% rec2$code)
  # dimsprepr 1.0.0.9000: conditioning QCs and ComBat batch alignment
  skip_if_not("batch_method" %in% names(formals(dimsprepr::run_DIpreprocess)), "dimsprepr is older than 1.0.0.9000")
  v$norm <- "median"
  run3 <- a$run_dims(utils::modifyList(v, list(combat = TRUE, cond_qc = 1)), data, m)
  expect_true(a$is_di(run3$obj))
  expect_true(any(grepl('batch_method = "ComBat"', run3$code)) && any(grepl("conditioning_qc = 1L", run3$code)))
})

# ---- Replication: script, Excel workbook and log ------------------------------------------------

test_that("the R script replicates the session, and the workbook and log hold it all", {
  skip_on_cran()
  a <- app()
  dir <- withr::local_tempdir()
  nm <- paste0(a$template_file("clinical"), ".csv")
  file.copy(a$template_csv("clinical"), file.path(dir, nm))
  rd <- a$read_data(file.path(dir, nm), nm)
  md5 <- a$fingerprint(rd$data)
  blocks <- list(a$new_block("data", "D1", paste("Data:", nm),
                             a$data_code(rd, list(kind = "tpl", id = "clinical", name = nm), md5),
                             info = paste("fingerprint", md5)))
  cl <- a$prep_call("factor", "Smoker")
  data <- a$apply_prep(rd$data, cl)$data
  expect_s3_class(data$Smoker, "factor")
  blocks <- c(blocks, list(a$new_block("prep", "C1", "Data change", c(a$fmt_call(cl),
                                       sprintf('check_data(data, "%s")', a$fingerprint(data))))))
  ctx <- list(data = data)
  results <- list()
  for (id in c("summary", "assoc", "logreg")) {
    sp <- a$SPECS[[id]]
    n <- length(results) + 1
    rec <- as_record(a, sp, a$run_analysis(sp, test_values(a, sp, ctx), ctx, n), n)
    results[[rec$id]] <- rec
    blocks <- c(blocks, list(a$new_block("analysis", rec$id, sp$title, rec$code, result = rec$id)))
  }
  # A02 removed from Results: left out of the script
  keep <- c("A01", "A03")
  script <- a$build_script(blocks, keep = keep)
  expect_false(any(grepl("A02", script)))
  f <- file.path(dir, "script.R")
  writeLines(script, f)
  expect_silent(parse(f))

  # Run the script where the data are: both data checks pass, results match
  withr::local_dir(dir)
  env <- new.env(parent = globalenv())
  msgs <- character()
  withCallingHandlers(sys.source(f, envir = env),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
                      warning = function(w) invokeRestart("muffleWarning"))
  expect_identical(sum(grepl("Data check passed", msgs)), 2L)
  for (id in keep) {
    r <- results[[id]]
    R <- mget(unname(r$objects), envir = env)
    names(R) <- names(r$objects)
    expect_equal(a$SPECS[[r$spec]]$show(R, r$values)$tables, r$tables, info = id)
  }
  expect_false(exists("assoc_2", envir = env))

  # Excel workbook: one sheet per analysis, pictures, and no broken links
  xl <- file.path(dir, "results.xlsx")
  log <- data.frame(Time = format(Sys.time()), Event = "Analysis", Details = "test")
  a$write_workbook(xl, results[keep], script, log, check = a$data_check(data),
                   overview = a$data_overview(data), data = data)
  sheets <- openxlsx::getSheetNames(xl)
  expect_identical(sheets[1], "Contents")
  expect_true(all(c("Data check", "Data", "R script", "Log") %in% sheets))
  expect_length(grep("^A0[13] ", sheets), 2)
  back <- readxl::read_excel(xl, sheet = "Data")
  expect_identical(names(back), names(data))
  expect_identical(nrow(back), nrow(data))
  unz <- withr::local_tempdir()
  utils::unzip(xl, exdir = unz)
  files <- list.files(unz, recursive = TRUE, all.files = TRUE)
  expect_length(grep("^xl/media/", files), sum(vapply(results[keep], function(r) length(r$plots), 0L)))
  # stricter readers (Python's openpyxl, pandas) refuse links to missing parts
  for (rf in grep("_rels/", files, value = TRUE)) {
    x <- paste(readLines(file.path(unz, rf), warn = FALSE), collapse = "")
    rels <- regmatches(x, gregexpr("<Relationship [^>]*/>", x))[[1]]
    rels <- rels[!grepl('TargetMode="External"', rels, fixed = TRUE)]
    targets <- sub('.*Target="([^"]*)".*', "\\1", rels)
    expect_true(all(vapply(targets, function(t) a$part_path(dirname(dirname(rf)), t) %in% files, TRUE)), info = rf)
  }

  # Report: one page with every result kept, its plots embedded
  rep <- file.path(dir, "report.html")
  a$write_report(rep, results[keep], about = data.frame(Item = "Data", Value = nm), script = script, dpi = 50)
  html <- paste(readLines(rep, encoding = "UTF-8"), collapse = "
")
  expect_identical(lengths(regmatches(html, gregexpr("data:image/png;base64", html, fixed = TRUE))),
                   sum(vapply(results[keep], function(r) length(r$plots), 0L)))
  expect_true(grepl("A03 - ", html, fixed = TRUE) && !grepl("A02 - ", html, fixed = TRUE))

  # Log: how to replicate, the data with their fingerprint, the results
  txt <- a$log_text(log, blocks, results[keep])
  expect_true(all(c("HOW TO REPLICATE", "DATA AND PREPROCESSING", "RESULTS", "ACTIVITY") %in% txt))
  expect_true(any(grepl(md5, txt, fixed = TRUE)))
  expect_true(any(grepl("A03", txt)) && !any(grepl("A02", txt)))
})

# ---- The app's server ---------------------------------------------------------------------

test_that("the app's server loads data, changes it, runs analyses and keeps the script", {
  skip_on_cran()
  for (p in c("shiny", "bslib", "DT", "readxl")) skip_if_not_installed(p)
  skip_if_not(dir.exists(app_dir()))
  shiny::testServer(shiny::shinyAppDir(app_dir()), {
    session$setInputs(src_type = "tpl", tpl = "clinical", sep = "auto", dec = "auto", na = "")
    session$setInputs(load_tpl = 1)
    expect_identical(dim(rv$data), c(150L, 10L))
    md5 <- rv$md5
    session$setInputs(conv_cols = "Smoker", conv_to = "factor")
    session$setInputs(conv_apply = 1)
    expect_s3_class(rv$data$Smoker, "factor")
    expect_false(identical(rv$md5, md5))
    session$setInputs(analysis = "summary", `summary-src` = "data")
    session$setInputs(`summary-run` = 1)
    expect_named(rv$results, "A01")
    expect_gt(length(rv$results$A01$tables), 0)
    expect_identical(vapply(rv$blocks, `[[`, "", "type"), c("data", "prep", "analysis"))
    expect_true(grepl("run_summarytable", output$script_text))
    expect_true(all(c("Data loaded", "Data changed", "Analysis") %in% rv$log$Event))
    # "Run again with these settings" sends the result's settings back to its analysis
    session$setInputs(res_edit = "A01")
    expect_identical(rv$restore$spec, "summary")
    expect_identical(rv$restore$values, rv$results$A01$values)
  })
})

test_that("the DIMS app's server loads data, finds the sample information, checks and preprocesses", {
  skip_on_cran()
  for (p in c("shiny", "bslib", "DT", "readxl", "dimsprepr")) skip_if_not_installed(p)
  skip_if_not("plot_missing" %in% getNamespaceExports("dimsprepr"), "dimsprepr lacks the QC plots")
  dims_dir <- file.path(dirname(app_dir()), "dimsapp")
  skip_if_not(dir.exists(dims_dir))
  a <- app()   # the server sees its own variables only, not the app's functions
  shiny::testServer(shiny::shinyAppDir(dims_dir), {
    session$setInputs(src_type = "tpl", tpl = "omics", sep = "auto", dec = "auto", na = "")
    session$setInputs(load_tpl = 1)
    session$setInputs(`map-sample` = "Sample", `map-group` = "Group", `map-qc` = "QC", `map-batch` = "Batch",
                      `map-inj` = "InjectionSequence", `map-subject` = "SubjectID")
    expect_identical(map()$group, "Group")
    session$setInputs(analysis = "qc_missing")
    session$setInputs(`qc_missing-thr` = 0.2, `qc_missing-iqr` = 3, `qc_missing-incl_qc` = FALSE)
    session$setInputs(`qc_missing-run` = 1)
    expect_named(rv$results, "A01")
    expect_true("Sample ID" %in% rv$results$A01$settings$Setting)
    dv <- a$input_defaults(a$DI_SPEC, list(data = rv$data))
    dv <- dv[!vapply(dv, is.null, TRUE) & names(dv) != "src"]
    do.call(session$setInputs, stats::setNames(dv, paste0("dims-", names(dv))))
    session$setInputs(`dims-run` = 1)
    expect_null(rv$errors$dims)
    expect_true(a$is_di(rv$di))
    expect_identical(vapply(rv$blocks, `[[`, "", "type"), c("data", "analysis", "dims"))
  })
})
