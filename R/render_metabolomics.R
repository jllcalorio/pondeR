#' Render a full metabolomics analysis report
#'
#' Runs the complete untargeted metabolomics workflow on one dataset and writes
#' a single self-contained HTML report that explains and interprets every
#' table and figure. The workflow covers preprocessing (missing values,
#' QC-based drift and batch correction, imputation, normalization,
#' transformation, QC quality filters, scaling), quality control, PCA, PLS-DA /
#' OPLS-DA with permutation tests, fold changes and statistical tests with
#' false-discovery-rate control, volcano plots, ROC analysis, elastic-net
#' (regularized) logistic regression and a synthesis across comparisons.
#' All analyses run in the R session first, so input problems surface
#' immediately; Quarto then only draws the report.
#'
#' @section What you get:
#' In a \code{results} folder next to the input file (or in \code{output_dir}):
#' \itemize{
#'   \item \code{<name>_report.html}: the report. It needs no other file; every
#'     figure has a button that downloads it as a 600 dpi PNG, and one button
#'     downloads all tables as one Excel workbook (one sheet per table, always
#'     complete whatever filters are applied in the page). In figures whose
#'     points are samples or features, hovering a point shows the sample ID
#'     (or feature) when the \pkg{plotly} package is installed; the downloaded
#'     PNG is static.
#'   \item \code{<name>_results.rds}: every result object, for further work.
#' }
#'
#' @section Two groups or more:
#' QC samples and blanks (\code{qc_types} and \code{blank_types} of
#' \code{run_DIpreprocess()}) never enter a
#' comparison. With two study groups the report has one comparison. With
#' three or more it adds an overall analysis of all groups (PLS-DA, ANOVA /
#' Kruskal-Wallis with post hoc tests, multinomial elastic net) and then
#' analyses every pair of groups exactly as a two-group study: fold changes,
#' tests, volcano plot, ROC curves, OPLS-DA and the elastic net of a pair all
#' use the samples of that pair only, so its tables and figures always agree.
#' The comparison "A vs B" uses B as the reference: fold change = A / B, and a
#' positive log2 fold change means higher in A.
#'
#' @section Fallbacks:
#' When the data do not allow a step, the report says why and continues:
#' drift correction needs enough QC injections per batch (it retries with
#' \code{min_QC = 4}, then skips the correction); OPLS-DA falls back to one
#' forced orthogonal component and then to PLS-DA; the elastic net uses
#' cross-validation instead of a hold-out set when groups are small and the
#' lambda minimizing the error when the one-standard-error rule keeps no
#' feature; groups with fewer than three samples are left out of the
#' comparisons. Every fallback is listed in the report's analysis log.
#'
#' @section Data layout:
#' Samples are rows and features are columns in \code{features}; \code{metadata}
#' has one row per sample. Supply either
#' \itemize{
#'   \item two files (\code{features}, \code{metadata}), or one workbook with two
#'     sheets (\code{features_sheet}, \code{metadata_sheet}), or
#'   \item one table holding metadata and features together (give only
#'     \code{features}); all non-numeric columns plus the columns named in
#'     \code{run_DIpreprocess()} (\code{sample_id_col}, \code{group_col},
#'     \code{batch_col}, \code{injection_col}) and \code{metadata_cols} are
#'     treated as metadata, the rest as features.
#' }
#' Supported formats: \code{.csv}, \code{.tsv}/\code{.txt}, \code{.xlsx}/\code{.xls}.
#' A data frame can also be given instead of a path (then set \code{output_dir}).
#' Features may carry a sample ID column, or be in the same row order as
#' \code{metadata}; a features table with samples as columns is transposed
#' automatically. Metadata column names are matched ignoring case and
#' punctuation, and an injection-order column called \code{Injection},
#' \code{InjectionOrder}, \code{InjectionSequence} or \code{RunOrder} is found
#' automatically. Without a batch column all samples form one batch; without
#' an injection-order column drift correction is skipped.
#'
#' @section Settings of each step:
#' Every setting belongs to the function that uses it. Write those functions
#' after the input files, with the arguments you want to change:
#' \preformatted{
#' render_metabolomics("features.csv", "metadata.csv",
#'   run_DIpreprocess(sample_id_col = "SampleID", qc_types = c("QC", "SQC"),
#'                    drift_method = "tGAM", rsd_threshold = 0.2),
#'   run_foldchange(up = 2, arrange = c("Case", "Control")),
#'   run_diff(test_alpha = 0.01),
#'   run_regreg(alpha = 1))       # LASSO instead of elastic net
#' }
#' They are not run as written: \code{render_metabolomics()} reads their
#' arguments and calls each function itself, with its own defaults replaced
#' by yours. \code{run_diff = list(test_alpha = 0.01)} is the same as
#' \code{run_diff(test_alpha = 0.01)}. Functions:
#' \code{dimsprepr::run_DIpreprocess} (all preprocessing),
#' \code{dimsprepr::plot_dist_beforeafter}, dimsprepr's diagnostic plots
#' (\code{plot_missing}, \code{plot_qc_rsd}, \code{plot_pca_beforeafter},
#' \code{plot_meansd_beforeafter}, \code{plot_qc_trend}, \code{plot_qc_pca},
#' \code{plot_qc_metrics} and \code{plot_qc_markers}; the pre-analytical
#' marker plot is drawn only when its features are named, e.g.
#' \code{plot_qc_markers(plot_what = c("hypoxanthine", "lactate"))}),
#' \code{\link{run_pca}}, \code{\link{plot_scree}},
#' \code{\link{run_pls}}, \code{\link{plot_score}} (PCA and PLS plots),
#' \code{plot_score.pca} and \code{plot_score.pls} (only that plot; they
#' override \code{\link{plot_score}}), \code{\link{run_foldchange}}, \code{\link{run_diff}},
#' \code{\link{plot_volcano}}, \code{\link{plot_meanmap}}, \code{\link{run_auc}},
#' \code{\link{run_regreg}}. Argument names are checked against the function;
#' a function given twice is combined, each argument once.
#'
#' Defaults the workflow sets, and arguments with a wider effect:
#' \itemize{
#'   \item \code{run_DIpreprocess}: \code{normalize_method = "sum"} (every
#'     sample, QC samples included, is divided by its own total intensity) and
#'     \code{transform_method = "log10"}. Samples with abnormally many missing
#'     values (likely failed injections) are removed by dimsprepr's sample
#'     check (\code{missing_sample_iqr}, default \code{3}), not by
#'     \code{outliers}; \code{missing_sample_iqr = NULL} turns it off, and the
#'     report then lists the samples the default rule would have removed.
#'     QC injections that condition the instrument at the start of each
#'     batch go in \code{conditioning_qc} (their sample IDs, or \code{n} for
#'     the first \code{n} QC injections of every batch), not in
#'     \code{outliers}: they take no part in preprocessing and the report
#'     lists them as conditioning QCs.
#'     Its column names
#'     (\code{sample_id_col}, \code{group_col}, \code{batch_col},
#'     \code{injection_col}) are used for reading the data and are matched
#'     ignoring case and punctuation. Without \code{qc_types}, labels such as
#'     \code{"PQC"} or \code{"Pooled QC"} (a word QC, alone or after one
#'     letter) count as QC besides \code{"QC"}, \code{"SQC"} and \code{"EQC"};
#'     give it to use exactly the labels listed. Without \code{blank_types},
#'     labels containing \code{blank} or \code{blk} are blanks
#'     (\code{character(0)}: none); blanks are used for blank filtering, then removed.
#'   \item \code{run_foldchange(arrange = )} lists every study group and sets
#'     the direction of every comparison, as in \code{\link{run_foldchange}}:
#'     \code{arrange[i]} vs \code{arrange[j]} for \eqn{i < j}, the later group
#'     being the reference (\code{c("Case", "Control")} gives fold change =
#'     Case / Control). Without it, one group whose name contains
#'     \code{control}, \code{healthy}, \code{normal}, \code{placebo},
#'     \code{baseline}, \code{vehicle} or \code{sham} is the reference, and the
#'     other groups are compared in alphabetical order (later vs earlier).
#'   \item \code{run_diff(num_cores = )}: cores for the feature-wise tests;
#'     default up to 8, one fewer than available.
#' }
#' Arguments the workflow sets itself (the data, the groups compared, and the
#' thresholds shared by several steps) cannot be changed; the thresholds come
#' from \code{run_foldchange} (\code{up}, \code{down}), \code{run_diff}
#' (\code{test_alpha}, \code{p_adjust_method}) and \code{run_auc}
#' (\code{min_vip}), and every table and figure uses them.
#'
#' @param features Path to the features file (or the combined file), or a data frame.
#' @param metadata Path to the metadata file, or a data frame. Omit when
#'   \code{metadata_sheet} is in the \code{features} workbook, or for a combined table.
#' @param ... Settings of the underlying functions, written as calls such as
#'   \code{run_DIpreprocess(qc_types = "QC")}; see Settings of each step.
#' @param features_sheet,metadata_sheet Sheet names (workbooks only).
#' @param metadata_cols Extra metadata column names for a combined table.
#' @param name Report name; default the features file name.
#' @param output_dir Folder that will contain \code{results/}. Default: the
#'   folder of the \code{features} file.
#' @param seed Random seed for cross-validation folds, permutation tests and
#'   bootstrap intervals, so the report is reproducible.
#' @param overwrite If \code{FALSE} (default) an existing report is never replaced:
#'   a timestamp (\code{_YYYYmmdd-HHMMSS}) is appended to the new file names.
#'   \code{TRUE} replaces the existing report and results.
#' @param timestamp If \code{TRUE}, always append a timestamp to the file names.
#' @param quiet Set \code{FALSE} to see Quarto's progress output.
#'
#' @return Invisibly, the path of the HTML report.
#' @examples
#' \donttest{
#' pkgs <- c("quarto", "dimsprepr", "DT", "htmltools", "ropls", "glmnet", "caret", "knitr")
#' if (rlang::is_installed(pkgs) && !is.null(quarto::quarto_path())) {
#'   x <- dimsprepr::dims_data
#'   report <- render_metabolomics(x[, seq_len(min(ncol(x), 300))], dimsprepr::dims_metadata,
#'                                 run_diff(num_cores = 1),
#'                                 output_dir = tempdir())
#' }
#' }
#' @seealso \code{\link{run_pca}}, \code{\link{run_pls}},
#'   \code{\link{run_foldchange}}, \code{\link{run_diff}},
#'   \code{\link{run_auc}}, \code{\link{run_regreg}}
#' @export
render_metabolomics <- function(features, metadata = NULL, ...,
                                features_sheet = NULL, metadata_sheet = NULL,
                                metadata_cols = NULL, name = NULL, output_dir = NULL,
                                seed = 123, overwrite = FALSE, timestamp = FALSE, quiet = TRUE) {
  for (p in c("quarto", "dimsprepr", "DT", "htmltools", "ropls", "glmnet", "caret", "knitr"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("Package '", p, "' is required.", call. = FALSE)
  src <- system.file("workflows", "metabolomics_report.qmd", package = "pondeR")
  if (!nzchar(src)) stop("Bundled workflow not found; reinstall pondeR.", call. = FALSE)
  if (is.null(quarto::quarto_path()))
    stop("Quarto was not found. Install it from https://quarto.org or set the ",
         "QUARTO_PATH environment variable.", call. = FALSE)

  qs <- rlang::enquos(...)
  # A step written right after `features` (workbook or combined table) lands in `metadata`
  mq <- rlang::enquo(metadata)
  if (!is.null(.wf_step_name(rlang::quo_get_expr(mq)))) { qs <- c(list(mq), qs); metadata <- NULL }
  over <- .wf_check_overrides(.wf_steps(qs))
  thr  <- .wf_thresholds(over)
  cores <- max(1L, min(8L, parallel::detectCores() - 1L, na.rm = TRUE))   # run_diff(num_cores) overrides

  if (is.null(output_dir)) {
    if (!is.character(features))
      stop("Give `output_dir` when `features` is a data frame.", call. = FALSE)
    output_dir <- dirname(normalizePath(features))
  }
  if (is.null(name))
    name <- if (is.character(features)) tools::file_path_sans_ext(basename(features)) else "dataset"
  name <- gsub("[^A-Za-z0-9._-]+", "_", name)

  message("Reading and checking the input...")
  pa <- over$run_DIpreprocess   # its column names and sample labels are needed to read the data
  d <- .wf_prepare(features, metadata, features_sheet, metadata_sheet, metadata_cols,
                   pa[["sample_id_col"]] %||% "Sample", pa[["group_col"]] %||% "Group",
                   pa[["batch_col"]] %||% "Batch", pa[["injection_col"]] %||% "InjectionSequence")
  types <- .wf_types(d$metadata[[d$cols$group]], pa[["qc_types"]] %||% c("QC", "SQC", "EQC"),
                     pa[["blank_types"]], auto_qc = is.null(pa[["qc_types"]]),
                     auto_blank = is.null(pa[["blank_types"]]))
  if (!length(types$groups))
    stop("No study groups: every group label is a QC or blank label (",
         paste(c(types$qc, types$blank), collapse = ", "), ").", call. = FALSE)
  ar <- .wf_arrange(over, types$groups)
  over <- ar$over

  message("Preprocessing...")
  withr::local_seed(seed)
  pp <- .wf_preprocess(d, types, over)
  message("Running the analyses (this can take a few minutes)...")
  res <- .wf_analyse(pp, d, types, ar$control_group, ar$group_order, thr, over, cores, seed)
  if (!is.null(ar$note))
    res$log <- rbind(data.frame(Section = "Comparisons", Type = "Note", Message = ar$note), res$log)
  res$meta <- list(
    name = name, date = Sys.time(), seed = seed, cores = cores,
    files = vapply(list(features = features, metadata = metadata), function(f)
      if (is.character(f)) normalizePath(f, mustWork = FALSE) else if (is.null(f))
        "(in the features file)" else "(data frame)", ""),
    versions = vapply(c("pondeR", "dimsprepr", "ropls", "glmnet", "pROC"),
                      function(p) as.character(utils::packageVersion(p)), ""))
  res$over <- over
  res$thr  <- thr

  res_dir <- file.path(output_dir, "results")
  dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
  res_dir <- normalizePath(res_dir)
  name <- .wf_output_name(res_dir, name, overwrite, timestamp)
  res$meta$name <- name
  results_file <- file.path(res_dir, paste0(name, "_results.rds"))
  saveRDS(res, results_file)

  # Render from a temp copy so nothing but the outputs is written to disk
  message("Writing the report...")
  tmp <- tempfile("pondeR_workflow_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file.copy(src, tmp)
  report <- paste0(name, "_report.html")
  assets <- file.path(tmp, "wf_assets")
  tryCatch(
    quarto::quarto_render(file.path(tmp, "metabolomics_report.qmd"),
                          execute_params = list(spec_file = results_file, asset_dir = assets,
                                                pkg_path = getNamespaceInfo("pondeR", "path")),
                          execute_dir = tmp, output_file = report, quiet = quiet),
    error = function(e) stop("Report rendering failed; rerun with `quiet = FALSE` for details.\n",
                             conditionMessage(e), call. = FALSE))
  .wf_inject(file.path(tmp, report), assets)

  out <- file.path(res_dir, report)
  file.copy(file.path(tmp, report), out, overwrite = TRUE)
  message("Report: ", out)
  invisible(out)
}

# ---- overrides --------------------------------------------------------------

# dimsprepr's plots the report draws
.wf_dims_plots <- c("plot_dist_beforeafter", "plot_missing", "plot_qc_rsd", "plot_pca_beforeafter",
                    "plot_meansd_beforeafter", "plot_qc_trend", "plot_qc_pca", "plot_qc_metrics",
                    "plot_qc_markers")

.wf_functions <- function() {
  s3 <- function(g, cls) formals(utils::getS3method(g, cls, envir = asNamespace("pondeR")))
  c(list(run_DIpreprocess = formals(dimsprepr::run_DIpreprocess)),
    # simplified: the diagnostics the installed dimsprepr lacks (added after
    # 1.0.1) are left out, and the report skips their figures
    lapply(stats::setNames(nm = intersect(.wf_dims_plots, getNamespaceExports("dimsprepr"))),
           function(f) formals(getExportedValue("dimsprepr", f))),
    list(
    run_pca               = formals(run_pca),
    plot_scree            = formals(plot_scree),
    run_pls               = formals(run_pls),
    plot_score            = c(s3("plot_score", "run_pca"), s3("plot_score", "run_pls")),
    plot_score.pca        = s3("plot_score", "run_pca"),
    plot_score.pls        = s3("plot_score", "run_pls"),
    run_foldchange        = formals(run_foldchange),
    run_diff              = formals(run_diff),
    plot_volcano          = formals(plot_volcano),
    plot_meanmap          = formals(plot_meanmap),
    run_auc               = formals(run_auc),
    run_regreg            = formals(run_regreg)))
}

# Arguments the workflow sets itself: data, the groups compared, and the
# thresholds every table and figure must share (set those in run_foldchange,
# run_diff and run_auc instead).
.wf_reserved <- list(
  run_DIpreprocess = c("metadata", "verbose"),
  # dimsprepr's diagnostics: the data, and the missing-value rule of the pipeline
  plot_missing            = c("metadata", "threshold", "sample_iqr", "include_qc"),
  plot_qc_rsd             = c("y", "metadata"),
  plot_pca_beforeafter    = c("y", "metadata"),
  plot_meansd_beforeafter = c("y", "metadata"),
  plot_qc_trend           = "metadata",
  plot_qc_pca             = "metadata",
  plot_qc_metrics         = "metadata",
  plot_qc_markers         = "metadata",
  run_pca          = c("metadata", "group", "exclude"),
  plot_scree       = "pca_result",
  run_pls          = c("metadata", "group", "exclude"),
  run_foldchange   = c("metadata", "group", "filter", "select"),   # arrange: see .wf_arrange()
  run_diff         = c("metadata", "outcome", "group", "filter", "summary_table", "simplify",
                       "group_order", "within", "subject_id", "paired", "subgroup"),
  plot_volcano     = c("y", "z", "group", "features", "up", "down", "pval"),
  plot_meanmap     = c("metadata", "group", "group_order"),
  run_auc          = c("y", "remove", "metadata", "set_control", "include_cols",
                       "include_rows", "plot", "up", "down", "p_value"),
  run_regreg       = c("metadata", "pred", "ref", "qc_types"))

# The workflow function a call such as run_pls(...) or pondeR::run_pls(...) names, else NULL
.wf_step_name <- function(e) {
  f <- if (is.call(e) && (is.name(e[[1]]) || is.call(e[[1]]))) utils::tail(as.character(e[[1]]), 1L)
  if (length(f) && f %in% names(.wf_functions())) f
}

# `...` as quosures: a step written as a call, run_pls(ncomp = 2), becomes
# run_pls = list(ncomp = 2) without being run (its arguments are evaluated where
# they were written); run_pls = list(ncomp = 2) is taken as it is
.wf_steps <- function(qs) {
  ex <- lapply(qs, rlang::quo_get_expr)
  nm <- names(qs) %||% rep("", length(qs))
  fn <- vapply(seq_along(ex), function(i) if (nzchar(nm[i])) "" else .wf_step_name(ex[[i]]) %||% "", "")
  out <- lapply(seq_along(qs), function(i) if (nzchar(fn[i]))
    lapply(as.list(ex[[i]])[-1], eval, envir = rlang::quo_get_env(qs[[i]])) else rlang::eval_tidy(qs[[i]]))
  stats::setNames(out, ifelse(nzchar(fn), fn, nm))
}

# Validate the steps: argument lists keyed by function, with argument names that exist
.wf_check_overrides <- function(over) {
  if (!length(over)) return(list())
  fns <- .wf_functions()
  if (is.null(names(over)) || any(names(over) == ""))
    stop("Settings must be written as the function they belong to, e.g. run_foldchange(up = 2). ",
         "Functions: ", paste(names(fns), collapse = ", "), call. = FALSE)
  # The same function given twice (e.g. two run_DIpreprocess lists) becomes one list
  if (anyDuplicated(names(over)) && all(vapply(over, is.list, TRUE)))
    over <- lapply(split(over, factor(names(over), unique(names(over)))),
                   function(l) do.call(c, unname(l)))
  for (fn in names(over)) {
    if (!fn %in% names(fns)) {
      # A setting written on its own: say which function it belongs to
      home <- c(control_group = "run_foldchange(arrange = c(..., <reference group>))",
                group_order = "run_foldchange(arrange = ...)", cores = "run_diff(num_cores = ...)")[fn]
      if (is.na(home)) {
        own <- names(fns)[vapply(names(fns), function(f) fn %in% setdiff(names(fns[[f]]),
                                 .wf_reserved[[sub("\\..*$", "", f)]]), TRUE)]
        if (length(own)) home <- sprintf("%s(%s = ...)", own[1], fn)
      }
      stop(if (!is.na(home)) sprintf("'%s' is set inside the function it belongs to: write %s. ", fn, home)
           else if (fn %in% .wf_dims_plots)
             sprintf("'%s' needs a newer dimsprepr than the installed %s. ", fn, utils::packageVersion("dimsprepr"))
           else sprintf("Unknown function '%s'. ", fn),
           "Functions: ", paste(names(fns), collapse = ", "), call. = FALSE)
    }
    o <- over[[fn]]
    if (!is.list(o) || (length(o) && (is.null(names(o)) || any(names(o) == ""))))
      stop("Name every argument of ", fn, ", e.g. ", fn, "(arg = value).", call. = FALSE)
    dup <- unique(names(o)[duplicated(names(o))])
    if (length(dup))
      stop("Argument(s) given more than once for ", fn, ": ", paste(dup, collapse = ", "), ".",
           call. = FALSE)
    ok <- names(fns[[fn]])
    reserved <- c("x", "res", .wf_reserved[[sub("\\..*$", "", fn)]])
    # Functions taking `...` (forwarded elsewhere) cannot be checked by name
    bad <- if ("..." %in% ok) character(0) else setdiff(names(o), ok)
    bad <- union(bad, intersect(names(o), reserved))
    if (length(bad))
      stop("Argument(s) not allowed for ", fn, ": ", paste(bad, collapse = ", "),
           ". Allowed: ", paste(setdiff(ok, c(reserved, "...")), collapse = ", "),
           call. = FALSE)
  }
  over
}

# run_foldchange's `arrange` sets the direction of every comparison, with
# run_foldchange's own meaning: arrange[i] vs arrange[j] for i < j, the later
# group being the reference. It becomes the group order (reference first) and
# the reference group, and is removed so each comparison keeps its two groups
# and every table and figure of a comparison agrees.
.wf_arrange <- function(over, groups) {
  arr <- over$run_foldchange$arrange
  if (is.null(arr)) return(list(over = over, control_group = NULL, group_order = NULL, note = NULL))
  if (!is.character(arr) || length(arr) < 2L || anyDuplicated(arr))
    stop("run_foldchange arrange must name at least two different study groups.", call. = FALSE)
  bad <- setdiff(arr, groups); miss <- setdiff(groups, arr)
  if (length(bad) || length(miss))
    stop("run_foldchange arrange must list every study group once. ",
         if (length(bad)) paste0("Not study groups: ", paste(bad, collapse = ", "), ". "),
         if (length(miss)) paste0("Missing: ", paste(miss, collapse = ", "), ". "),
         "Study groups: ", paste(groups, collapse = ", "), ".", call. = FALSE)
  ref <- arr[length(arr)]
  over$run_foldchange$arrange <- NULL
  pairs <- utils::combn(arr, 2L, function(p) paste(p[1], "vs", p[2]))
  note <- sprintf("run_foldchange arrange = c(%s) set the comparisons (%s; fold change = first / second) and the reference group (%s).",
                  paste0('"', arr, '"', collapse = ", "), paste(pairs, collapse = ", "), ref)
  list(over = over, control_group = ref, group_order = rev(arr), note = note)
}

# Replace defaults with user values (NULL values are kept)
.wf_merge <- function(defaults, user) {
  if (length(user)) defaults[names(user)] <- user
  defaults
}

# Run `fn` with workflow defaults, overridden by the user's;
# plot_score.pca / plot_score.pls call plot_score; their overrides win over plot_score's
.wf_call <- function(fn, defaults, over) {
  base <- if (startsWith(fn, "plot_score.")) "plot_score" else fn
  f <- if (base %in% c("run_DIpreprocess", .wf_dims_plots))
    getExportedValue("dimsprepr", base) else getExportedValue("pondeR", base)
  ov <- over[[base]]
  if (fn != base) ov <- .wf_merge(if (is.null(ov)) list() else ov, over[[fn]])
  do.call(f, .wf_merge(defaults, ov))
}

# Thresholds shared by every table and figure
.wf_thresholds <- function(over) {
  up   <- over$run_foldchange$up %||% 1.5
  down <- over$run_foldchange$down %||% (1 / up)
  thr  <- list(up = up, down = down, p = over$run_diff$test_alpha %||% 0.05,
               p_adjust = over$run_diff$p_adjust_method %||% "BH",
               vip = over$run_auc$min_vip %||% 1, auc = 0.7)
  if (!is.numeric(up) || length(up) != 1L || up <= 1 ||
      !is.numeric(down) || length(down) != 1L || down <= 0 || down >= 1)
    stop("Fold-change thresholds need up > 1 and 0 < down < 1 (run_foldchange).", call. = FALSE)
  if (!is.numeric(thr$p) || thr$p <= 0 || thr$p >= 1)
    stop("run_diff test_alpha must be between 0 and 1.", call. = FALSE)
  thr
}

# ---- input ------------------------------------------------------------------

.wf_read <- function(x, sheet, what) {
  if (is.data.frame(x) || is.matrix(x)) return(as.data.frame(x, check.names = FALSE))
  if (!is.character(x) || length(x) != 1 || !file.exists(x))
    stop(what, " file not found: ", x, call. = FALSE)
  ext <- tolower(tools::file_ext(x))
  switch(ext,
    csv = utils::read.csv(x, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    tsv = , txt = utils::read.delim(x, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    xlsx = , xls = {
      if (!requireNamespace("openxlsx", quietly = TRUE))
        stop("Package 'openxlsx' is required for Excel files.", call. = FALSE)
      sheets <- openxlsx::getSheetNames(x)
      if (is.null(sheet)) {
        if (length(sheets) == 1) sheet <- sheets
        else stop("Specify the ", what, " sheet. Sheets in ", basename(x), ": ",
                  paste(sheets, collapse = ", "), call. = FALSE)
      }
      if (!sheet %in% sheets)
        stop("Sheet '", sheet, "' not found in ", basename(x), ". Sheets: ",
             paste(sheets, collapse = ", "), call. = FALSE)
      openxlsx::read.xlsx(x, sheet = sheet, check.names = FALSE)
    },
    stop("Unsupported ", what, " file type '.", ext, "' (use csv, tsv/txt or xlsx).", call. = FALSE))
}

# Metadata column `nm`, matched ignoring case and punctuation; `alts` are
# accepted synonyms. NULL when absent and not required.
.wf_col <- function(nm, have, alts = character(), required = TRUE, what = nm) {
  if (nm %in% have) return(nm)
  key <- function(s) gsub("[^a-z0-9]", "", tolower(s))
  hit <- have[key(have) %in% key(c(nm, alts))]
  if (length(hit)) return(hit[1])
  if (required)
    stop("Metadata has no ", what, " column '", nm, "'. Columns: ",
         paste(have, collapse = ", "), call. = FALSE)
  NULL
}

# Load + validate; returns list(features, metadata, cols, notes) with matching rows
.wf_prepare <- function(features, metadata, features_sheet, metadata_sheet,
                        metadata_cols, sample_id_col, group_col, batch_col, injection_col) {
  notes <- character()
  # Workbook with metadata in a second sheet of the same file
  if (is.null(metadata) && !is.null(metadata_sheet)) metadata <- features
  ft <- .wf_read(features, features_sheet, "features")

  if (is.null(metadata)) {
    # Combined table
    meta_names <- intersect(names(ft), c(sample_id_col, group_col, batch_col, injection_col, metadata_cols))
    non_num <- names(ft)[!vapply(ft, is.numeric, logical(1))]
    meta_names <- union(meta_names, non_num)
    message("Combined table: using ", length(meta_names), " metadata column(s): ",
            paste(meta_names, collapse = ", "), " (add others via `metadata_cols`).")
    md <- ft[meta_names]
    ft <- ft[setdiff(names(ft), meta_names)]
  } else {
    md <- .wf_read(metadata, metadata_sheet, "metadata")
  }

  sid <- tryCatch(.wf_col(sample_id_col, names(md), c("SampleID", "Sample_ID", "Sample Name")),
                  error = function(e) stop("Metadata has no sample ID column '", sample_id_col,
                                           "'. Columns: ", paste(names(md), collapse = ", "),
                                           call. = FALSE))
  cols <- list(sample = sid,
               group = .wf_col(group_col, names(md), what = "group"),
               batch = .wf_col(batch_col, names(md), required = FALSE),
               injection = .wf_col(injection_col, names(md),
                                   c("Injection", "InjectionOrder", "InjectionSequence",
                                     "RunOrder", "Run order"), required = FALSE))
  for (k in c("sample", "group", "batch", "injection"))
    if (!is.null(cols[[k]]) && !cols[[k]] %in% c(sample_id_col, group_col, batch_col, injection_col))
      notes <- c(notes, sprintf("The %s column was taken from metadata column '%s'.",
                                if (k == "injection") "injection-order" else k, cols[[k]]))
  ids <- as.character(md[[cols$sample]])
  if (anyDuplicated(ids)) stop("Sample IDs in metadata are not unique.", call. = FALSE)

  # Orient features: samples in rows, ordered like metadata
  if (cols$sample %in% names(ft)) {
    rownames(ft) <- as.character(ft[[cols$sample]]); ft[[cols$sample]] <- NULL
  } else if (all(ids %in% names(ft))) {
    first <- ft[[1]]
    if (!is.numeric(first)) { r <- ft[-1]; rownames(r) <- as.character(first); ft <- r }
    ft <- as.data.frame(t(ft[ids]), check.names = FALSE)
    message("Features had samples as columns; transposed.")
  } else if (!is.numeric(ft[[1]]) && all(ids %in% as.character(ft[[1]]))) {
    rownames(ft) <- as.character(ft[[1]]); ft <- ft[-1]
  } else if (nrow(ft) == nrow(md)) {
    message("No sample IDs in features; assuming the same row order as metadata.")
    notes <- c(notes, "The features file has no sample ID column; its rows were matched to the metadata by position.")
    rownames(ft) <- ids
  } else {
    stop("Cannot match features to metadata: features have ", nrow(ft), " rows, metadata ",
         nrow(md), ". Include a '", sample_id_col, "' column in the features.", call. = FALSE)
  }
  if (!all(ids %in% rownames(ft)))
    stop(sum(!ids %in% rownames(ft)), " metadata sample(s) missing from features, e.g. ",
         paste(utils::head(ids[!ids %in% rownames(ft)], 3), collapse = ", "), call. = FALSE)
  extra <- setdiff(rownames(ft), ids)
  if (length(extra))
    notes <- c(notes, sprintf("%d feature row(s) without metadata were ignored (e.g. %s).",
                              length(extra), paste(utils::head(extra, 3), collapse = ", ")))
  ft <- ft[ids, , drop = FALSE]
  rownames(md) <- ids

  bad <- names(ft)[!vapply(ft, is.numeric, logical(1))]
  if (length(bad))
    stop(length(bad), " non-numeric feature column(s), e.g. ", paste(utils::head(bad, 3), collapse = ", "),
         ". For a combined table list extra metadata columns in `metadata_cols`.", call. = FALSE)
  fn <- names(ft)
  fn[is.na(fn) | !nzchar(fn)] <- paste0("Feature_", which(is.na(fn) | !nzchar(fn)))
  if (anyDuplicated(fn)) {
    notes <- c(notes, sprintf("%d duplicated feature name(s) were made unique (suffix .1, .2, ...).",
                              sum(duplicated(fn))))
    fn <- make.unique(fn)
  }
  names(ft) <- fn

  # Group labels: trimmed; samples without a group cannot be analysed
  g <- trimws(as.character(md[[cols$group]]))
  if (!identical(g, as.character(md[[cols$group]])))
    notes <- c(notes, "Leading/trailing spaces were removed from group labels.")
  md[[cols$group]] <- g
  no_grp <- is.na(g) | !nzchar(g)
  if (any(no_grp)) {
    notes <- c(notes, sprintf("%d sample(s) without a group label were removed: %s.",
                              sum(no_grp), paste(utils::head(ids[no_grp], 10), collapse = ", ")))
    ft <- ft[!no_grp, , drop = FALSE]; md <- md[!no_grp, , drop = FALSE]
  }
  if (is.null(cols$batch)) {
    cols$batch <- "Batch"; md$Batch <- 1L
    notes <- c(notes, "No batch column: all samples were treated as one batch.")
  }
  if (is.null(cols$injection))
    notes <- c(notes, "No injection-order column: drift correction is not possible and plots use the file order.")
  list(features = ft, metadata = md, cols = cols, notes = notes)
}

# Report/results base name; stamped when asked, or when an earlier report exists
.wf_output_name <- function(dir, name, overwrite, timestamp) {
  taken <- file.exists(file.path(dir, c(paste0(name, "_report.html"), paste0(name, "_results.rds"))))
  if (isTRUE(timestamp) || (!isTRUE(overwrite) && any(taken)))
    name <- paste0(name, "_", format(Sys.time(), "%Y%m%d-%H%M%S"))
  name
}

# Sample types from group labels.
# simplified: name patterns ("QC" as a word or after one letter; "blank"/"blk")
# catch the usual labels; give qc_types / blank_types to be exact.
.wf_types <- function(groups, qc_types, blank_types, auto_qc = TRUE, auto_blank = TRUE) {
  lv <- unique(as.character(groups))
  lo <- tolower(lv)
  qc <- intersect(qc_types, lv)
  if (auto_qc) qc <- union(qc, lv[grepl("(^|[^a-z])[a-z]?qcs?([^a-z]|$)", lo)])
  blank <- intersect(blank_types, lv)
  if (auto_blank) blank <- union(blank, lv[grepl("(^|[^a-z])(blanks?|blk)([^a-z]|$)", lo)])
  blank <- setdiff(blank, qc)
  list(qc = qc, blank = blank, groups = setdiff(lv, c(qc, blank)))
}

.wf_type_of <- function(g, types)
  ifelse(g %in% types$qc, "QC", ifelse(g %in% types$blank, "Blank", "Study sample"))

# Group order, reference group and the pairs compared ("later vs earlier")
.wf_groups <- function(groups, control_group = NULL, group_order = NULL) {
  ord <- if (is.null(group_order)) sort(groups) else
    c(intersect(group_order, groups), sort(setdiff(groups, group_order)))
  ref <- control_group
  auto <- FALSE
  if (is.null(ref)) {
    # simplified: one group named like a control becomes the reference
    hit <- groups[grepl("\\b(controls?|ctrls?|healthy|normal|placebo|baseline|vehicle|sham)\\b",
                        groups, ignore.case = TRUE)]
    if (length(hit) == 1L) { ref <- hit; auto <- TRUE }
  } else if (!ref %in% groups) {
    stop("The reference group '", ref, "' (last of run_foldchange arrange) is not a study group with at least 3 samples. Groups: ",
         paste(groups, collapse = ", "), call. = FALSE)
  }
  if (!is.null(ref)) ord <- c(ref, setdiff(ord, ref))
  pairs <- if (length(ord) >= 2L)
    lapply(utils::combn(seq_along(ord), 2L, simplify = FALSE),
           function(i) c(test = ord[i[2]], ref = ord[i[1]])) else list()
  names(pairs) <- vapply(pairs, function(p) paste(p[["test"]], "vs", p[["ref"]]), "")
  list(order = ord, ref = ref, auto_ref = auto, pairs = pairs)
}

# ---- analysis log -----------------------------------------------------------

.wf_log <- function() {
  e <- new.env()
  e$rows <- list()
  e$add <- function(section, type, message)
    e$rows[[length(e$rows) + 1L]] <- data.frame(Section = section, Type = type,
                                                Message = message, stringsAsFactors = FALSE)
  e$df <- function() if (length(e$rows)) unique(do.call(rbind, e$rows)) else
    data.frame(Section = character(), Type = character(), Message = character())
  e
}

.wf_fail <- function(message) structure(list(message = message), class = "wf_fail")
.wf_failed <- function(x) is.null(x) || inherits(x, "wf_fail")

# Evaluate `expr`; errors become a wf_fail, warnings go to the log
.wf_try <- function(expr, log, section) {
  w <- character()
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) .wf_fail(conditionMessage(e))),
    warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") },
    message = function(cm) invokeRestart("muffleMessage"))
  for (m in unique(w)) log$add(section, "Warning", m)
  if (inherits(val, "wf_fail")) log$add(section, "Failed", val$message)
  val
}

# ---- preprocessing ----------------------------------------------------------

# run_DIpreprocess with fallbacks for what the data cannot support
.wf_preprocess <- function(d, types, over) {
  cols <- d$cols
  # Workflow defaults, then the user's run_DIpreprocess() settings, then what the
  # workflow found from them (the matched columns, the QC and blank labels present)
  args <- .wf_merge(list(normalize_method = "sum", transform_method = "log10"), over$run_DIpreprocess)
  args <- .wf_merge(args, list(
    x = d$features, metadata = d$metadata, sample_id_col = cols$sample,
    group_col = cols$group,
    qc_types = if (length(types$qc)) types$qc else "QC",   # run_filterRSD needs a label
    batch_col = cols$batch, injection_col = cols$injection %||% "InjectionSequence",
    blank_types = if (length(types$blank)) types$blank,
    verbose = FALSE))
  log <- list()
  add <- function(step, problem, action, reason = "")
    log[[length(log) + 1L]] <<- data.frame(Step = step, Problem = problem, Action = action,
                                           Reason = reason, stringsAsFactors = FALSE)
  run <- function(a) {
    w <- character()
    di <- withCallingHandlers(suppressMessages(do.call(dimsprepr::run_DIpreprocess, a)),
                              warning = function(cw) {
                                w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning")
                              })
    if (inherits(di, "run_DIpreprocess_multi"))
      stop("render_metabolomics() needs one preprocessing combination: give single ",
           "normalization, transformation and scaling methods.", call. = FALSE)
    list(di = di, warnings = unique(w))
  }
  r <- run(args)

  # Drift correction: the error happened after the missing filter but before
  # the corrected data existed
  in_drift <- function(di) !is.null(di$error) &&
    "After missing filter" %in% di$dimensions$Step && !"After drift correction" %in% di$dimensions$Step
  if (in_drift(r$di) && !identical(args$drift_method, "none")) {
    grp <- d$metadata[[cols$group]]
    is_qc <- grp %in% types$qc & !rownames(d$metadata) %in% r$di$parameters$conditioning_qc
    n_qc <- if (any(is_qc)) table(d$metadata[[cols$batch]][is_qc]) else integer()
    first_err <- r$di$error
    min_qc <- args$drift_args$min_QC %||% 5
    if (length(n_qc) && all(n_qc >= 4) && min_qc > 4) {
      a2 <- args; a2$drift_args$min_QC <- 4
      r2 <- run(a2)
      if (is.null(r2$di$error)) {
        add("Drift/batch correction", first_err,
            "Retried with min_QC = 4 (the smallest number of QC injections a smoothing curve needs); this worked.",
            "a batch has fewer than 5 QC injections")
        r <- r2; args <- a2
      }
    }
    if (in_drift(r$di)) {
      qc_txt <- paste(sprintf("batch %s = %d", names(n_qc), as.integer(n_qc)), collapse = ", ")
      why <- if (!any(is_qc)) "There are no QC samples, so QC-based correction is impossible." else
        sprintf("QC injections per batch: %s. QC-based correction needs at least 4-5 QC injections per batch, spread over the run.", qc_txt)
      a3 <- args; a3$drift_method <- "none"
      r <- run(a3); args <- a3
      add("Drift/batch correction", paste(first_err, why),
          "Drift and batch correction were skipped (drift_method = 'none'); the data are analysed uncorrected.",
          if (!any(is_qc)) "no QC samples" else sprintf("too few QC injections (%s; at least 4-5 per batch are needed)", qc_txt))
    }
  }

  # Quality filters removing everything: relax step by step
  if (!is.null(r$di$error) && grepl("RSD filter|quality filtering", r$di$error)) {
    for (t in c(0.5, 1)) {
      if (t <= (args$rsd_threshold %||% 0.3)) next
      a2 <- args; a2$rsd_threshold <- t
      r2 <- run(a2)
      add("Quality filtering", r$di$error,
          sprintf("Retried with the QC RSD threshold relaxed to %.0f%%%s.", t * 100,
                  if (is.null(r2$di$error)) "; this worked" else "; still no feature passed"),
          "no feature passed the QC precision filter")
      if (is.null(r2$di$error)) { r <- r2; args <- a2; break }
    }
  }
  if (!is.null(r$di$error))
    stop("Preprocessing failed: ", r$di$error, call. = FALSE)
  for (w in r$warnings) add("Preprocessing", w, "Warning from run_DIpreprocess().")
  list(di = r$di, args = args,
       log = if (length(log)) do.call(rbind, log) else
         data.frame(Step = character(), Problem = character(), Action = character(),
                    Reason = character()))
}

# QC relative standard deviation of each feature (missing values ignored)
.wf_rsd <- function(x, rows) {
  x <- as.matrix(x)[rows, , drop = FALSE]
  r <- apply(x, 2L, stats::sd, na.rm = TRUE) / colMeans(x, na.rm = TRUE)
  r[!is.finite(r)] <- NA
  r
}

# Input data: dimensions, sample types, missing values, design balance
.wf_overview <- function(d, types) {
  x  <- as.matrix(d$features)
  md <- d$metadata
  cols <- d$cols
  grp  <- as.character(md[[cols$group]])
  type <- .wf_type_of(grp, types)
  zero <- !is.na(x) & x == 0
  miss <- is.na(x) | zero
  inj  <- if (is.null(cols$injection)) seq_len(nrow(x)) else md[[cols$injection]]
  design <- data.frame(Sample = rownames(x), Group = grp, Type = type,
                       Batch = as.character(md[[cols$batch]]), Injection = inj,
                       Missing = rowMeans(miss) * 100, Detected = rowSums(!miss),
                       Total = rowSums(x, na.rm = TRUE), stringsAsFactors = FALSE)
  # Each sample against the others of its batch (sensitivity differs between
  # batches). simplified: "little or no signal" = fewer than half the batch's
  # median number of detected features; "unusual missingness" = more than 20
  # percentage points from the median of its group in its batch. Descriptive
  # flags; the pipeline's own sample check decides what is removed.
  nb <- type != "Blank"
  rel <- function(v) 100 * v / stats::ave(ifelse(nb, v, NA), design$Batch,
                                          FUN = function(u) stats::median(u, na.rm = TRUE))
  design$DetectedRel <- rel(design$Detected)
  design$TotalRel <- rel(design$Total)
  design$MissingDev <- design$Missing - stats::ave(design$Missing, grp, design$Batch, FUN = stats::median)
  design$Flag <- ifelse(nb & (design$DetectedRel < 50) %in% TRUE, "Little or no signal",
                        ifelse(nb & abs(design$MissingDev) > 20, "Unusual missingness", ""))
  lv <- c(intersect(sort(types$groups), grp), intersect(types$qc, grp), intersect(types$blank, grp))
  by_group <- do.call(rbind, lapply(lv, function(g) {
    i <- grp == g
    data.frame(Group = g, Type = type[i][1], Samples = sum(i),
               `Zero values` = sum(zero[i, ]), `Empty (NA) values` = sum(is.na(x[i, ])),
               `Missing values (%)` = mean(miss[i, ]) * 100,
               `Median missing per sample (%)` = stats::median(rowMeans(miss[i, , drop = FALSE]) * 100),
               `Features without missing values` = sum(colSums(miss[i, , drop = FALSE]) == 0),
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
  by_group_total <- data.frame(Group = "Total", Type = "", Samples = nrow(x),
               `Zero values` = sum(zero), `Empty (NA) values` = sum(is.na(x)),
               `Missing values (%)` = mean(miss) * 100,
               `Median missing per sample (%)` = stats::median(rowMeans(miss) * 100),
               `Features without missing values` = sum(colSums(miss) == 0),
               check.names = FALSE, stringsAsFactors = FALSE)
  study <- type == "Study sample"
  gb <- table(Group = grp, Batch = design$Batch)
  balance <- NULL
  st_tab <- table(grp[study], design$Batch[study])
  if (nrow(st_tab) > 1L && ncol(st_tab) > 1L) {
    chi <- suppressWarnings(stats::chisq.test(st_tab, correct = FALSE))
    fp  <- tryCatch(stats::fisher.test(st_tab, simulate.p.value = TRUE, B = 5000)$p.value,
                    error = function(e) NA_real_)
    balance <- list(p = fp, cramer = sqrt(unname(chi$statistic) /
                                            (sum(st_tab) * (min(dim(st_tab)) - 1))),
                    absent = which(st_tab == 0, arr.ind = TRUE), table = st_tab)
  }
  qcb <- if (any(type == "QC")) tapply(inj[type == "QC"], design$Batch[type == "QC"], function(v)
    c(n = length(v), first = min(v), last = max(v))) else NULL
  list(n_samples = nrow(x), n_features = ncol(x), meta_cols = names(md),
       n_cells = length(x), n_zero = sum(zero), n_na = sum(is.na(x)),
       n_neg = sum(x < 0, na.rm = TRUE), design = design, by_group = by_group,
       by_group_total = by_group_total,
       feature_missing = colMeans(miss[study, , drop = FALSE]) * 100,
       group_batch = gb, balance = balance, qc_batches = qcb, run_pattern = .wf_run_pattern(design),
       injection_from_file = is.null(cols$injection), notes = d$notes)
}

# Per batch and for QC and blank injections: how many come before the first
# study sample, the numbers of study samples between two consecutive ones
# (min / median / max), and the study samples after the last one
.wf_run_pattern <- function(design) {
  out <- lapply(split(design, design$Batch), function(b) {
    b <- b[order(b$Injection), ]
    st <- b$Type == "Study sample"
    n_st <- cumsum(st)
    first <- match(TRUE, st)
    one <- function(type) {
      at <- which(b$Type == type)
      gap <- diff(n_st[at])
      gap <- gap[gap > 0]   # consecutive QCs (e.g. conditioning) hold no study sample
      c(before = if (is.na(first)) length(at) else sum(at < first),
        gap_min = if (length(gap)) min(gap) else NA, gap_med = if (length(gap)) stats::median(gap) else NA,
        gap_max = if (length(gap)) max(gap) else NA,
        after = if (length(at)) sum(st) - n_st[max(at)] else NA)
    }
    c(qc = one("QC"), blank = one("Blank"))
  })
  data.frame(Batch = names(out), do.call(rbind, out), row.names = NULL)
}

# Re-run the filtering steps with the stored parameters, so every number shown
# in the report is exactly what the pipeline used
.wf_prep_detail <- function(di, d, types, over = list()) {
  p <- di$parameters
  meta <- di$metadata
  out <- list()
  out$missing <- suppressWarnings(dimsprepr::run_filtermissing(
    di$data_raw, meta, threshold = p$missing_threshold, filter_by_group = p$missing_by_group,
    any_group = p$missing_any_group, include_QC = p$missing_include_qc, group_col = "Group",
    qc_types = p$qc_types, zero_as_missing = FALSE, absent_threshold = p$missing_absent_threshold,
    sample_iqr = NULL, verbose = FALSE))
  # Sample check (QComics) on the samples entering the missing-value step
  kept0 <- setdiff(rownames(d$features), c(p$conditioning_qc, p$outliers,
                   rownames(d$metadata)[d$metadata[[d$cols$group]] %in% p$blank_types]))
  x0 <- as.matrix(d$features[kept0, colnames(di$data_raw), drop = FALSE])
  x0[!is.na(x0) & x0 == 0] <- NA
  m0 <- d$metadata[kept0, , drop = FALSE]
  # Turned off by the user (missing_sample_iqr = NULL): still run it with
  # dimsprepr's default rule, to report the samples it would have removed
  iqr <- p$missing_sample_iqr %||% formals(dimsprepr::run_DIpreprocess)$missing_sample_iqr
  sc <- if (!is.null(iqr)) tryCatch(suppressWarnings(
    dimsprepr::run_filtermissing(x0, m0, threshold = p$missing_threshold,
      filter_by_group = p$missing_by_group, any_group = p$missing_any_group,
      include_QC = p$missing_include_qc, group_col = d$cols$group, qc_types = p$qc_types,
      zero_as_missing = FALSE, absent_threshold = p$missing_absent_threshold,
      sample_iqr = iqr, verbose = FALSE)),
    error = function(e) NULL)
  out$sample_check <- sc$sample_missing_rate
  out$sample_check_iqr <- iqr
  out$sample_check_kept <- if (is.null(p$missing_sample_iqr)) as.character(sc$samples_removed) else character()
  # dimsprepr's missing-value diagnostics, on the same samples and rule
  inj <- d$cols$injection
  if (is.null(inj)) { inj <- ".file_order"; m0[[inj]] <- seq_len(nrow(m0)) }
  out$missing_plot <- if (!is.null(iqr)) tryCatch(suppressWarnings(.wf_call("plot_missing", list(
    x = x0, metadata = m0, threshold = p$missing_threshold, sample_iqr = iqr,
    include_qc = p$missing_include_qc, col_group = d$cols$group, col_batch = d$cols$batch,
    col_injection = inj, col_sample = d$cols$sample, col_qc_label = p$qc_types), over)),
    error = function(e) .wf_fail(conditionMessage(e)))

  # The filters as dimsprepr ran them. From 1.0.0.9000 (results recording
  # batch_method): drift correction -> QC-RSD on the measured, corrected values
  # -> normalization -> imputation -> transformation -> variance over the study
  # samples. Before: imputation of the corrected data -> normalization -> QC-RSD
  # on the measured, normalized values -> transformation -> variance over every
  # sample.
  imputed_last <- "batch_method" %in% names(p)
  corr <- as.matrix(di$data_corrected)
  rsd_qc <- if (identical(p$rsd_qc_type, "QC")) p$qc_types else p$rsd_qc_type
  na <- list(metadata = meta, method = p$normalize_method, factor_col = p$norm_factor_col,
             ref_sample = p$normalize_ref_sample, qc_normalize = p$normalize_qc_method,
             group_col = "Group", qc_types = p$qc_types, sample_id_col = "Sample", verbose = FALSE)
  # dimsprepr 1.0.1 has (and records) no reference group or PQN integral: its defaults then
  na$group_sample <- p$normalize_ref_group
  na$pqn_integral <- p$normalize_pqn_integral
  normalize <- function(v) as.matrix(do.call(dimsprepr::run_normalize, c(list(v), na))$data)
  # simplified: a random imputation method (QRILC, mice) re-imputes differently
  # here; the variances then differ slightly and `consistent` flags it
  impute <- function(v) dimsprepr::run_mvimpute(v, method = p$impute_method, positive_only = p$positive_only,
                                                verbose = FALSE)$data
  transform <- function(v) as.matrix(dimsprepr::run_transform(v, method = p$transform_method, metadata = meta,
                                                              group_col = "Group_", qc_types = "QC",
                                                              verbose = FALSE)$data)
  filter_rsd <- function(v) suppressWarnings(dimsprepr::run_filterRSD(v, meta, max_rsd = p$rsd_threshold,
                                                                      group_col = "Group", qc_types = rsd_qc,
                                                                      verbose = FALSE))
  if (imputed_last) {
    rsd   <- filter_rsd(corr)
    x_in  <- corr[, rsd$features_kept, drop = FALSE]
    norm  <- normalize(x_in)
    trans <- transform(impute(norm))
  } else {
    x_in <- impute(corr)
    norm <- normalize(x_in)
    obs  <- norm
    obs[is.na(corr)] <- NA
    rsd   <- filter_rsd(obs)
    trans <- transform(norm)[, rsd$features_kept, drop = FALSE]
  }
  # Each sample's normalization factor, and the share of its total taken by its
  # largest feature and its five largest (a total is swayed by a few features),
  # over the measured values the factor was computed from
  x0 <- x_in
  x0[is.na(x0)] <- 0
  tops <- apply(x0, 1L, function(v) {
    v <- sort(v, decreasing = TRUE)
    c(v[1], sum(v[seq_len(min(5L, length(v)))])) / sum(v)
  })
  out$norm_check <- data.frame(Sample = meta$Sample, Factor = apply(x_in / norm, 1L, stats::median, na.rm = TRUE),
                               Top1 = tops[1, ], Top5 = tops[2, ], TopFeature = colnames(x0)[max.col(x0, "first")],
                               stringsAsFactors = FALSE)
  vf <- suppressWarnings(dimsprepr::run_filtervariance(
    trans[if (imputed_last) meta$Group_ != "QC" else TRUE, , drop = FALSE],
    percentile = p$variance_percentile, verbose = FALSE))
  out$rsd <- rsd$rsd_values
  out$rsd_kept <- rsd$features_kept
  # Measured QC values per feature: fewer than 2 make the RSD not computable
  out$rsd_n_qc <- colSums(!is.na(corr[meta$Group %in% rsd_qc, , drop = FALSE]))
  out$variance <- vf$variance_values
  out$variance_threshold <- vf$variance_threshold
  out$consistent <- setequal(vf$features_kept, di$features_final)
  out$imputed_last <- imputed_last

  qc_rows <- meta$Group %in% p$qc_types
  out$has_qc <- any(qc_rows)
  if (any(qc_rows)) {
    fc <- colnames(di$data_corrected)
    out$rsd_raw <- .wf_rsd(di$data_missing_filtered[, fc, drop = FALSE], qc_rows)
    out$rsd_corrected <- .wf_rsd(di$data_corrected, qc_rows)
    # PCA of all samples just before and just after drift/batch correction
    # (missing values imputed as in the pipeline, then transformed and auto-scaled)
    if (!identical(p$drift_method, "none"))
      out$drift_pca <- lapply(list(before = di$data_missing_filtered[, fc, drop = FALSE],
                                   after = di$data_corrected), function(x) tryCatch({
        x <- dimsprepr::run_mvimpute(x, method = p$impute_method, verbose = FALSE)$data
        pc <- run_pca(x, meta, transform_method = if (!identical(p$transform_method, "none")) p$transform_method,
                      scale_method = "auto", group = "Group")
        pc$data_used <- NULL; pc$pca_object <- NULL   # only the scores are drawn
        pc
      }, error = function(e) NULL))
  }
  # Imputation runs on the normalized features that passed the RSD filter
  # (before 1.0.0.9000: on every corrected feature)
  na_norm <- is.na(if (imputed_last) norm else corr)
  out$imputed <- sum(na_norm)
  out$imputed_cells <- length(na_norm)
  out$imputed_by_type <- tapply(rowSums(na_norm), .wf_type_of(meta$Group, types), sum)

  # Fate of every input feature
  f0 <- colnames(d$features)
  fate <- data.frame(Feature = f0, Status = "Retained", Step = "Retained in final data",
                     Detail = "", stringsAsFactors = FALSE)
  set <- function(f, step, detail) {
    i <- match(f, f0)
    fate$Status[i] <<- "Removed"; fate$Step[i] <<- step; fate$Detail[i] <<- detail
  }
  ms <- out$missing$missingness_summary
  gcols <- setdiff(names(ms), c("Feature", "Absent", "Kept"))
  gone0 <- setdiff(f0, colnames(di$data_raw))
  set(gone0, if (length(p$blank_types)) "Blank filter / no signal" else "No signal",
      if (length(p$blank_types)) "Unstable in blanks (contaminant) or zero/empty in every sample" else
        "Zero or empty in every sample")
  f_miss <- setdiff(colnames(di$data_raw), colnames(di$data_missing_filtered))
  if (length(f_miss)) {
    mm <- ms[match(f_miss, ms$Feature), gcols, drop = FALSE]
    set(f_miss, "Missing-value filter", apply(mm, 1L, function(v)
      paste0("Missing: ", paste(sprintf("%s %.0f%%", gcols, v * 100), collapse = ", "))))
  }
  f_unc <- setdiff(colnames(di$data_missing_filtered), colnames(di$data_corrected))
  if (length(f_unc)) set(f_unc, "Drift correction", "Too few measured QC values to fit a drift curve in at least one batch")
  f_rsd <- setdiff(colnames(di$data_corrected), rsd$features_kept)
  if (length(f_rsd)) set(f_rsd, "QC RSD filter",
                         ifelse(is.na(out$rsd[f_rsd]), ifelse(out$rsd_n_qc[f_rsd] < 2,
                                  sprintf("QC RSD not computable: %d measured (non-missing) QC value(s)", out$rsd_n_qc[f_rsd]),
                                  "QC RSD not computable: QC mean is zero or not finite"),
                                sprintf("QC RSD = %.1f%% (threshold %.0f%%)", out$rsd[f_rsd] * 100,
                                        p$rsd_threshold * 100)))
  f_var <- setdiff(rsd$features_kept, di$features_final)
  if (length(f_var)) set(f_var, "Variance filter",
                         sprintf("Variance = %.3g (cut-off %.3g, lowest %g%%)", out$variance[f_var],
                                 out$variance_threshold, p$variance_percentile))
  fate[["Missing in study samples (%)"]] <- .wf_overview_missing(d, types)[f0]
  fate[["QC RSD (%)"]] <- unname(out$rsd[f0]) * 100
  out$fate <- fate
  out
}

.wf_overview_missing <- function(d, types) {
  x <- as.matrix(d$features)
  st <- .wf_type_of(d$metadata[[d$cols$group]], types) == "Study sample"
  colMeans(is.na(x[st, , drop = FALSE]) | x[st, , drop = FALSE] == 0, na.rm = FALSE) * 100
}

# ---- analyses ---------------------------------------------------------------

# Share of each component's variance explained by a factor (one-way ANOVA):
# eta-squared = SS_between / SS_total (with one factor, the same as R-squared
# and partial eta-squared), with its sampsizer magnitude
.wf_eta2 <- function(scores, g, k = 5L, var_expl = NULL) {
  scores <- as.matrix(scores)
  k <- min(k, ncol(scores))
  g <- factor(g)
  if (nlevels(g) < 2L) return(NULL)
  out <- do.call(rbind, lapply(seq_len(k), function(i) {
    a <- stats::anova(stats::lm(scores[, i] ~ g))
    data.frame(Component = colnames(scores)[i],
               `Variance explained (%)` = if (is.null(var_expl)) NA_real_ else var_expl[i],
               `Eta-squared` = a[["Sum Sq"]][1] / sum(a[["Sum Sq"]]),
               `F` = a[["F value"]][1], `p-value` = a[["Pr(>F)"]][1],
               check.names = FALSE)
  }))
  out$Magnitude <- .es_label(out[["Eta-squared"]], "eta2")
  out
}

# QC spread relative to study samples in the first two PCs
.wf_qc_spread <- function(pca, qc) {
  s <- as.matrix(pca$scores)[, 1:2, drop = FALSE]
  is_qc <- pca$metadata$Group %in% qc
  if (sum(is_qc) < 2L || sum(!is_qc) < 2L) return(NULL)
  disp <- function(m) stats::median(sqrt(rowSums(sweep(m, 2L, colMeans(m))^2)))
  q <- disp(s[is_qc, , drop = FALSE]); st <- disp(s[!is_qc, , drop = FALSE])
  # Distance of the QC centre from the study-sample centre, in units of the
  # study samples' typical spread: a pooled QC should sit near the middle
  off <- sqrt(sum((colMeans(s[is_qc, , drop = FALSE]) - colMeans(s[!is_qc, , drop = FALSE]))^2)) / st
  list(qc = q, study = st, ratio = q / st, offset = off)
}

.wf_pls_stats <- function(fit) {
  o <- fit$pls_object
  if (!inherits(o, "opls")) return(NULL)
  list(summary = o@summaryDF, model = o@modelDF, perm = o@suppLs$permMN, type = o@typeC)
}

# OPLS-DA -> OPLS-DA with one forced orthogonal component -> PLS-DA (two
# groups); PLS-DA only for more groups
.wf_pls_fit <- function(di, exclude, two, over, seed, log, section) {
  n <- sum(!di$metadata$Group %in% exclude)
  tries <- if (two) list(list(method = "oplsda"), list(method = "oplsda", orthoI = 1),
                         list(method = "plsda")) else list(list(method = "plsda"))
  why <- character()
  for (a in tries) {
    withr::local_seed(seed)
    fit <- .wf_try(.wf_call("run_pls", c(list(x = di, group = "Group", exclude = exclude,
                                              crossvalI = min(10L, n), permI = 100,
                                              verbose = FALSE), a), over), log, section)
    label <- if (.wf_failed(fit)) toupper(a$method) else
      switch(fit$method_used, oplsda = if (identical(fit$parameters$orthoI, 1))
        "OPLS-DA (one orthogonal component forced)" else "OPLS-DA",
        plsda = "PLS-DA", splsda = "sPLS-DA", fit$method_used)
    ok <- !.wf_failed(fit) && !all(is.na(as.matrix(fit$scores))) &&
      !is.na(fit$variance_explained[1])
    if (ok) {
      if (length(why)) log$add(section, "Fallback",
                               paste0("Used ", label, " because: ", paste(why, collapse = "; ")))
      return(list(fit = fit, label = label, attempts = why, stats = .wf_pls_stats(fit)))
    }
    why <- c(why, paste0(label, " - ", if (.wf_failed(fit)) fit$message else
      "no component was significant in cross-validation"))
  }
  .wf_fail(paste(why, collapse = "; "))
}

# Elastic net: hold-out when every group can give >= 5 test samples, else
# cross-validation only; lambda.min when the 1-SE rule keeps no feature
.wf_enet <- function(x, meta, ref, over, seed, log, section) {
  n_min <- min(table(meta$Group))
  base <- list(x = x, metadata = meta, pred = "Group", ref = ref, qc_types = NULL,
               alpha = 0.5, lambda = "1se", cv_folds = 10L, type_measure = "deviance",
               train_percent = if (n_min >= 25) 0.8 else 1, seed = seed)
  a <- .wf_merge(base, over$run_regreg)
  fit <- .wf_try(do.call(run_regreg, a), log, section)
  if (.wf_failed(fit)) return(fit)
  nfeat <- function(f) length(setdiff(unique(f$BestModel$Coefficients$Feature), "(Intercept)"))
  out <- list(fit = fit, args = a, rule = a$lambda, n_min = n_min, fallback = NULL)
  if (nfeat(fit) == 0L && identical(a$lambda, "1se")) {
    a2 <- a; a2$lambda <- "min"
    fit2 <- .wf_try(do.call(run_regreg, a2), log, section)
    if (!.wf_failed(fit2)) {
      out$fallback <- sprintf(
        "The one-standard-error rule (lambda = %.3g) kept no feature, i.e. a model without any feature was within one standard error of the best one. The lambda with the lowest cross-validated error (%.3g) was used instead and keeps %d feature(s).",
        fit$BestModel$Lambda, fit2$BestModel$Lambda, nfeat(fit2))
      log$add(section, "Fallback", out$fallback)
      out$fit <- fit2; out$rule <- "min"; out$args <- a2
    }
  }
  out$n_features <- nfeat(out$fit)
  out
}

# One comparison: every analysis on the samples of these two groups only
.wf_pair <- function(di, g1, g2, feats, thr, over, cores, seed, log) {
  meta <- di$metadata
  lab  <- paste(g1, "vs", g2)
  sec  <- function(s) paste0(lab, ": ", s)
  drop <- setdiff(unique(meta$Group), c(g1, g2))
  rows <- meta$Group %in% c(g1, g2)
  r <- list(label = lab, g1 = g1, g2 = g2,
            n = c(sum(meta$Group == g1), sum(meta$Group == g2)))
  r$pls <- .wf_pls_fit(di, drop, two = TRUE, over, seed, log, sec("OPLS-DA"))
  r$fc <- .wf_try(.wf_call("run_foldchange", list(x = di, from = "normalized", arrange = c(g1, g2),
                                                  filter = drop, up = thr$up, down = thr$down),
                           over), log, sec("fold change"))
  withr::local_seed(seed)
  r$diff <- .wf_try(.wf_call("run_diff", list(
    x = di, outcome = feats, filter = drop, summary_table = TRUE, simplify = FALSE,
    test_alpha = thr$p, p_adjust_method = thr$p_adjust, group_order = c(g1, g2),
    num_cores = if (length(feats) >= 300L) cores else 1L), over), log, sec("statistical tests"))
  dat <- .wf_pair_data(di, g1, g2, feats)
  r$auc <- .wf_try(.wf_call("run_auc", list(x = dat, y = "Group", set_control = g2, plot = "none"),
                            over), log, sec("ROC analysis"))
  r$enet <- .wf_enet(di$data_nonpls[rows, feats, drop = FALSE], meta[rows, , drop = FALSE],
                     ref = g2, over, seed, log, sec("elastic net"))
  r$table <- .wf_pair_table(r, feats, thr)
  r$roc <- .wf_roc_pick(r$table, thr, g1)
  # Keep what the report needs; ROC curves are re-drawn from the data
  if (!.wf_failed(r$auc)) r$auc <- list(auc_table = r$auc$auc_table)
  if (!.wf_failed(r$diff)) r$diff <- list(summary_table = r$diff$summary_table)
  r
}

# Normalized intensities of one comparison, for ROC curves (cut-offs in data units)
.wf_pair_data <- function(di, g1, g2, feats) {
  rows <- di$metadata$Group %in% c(g1, g2)
  data.frame(Group = di$metadata$Group[rows],
             .di_unpack(di, stage = "normalized")$data[rows, feats, drop = FALSE],
             check.names = FALSE, stringsAsFactors = FALSE)
}

# Integrated feature table of one comparison
.wf_pair_table <- function(r, feats, thr) {
  g1 <- r$g1; g2 <- r$g2
  tb <- data.frame(Feature = feats, stringsAsFactors = FALSE)
  if (!.wf_failed(r$fc)) {
    fs <- r$fc$feature_stats
    m <- match(feats, fs$feature)
    tb[[sprintf("Mean (%s)", g1)]] <- fs$mean_num[m]
    tb[[sprintf("Mean (%s)", g2)]] <- fs$mean_den[m]
    tb[["Fold change"]] <- fs$fold_change[m]
    tb[["log2 fold change"]] <- fs$log2_fc[m]
  }
  if (!.wf_failed(r$diff)) {
    st <- as.data.frame(unclass(r$diff$summary_table), check.names = FALSE, stringsAsFactors = FALSE)
    m <- match(feats, st$Variable)
    tb$Test <- st$Test[m]
    if ("ES" %in% names(st)) {
      tb[["Effect size measure"]] <- st[["ES measure"]][m]
      tb[["Effect size"]] <- st$ES[m]
      tb[["Effect size 95% CI lower"]] <- st[["ES CI lower"]][m]
      tb[["Effect size 95% CI upper"]] <- st[["ES CI upper"]][m]
      tb[["Effect size magnitude"]] <- st$Magnitude[m]
    }
    tb[["p-value"]] <- .p_to_num(st[["p-value"]][m])
    tb[["FDR-adjusted p-value"]] <- .p_to_num(st[["Adjusted p-value"]][m])
    if ("Interpretation" %in% names(st)) tb$Interpretation <- st$Interpretation[m]
  }
  if (!.wf_failed(r$pls) && length(r$pls$fit$vip_scores))
    tb$VIP <- unname(r$pls$fit$vip_scores[feats])
  if (!.wf_failed(r$auc) && nrow(r$auc$auc_table)) {
    au <- r$auc$auc_table
    m <- match(feats, au$Predictor)
    tb$AUC <- au$AUC[m]
    tb[["AUC 95% CI lower"]] <- au[["95% CI lower"]][m]
    tb[["AUC 95% CI upper"]] <- au[["95% CI upper"]][m]
  }
  if (!.wf_failed(r$enet)) {
    cf <- r$enet$fit$BestModel$Coefficients
    tb[["Elastic-net coefficient"]] <- cf$Coefficient[match(feats, cf$Feature)] %||% NA
    tb[["Elastic-net coefficient"]][is.na(tb[["Elastic-net coefficient"]])] <- 0
  }
  lfc <- tb[["log2 fold change"]]
  padj <- tb[["FDR-adjusted p-value"]]
  if (!is.null(lfc))
    tb$Direction <- ifelse(is.na(lfc), NA, ifelse(lfc > 0, paste("Higher in", g1),
                                         ifelse(lfc < 0, paste("Lower in", g1), "No change")))
  if (!is.null(lfc) && !is.null(padj)) {
    sig <- !is.na(padj) & padj < thr$p
    tb$Regulation <- ifelse(sig & lfc >= log2(thr$up), paste("Higher in", g1),
                     ifelse(sig & lfc <= log2(thr$down), paste("Lower in", g1), "Not significant"))
  }
  # Evidence: how many of the criteria a feature meets (NA = criterion unavailable)
  crit <- list(
    `FDR < alpha`    = if (!is.null(padj)) !is.na(padj) & padj < thr$p,
    `Fold change`    = if (!is.null(lfc)) !is.na(lfc) & (lfc >= log2(thr$up) | lfc <= log2(thr$down)),
    `VIP`            = if (!is.null(tb$VIP)) !is.na(tb$VIP) & tb$VIP >= thr$vip,
    `AUC`            = if (!is.null(tb$AUC)) !is.na(tb$AUC) & tb$AUC >= thr$auc,
    `Elastic net`    = if (!is.null(tb[["Elastic-net coefficient"]])) tb[["Elastic-net coefficient"]] != 0)
  crit <- Filter(Negate(is.null), crit)
  lab <- c(`FDR < alpha` = sprintf("FDR < %g", thr$p),
           `Fold change` = sprintf("FC >= %g or <= %.3g", thr$up, thr$down),
           VIP = sprintf("VIP >= %g", thr$vip), AUC = sprintf("AUC >= %g", thr$auc),
           `Elastic net` = "selected by elastic net")
  if (length(crit)) {
    cm <- do.call(cbind, crit)
    tb[["Criteria met"]] <- rowSums(cm)
    tb[["Criteria available"]] <- ncol(cm)
    tb[["Which criteria"]] <- apply(cm, 1L, function(v) paste(lab[colnames(cm)][v], collapse = "; "))
    ord <- order(-tb[["Criteria met"]], if (is.null(padj)) 0 else padj, na.last = TRUE)
    tb <- tb[ord, , drop = FALSE]
  }
  rownames(tb) <- NULL
  tb
}

# Features drawn as ROC curves: the strongest candidates, with fallbacks
.wf_roc_pick <- function(tb, thr, g1, k = 6L) {
  if (is.null(tb$AUC)) return(list(features = character(), rule = "No AUC values."))
  sig <- if (is.null(tb[["FDR-adjusted p-value"]])) rep(FALSE, nrow(tb)) else
    !is.na(tb[["FDR-adjusted p-value"]]) & tb[["FDR-adjusted p-value"]] < thr$p
  reg <- if (is.null(tb$Regulation)) sig else tb$Regulation != "Not significant"
  vip <- if (is.null(tb$VIP)) rep(TRUE, nrow(tb)) else !is.na(tb$VIP) & tb$VIP >= thr$vip
  rules <- list(
    list(sig & reg & vip, sprintf("significant (FDR < %g), beyond the fold-change thresholds%s",
                                  thr$p, if (is.null(tb$VIP)) "" else sprintf(" and VIP >= %g", thr$vip))),
    list(sig & reg, sprintf("significant (FDR < %g) and beyond the fold-change thresholds (no feature also had VIP >= %g)", thr$p, thr$vip)),
    list(sig, sprintf("significant (FDR < %g) (no feature also passed the fold-change thresholds)", thr$p)),
    list(rep(TRUE, nrow(tb)), "highest AUC among all features (exploratory: no feature was significant after FDR correction)"))
  for (r in rules) {
    cand <- tb[r[[1]] & !is.na(tb$AUC), , drop = FALSE]
    if (nrow(cand)) {
      cand <- cand[order(-cand$AUC), , drop = FALSE]
      return(list(features = utils::head(cand$Feature, k), rule = r[[2]], n = nrow(cand)))
    }
  }
  list(features = character(), rule = "No feature had an AUC.")
}

# Omnibus table: tests across all groups, with group means on the normalized scale
.wf_omnibus_table <- function(dif, di, gp) {
  st <- as.data.frame(unclass(dif$summary_table), check.names = FALSE, stringsAsFactors = FALSE)
  feats <- st$Variable
  dn <- as.matrix(.di_unpack(di, stage = "normalized")$data)
  g <- di$metadata$Group
  means <- vapply(gp$order, function(k) colMeans(dn[g == k, feats, drop = FALSE]), numeric(length(feats)))
  if (is.null(dim(means))) means <- matrix(means, nrow = 1L)
  colnames(means) <- sprintf("Mean (%s)", gp$order)
  keep <- intersect(c("Variable", "Test", "Statistic", "df", "ES measure", "ES", "ES CI lower",
                      "ES CI upper", "Magnitude", "Significant pairs", "Pairs tested", "p-value",
                      "Adjusted p-value", "Significant", "Interpretation"), names(st))
  out <- cbind(st[, c("Variable", "Test", "Statistic", "df")], as.data.frame(means, check.names = FALSE),
               st[, setdiff(keep, c("Variable", "Test", "Statistic", "df")), drop = FALSE])
  names(out) <- sub("^Variable$", "Feature", names(out))
  names(out) <- sub("^ES measure$", "Effect size measure", names(out))
  names(out) <- sub("^ES$", "Effect size", names(out))
  names(out) <- sub("^ES CI lower$", "Effect size 95% CI lower", names(out))
  names(out) <- sub("^ES CI upper$", "Effect size 95% CI upper", names(out))
  names(out) <- sub("^Magnitude$", "Effect size magnitude", names(out))
  names(out) <- sub("^Adjusted p-value$", "FDR-adjusted p-value", names(out))
  out[["p-value"]] <- .p_to_num(out[["p-value"]])
  out[["FDR-adjusted p-value"]] <- .p_to_num(out[["FDR-adjusted p-value"]])
  out$Significant <- ifelse(out$Significant %in% TRUE, "Yes", "No")
  out <- out[order(out[["FDR-adjusted p-value"]], na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Post hoc pairs of every feature (one row per feature and pair)
.wf_posthoc <- function(dif, feats, omnibus) {
  rows <- lapply(feats, function(f) {
    ph <- dif[[f]]$posthoc_result
    if (!is.data.frame(ph) || !nrow(ph)) return(NULL)
    keep <- intersect(c("Test", "Group 1", "Group 2", "Estimate", "Statistic", "p-value",
                        "Adjusted p-value", "Significant", "Interpretation"), names(ph))
    data.frame(Feature = f, ph[, keep, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(NULL)
  out[["Omnibus FDR-adjusted p-value"]] <- omnibus[["FDR-adjusted p-value"]][match(out$Feature, omnibus$Feature)]
  names(out) <- sub("^Adjusted p-value$", "Post hoc adjusted p-value", names(out))
  if ("Significant" %in% names(out)) out$Significant <- ifelse(out$Significant %in% TRUE, "Yes", "No")
  rownames(out) <- NULL
  out
}

.wf_analyse <- function(pp, d, types, control_group, group_order, thr, over, cores, seed) {
  di <- pp$di
  meta <- di$metadata
  log <- .wf_log()
  for (i in seq_len(nrow(pp$log))) log$add(paste("Preprocessing:", pp$log$Step[i]),
                                           if (grepl("^Warning", pp$log$Action[i])) "Warning" else "Fallback",
                                           paste(pp$log$Problem[i], pp$log$Action[i]))
  for (n in d$notes) log$add("Input", "Note", n)
  feats <- colnames(di$data_nonpls)
  present <- unique(as.character(meta$Group))
  qc_present <- intersect(types$qc, present)
  n_by <- table(meta$Group)
  study <- intersect(types$groups, present)
  small <- study[n_by[study] < 3]
  if (length(small))
    log$add("Comparisons", "Skipped", sprintf(
      "Group(s) with fewer than 3 samples after preprocessing are shown in the PCA but left out of all comparisons: %s.",
      paste(sprintf("%s (n = %d)", small, as.integer(n_by[small])), collapse = ", ")))
  gp <- .wf_groups(setdiff(study, small), control_group, group_order)
  if (gp$auto_ref)
    log$add("Comparisons", "Note", sprintf("'%s' was used as the reference group because its name suggests a control (change it with run_foldchange(arrange = ...), the reference group last).", gp$ref))
  out <- list(gp = gp, feats = feats, qc = qc_present, study = study, small = small,
              input = .wf_overview(d, types), types = types)
  message("  preprocessing summary")
  out$prep <- c(list(di = di, log = pp$log, args = pp$args[setdiff(names(pp$args), c("x", "metadata"))]),
                .wf_prep_detail(di, d, types, over))
  out$prep$missing <- out$prep$missing[c("missingness_summary", "parameters")]
  if (!out$prep$consistent)
    log$add("Preprocessing", "Warning", "The re-computed quality filters did not reproduce the pipeline's feature set exactly; the audit table may differ slightly.")

  message("  PCA")
  non_study <- setdiff(present, study)
  pca <- .wf_try(.wf_call("run_pca", list(x = di, group = "Group",
                                          exclude = if (length(non_study)) non_study,
                                          verbose = FALSE), over), log, "PCA")
  out$pca <- list(study = pca)
  if (!.wf_failed(pca)) {
    out$pca$eta <- .wf_eta2(pca$scores, pca$metadata$Group, 5L, pca$variance_explained)
    if (length(unique(pca$metadata$Batch)) > 1L)
      out$pca$eta_batch <- .wf_eta2(pca$scores, pca$metadata$Batch, 5L, pca$variance_explained)
  }
  if (length(qc_present)) {
    pa <- .wf_try(.wf_call("run_pca", list(x = di, group = "Group", verbose = FALSE), over),
                  log, "PCA with QC samples")
    out$pca$all <- pa
    if (!.wf_failed(pa)) out$pca$qc <- .wf_qc_spread(pa, qc_present)
  }

  if (length(gp$order) < 2L) {
    log$add("Comparisons", "Skipped", "Fewer than two study groups with at least 3 samples: no comparison is possible.")
    out$log <- log$df()
    return(out)
  }
  excl <- setdiff(present, gp$order)
  if (length(gp$order) >= 3L) {
    message("  overall comparison of all groups")
    ov <- list()
    ov$pls <- .wf_pls_fit(di, excl, two = FALSE, over, seed, log, "All groups: PLS-DA")
    withr::local_seed(seed)
    ov$diff <- .wf_try(.wf_call("run_diff", list(
      x = di, outcome = feats, filter = excl, summary_table = TRUE, simplify = FALSE,
      test_alpha = thr$p, p_adjust_method = thr$p_adjust, group_order = gp$order,
      num_cores = if (length(feats) >= 100L) cores else 1L), over), log, "All groups: statistical tests")
    if (!.wf_failed(ov$diff)) {
      ov$table <- .wf_omnibus_table(ov$diff, di, gp)
      if (!.wf_failed(ov$pls) && length(ov$pls$fit$vip_scores))
        ov$table$VIP <- unname(ov$pls$fit$vip_scores[ov$table$Feature])
      ov$posthoc <- .wf_posthoc(ov$diff, feats, ov$table)
      ov$diff <- list(summary_table = ov$diff$summary_table)   # per-feature objects are large
    }
    rows <- meta$Group %in% gp$order
    ov$enet <- .wf_enet(di$data_nonpls[rows, feats, drop = FALSE], meta[rows, , drop = FALSE],
                        ref = gp$order[1], over, seed, log, "All groups: elastic net")
    out$overall <- ov
  }
  out$pairs <- list()
  for (nm in names(gp$pairs)) {
    message("  ", nm)
    pr <- gp$pairs[[nm]]
    out$pairs[[nm]] <- .wf_pair(di, pr[["test"]], pr[["ref"]], feats, thr, over, cores, seed, log)
  }
  out$summary <- .wf_summary(out, thr)
  out$log <- log$df()
  out
}

# One row per comparison: the headline numbers
.wf_summary <- function(out, thr) {
  do.call(rbind, lapply(out$pairs, function(r) {
    tb <- r$table
    padj <- tb[["FDR-adjusted p-value"]]
    best <- if (!is.null(tb$AUC) && any(!is.na(tb$AUC))) tb[which.max(tb$AUC), ] else NULL
    st <- if (!.wf_failed(r$pls)) r$pls$stats$summary else NULL
    en <- if (!.wf_failed(r$enet)) r$enet$fit$BestModel$Performance else NULL
    data.frame(
      Comparison = r$label,
      `n (group 1)` = r$n[1], `n (group 2)` = r$n[2],
      `Features tested` = nrow(tb),
      `Significant (FDR)` = if (is.null(padj)) NA_integer_ else sum(padj < thr$p, na.rm = TRUE),
      `Higher in group 1` = if (is.null(tb$Regulation)) NA_integer_ else sum(startsWith(tb$Regulation, "Higher")),
      `Lower in group 1` = if (is.null(tb$Regulation)) NA_integer_ else sum(startsWith(tb$Regulation, "Lower")),
      `Multivariate model` = if (.wf_failed(r$pls)) "None" else r$pls$label,
      `Q2` = if (is.null(st)) NA_real_ else st[["Q2(cum)"]][1],
      `Permutation p (Q2)` = if (is.null(st)) NA_real_ else st[["pQ2"]][1],
      `Best single-feature AUC` = if (is.null(best)) NA_real_ else best$AUC,
      `Best feature` = if (is.null(best)) NA_character_ else best$Feature,
      `Features with AUC >= 0.7` = if (is.null(tb$AUC)) NA_integer_ else sum(tb$AUC >= thr$auc, na.rm = TRUE),
      `Elastic-net features` = if (.wf_failed(r$enet)) NA_integer_ else r$enet$n_features,
      `Elastic-net AUC` = if (is.null(en$AUC)) NA_real_ else en$AUC,
      `Elastic-net validation` = if (.wf_failed(r$enet)) NA_character_ else
        if (r$enet$fit$BestModel$Validation == "hold-out") "Hold-out test set" else "Cross-validation",
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
}

# ---- report helpers (called from the Quarto document) -----------------------

.wf_state <- new.env()

# Figures and the workbook are written to `assets` and referenced by tokens;
# .wf_inject() puts them into the final HTML. Pandoc is very slow on tens of
# megabytes of inline base64, so it never sees them.
.wf_reset <- function(assets = tempfile("wf_assets_")) {
  dir.create(assets, showWarnings = FALSE, recursive = TRUE)
  .wf_state$assets <- assets
  .wf_state$n_fig <- 0L
  .wf_state$n_tab <- 0L
  .wf_state$tables <- list()
  .wf_state$folder <- ""        # folder of the next figures in the ZIP of all figures
  .wf_state$samples <- NULL     # sample IDs: labels showing them are hidden by default
  invisible()
}

# URI-safe placeholder (asset names use only letters, digits, '.' and '-')
.wf_token <- function(file) paste0("WFASSET_", basename(file), "_WFEND")

# Replace every asset token in `html` (a file) by the asset's base64 content
.wf_inject <- function(html, assets) {
  # Byte-level work: the page is UTF-8 and the payloads are ASCII
  x <- rawToChar(readBin(html, "raw", file.size(html)))
  m <- gregexpr("WFASSET_[A-Za-z0-9.-]+_WFEND", x, useBytes = TRUE)
  tok <- regmatches(x, m)[[1]]
  if (!length(tok)) return(invisible(html))
  files <- file.path(assets, sub("^WFASSET_(.*)_WFEND$", "\\1", tok, useBytes = TRUE))
  regmatches(x, m) <- list(vapply(files, function(f)
    if (file.exists(f)) .wf_b64(f) else "", ""))
  writeBin(charToRaw(x), html)
  invisible(html)
}

# Okabe-Ito colours for the study groups, greys for QC labels, browns for
# blanks; the order (study groups, QC, blanks) is the legend order everywhere
.wf_palette <- function(groups, qc = character(), blank = character()) {
  oi <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442")
  cols <- if (length(groups) <= length(oi)) oi[seq_along(groups)] else
    grDevices::hcl.colors(length(groups), "Dark 3")
  c(stats::setNames(cols, groups),
    stats::setNames(rep_len(c("grey35", "grey65", "grey50"), length(qc)), qc),
    stats::setNames(rep_len(c("#A6761D", "#D9B26F"), length(blank)), blank))
}

# Hover text of the interactive figure: on every point (and bar) layer, `text`
# is tips[<key column>], or the key column itself when `tips` is NULL. Layers
# are copied, so `p` is unchanged; repelled labels become plain labels
# because plotly cannot draw them.
.wf_hover <- function(p, key, tips = NULL) {
  q <- if (is.null(tips)) rlang::quo(.data[[key]]) else
    rlang::quo(unname(tips[as.character(.data[[key]])]))
  p$layers <- lapply(p$layers, function(orig) {
    # (ggproto finds its parent by re-evaluating `orig`, so never reassign it)
    l <- ggplot2::ggproto(NULL, orig)
    if (inherits(l$geom, c("GeomTextRepel", "GeomLabelRepel"))) l$geom <- ggplot2::GeomText
    if (inherits(l$geom, c("GeomPoint", "GeomRect"))) {
      m <- l$mapping %||% ggplot2::aes()
      m$text <- q
      l$mapping <- m
    }
    l
  })
  p
}

# Text layers that print sample IDs (.wf_state$samples), e.g. the names of
# samples outside their ellipse
.wf_name_layer <- function(l, data) {
  smp <- .wf_state$samples
  if (is.null(smp) || !inherits(l$geom, c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel")) ||
      is.null(l$mapping$label)) return(FALSE)
  d <- if (is.data.frame(l$data)) l$data else data
  lab <- tryCatch(rlang::eval_tidy(l$mapping$label, d), error = function(e) NULL)
  length(lab) > 0L && all(as.character(lab) %in% smp)
}

# The plot without its sample-name labels: what the static image shows
.wf_drop_names <- function(p) {
  if (!inherits(p, "ggplot") || inherits(p, "patchwork")) return(p)
  p$layers <- Filter(function(l) !.wf_name_layer(l, p$data), p$layers)
  p
}

# Shrink (to at most 80%), then wrap, the title and subtitle of a ggplot so
# they fit `width` inches. Plots side by side (a list, a dimsprepr panel set)
# share the width. simplified: patchworks are left as they are.
.wf_fit <- function(p, width) {
  if (inherits(p, "patchwork")) return(p)
  if (!inherits(p, "ggplot")) {
    if (!is.list(p)) return(p)
    gg <- vapply(p, inherits, TRUE, "ggplot")
    n <- if (inherits(p, "dimsprepr_plot")) 2L else max(1L, sum(gg))   # before | after
    p[gg] <- lapply(p[gg], .wf_fit, width / n)
    return(p)
  }
  grDevices::pdf(NULL)   # a device to measure text on
  on.exit(grDevices::dev.off(), add = TRUE)
  th <- ggplot2::theme_get() + p$theme
  avail <- width * 72 - 24   # points, less the plot margins
  for (el in c("title", "subtitle")) {
    s <- p$labels[[el]]
    if (!is.character(s) || length(s) != 1L || !nzchar(s)) next
    e <- ggplot2::calc_element(paste0("plot.", el), th)
    sz <- e$size %||% 11
    wd <- function(z, txt) {
      grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = z, fontface = e$face %||% "plain")))
      on.exit(grid::popViewport())
      # simplified: pdf(NULL) encodes Latin-1 only (other characters are an
      # error under R CMD check --as-cran), so each one is measured as an "n"
      txt <- gsub("[^\\x{01}-\\x{ff}]", "n", txt, perl = TRUE)
      max(grid::convertWidth(grid::stringWidth(strsplit(txt, "\n", fixed = TRUE)[[1]]), "pt", TRUE))
    }
    w0 <- wd(sz, s)
    if (w0 <= avail) next
    z <- max(0.8 * sz, sz * avail / w0)
    w1 <- wd(z, s)
    if (w1 > avail) {
      s <- paste(strwrap(gsub("\n", " ", s), floor(max(nchar(strsplit(s, "\n")[[1]])) * avail / w1)),
                 collapse = "\n")
    }
    p <- p + do.call(ggplot2::labs, stats::setNames(list(s), el)) +
      do.call(ggplot2::theme, stats::setNames(list(ggplot2::element_text(size = z)), paste0("plot.", el)))
  }
  p
}

# Interactive version of a figure (a ggplot, or a list of them side by side);
# NULL without plotly or when the conversion fails, so the static image is used.
# Sample-name labels start hidden and black rings can be hidden (toggles); a
# ringed point shows only the ring's hover text. Returns the HTML with
# attribute "toggles" (TRUE when the figure has any).
.wf_plotly <- function(p, caption, width, height, id = "") {
  if (!requireNamespace("plotly", quietly = TRUE)) return(NULL)
  w <- tryCatch(suppressWarnings(suppressMessages({
    one <- function(g, w = width) {
      # plotly sizes a facet strip for one line of text and cannot clip it:
      # make room for multi-line labels and shrink labels wider than their panel
      lay <- tryCatch(ggplot2::ggplot_build(g)$layout$layout, error = function(e) NULL)
      lab <- unlist(lapply(lay[setdiff(names(lay), c("PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y"))],
                           function(v) if (is.character(v) || is.factor(v)) as.character(v)))
      if (length(lab)) {
        lines <- unlist(strsplit(lab, "\n", fixed = TRUE))
        nl <- max(1L, lengths(strsplit(lab, "\n", fixed = TRUE)))
        sz <- ggplot2::calc_element("strip.text", ggplot2::theme_get() + g$theme)$size %||% 9
        # simplified: panel width = figure less ~1.5 in for the legend, shared by
        # the columns, less ~0.45 in for each panel's own axis; a character is
        # ~0.58 em wide
        panel_pt <- ((w - 1.5) / max(1L, lay$COL) - 0.45) * 72
        sz <- max(6, min(sz, 0.9 * panel_pt / (0.58 * max(nchar(lines)))))
        g <- g + ggplot2::theme(strip.text = ggplot2::element_text(size = sz,
          margin = ggplot2::margin(4.4 + (nl - 1) * sz * 1.3, 4.4, 4.4, 4.4, unit = "pt")))
      }
      plotly::ggplotly(g, tooltip = "text", height = round(height * 96))
    }
    if (inherits(p, "ggplot")) w <- one(p) else {
      # Panel titles become annotations: a subplot keeps one title only
      tt <- vapply(p, function(g) g$labels$title %||% "", "")
      w <- plotly::subplot(lapply(p, function(g) one(g + ggplot2::labs(title = NULL), width / length(p))),
                           nrows = 1, titleX = TRUE, titleY = TRUE, margin = 0.06)
      w <- plotly::layout(w, margin = list(t = 50), annotations = lapply(seq_along(p), function(i)
        list(text = paste0("<b>", tt[i], "</b>"), x = (i - 1) / length(p), xref = "paper",
             xanchor = "left", y = 1.06, yref = "paper", showarrow = FALSE, font = list(size = 15))))
    }
    # Legend on the right (a bottom legend overlaps the axis title) and text
    # labels above their point or bar (plotly ignores ggplot's vjust)
    w <- plotly::plotly_build(plotly::layout(w, legend = list(orientation = "v", x = 1.02, xanchor = "left",
                                                              y = 1, yanchor = "top")))
    for (i in seq_along(w$x$data))
      if (identical(w$x$data[[i]]$mode, "text")) w$x$data[[i]]$textposition <- "top center"
    plotly::config(w, displaylogo = FALSE,
                   modeBarButtonsToRemove = c("toImage", "lasso2d", "select2d", "autoScale2d"))
  })), error = function(e) NULL)
  if (is.null(w)) return(NULL)
  dat <- w$x$data
  smp <- .wf_state$samples
  untag <- function(s) gsub("<[^>]+>", "", s)
  is_name <- vapply(dat, function(t) identical(t$mode, "text") && length(t$text) > 0L &&
                      all(untag(t$text) %in% smp), TRUE)
  is_ring <- vapply(dat, function(t) identical(t$mode, "markers") && identical(t$marker$symbol, "circle-open") &&
                      grepl("^rgba\\(0,0,0,", t$marker$line$color %||% t$marker$color %||% ""), TRUE)
  # A ringed point: keep the hover text of the ring only (an empty text shows no label)
  at <- function(t) paste(signif(unlist(t$x), 10), signif(unlist(t$y), 10))
  ringed <- unlist(lapply(dat[is_ring], at))
  for (i in which(!is_ring & !is_name)) {
    t <- dat[[i]]
    if (identical(t$mode, "markers") && length(t$text) == length(t$x) && length(ringed))
      dat[[i]]$text[at(t) %in% ringed] <- ""
  }
  for (i in which(is_name)) dat[[i]]$visible <- FALSE
  w$x$data <- dat
  w$width <- NULL   # fill the figure box
  h <- htmltools::renderTags(w)
  knitr::knit_meta_add(h$dependencies)
  js_idx <- function(v) paste0("[", paste(which(v) - 1L, collapse = ","), "]")
  tog <- c(if (any(is_name)) sprintf(
             '<label><input type="checkbox" onchange="wfToggle(\'%s\', %s, this.checked, \'names\')"> Show sample names</label>',
             id, js_idx(is_name)),
           if (any(is_ring)) sprintf(
             '<label><input type="checkbox" checked onchange="wfToggle(\'%s\', %s, this.checked, \'rings\')"> Show black circles</label>',
             id, js_idx(is_ring)))
  structure(sprintf('%s<div class="wf-live" role="img" aria-label="%s" style="max-width:%dpx">%s</div>',
                    if (length(tog)) paste0('<div class="wf-toggles">', paste(tog, collapse = ""), '</div>') else "",
                    .wf_esc(caption), round(width * 96), as.character(h$html)),
            toggles = length(tog) > 0L)
}

.wf_theme <- function(base_size = 11) .ponder_theme("nature", .text_sizes(base_size))

.wf_esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("\"", "&quot;", x, fixed = TRUE)
}

.wf_b64 <- function(file) sub("^data:[^,]*,", "", knitr::image_uri(file))

.wf_png <- function(p, file, width, height, dpi) {
  grDevices::png(file, width = width, height = height, units = "in", res = dpi,
                 type = if (isTRUE(capabilities("cairo"))) "cairo" else getOption("bitmapType"))
  on.exit(grDevices::dev.off())
  # A dimsprepr plot is drawn here, not by its print method: the report's R
  # session may not have loaded dimsprepr (and its methods) yet
  if (inherits(p, "dimsprepr_plot") && !inherits(p, "grob")) p <- p$plot_combined %||% p
  if (inherits(p, c("gg", "ggplot", "patchwork"))) print(p) else
    if (inherits(p, "grob")) { grid::grid.newpage(); grid::grid.draw(p) } else print(p)
  invisible(file)
}

# Raw HTML block, passed through Pandoc untouched
.wf_html <- function(...) cat("\n```{=html}\n", ..., "\n```\n\n", sep = "")

# A figure: shown at 150 dpi (or interactive, from `hover`: a ggplot or a list
# of ggplots, see .wf_hover), downloadable as a PNG at 600 dpi. The static
# image has no sample names; an interactive figure with toggles is downloaded
# as shown. The PNG also goes into the ZIP of all figures, in .wf_state$folder.
.wf_fig <- function(p, caption, width = 7, height = 5, name = caption, hover = NULL) {
  st <- .wf_state
  st$n_fig <- st$n_fig + 1L
  k <- st$n_fig
  id <- sprintf("wf-fig-%d", k)
  f1 <- file.path(st$assets, paste0(id, ".png"))
  f2 <- file.path(st$assets, paste0(id, "-600dpi.png"))
  p <- .wf_drop_names(.wf_fit(p, width))
  .wf_png(p, f2, width, height, 600)
  live <- if (!is.null(hover)) .wf_plotly(.wf_fit(hover, width), caption, width, height, id)
  if (is.null(live)) .wf_png(p, f1, width, height, 150)
  fname <- sprintf("Figure_%02d_%s.png", k, substr(gsub("[^A-Za-z0-9]+", "_", name), 1, 60))
  zip_path <- paste0(if (nzchar(st$folder %||% "")) paste0(gsub('[\\\\:*?"<>|]', "_", st$folder), "/"), fname)
  as_shown <- isTRUE(attr(live, "toggles"))
  .wf_html(
    '<figure class="wf-figure" id="', id, '">',
    if (is.null(live)) paste0('<img src="data:image/png;base64,', .wf_token(f1), '" alt="',
                              .wf_esc(caption), '" style="width:', round(width * 96), 'px">') else live,
    '<figcaption><strong>Figure ', k, '.</strong> ', .wf_esc(caption), '</figcaption>',
    '<div class="wf-dl"><button type="button" class="btn btn-sm btn-outline-secondary" ',
    if (as_shown) sprintf('onclick="wfPlotlyPng(\'%s\', \'%s\', %d, %d)">&#x2B73; Download figure %d as currently shown (PNG, 600 dpi)',
                          id, fname, round(width * 96), round(height * 96), k) else
      sprintf('onclick="wfDownload(\'%s-png\', \'%s\', \'image/png\')">&#x2B73; Download figure %d (PNG, 600 dpi)', id, fname, k),
    '</button></div>',
    '<script type="application/octet-stream" id="', id, '-png" data-zip="', .wf_esc(zip_path), '">',
    .wf_token(f2), '</script>',
    '</figure>')
  invisible(k)
}

# An interactive table (search, filters, sorting); the full data (or `xl`, the
# same content in another layout) also go to the Excel workbook. `id` is an
# anchor for links (#id). Returns the table number.
.wf_tab <- function(df, caption, name = caption, digits = 3, page = 10L, xl = NULL, id = NULL) {
  st <- .wf_state
  st$n_tab <- st$n_tab + 1L
  k <- st$n_tab
  clean <- function(df) {
    df <- as.data.frame(df, check.names = FALSE, stringsAsFactors = FALSE)
    for (j in seq_along(df)) {
      if (is.factor(df[[j]])) df[[j]] <- as.character(df[[j]])
      if (is.logical(df[[j]])) df[[j]] <- ifelse(df[[j]], "Yes", "No")
    }
    rownames(df) <- NULL
    df
  }
  df <- clean(df)
  st$tables[[k]] <- list(number = k, caption = caption, name = name,
                         data = if (is.null(xl)) df else clean(xl))
  big <- nrow(df) > 15L
  # Columns with at most 15 distinct values (text or numbers) get a dropdown
  # filter; the Excel workbook keeps the original values
  for (j in seq_along(df)) {
    v <- df[[j]]
    u <- sort(unique(v[!is.na(v)]))
    if (!(is.character(v) || is.numeric(v)) || !length(u) || length(u) > 15L) next
    lab <- if (is.numeric(v)) as.character(signif(u, 4)) else u
    df[[j]] <- factor(v, levels = u, labels = if (anyDuplicated(lab)) as.character(u) else lab)
  }
  id <- id %||% sprintf("wf-tab-%d", k)
  num <- unname(which(vapply(df, is.numeric, logical(1)))) - 1L   # a JSON array, not an object
  fmt <- DT::JS(
    "function(d, type) {",
    "  if (type !== 'display' || d === null || d === '' || isNaN(d)) return d;",
    "  var x = Number(d), a = Math.abs(x);",
    "  if (Number.isInteger(x) && a < 1e6) return String(x);",
    "  if (a !== 0 && (a < 0.001 || a >= 1e6)) return x.toExponential(2);",
    "  if (a >= 100) return x.toFixed(1);",
    sprintf("  return String(Number(x.toPrecision(%d)));", digits),
    "}")
  opts <- list(pageLength = if (big) page else max(1L, nrow(df)),
               lengthMenu = list(c(10, 25, 50, 100, -1), c("10", "25", "50", "100", "All")),
               dom = if (big) "lfrtip" else "t", scrollX = TRUE, autoWidth = FALSE)
  # Cells stay on one line; only long text (descriptions, interpretations)
  # wraps, inside a block wide enough to stay readable
  long <- unname(which(vapply(df, function(v) is.character(v) && any(nchar(v) > 60, na.rm = TRUE), TRUE))) - 1L
  opts$columnDefs <- c(
    if (length(num)) list(list(targets = num, render = fmt, className = "dt-right")),
    if (length(long)) list(list(targets = long, render = DT::JS(
      "function(d, type) { return type === 'display' && d ? '<div class=\"wf-long\">' + d + '</div>' : d; }"))))
  dt <- DT::datatable(
    df, rownames = FALSE, width = "100%",
    filter = "top",
    class = "compact stripe hover row-border",
    caption = htmltools::tags$caption(class = "wf-tabcap", htmltools::tags$strong(sprintf("Table %d.", k)),
                                      " ", caption),
    options = opts)
  h <- htmltools::renderTags(dt)
  knitr::knit_meta_add(h$dependencies)
  .wf_html('<div class="wf-table" id="', id, '">',
           '<div class="wf-reset"><button type="button" class="btn btn-sm btn-outline-secondary" ',
           sprintf('onclick="wfReset(\'%s\')">&#x21BA; Reset filters and sorting</button></div>', id),
           as.character(h$html),
           if (big) sprintf('<div class="wf-tabnote">%s rows. Search, sort and filter in the page; the Excel download always holds all rows.</div>',
                            format(nrow(df), big.mark = ",")), '</div>')
  invisible(k)
}

# Every table as one Excel workbook (one sheet each), embedded for download
.wf_excel <- function(info = NULL) {
  tabs <- .wf_state$tables
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E8EEF4", wrapText = TRUE,
                              valign = "top", border = "bottom")
  sheet_names <- character()
  for (t in tabs) {
    nm <- substr(sprintf("T%02d %s", t$number, gsub("[\\[\\]:*?/\\\\]", " ", t$name, perl = TRUE)), 1, 31)
    nm <- trimws(nm)
    while (nm %in% sheet_names) nm <- paste0(substr(nm, 1, 28), "_", length(sheet_names))
    sheet_names <- c(sheet_names, nm)
  }
  contents <- data.frame(Table = vapply(tabs, function(t) paste("Table", t$number), ""),
                         Title = vapply(tabs, `[[`, "", "caption"), Sheet = sheet_names,
                         Rows = vapply(tabs, function(t) nrow(t$data), 1L))
  openxlsx::addWorksheet(wb, "Contents")
  if (!is.null(info)) {
    openxlsx::writeData(wb, "Contents", info, colNames = FALSE)
    start <- nrow(info) + 2L
  } else start <- 1L
  openxlsx::writeData(wb, "Contents", contents, startRow = start, headerStyle = hs)
  openxlsx::setColWidths(wb, "Contents", 1:4, c(12, 90, 34, 8))
  for (i in seq_along(tabs)) {
    df <- tabs[[i]]$data
    openxlsx::addWorksheet(wb, sheet_names[i])
    openxlsx::writeData(wb, sheet_names[i], df, headerStyle = hs, keepNA = FALSE)
    openxlsx::freezePane(wb, sheet_names[i], firstRow = TRUE)
    w <- pmin(60, pmax(10, nchar(names(df)) + 2,
                       vapply(df, function(v) max(c(0, nchar(utils::head(format(v), 200))), na.rm = TRUE), 1)))
    openxlsx::setColWidths(wb, sheet_names[i], seq_along(df), w)
  }
  f <- file.path(.wf_state$assets, "wf-tables.xlsx")
  openxlsx::saveWorkbook(wb, f, overwrite = TRUE)
  .wf_html('<script type="application/octet-stream" id="wf-xlsx">', .wf_token(f), '</script>')
  invisible(length(tabs))
}

# Markdown callout; `body` is markdown text
.wf_callout <- function(type, title, ..., collapse = NULL) {
  body <- gsub("= <", "<", paste0(c(...), collapse = "\n\n"), fixed = TRUE)   # "p = < 0.001"
  cat(sprintf('\n::: {.callout-%s title="%s"%s}\n', type, gsub('"', "'", title),
              if (is.null(collapse)) "" else sprintf(' collapse="%s"', tolower(collapse))),
      body, "\n:::\n\n", sep = "")
}

# Number formatting for the narrative
.wf_p <- function(p) {
  if (length(p) != 1L || is.na(p)) return("NA")
  if (p < 0.001) return("< 0.001")
  sprintf("%.3f", p)
}
.wf_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
.wf_pct <- function(x, d = 1) sprintf(paste0("%.", d, "f%%"), x)
.wf_and <- function(x) {
  x <- as.character(x)
  if (length(x) <= 1L) return(paste(x, collapse = ""))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

# ---- report plots -----------------------------------------------------------

.wf_batch_edges <- function(design) {
  starts <- sort(tapply(design$Injection, design$Batch, min, na.rm = TRUE))
  if (length(starts) > 1L) unname(starts[-1]) - 0.5 else numeric()
}

# Run order of every sample, by group, with batch boundaries; one colour (the
# legend shows the sample type, the rows the group)
.wf_plot_runorder <- function(design, pal) {
  lv <- names(pal)[names(pal) %in% design$Group]
  design$Group <- factor(design$Group, levels = rev(lv))   # first group on top
  design$Type <- factor(design$Type, levels = c("Study sample", "QC", "Blank"))
  edges <- .wf_batch_edges(design)
  ggplot2::ggplot(design, ggplot2::aes(.data$Injection, .data$Group, shape = .data$Type)) +
    ggplot2::geom_vline(xintercept = edges, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_point(size = 2.2, alpha = 0.85, colour = "grey35") +
    ggplot2::scale_shape_manual(values = c(`Study sample` = 16, QC = 17, Blank = 4), name = NULL,
                                drop = TRUE) +
    ggplot2::labs(x = "Injection order", y = NULL,
                  subtitle = if (length(edges)) "Dashed lines: batch boundaries" else NULL) +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Missing values and total intensity of every sample along the run; samples
# with a Flag are ringed (and named when there are few)
.wf_plot_signal <- function(design, pal) {
  lv <- names(pal)[names(pal) %in% design$Group]
  m <- c("Missing values per sample (%)", "Total intensity (log10 of the sum of all features)")
  long <- rbind(data.frame(design[c("Sample", "Group", "Injection", "Flag")], m = m[1], v = design$Missing),
                data.frame(design[c("Sample", "Group", "Injection", "Flag")], m = m[2],
                           v = log10(pmax(design$Total, 1))))
  long$m <- factor(long$m, levels = m)
  long$Group <- factor(long$Group, levels = lv)
  fl <- long[nzchar(long$Flag), , drop = FALSE]
  p <- ggplot2::ggplot(long, ggplot2::aes(.data$Injection, .data$v, colour = .data$Group)) +
    ggplot2::geom_vline(xintercept = .wf_batch_edges(design), linetype = "dashed", colour = "grey60") +
    ggplot2::geom_point(size = 1.8, alpha = 0.8) +
    ggplot2::geom_point(data = fl, shape = 1, size = 3.8, stroke = 0.8, colour = "black") +
    ggplot2::facet_wrap(~ m, ncol = 1, scales = "free_y") +
    ggplot2::scale_colour_manual(values = pal, limits = lv, name = NULL) +
    ggplot2::labs(x = "Injection order", y = NULL,
                  subtitle = "Black rings: flagged samples (table below); dashed lines: batch boundaries") +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
  if (nrow(fl) && nrow(fl) <= 30L)
    p <- p + ggplot2::geom_text(data = fl, ggplot2::aes(label = .data$Sample), colour = "black",
                                size = .pt_to_mm(8), vjust = -1, show.legend = FALSE)
  p
}

# Features binned by a filter statistic (in %): kept/removed fill, the
# threshold, the count above each bar and in the hover text. With `overflow`,
# values >= lim get their own bar, as do values that could not be computed (NA).
.wf_plot_bins <- function(v, kept, threshold, xlab, step = 10, lim = 100, overflow = FALSE) {
  x0 <- floor(v / step) * step
  x0 <- if (overflow) pmin(x0, lim) else pmin(x0, lim - step)
  na_at <- lim + if (overflow) step else 0
  x0[is.na(v)] <- na_at
  lab <- ifelse(x0 < lim, sprintf("%g-%g%%", x0, x0 + step),
                ifelse(is.na(v), "not computable", sprintf("%g%% or more", lim)))
  df <- stats::aggregate(n ~ x + k + lab, data.frame(x = x0 + step / 2, n = 1, lab = lab,
                                                     k = ifelse(kept, "Kept", "Removed")), sum)
  tot <- stats::aggregate(n ~ x, df, sum)
  df$tip <- sprintf("%s: %s feature%s, %s", df$lab, .wf_n(df$n), ifelse(df$n == 1, "", "s"), tolower(df$k))
  extra <- c(if (overflow) stats::setNames(lim + step / 2, sprintf("\u2265%g", lim)),
             if (any(is.na(v))) stats::setNames(na_at + step / 2, "n/a"))
  brk <- seq(0, if (overflow) lim - step else lim, step)
  ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$n, fill = .data$k)) +
    ggplot2::geom_col(width = step * 0.9) +
    ggplot2::geom_text(data = tot, ggplot2::aes(.data$x, .data$n, label = .data$n), inherit.aes = FALSE,
                       vjust = -0.4, size = .pt_to_mm(8.5)) +
    ggplot2::geom_vline(xintercept = threshold * 100, linetype = "dashed") +
    ggplot2::scale_x_continuous(breaks = c(brk, unname(extra)), labels = c(brk, names(extra))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
    ggplot2::scale_fill_manual(values = c(Kept = "#0072B2", Removed = "#D55E00"), name = NULL) +
    ggplot2::labs(x = xlab, y = "Number of features") +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Features remaining after each preprocessing step
.wf_plot_steps <- function(steps) {
  steps$Step <- factor(steps$Step, levels = rev(steps$Step))
  ggplot2::ggplot(steps, ggplot2::aes(.data$Features, .data$Step)) +
    ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = format(.data$Features, big.mark = ",")),
                       hjust = -0.15, size = .pt_to_mm(9.5)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(x = "Features remaining", y = NULL) +
    .wf_theme(11)
}

# QC RSD of each feature before and after drift correction: two panels (a
# list); every value at its true RSD, the threshold dashed
.wf_plot_rsd_drift <- function(rsd_raw, rsd_corr, threshold) {
  ok <- !is.na(rsd_raw) & !is.na(rsd_corr)
  d1 <- rbind(data.frame(v = rsd_raw[ok] * 100, s = "Before drift correction"),
              data.frame(v = rsd_corr[ok] * 100, s = "After drift correction"))
  d1$s <- factor(d1$s, levels = c("Before drift correction", "After drift correction"))
  a <- ggplot2::ggplot(d1, ggplot2::aes(.data$v, colour = .data$s, fill = .data$s)) +
    ggplot2::geom_density(alpha = 0.2, adjust = 0.8) +
    ggplot2::geom_vline(xintercept = threshold * 100, linetype = "dashed") +
    ggplot2::scale_colour_manual(values = c("#D55E00", "#0072B2"), name = NULL) +
    ggplot2::scale_fill_manual(values = c("#D55E00", "#0072B2"), name = NULL) +
    ggplot2::labs(x = "QC RSD (%)", y = "Density", title = "A. Distribution of QC RSD") +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
  d2 <- data.frame(b = rsd_raw[ok] * 100, a = rsd_corr[ok] * 100,
                   tip = sprintf("<b>%s</b><br>QC RSD before: %.1f%%<br>QC RSD after: %.1f%%",
                                 .wf_esc(names(rsd_raw)[ok]), rsd_raw[ok] * 100, rsd_corr[ok] * 100))
  lim <- max(c(d2$b, d2$a, threshold * 100), na.rm = TRUE) * 1.02
  b <- ggplot2::ggplot(d2, ggplot2::aes(.data$b, .data$a)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey50") +
    ggplot2::geom_hline(yintercept = threshold * 100, linetype = "dashed") +
    ggplot2::annotate("text", x = lim, y = threshold * 100, hjust = 1, vjust = -0.5, size = .pt_to_mm(8.5),
                      label = sprintf("%g%% threshold", threshold * 100)) +
    ggplot2::geom_point(alpha = 0.35, size = 1.2, colour = "#0072B2") +
    # square panel without coord_equal(), which plotly cannot place in a subplot
    ggplot2::coord_cartesian(xlim = c(0, lim), ylim = c(0, lim)) +
    ggplot2::labs(x = "QC RSD before correction (%)", y = "QC RSD after correction (%)",
                  title = "B. Per feature") +
    .wf_theme(11) + ggplot2::theme(aspect.ratio = 1)
  list(a, b)
}

# Sample missingness check (QComics, as in dimsprepr::run_filtermissing): the
# share of missing values of each sample over the commonly detected features,
# by group; dashed: the group's removal threshold, Q3 + iqr x max(IQR, 5 points)
.wf_plot_samplecheck <- function(rate, group, flagged, iqr, flag_lab) {
  lv <- if (is.factor(group)) levels(droplevels(group)) else unique(group)
  group <- as.character(group)
  df <- data.frame(Sample = names(rate), Group = group, v = 100 * unname(rate),
                   f = ifelse(names(rate) %in% flagged, flag_lab, "Below the threshold"))
  # simplified: deterministic jitter (golden-ratio sequence), so names sit on their points
  df$x <- match(df$Group, lv) + ((seq_len(nrow(df)) * 0.618034) %% 1 - 0.5) * 0.5
  thr <- do.call(rbind, lapply(lv, function(g) {
    q <- stats::quantile(df$v[df$Group == g], c(0.25, 0.75), names = FALSE, na.rm = TRUE)
    data.frame(x = match(g, lv), t = q[2] + iqr * max(q[2] - q[1], 5))
  }))
  fl <- df[df$f != "Below the threshold", , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$v)) +
    ggplot2::geom_segment(data = thr, ggplot2::aes(x = .data$x - 0.35, xend = .data$x + 0.35,
                                                   y = .data$t, yend = .data$t), linetype = "dashed") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$f), size = 1.8, alpha = 0.8) +
    ggplot2::geom_text(data = fl, ggplot2::aes(label = .data$Sample), vjust = -1, size = .pt_to_mm(8)) +
    ggplot2::scale_x_continuous(breaks = seq_along(lv), labels = lv) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("grey55", "#D55E00"), c("Below the threshold", flag_lab)),
                                 name = NULL) +
    ggplot2::labs(x = NULL, y = "Missing values among commonly detected features (%)",
                  subtitle = sprintf("Dashed lines: removal threshold of each group (upper quartile + %g \u00d7 IQR)", iqr)) +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Variance filter: histogram of the feature variances (log scale), kept and removed
.wf_plot_variance <- function(v, kept, threshold) {
  df <- data.frame(v = v, k = ifelse(kept, "Kept", "Removed"))
  df <- df[is.finite(df$v) & df$v > 0, , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(.data$v, fill = .data$k)) +
    ggplot2::geom_histogram(bins = 40, boundary = log10(threshold)) +
    ggplot2::geom_vline(xintercept = threshold, linetype = "dashed") +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::scale_fill_manual(values = c(Kept = "#0072B2", Removed = "#D55E00"), name = NULL) +
    ggplot2::labs(x = "Variance of the feature (transformed scale, log axis)", y = "Number of features") +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Example features along the run before and after drift/batch correction
# (log10 intensity), two panels per feature; dark red lines: LOESS through the
# QC injections of each batch; grey dashed lines: batch boundaries
.wf_plot_drift_features <- function(before, after, meta, feats, pal, qc) {
  lv <- names(pal)[names(pal) %in% meta$Group]
  st <- c("Before correction", "After correction")
  n <- nrow(meta)
  df <- do.call(rbind, lapply(feats, function(f) data.frame(
    Panel = paste0(f, "\n", rep(st, each = n)), Sample = meta$Sample, Group = meta$Group,
    Batch = meta$Batch, Injection = meta$InjectionSequence,
    v = suppressWarnings(log10(c(before[, f], after[, f]))), stringsAsFactors = FALSE)))
  df$v[!is.finite(df$v)] <- NA
  df$Panel <- factor(df$Panel, levels = paste0(rep(feats, each = 2), "\n", st))
  df$Group <- factor(df$Group, levels = lv)
  ggplot2::ggplot(df, ggplot2::aes(.data$Injection, .data$v)) +
    ggplot2::geom_vline(xintercept = .wf_batch_edges(df), linetype = "dashed", colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$Group), size = 1.4, alpha = 0.7, na.rm = TRUE) +
    ggplot2::geom_smooth(data = df[df$Group %in% qc, , drop = FALSE], ggplot2::aes(group = .data$Batch),
                         method = "loess", formula = y ~ x, se = FALSE, colour = "darkred",
                         linewidth = 0.7, na.rm = TRUE) +
    ggplot2::facet_wrap(~ Panel, ncol = 4, scales = "free_y") +
    ggplot2::scale_colour_manual(values = pal, limits = lv, name = NULL) +
    ggplot2::labs(x = "Injection order", y = "log10 intensity",
                  subtitle = "Dark red lines: trend of the QC injections in each batch; grey dashed lines: batch boundaries") +
    .wf_theme(10) + ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 8.5))
}

# Significant features shared between comparisons (one bar per combination)
.wf_plot_overlap <- function(sig) {
  feats <- unique(unlist(sig))
  if (!length(feats)) return(NULL)
  pat <- vapply(feats, function(f) paste(names(sig)[vapply(sig, function(s) f %in% s, TRUE)],
                                         collapse = "  +  "), "")
  tb <- sort(table(pat), decreasing = TRUE)
  df <- data.frame(p = factor(names(tb), levels = rev(names(tb))), n = as.integer(tb))
  ggplot2::ggplot(df, ggplot2::aes(.data$n, .data$p)) +
    ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = .data$n), hjust = -0.2, size = .pt_to_mm(9.5)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::scale_y_discrete(labels = function(x) vapply(strwrap(x, 45, simplify = FALSE),
                                                         paste, "", collapse = "\n")) +
    ggplot2::labs(x = "Number of significant features", y = "Significant in") +
    .wf_theme(10)
}

# ropls permutation test: R2Y and Q2 of models with permuted labels
.wf_plot_perm <- function(perm) {
  df <- data.frame(sim = perm[, "sim"], R2Y = perm[, "R2Y(cum)"], Q2 = perm[, "Q2(cum)"])
  orig <- df[1, ]
  long <- rbind(data.frame(sim = df$sim[-1], v = df$R2Y[-1], m = "R2Y"),
                data.frame(sim = df$sim[-1], v = df$Q2[-1], m = "Q2"))
  ggplot2::ggplot(long, ggplot2::aes(.data$sim, .data$v, colour = .data$m)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70") +
    ggplot2::geom_point(alpha = 0.6, size = 1.8) +
    ggplot2::geom_point(data = data.frame(sim = 1, v = c(orig$R2Y, orig$Q2), m = c("R2Y", "Q2")),
                        size = 4.5, shape = 18) +
    ggplot2::scale_colour_manual(values = c(R2Y = "#0072B2", Q2 = "#D55E00"), name = NULL,
                                 labels = c(R2Y = "R\u00b2Y", Q2 = "Q\u00b2")) +
    ggplot2::labs(x = "Correlation between permuted and original group labels",
                  y = "Model statistic",
                  subtitle = "Diamonds at 1: the real model; dots: models fitted to permuted labels") +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Top VIP scores, coloured by the group with the higher mean
.wf_plot_vip <- function(vip, direction, thr, n = 20L, pal = NULL) {
  vip <- sort(vip[!is.na(vip)], decreasing = TRUE)
  vip <- utils::head(vip, n)
  df <- data.frame(f = factor(names(vip), levels = rev(names(vip))), v = unname(vip),
                   d = if (is.null(direction)) "VIP" else unname(direction[names(vip)]))
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$v, .data$f, fill = .data$d)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = thr, linetype = "dashed") +
    ggplot2::labs(x = "VIP score", y = NULL) +
    .wf_theme(10) + ggplot2::theme(legend.position = "bottom")
  if (!is.null(pal)) p <- p + ggplot2::scale_fill_manual(values = pal, name = NULL)
  p
}

# One-dimensional score plot (a single predictive component)
.wf_plot_scores1 <- function(fit, pal) {
  df <- data.frame(t1 = fit$scores[[1]], g = factor(fit$metadata$Group, levels = names(pal)[names(pal) %in% fit$metadata$Group]),
                   Sample = fit$metadata$Sample %||% NA)
  ggplot2::ggplot(df, ggplot2::aes(.data$g, .data$t1, colour = .data$g)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.5) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.7, size = 2) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::labs(x = NULL, y = sprintf("Predictive component t1 (%.1f%%)", fit$variance_explained[1])) +
    .wf_theme(11)
}

# Distributions of the top features (transformed normalized intensity)
.wf_plot_box <- function(values, group, feats, labels, pal, ncol = 3L,
                         ylab = "log10 normalized intensity") {
  df <- do.call(rbind, lapply(seq_along(feats), function(i)
    data.frame(f = labels[i], v = values[, feats[i]], g = group, Sample = rownames(values) %||% NA,
               stringsAsFactors = FALSE)))
  df$f <- factor(df$f, levels = labels)
  df$g <- factor(df$g, levels = names(pal)[names(pal) %in% group])
  ggplot2::ggplot(df, ggplot2::aes(.data$g, .data$v, colour = .data$g)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.55) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.6, size = 1.4) +
    ggplot2::facet_wrap(~ f, scales = "free_y", ncol = ncol) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_x_discrete(labels = function(x) vapply(strwrap(x, 14, simplify = FALSE),
                                                         paste, "", collapse = "\n")) +
    ggplot2::labs(x = NULL, y = ylab) +
    .wf_theme(10)
}

# Cross-validation curve of the elastic net, with both lambda choices
.wf_plot_cv <- function(cv, chosen) {
  df <- data.frame(l = log(cv$lambda), m = cv$cvm, lo = cv$cvlo, hi = cv$cvup, nz = cv$nzero)
  lines <- data.frame(x = log(c(cv$lambda.min, cv$lambda.1se)),
                      k = c("lambda.min (lowest error)", "lambda.1se (one-SE rule)"))
  lines$k <- factor(lines$k, levels = lines$k)
  ax <- df[unique(round(seq(1, nrow(df), length.out = 8))), ]
  ggplot2::ggplot(df, ggplot2::aes(.data$l, .data$m)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), colour = "grey70", width = 0) +
    ggplot2::geom_point(colour = "#D55E00", size = 1.6) +
    ggplot2::geom_vline(data = lines, ggplot2::aes(xintercept = .data$x, linetype = .data$k)) +
    ggplot2::scale_linetype_manual(values = c("dashed", "solid"), name = NULL) +
    ggplot2::scale_x_continuous(sec.axis = ggplot2::dup_axis(breaks = ax$l, labels = ax$nz,
                                                             name = "Number of features kept")) +
    ggplot2::labs(x = "log(lambda)", y = paste("Cross-validated", cv$name),
                  subtitle = sprintf("Used: %s", chosen)) +
    .wf_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Non-zero elastic-net coefficients
.wf_plot_coef <- function(coefs, n = 25L) {
  cf <- coefs[coefs$Feature != "(Intercept)", , drop = FALSE]
  if (!nrow(cf)) return(NULL)
  if (!"Comparison" %in% names(cf)) cf$Comparison <- "Coefficient"
  top <- utils::head(unique(cf$Feature[order(-abs(cf$Coefficient))]), n)
  cf <- cf[cf$Feature %in% top, , drop = FALSE]
  imp <- tapply(abs(cf$Coefficient), cf$Feature, max)
  cf$Feature <- factor(cf$Feature, levels = names(sort(imp)))
  p <- ggplot2::ggplot(cf, ggplot2::aes(.data$Coefficient, .data$Feature,
                                        fill = .data$Coefficient > 0)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "#0072B2"), guide = "none") +
    ggplot2::labs(x = "Coefficient (log-odds per standard deviation)", y = NULL) +
    .wf_theme(10)
  if (length(unique(cf$Comparison)) > 1L) p <- p + ggplot2::facet_wrap(~ Comparison, nrow = 1)
  p
}
