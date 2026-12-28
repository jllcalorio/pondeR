#' Launch the pondeR app
#'
#' Opens a Shiny app that runs pondeR analyses without writing code: load data
#' (CSV, Excel or a Google Sheets link) or a template, check the data, run
#' analyses (or open a DIMS preprocessing result made with [run_dims_app()]),
#' customize and download every plot, export every result to one Excel
#' workbook and an HTML report, and download a log and an R script that
#' reproduce the session.
#'
#' @param allow_rds Logical. Allow opening saved dimsprepr results (`.rds`
#'   files) in the app. R objects can contain code, so set it to `FALSE` when
#'   the app is deployed for users you do not trust. Default: `TRUE`.
#' @param ... Arguments passed to [shiny::runApp()], such as `port` or
#'   `launch.browser`.
#' @return The value returned by [shiny::runApp()]; called for its side
#'   effect.
#' @details The app needs the packages shiny, bslib and DT, and readxl to
#'   read Excel files; `run_app()` names any that are missing. Some analyses
#'   need the optional packages listed in their error message.
#' @seealso [run_dims_app()] for DIMS metabolomics preprocessing.
#' @examples
#' if (interactive()) {
#'   run_app()
#' }
#' @export
run_app <- function(allow_rds = TRUE, ...) .launch_app("app", allow_rds, ...)

#' Launch the DIMS preprocessing app
#'
#' Opens a Shiny app for direct-infusion mass spectrometry (DIMS)
#' metabolomics data, built on the dimsprepr package: load the raw
#' intensities, set the sample information, check the raw data (missing
#' values, QC control charts, quality markers, QC PCA and outliers),
#' preprocess them with [dimsprepr::run_DIpreprocess()] (comparing methods),
#' check the result before and after (drift correction, QC precision, PCA,
#' mean-SD trend, distributions), and save the processed data, an Excel
#' workbook, an HTML report, the result for [run_app()] (`.rds`) and an R
#' script that reproduces the session.
#'
#' @inheritParams run_app
#' @return The value returned by [shiny::runApp()]; called for its side
#'   effect.
#' @details Needs the packages shiny, bslib, DT and dimsprepr
#'   (`remotes::install_github("jllcalorio/dimsprepr")`).
#' @seealso [run_app()] to analyse the preprocessed data.
#' @examples
#' if (interactive()) {
#'   run_dims_app()
#' }
#' @export
run_dims_app <- function(allow_rds = TRUE, ...) .launch_app("dimsapp", allow_rds, ...)

.launch_app <- function(folder, allow_rds, ...) {
  pkgs <- c("shiny", "bslib", "DT", if (folder == "dimsapp") "dimsprepr")
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("The app needs these packages: ", paste(miss, collapse = ", "), ". Install them with ",
         "install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))",
         if ("dimsprepr" %in% miss) ' (dimsprepr: remotes::install_github("jllcalorio/dimsprepr"))', call. = FALSE)
  dir <- system.file(folder, package = "pondeR")
  if (!nzchar(dir)) stop("The app folder was not found; please reinstall pondeR.", call. = FALSE)
  shiny::shinyOptions(pondeR.allow_rds = isTRUE(allow_rds))
  shiny::runApp(dir, ...)
}
