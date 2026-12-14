#' Launch the pondeR app
#'
#' Opens a Shiny app that runs pondeR analyses without writing code: load data
#' (CSV, Excel or a Google Sheets link) or a template, check the data,
#' optionally preprocess DIMS metabolomics data with dimsprepr, run analyses,
#' export every result to one Excel workbook, and download a log and an R
#' script that reproduce the session.
#'
#' @param allow_rds Logical. Allow opening saved dimsprepr results (`.rds`
#'   files) in the app. R objects can contain code, so set it to `FALSE` when
#'   the app is deployed for users you do not trust. Default: `TRUE`.
#' @param ... Arguments passed to [shiny::runApp()], such as `port` or
#'   `launch.browser`.
#' @return The value returned by [shiny::runApp()]; called for its side
#'   effect.
#' @details The app needs the packages shiny, bslib and DT, and readxl to
#'   read Excel files; `run_app()` names any that are missing. DIMS
#'   preprocessing needs dimsprepr, and some analyses need the optional
#'   packages listed in their error message.
#' @examples
#' if (interactive()) {
#'   run_app()
#' }
#' @export
run_app <- function(allow_rds = TRUE, ...) {
  pkgs <- c("shiny", "bslib", "DT")
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("The app needs these packages: ", paste(miss, collapse = ", "), ". Install them with ",
         "install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))", call. = FALSE)
  dir <- system.file("app", package = "pondeR")
  if (!nzchar(dir)) stop("The app folder was not found; please reinstall pondeR.", call. = FALSE)
  shiny::shinyOptions(pondeR.allow_rds = isTRUE(allow_rds))
  shiny::runApp(dir, ...)
}
