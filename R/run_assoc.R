#' Automatic Statistical Comparison for Categorical Variables
#'
#' @title Automatic Statistical Comparison for Categorical Variables
#'
#' @description
#' Performs an automatic comparison between two categorical variables. It
#' intelligently selects the appropriate statistical test (Chi-square, Fisher's
#' Exact Test, or McNemar's Test), calculates measures of association, and
#' performs post-hoc tests when appropriate.
#'
#' @details
#' \strong{Test Family Selection:}
#' \itemize{
#'   \item If \code{paired = TRUE}, requires a 2x2 table and performs
#'     \strong{McNemar's Test}.
#'   \item If \code{paired = FALSE}, assumes independent samples and builds a
#'     contingency table.
#' }
#'
#' \strong{Test Selection Logic (\code{test_type = "auto"} for independent samples):}
#' The choice between Chi-square and Fisher's test is based on the expected
#' cell counts.
#' \itemize{
#'   \item The function first calculates expected frequencies via a Chi-square
#'     check.
#'   \item If \emph{any} cell has an expected frequency below
#'     \code{expected_freq_threshold} (default 5), Fisher's Exact Test is used.
#'     This is stricter than Cochran's (1954) rule, which accepts up to 20% of
#'     cells below 5 when none is below 1.
#'   \item Otherwise, Pearson's Chi-square Test is used.
#' }
#' Unused factor levels (empty rows or columns) are dropped before testing.
#'
#' \strong{Post-Hoc Tests:}
#' For a significant result on a table where one dimension is binary (2 x C or
#' R x 2), pairwise Fisher's tests are performed via
#' \code{rstatix::pairwise_fisher_test}. P-values are adjusted using
#' \code{p_adjust_method}.
#'
#' \strong{Measures of Association (Effect Sizes):}
#' \itemize{
#'   \item \strong{Phi}, \strong{Cohen's h} and the \strong{odds ratio} for
#'     2x2 independent tables. Cohen's h compares the proportion of the first
#'     level of \code{var1} between the two levels of \code{var2}, so
#'     \code{var2} is treated as the grouping variable. With a zero cell, 0.5
#'     is added to every cell for the odds ratio (Haldane-Anscombe correction).
#'   \item \strong{Cramer's V} for RxC independent tables (larger than 2x2).
#'   \item \strong{Odds ratio (paired)} for 2x2 paired (McNemar's) tables:
#'     the ratio of the discordant counts, with the exact confidence interval
#'     of the binomial proportion of discordant pairs.
#' }
#' Phi and Cramer's V are the classic, unadjusted indices, with two-sided
#' confidence intervals (\code{effectsize} with \code{adjust = FALSE}).
#'
#' \strong{Magnitude} uses the benchmarks of the \pkg{sampsizer} package:
#' phi and Cramer's V through Cohen's w (\eqn{w = \phi}, and
#' \eqn{w = V\sqrt{k - 1}} with \eqn{k} the smaller table dimension): 0.1
#' small, 0.3 medium, 0.5 large; Cohen's h: 0.2, 0.5, 0.8 (Cohen, 1988); odds
#' ratios: 1.68, 3.47, 6.71, with values below 1 inverted (Chen, Cohen and
#' Chen, 2010). A value within 1% of a benchmark takes its name, a value
#' between two is labelled with both (e.g. \code{"small-to-medium"}), and a
#' value below the first is \code{"below small"}.
#'
#' @param x A data frame containing the variables for analysis.
#' @param var1 A character vector of one or more column names in \code{x}
#'   specifying the categorical variable(s) to test. Each variable in
#'   \code{var1} will be independently paired with \code{var2} for a test of
#'   association. All listed columns must be categorical (factor or character),
#'   unless \code{force_categorical = TRUE}.
#' @param var2 A character string specifying the name of a single categorical
#'   variable (typically the grouping or outcome column). Each variable in
#'   \code{var1} will be compared against this variable.
#' @param force_categorical Logical. If \code{TRUE}, any column in \code{var1}
#'   or \code{var2} that is not already a factor or character will be coerced
#'   to a factor before analysis. This is useful when numeric codes represent
#'   categorical groups (e.g., \code{0}/\code{1}, \code{1}/\code{2}/\code{3}).
#'   A warning is issued for each coerced column. Default is \code{FALSE}.
#' @param weight An optional character string specifying the name of a weight
#'   column. Use this if \code{x} is in a frequency-aggregated format (e.g.,
#'   from \code{as.data.frame.table()}).
#' @param paired A logical indicating whether the observations are paired (for
#'   McNemar's test). Default is \code{FALSE}.
#' @param test_type A character string specifying the test strategy for
#'   independent samples. One of \code{"auto"} (default), \code{"chisq"}, or
#'   \code{"fisher"}. Ignored if \code{paired = TRUE}.
#' @param expected_freq_threshold The minimum expected cell frequency to justify
#'   using the Chi-square test when \code{test_type = "auto"}. Default is 5.
#' @param continuity_correction A logical indicating whether to apply Yates'
#'   continuity correction for 2x2 Chi-square or McNemar's tests. Default is
#'   \code{TRUE}.
#' @param fisher_simulate A logical indicating whether to use Monte Carlo
#'   simulation for Fisher's Exact Test p-values. Recommended for tables larger
#'   than 2x2. Default is \code{FALSE}.
#' @param test_alpha Significance level for the final statistical test. Default
#'   is 0.05.
#' @param calculate_association Logical. Whether to calculate measures of
#'   association (Cramer's V, Phi, Cohen's h, odds ratio). Requires \code{effectsize}.
#'   Default is \code{TRUE}.
#' @param perform_posthoc Logical. Whether to perform post-hoc pairwise Fisher's
#'   tests for significant tables with one binary dimension. Requires
#'   \code{rstatix}. Default is \code{TRUE}.
#' @param p_adjust_method P-value adjustment method for post-hoc comparisons.
#'   See \code{\link[stats]{p.adjust}}. Default is \code{"BH"}.
#' @param verbose A logical indicating whether to print detailed messages.
#'   Default is \code{FALSE}.
#'
#' @return A list with class \code{"run_assoc"} containing:
#'   \item{test_used}{Character string of the statistical test performed.}
#'   \item{test_result}{An \code{htest} object from the selected test.}
#'   \item{contingency_table}{Observed contingency table as a data frame.}
#'   \item{expected_table}{Expected frequencies as a data frame (\code{NULL}
#'     for Fisher's/McNemar's).}
#'   \item{residuals}{Pearson residuals as a data frame (\code{NULL} for
#'     Fisher's/McNemar's).}
#'   \item{stdres}{Standardized residuals as a data frame (\code{NULL} for
#'     Fisher's/McNemar's). Values beyond \eqn{\pm}{+/-}1.96 or \eqn{\pm}{+/-}2.58 indicate cells
#'     contributing to significance.}
#'   \item{association}{Data frame with one row per measure of association:
#'     \code{Metric}, \code{Estimate}, \code{95\% CI lower},
#'     \code{95\% CI upper}, \code{Magnitude} and \code{Interpretation}; or
#'     \code{NULL}.}
#'   \item{posthoc_result}{Data frame of post-hoc pairwise comparisons, or
#'     \code{NULL}.}
#'   \item{assumptions}{Data frame summarising assumption check results.}
#'   \item{var1}{Name of the row variable.}
#'   \item{var2}{Name of the column variable.}
#'   \item{paired}{The paired setting used.}
#'   \item{test_alpha}{The significance level used.}
#'   \item{warnings}{Character vector of any warnings generated.}
#'   \item{parameters}{List of all parameters used in the analysis.}
#'
#'
#' @author John Lennon L. Calorio
#'
#' @seealso \code{\link{run_summarytable}}
#' 
#' @note
#' The data each design needs:
#'
#' | **Design** | **Arguments** | **Data needed** |
#' |---|---|---|
#' | Independent samples | `var1`, `var2` | One row per subject; factor or character columns |
#' | Paired samples | `paired = TRUE` | Wide format: before in `var1`, after in `var2` |
#' | Counts per cell | `weight` | One row per combination of levels; numeric counts |
#'
#' Numbers coding categories need \code{force_categorical = TRUE}. A test
#' needs at least a 2 x 2 table after empty levels are dropped. McNemar's
#' test (paired) needs two levels in total, such as "Yes" and "No" before and
#' after. Post hoc tests need a 2 x C or R x 2 table larger than 2 x 2.
#'
#' @references
#' Pearson K (1900). On the criterion that a given system of deviations from
#'   the probable in the case of a correlated system of variables is such that
#'   it can be reasonably supposed to have arisen from random sampling.
#'   \emph{Philosophical Magazine}, 50(302), 157-175.
#'   \doi{10.1080/14786440009463897}
#'
#' Fisher RA (1922). On the interpretation of chi-squared from contingency
#'   tables, and the calculation of P. \emph{Journal of the Royal Statistical
#'   Society}, 85(1), 87-94. \doi{10.2307/2340521}
#'
#' McNemar Q (1947). Note on the sampling error of the difference between
#'   correlated proportions or percentages. \emph{Psychometrika}, 12(2),
#'   153-157. \doi{10.1007/BF02295996}
#'
#' Fagerland MW, Lydersen S, Laake P (2014). Recommended tests and confidence
#'   intervals for paired binomial proportions. \emph{Statistics in
#'   Medicine}, 33(16), 2850-2875. \doi{10.1002/sim.6148}
#'
#' Haldane JBS (1956). The estimation and significance of the logarithm of a
#'   ratio of frequencies. \emph{Annals of Human Genetics}, 20(4), 309-311.
#'   \doi{10.1111/j.1469-1809.1955.tb01285.x}
#'
#' Anscombe FJ (1956). On estimating binomial response relations.
#'   \emph{Biometrika}, 43(3-4), 461-464. \doi{10.1093/biomet/43.3-4.461}
#'
#' Cochran WG (1954). Some methods for strengthening the common chi-squared
#'   tests. \emph{Biometrics}, 10(4), 417-451. \doi{10.2307/3001616}
#'
#' Cramer H (1946). \emph{Mathematical Methods of Statistics}. Princeton
#'   University Press.
#'
#' Chen H, Cohen P, Chen S (2010). How big is a big odds ratio? Interpreting
#'   the magnitudes of odds ratios in epidemiological studies.
#'   \emph{Communications in Statistics - Simulation and Computation}, 39(4),
#'   860-864. \doi{10.1080/03610911003650383}
#'
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Ben-Shachar MS, Ludecke D, Makowski D (2020). effectsize: Estimation of
#'   effect size indices and standardized parameters. \emph{Journal of Open
#'   Source Software}, 5(56), 2815. \doi{10.21105/joss.02815}
#'
#' @examples
#' data(mtcars)
#' res <- run_assoc(x = mtcars, var1 = "am", var2 = "vs",
#'                  force_categorical = TRUE)
#' print(res)
#' summary(res)
#'
#' data(HairEyeColor)
#' he <- as.data.frame.table(HairEyeColor)
#' he_male <- he[he$Sex == "Male", ]
#' res_hair <- run_assoc(x = he_male, var1 = "Hair", var2 = "Eye", weight = "Freq")
#' summary(res_hair)
#'
#' set.seed(42)
#' N <- 100
#' before <- sample(c("No", "Yes"), N, replace = TRUE, prob = c(0.7, 0.3))
#' after  <- before
#' after[before == "No"][1:14]  <- "Yes"
#' after[before == "Yes"][1:3]  <- "No"
#' paired_df <- data.frame(before = before, after = after)
#' res_paired <- run_assoc(x = paired_df, var1 = "before", var2 = "after",
#'                          paired = TRUE)
#' summary(res_paired)
#'
#' res_chisq <- run_assoc(x = mtcars, var1 = "am", var2 = "vs",
#'                         test_type = "chisq", continuity_correction = TRUE,
#'                         force_categorical = TRUE)
#' print(res_chisq)
#' @export
run_assoc <- function(x,
                      var1,
                      var2,
                      weight                  = NULL,
                      paired                  = FALSE,
                      force_categorical       = FALSE,
                      test_type               = c("auto", "chisq", "fisher"),
                      expected_freq_threshold = 5,
                      continuity_correction   = TRUE,
                      fisher_simulate         = FALSE,
                      test_alpha              = 0.05,
                      calculate_association   = TRUE,
                      perform_posthoc         = TRUE,
                      p_adjust_method         = "BH",
                      verbose                 = FALSE) {

  # ---------------------------------------------------------------------------
  # 1. Input Validation and Preparation
  # ---------------------------------------------------------------------------
  test_type     <- match.arg(test_type)
  warnings_list <- character(0)

  if (!is.data.frame(x))
    stop("'x' must be a data frame.")

  # var1 can now be a vector of column names; var2 must be scalar
  if (!is.character(var1) || length(var1) < 1L)
    stop("'var1' must be a non-empty character vector of column name(s).")
  if (!is.character(var2) || length(var2) != 1L)
    stop("'var2' must be a single character string.")

  vars_to_check <- if (is.null(weight)) c(var1, var2) else c(var1, var2, weight)
  missing_vars  <- setdiff(vars_to_check, names(x))
  if (length(missing_vars) > 0)
    stop(paste("Variable(s) not found in 'x':", paste(missing_vars, collapse = ", ")))

  if (!is.logical(force_categorical) || length(force_categorical) != 1L)
    stop("'force_categorical' must be a single logical value (TRUE or FALSE).")
  if (!is.logical(paired) || length(paired) != 1L)
    stop("'paired' must be a single logical value (TRUE or FALSE).")
  if (!is.numeric(expected_freq_threshold) || length(expected_freq_threshold) != 1L ||
      expected_freq_threshold <= 0)
    stop("'expected_freq_threshold' must be a single positive number.")
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L)
    stop("'continuity_correction' must be a single logical value (TRUE or FALSE).")
  if (!is.logical(fisher_simulate) || length(fisher_simulate) != 1L)
    stop("'fisher_simulate' must be a single logical value (TRUE or FALSE).")
  if (!is.numeric(test_alpha) || length(test_alpha) != 1L ||
      test_alpha <= 0 || test_alpha >= 1)
    stop("'test_alpha' must be a single numeric value between 0 and 1.")
  if (!is.logical(calculate_association) || length(calculate_association) != 1L)
    stop("'calculate_association' must be a single logical value (TRUE or FALSE).")
  if (!is.logical(perform_posthoc) || length(perform_posthoc) != 1L)
    stop("'perform_posthoc' must be a single logical value (TRUE or FALSE).")
  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L ||
      !p_adjust_method %in% stats::p.adjust.methods)
    stop(paste0("'p_adjust_method' must be one of: ",
                paste(stats::p.adjust.methods, collapse = ", "), "."))

  # -- Categorical type check / force_categorical coercion --------------------
  cat_cols <- c(var1, var2)
  for (col in cat_cols) {
    is_cat <- is.factor(x[[col]]) || is.character(x[[col]])
    if (!is_cat) {
      if (!force_categorical) {
        stop(sprintf(
          paste0("Column '%s' is not a factor or character (found: %s). ",
                 "Coerce it to a factor first, or set `force_categorical = TRUE`."),
          col, class(x[[col]])[1L]
        ))
      } else {
        msg           <- sprintf(
          "Column '%s' (%s) coerced to factor via `force_categorical = TRUE`.",
          col, class(x[[col]])[1L]
        )
        warnings_list <- c(warnings_list, msg)
        if (verbose) message("Warning: ", msg)
        x[[col]]      <- as.factor(x[[col]])
      }
    }
  }

  # -- If var1 has multiple variables, dispatch a loop and return a list ------
  if (length(var1) > 1L) {
    if (verbose)
      message(sprintf(
        "\n=== run_assoc: running %d pairwise associations with '%s' ===",
        length(var1), var2
      ))
    results <- lapply(var1, function(v) {
      if (verbose) message(sprintf("\n--- Testing: %s vs. %s ---", v, var2))
      tryCatch(
        run_assoc(
          x                       = x,
          var1                    = v,
          var2                    = var2,
          weight                  = weight,
          paired                  = paired,
          force_categorical       = force_categorical,
          test_type               = test_type,
          expected_freq_threshold = expected_freq_threshold,
          continuity_correction   = continuity_correction,
          fisher_simulate         = fisher_simulate,
          test_alpha              = test_alpha,
          calculate_association   = calculate_association,
          perform_posthoc         = perform_posthoc,
          p_adjust_method         = p_adjust_method,
          verbose                 = verbose
        ),
        error = function(e) {
          msg <- sprintf("Error in '%s' vs. '%s': %s", v, var2, conditionMessage(e))
          if (verbose) message("  ERROR: ", msg)
          structure(list(error = msg, var1 = v, var2 = var2), class = "run_assoc_error")
        }
      )
    })
    names(results) <- paste0(var1, "_vs_", var2)
    class(results) <- "run_assoc_multi"
    return(results)
  }

  # ---------------------------------------------------------------------------
  # 2. Build Contingency Table
  # ---------------------------------------------------------------------------
  assumptions <- data.frame(
    check    = character(),
    result   = character(),
    decision = character(),
    stringsAsFactors = FALSE
  )

  # Drop rows with NA in any analysis column
  cols_for_complete <- if (is.null(weight)) c(var1, var2) else c(var1, var2, weight)
  data_complete     <- x[stats::complete.cases(x[, cols_for_complete, drop = FALSE]), ]

  if (nrow(data_complete) == 0L)
    stop("No complete cases found after removing rows with missing values.")
  if (nrow(data_complete) < nrow(x) && verbose)
    message(sprintf("Note: %d row(s) with missing values removed before analysis.",
                    nrow(x) - nrow(data_complete)))

  # Paired: both variables share their levels, so the table stays square
  v1 <- data_complete[[var1]]
  v2 <- data_complete[[var2]]
  if (paired) {
    lv <- union(levels(as.factor(v1)), levels(as.factor(v2)))
    v1 <- factor(v1, lv)
    v2 <- factor(v2, lv)
  }
  if (is.null(weight)) {
    tbl <- table(v1, v2)
  } else {
    if (!is.numeric(data_complete[[weight]]))
      stop("'weight' column must be numeric.")
    tbl <- stats::xtabs(data_complete[[weight]] ~ v1 + v2)
  }

  tbl              <- as.table(as.matrix(tbl))
  # Unused levels give empty rows or columns (and NaN tests)
  if (!paired) tbl <- tbl[rowSums(tbl) > 0, colSums(tbl) > 0, drop = FALSE]
  names(dimnames(tbl)) <- c(var1, var2)

  n_rows <- nrow(tbl)
  n_cols <- ncol(tbl)

  if (n_rows < 2 || n_cols < 2)
    stop("Contingency table must have at least 2 rows and 2 columns.")

  # ---------------------------------------------------------------------------
  # 3. Select and Perform Test
  # ---------------------------------------------------------------------------
  test_used      <- NULL
  test_result    <- NULL
  expected_table <- NULL
  residuals_out  <- NULL
  stdres_out     <- NULL

  # Internal helper: run Chi-square
  .run_chisq <- function(warn_small = FALSE) {
    res        <- suppressWarnings(
      stats::chisq.test(tbl, correct = continuity_correction)
    )
    small      <- any(res$expected < expected_freq_threshold)
    n_small    <- sum(res$expected < expected_freq_threshold)
    n_total    <- length(res$expected)

    if (warn_small && small) {
      msg           <- sprintf(
        "Chi-square used, but %d cell(s) have expected counts < %.1f. Consider Fisher's test.",
        n_small, expected_freq_threshold
      )
      warnings_list <<- c(warnings_list, msg)
      if (verbose) message(paste("Warning:", msg))
    }

    assumptions <<- rbind(assumptions, data.frame(
      check    = sprintf("Expected freq. > %.1f", expected_freq_threshold),
      result   = sprintf("%d/%d cells OK", n_total - n_small, n_total),
      decision = if (small) "VIOLATED" else "OK",
      stringsAsFactors = FALSE
    ))

    expected_table <<- res$expected
    residuals_out  <<- res$residuals
    stdres_out     <<- res$stdres
    res
  }

  # Internal helper: run Fisher's Exact Test
  .run_fisher <- function() {
    res <- tryCatch(
      stats::fisher.test(tbl, simulate.p.value = fisher_simulate),
      error = function(e) {
        if (!fisher_simulate) {
          msg           <- "Exact Fisher's test failed (possibly out of memory). Switching to simulation."
          warnings_list <<- c(warnings_list, msg)
          if (verbose) message(msg)
          stats::fisher.test(tbl, simulate.p.value = TRUE)
        } else {
          stop(e)
        }
      }
    )
    if (fisher_simulate && verbose)
      message("Note: Using simulated p-value for Fisher's test (Monte Carlo).")
    assumptions <<- rbind(assumptions, data.frame(
      check    = "Test Selection",
      result   = "Fisher's Exact Test used",
      decision = "OK",
      stringsAsFactors = FALSE
    ))
    res
  }

  if (paired) {
    if (n_rows != 2 || n_cols != 2)
      stop(sprintf("McNemar's test requires a 2x2 table, but got %dx%d.", n_rows, n_cols))
    test_used   <- "McNemar's test"
    test_result <- stats::mcnemar.test(tbl, correct = continuity_correction)
    assumptions <- rbind(assumptions, data.frame(
      check    = "Data Structure",
      result   = "2x2 paired table",
      decision = "OK",
      stringsAsFactors = FALSE
    ))

  } else {

    if (test_type == "auto") {
      chisq_check <- suppressWarnings(stats::chisq.test(tbl, correct = FALSE))
      if (any(chisq_check$expected < expected_freq_threshold)) {
        if (verbose)
          message(sprintf(
            "Note: Expected counts < %.1f detected. Using Fisher's Exact Test.",
            expected_freq_threshold
          ))
        test_used   <- "Fisher's Exact Test"
        test_result <- .run_fisher()
      } else {
        test_used   <- "Pearson's Chi-square test"
        test_result <- .run_chisq()
      }
    } else if (test_type == "chisq") {
      test_used   <- "Pearson's Chi-square test (forced)"
      test_result <- .run_chisq(warn_small = TRUE)
    } else {
      test_used   <- "Fisher's Exact Test (forced)"
      test_result <- .run_fisher()
    }
  }

  # ---------------------------------------------------------------------------
  # 4. Measures of Association
  # ---------------------------------------------------------------------------
  association_result <- NULL

  if (calculate_association) {
    if (!requireNamespace("effectsize", quietly = TRUE)) {
      msg           <- "Package 'effectsize' not available. Skipping association measures."
      warnings_list <- c(warnings_list, msg)
      if (verbose) message(msg)
    } else {
      association_result <- tryCatch({
        # One row per measure; `type` picks the benchmarks (see .es_bench),
        # applied to `bench` (the estimate unless given)
        es_row <- function(metric, est, lo, hi, type, note = "", bench = est) {
          mag <- .es_label(bench, type)
          data.frame(
            metric = metric, estimate = est, ci_low = lo, ci_high = hi, magnitude = mag,
            interpretation = sprintf("%s = %.3f (95%% CI: %.3f, %.3f), magnitude %s (%s%s)",
                                     metric, est, lo, hi, mag, note, .es_source(mag, type)),
            stringsAsFactors = FALSE
          )
        }
        if (paired) {
          # Conditional odds ratio b / c of the discordant pairs, with the
          # exact CI from the binomial proportion b / (b + c); 0.5 is added to
          # b and c for the estimate when either is zero
          b      <- tbl[1L, 2L]
          cc     <- tbl[2L, 1L]
          if (b + cc == 0) stop("no discordant pairs, so the paired odds ratio is undefined")
          ci     <- stats::binom.test(b, b + cc)$conf.int
          or_est <- if (b > 0 && cc > 0) b / cc else (b + 0.5) / (cc + 0.5)
          dirn   <- if (or_est > 1) "positive change" else
                    if (or_est < 1) "negative change" else "no change"
          es_row("Odds ratio (paired)", or_est, ci[1L] / (1 - ci[1L]), ci[2L] / (1 - ci[2L]),
                 "or", paste0(dirn, "; exact CI; "))
        } else if (n_rows == 2L && n_cols == 2L) {
          # Classic (unadjusted) phi and V, the indices Cohen's w benchmarks
          # describe, with two-sided intervals. effectsize tables hold the
          # estimate in their first column.
          phi_val <- effectsize::phi(tbl, adjust = FALSE, ci = 0.95, alternative = "two.sided")
          h_val   <- effectsize::cohens_h(tbl, ci = 0.95)
          # A zero cell makes the odds ratio infinite: add 0.5 to every cell
          # (Haldane-Anscombe correction)
          zero    <- any(tbl == 0)
          or_val  <- effectsize::oddsratio(if (zero) tbl + 0.5 else tbl, ci = 0.95)
          rbind(
            es_row("Phi", phi_val[[1L]], phi_val$CI_low, phi_val$CI_high, "w",
                   "as Cohen's w; "),
            # proportions of the first row level, compared between the columns
            es_row("Cohen's h", h_val[[1L]], h_val$CI_low, h_val$CI_high, "h",
                   sprintf("proportion of %s = %s in %s = %s vs %s; ", var1, rownames(tbl)[1L],
                           var2, colnames(tbl)[1L], colnames(tbl)[2L])),
            es_row("Odds ratio", or_val[[1L]], or_val$CI_low, or_val$CI_high, "or",
                   if (zero) "0.5 added to each cell (Haldane-Anscombe); " else "")
          )
        } else {
          # Cohen's w = V * sqrt(min(rows, columns) - 1)
          v_val <- effectsize::cramers_v(tbl, adjust = FALSE, ci = 0.95,
                                         alternative = "two.sided")
          w_est <- v_val[[1L]] * sqrt(min(n_rows, n_cols) - 1)
          es_row("Cramer's V", v_val[[1L]], v_val$CI_low, v_val$CI_high, "w",
                 sprintf("Cohen's w = %.3f; ", w_est), bench = w_est)
        }
      }, error = function(e) {
        msg           <- paste("Could not calculate association:", e$message)
        warnings_list <<- c(warnings_list, msg)
        NULL
      })
    }
  }

  # ---------------------------------------------------------------------------
  # 5. Post-Hoc Tests
  # ---------------------------------------------------------------------------
  posthoc_result     <- NULL
  posthoc_applicable <- (!paired) && ((n_rows > 2L && n_cols == 2L) ||
                                      (n_cols > 2L && n_rows == 2L))

  if (perform_posthoc && posthoc_applicable && isTRUE(test_result$p.value < test_alpha)) {

    if (!requireNamespace("rstatix", quietly = TRUE)) {
      msg           <- "Package 'rstatix' not available. Skipping post-hoc tests."
      warnings_list <- c(warnings_list, msg)
      if (verbose) message(msg)
    } else {
      posthoc_result <- tryCatch({
        if (verbose)
          message(sprintf(
            "Performing post-hoc pairwise Fisher's tests (p-adjust: %s)...",
            p_adjust_method
          ))
        # pairwise_fisher_test expects the raw table object directly
        rstatix::pairwise_fisher_test(tbl, p.adjust.method = p_adjust_method)
      }, error = function(e) {
        msg           <- paste("Could not perform post-hoc test:", e$message)
        warnings_list <<- c(warnings_list, msg)
        NULL
      })
    }

  } else if (perform_posthoc && !posthoc_applicable && verbose) {
    message("Post-hoc tests skipped: applicable only for tables where one dimension is binary (2 x C or R x 2).")
  }

  # ---------------------------------------------------------------------------
  # 6. Verbose Output
  # ---------------------------------------------------------------------------
  if (verbose) {
    message("\n--- Test Results ---")
    message(sprintf("Test Selected: %s", test_used))
    if ("statistic" %in% names(test_result)) {
      sn  <- names(test_result$statistic)
      sv  <- as.numeric(test_result$statistic)
      message(sprintf("%s: %.4f", if (is.null(sn) || sn == "") "Statistic" else sn, sv))
    }
    if (test_result$p.value < 0.001)
      message("P-value: < 0.001")
    else
      message(sprintf("P-value: %.4f", test_result$p.value))

    if (test_result$p.value < test_alpha) {
      message(sprintf("Interpretation: Significant association detected (p < %.2f) ***", test_alpha))
      if (!is.null(association_result))
        message(paste(association_result$interpretation, collapse = "\n"))
    } else {
      message(sprintf("Interpretation: No significant association detected (p >= %.2f)", test_alpha))
    }
  }

  # ---------------------------------------------------------------------------
  # 7. Return Object
  # ---------------------------------------------------------------------------
  result <- list(
    test_used         = test_used,
    test_result       = test_result,
    contingency_table = as.data.frame.matrix(tbl),
    expected_table    = if (!is.null(expected_table)) as.data.frame.matrix(expected_table) else NULL,
    residuals         = if (!is.null(residuals_out))  as.data.frame.matrix(residuals_out)  else NULL,
    stdres            = if (!is.null(stdres_out))      as.data.frame.matrix(stdres_out)     else NULL,
    association       = if (!is.null(association_result)) {
      .report_names(as.data.frame(
        lapply(association_result, function(v) if (length(v) == 0L || is.null(v)) NA else v),
        stringsAsFactors = FALSE
      ))
    } else NULL,
    posthoc_result    = if (!is.null(posthoc_result)) .report_names(posthoc_result),
    assumptions       = .report_names(assumptions),
    var1              = var1,
    var2              = var2,
    paired            = paired,
    test_alpha        = test_alpha,
    warnings          = unique(warnings_list),
    parameters        = list(
      test_type               = test_type,
      expected_freq_threshold = expected_freq_threshold,
      continuity_correction   = continuity_correction,
      fisher_simulate         = fisher_simulate,
      test_alpha              = test_alpha,
      calculate_association   = calculate_association,
      perform_posthoc         = perform_posthoc,
      p_adjust_method         = p_adjust_method,
      paired                  = paired,
      weight                  = weight
    )
  )

  class(result) <- "run_assoc"
  result
}


# =============================================================================
# S3 Methods
# =============================================================================

#' Print method for run_assoc objects
#' @param x An object from \code{\link{run_assoc}}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{x}, invisibly; called for its side effect of printing.
#' @export
print.run_assoc <- function(x, ...) {
  cat("\n=== Automatic Categorical Comparison ===\n\n")
  cat(sprintf("Test Used: %s\n", x$test_used))
  cat(sprintf("Variables: %s vs. %s\n", x$var1, x$var2))
  cat(sprintf("Paired: %s\n\n", x$paired))

  cat("Test Results:\n")
  if ("statistic" %in% names(x$test_result)) {
    sn <- names(x$test_result$statistic)
    sv <- as.numeric(x$test_result$statistic)
    cat(sprintf("  %s: %.4f\n",
                if (is.null(sn) || sn == "") "Statistic" else sn, sv))
  }
  if (x$test_result$p.value < 0.001) {
    cat("  P-value: < 0.001 ***\n")
  } else {
    pv <- x$test_result$p.value
    cat(sprintf("  P-value: %.4f%s\n", pv,
                if (pv < 0.01) " **" else if (pv < 0.05) " *" else ""))
  }
  cat(sprintf("  Interpretation: %s\n",
              if (x$test_result$p.value < x$test_alpha)
                "Significant association detected."
              else
                "No significant association detected."))

  if (!is.null(x$association))
    cat(sprintf("  %s\n", x$association$Interpretation))

  cat("\nObserved Frequencies:\n")
  print(x$contingency_table)

  if (!is.null(x$posthoc_result)) {
    cat(sprintf("\nPost-Hoc Tests (p-adjust: %s):\n", x$parameters$p_adjust_method))
    p_adj    <- x$posthoc_result[["Adjusted p-value"]]
    sig_only <- x$posthoc_result[!is.na(p_adj) & p_adj < x$test_alpha, ]
    if (nrow(sig_only) > 0) {
      cat("Significant comparisons:\n")
      cols <- intersect(c("Group 1", "Group 2", "p-value", "Adjusted p-value"), names(sig_only))
      print(sig_only[, cols], row.names = FALSE)
    } else {
      cat("No significant pairwise differences found.\n")
    }
  }

  if (length(x$warnings) > 0) {
    cat("\nWarnings:\n")
    for (w in x$warnings) cat(sprintf("  - %s\n", w))
  }
  invisible(x)
}

#' Summary method for run_assoc objects
#' @param object An object from \code{\link{run_assoc}}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{object}, invisibly; called for its side effect of printing.
#' @export
summary.run_assoc <- function(object, ...) {
  cat("\n=== Detailed Categorical Comparison Summary ===\n\n")
  cat(sprintf("Row Variable:    %s\n", object$var1))
  cat(sprintf("Col Variable:    %s\n", object$var2))
  cat(sprintf("Paired:          %s\n", object$paired))
  cat(sprintf("Test Strategy:   %s (alpha = %.2f)\n",
              if (object$paired) "mcnemar" else object$parameters$test_type,
              object$test_alpha))
  cat(sprintf("Test Selected:   %s\n\n", object$test_used))

  cat("--- Observed Frequencies ---\n")
  print(object$contingency_table)

  if (!is.null(object$expected_table)) {
    cat("\n--- Expected Frequencies ---\n")
    print(round(object$expected_table, 2))
  }

  if (!is.null(object$residuals)) {
    cat("\n--- Pearson Residuals ---\n")
    print(round(object$residuals, 2))
  }

  if (!is.null(object$stdres)) {
    cat("\n--- Standardized Residuals ---\n")
    print(round(object$stdres, 2))
    cat("  (Values beyond |1.96| or |2.58| indicate cells driving the association)\n")
  }

  cat("\n--- Assumption Checks ---\n")
  if (nrow(object$assumptions) > 0)
    print(object$assumptions, row.names = FALSE)
  else
    cat("  No specific assumptions checked for this test.\n")

  cat("\n--- Statistical Test Results ---\n")
  cat(sprintf("  Method: %s\n", object$test_result$method))
  if ("statistic" %in% names(object$test_result)) {
    sn <- names(object$test_result$statistic)
    sv <- as.numeric(object$test_result$statistic)
    cat(sprintf("  %s: %.4f\n",
                if (is.null(sn) || sn == "") "Statistic" else sn, sv))
  }
  if ("parameter" %in% names(object$test_result)) {
    pn  <- names(object$test_result$parameter)
    pv2 <- as.numeric(object$test_result$parameter)
    if (!is.na(pv2))
      cat(sprintf("  %s: %d\n",
                  if (is.null(pn) || pn == "") "Parameter" else pn,
                  as.integer(pv2)))
  }
  if (object$test_result$p.value < 0.001)
    cat("  p-value: < 0.001\n")
  else
    cat(sprintf("  p-value: %.4f\n", object$test_result$p.value))

  if ("conf.int" %in% names(object$test_result))
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n",
                object$test_result$conf.int[1L], object$test_result$conf.int[2L]))

  if (!is.null(object$association)) {
    cat("\n--- Measures of Association ---\n")
    a <- object$association
    num <- vapply(a, is.numeric, logical(1))
    a[num] <- lapply(a[num], round, digits = 3)
    print(a[names(a) != "Interpretation"], row.names = FALSE)
  }

  if (!is.null(object$posthoc_result)) {
    cat(sprintf("\n--- Post-Hoc Pairwise Comparisons ---\n"))
    cat(sprintf("P-value adjustment: %s\n\n", object$parameters$p_adjust_method))
    print(object$posthoc_result, row.names = FALSE)
  }

  cat("\n--- Interpretation ---\n")
  if (object$test_result$p.value < object$test_alpha) {
    cat(sprintf("Result: SIGNIFICANT association detected (p < %.2f).\n", object$test_alpha))
    if (!is.null(object$association))
      cat(sprintf("Strength: %s.\n", object$association$Interpretation))
  } else {
    cat(sprintf("Result: NO significant association detected (p >= %.2f).\n", object$test_alpha))
  }

  if (length(object$warnings) > 0) {
    cat("\n--- Warnings ---\n")
    for (w in object$warnings) cat(sprintf("  - %s\n", w))
  }

  invisible(object)
}

#' Print method for run_assoc_multi objects
#' @param x An object of class \code{run_assoc_multi} from \code{\link{run_assoc}}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{x}, invisibly; called for its side effect of printing.
#' @export
print.run_assoc_multi <- function(x, ...) {
  cat(sprintf("\n=== run_assoc: %d pairwise association result(s) ===\n", length(x)))
  for (nm in names(x)) {
    cat(sprintf("\n--- %s ---\n", nm))
    if (inherits(x[[nm]], "run_assoc_error")) {
      cat(sprintf("  ERROR: %s\n", x[[nm]]$error))
    } else {
      print(x[[nm]])
    }
  }
  invisible(x)
}

#' Summary method for run_assoc_multi objects
#' @param object An object of class \code{run_assoc_multi} from \code{\link{run_assoc}}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{object}, invisibly; called for its side effect of printing.
#' @export
summary.run_assoc_multi <- function(object, ...) {
  cat(sprintf("\n=== run_assoc: Summary of %d pairwise association(s) ===\n", length(object)))
  for (nm in names(object)) {
    cat(sprintf("\n--- %s ---\n", nm))
    if (inherits(object[[nm]], "run_assoc_error")) {
      cat(sprintf("  ERROR: %s\n", object[[nm]]$error))
    } else {
      summary(object[[nm]])
    }
  }
  invisible(object)
}

#' Print method for run_assoc_error objects
#' @param x An object of class \code{run_assoc_error}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{x}, invisibly; called for its side effect of printing.
#' @export
print.run_assoc_error <- function(x, ...) {
  cat(sprintf("\n[run_assoc ERROR] %s vs. %s\n  %s\n", x$var1, x$var2, x$error))
  invisible(x)
}
