#' @title Compare Correlations Between Two Independent Groups
#'
#' @description
#' Tests whether the correlation between two variables differs between two
#' independent groups, such as men and women or cases and controls, with
#' Fisher's z test, and reports the effect size Cohen's q, the difference
#' between the Fisher z-transformed correlations (Cohen, 1988). Several
#' variable pairs can be compared at once, with p-values adjusted across
#' pairs. Plot the result with \code{\link{plot_correldiff}}.
#'
#' @param x A data frame, tibble, or matrix whose columns are the variables
#'   to correlate (and, without \code{metadata}, the \code{group} column).
#' @param y A character vector naming one or more columns of \code{x}. With
#'   \code{z}, each is paired with \code{z}; without \code{z}, every pair of
#'   numeric columns that includes at least one of them is compared. When
#'   both \code{y} and \code{z} are \code{NULL}, every pair of numeric columns
#'   of \code{x} is compared. Default \code{NULL}.
#' @param z A single column name of \code{x} paired with each \code{y}.
#'   Default \code{NULL}.
#' @param group A single column name (in \code{metadata} when supplied,
#'   otherwise in \code{x}) with exactly two groups, after \code{remove}.
#' @param metadata Optional data frame with one row per row of \code{x},
#'   holding \code{group} and any column named in \code{remove}. Default
#'   \code{NULL}.
#' @param remove A list of formulas of the form
#'   \code{list("colname" ~ c("level1", "level2"))} dropping the rows with
#'   those values before analysis, as in \code{\link{run_correl}}; use it to
#'   keep two groups of a column with more. Default \code{NULL}.
#' @param method \code{"pearson"} (default) or \code{"spearman"}.
#' @param p_adjust_method Method passed to \code{\link[stats]{p.adjust}} to
#'   adjust the p-values across pairs: \code{"holm"}, \code{"hochberg"},
#'   \code{"hommel"}, \code{"bonferroni"}, \code{"BH"} (default),
#'   \code{"BY"}, \code{"fdr"}, or \code{"none"}. Used only with more than one
#'   pair.
#' @param sig_threshold Significance level used by \code{Significance} and
#'   \code{Interpretation}. Default \code{0.05}.
#' @param verbose Logical. If \code{TRUE}, reports each pair. Default
#'   \code{FALSE}.
#'
#' @details
#' In each group the correlation \eqn{r_g} is computed from the rows complete
#' for both variables and transformed to \eqn{z_g = \operatorname{atanh}(r_g)}.
#' Cohen's q is \eqn{q = z_1 - z_2}, positive when the correlation is higher in
#' the first group (the first factor level, or the first in alphabetical
#' order). The test statistic is \eqn{Z = q / SE_q} with
#' \eqn{SE_q = \sqrt{1/(n_1 - 3) + 1/(n_2 - 3)}} for Pearson's r (Fisher,
#' 1921; Cohen, 1988), and \eqn{\sqrt{1.06/(n_1 - 3) + 1.06/(n_2 - 3)}} for
#' Spearman's rho (Fieller, Hartley and Pearson, 1957). The 95% confidence
#' intervals of q and of each correlation are Wald intervals on the z scale.
#' Each group needs at least four complete rows, and a perfect correlation
#' (\eqn{|r| = 1}) gives \code{NA}. The normal approximation is rough for
#' small groups, so treat p-values from fewer than about 10 rows per group
#' with caution.
#'
#' \code{Magnitude} labels \eqn{|q|} with the benchmarks of Cohen (1988), as in
#' the \pkg{sampsizer} package: 0.1 small, 0.3 medium, 0.5 large. A value
#' within 1% of a benchmark takes its name, a value between two is labelled
#' with both (e.g. \code{"small-to-medium"}), and a value below 0.1 is
#' \code{"below small"}.
#'
#' @return A list of class \code{"run_correldiff"}:
#' \describe{
#'   \item{\code{comparisons}}{One row per pair: \code{Variable 1},
#'     \code{Variable 2}, the correlation and n in each group (e.g.
#'     \code{r (Female)}, \code{n (Female)}), \verb{Cohen's q},
#'     \code{95\% CI lower}, \code{95\% CI upper} (of q), \code{z},
#'     \code{p-value}, \code{Adjusted p-value} (several pairs only),
#'     \code{Significance}, \code{Magnitude} and \code{Interpretation}.}
#'   \item{\code{correlations}}{One row per pair and group: \code{Variable 1},
#'     \code{Variable 2}, \code{Group}, \code{Correlation}, \code{n},
#'     \code{95\% CI lower} and \code{95\% CI upper}.}
#'   \item{\code{data}}{The analysed variables with a \code{.group} column,
#'     used by \code{\link{plot_correldiff}}.}
#'   \item{\code{parameters}}{The inputs and the two groups.}
#' }
#'
#' @note
#' Data needed:
#'
#' | **Input** | **Form needed** |
#' |---|---|
#' | Rows | One per subject; each subject in one group (independent groups) |
#' | `group` | Exactly two groups; drop others with `remove` |
#' | Variables | Numeric columns |
#' | Group size | At least 4 complete rows per group; 10 or more for usable p-values |
#' | `method = "spearman"` | For ranks, ordinal scores or skewed data |
#'
#' The test does not apply to two correlations from the same subjects
#' (dependent correlations).
#'
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Fieller EC, Hartley HO, Pearson ES (1957). Tests for rank correlation
#'   coefficients. I. \emph{Biometrika}, 44(3/4), 470-481.
#'   \doi{10.1093/biomet/44.3-4.470}
#'
#' Fisher RA (1921). On the "probable error" of a coefficient of correlation
#'   deduced from a small sample. \emph{Metron}, 1, 3-32.
#'
#' @seealso \code{\link{plot_correldiff}}, \code{\link{run_correl}}
#'
#' @examples
#' d <- mtcars
#' d$am <- factor(d$am, labels = c("automatic", "manual"))
#' res <- run_correldiff(d, y = "wt", z = "mpg", group = "am")
#' res
#' res$comparisons
#'
#' run_correldiff(iris[1:4], metadata = iris["Species"], group = "Species",
#'                remove = list("Species" ~ "setosa"), method = "spearman")
#' @author John Lennon L. Calorio
#'
#' @export
run_correldiff <- function(x, y = NULL, z = NULL, group, metadata = NULL, remove = NULL,
                           method = c("pearson", "spearman"), p_adjust_method = "BH",
                           sig_threshold = 0.05, verbose = FALSE) {

  # ---- input validation ------------------------------------------------------
  if (is.matrix(x)) x <- as.data.frame(x)
  if (!is.data.frame(x)) stop("'x' must be a data frame, tibble, or matrix.", call. = FALSE)
  x <- as.data.frame(x)
  method <- match.arg(method)
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)
  if (!is.numeric(sig_threshold) || length(sig_threshold) != 1L || is.na(sig_threshold) ||
      sig_threshold <= 0 || sig_threshold >= 1)
    stop("'sig_threshold' must be a single number between 0 and 1.", call. = FALSE)
  if (!isTRUE(verbose) && !isFALSE(verbose)) stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(metadata)) {
    if (!is.data.frame(metadata)) stop("'metadata' must be a data frame.", call. = FALSE)
    if (nrow(metadata) != nrow(x))
      stop(sprintf("'metadata' must have the same number of rows as 'x' (%d), but has %d.",
                   nrow(x), nrow(metadata)), call. = FALSE)
  }
  meta <- if (is.null(metadata)) x else as.data.frame(metadata)
  if (!is.character(group) || length(group) != 1L || !group %in% names(meta))
    stop(sprintf("'group' must name one column of '%s'.", if (is.null(metadata)) "x" else "metadata"),
         call. = FALSE)
  if (!is.null(y) && (!is.character(y) || !all(y %in% names(x))))
    stop("'y' must name columns of 'x'. Not found: ", paste(setdiff(y, names(x)), collapse = ", "),
         call. = FALSE)
  if (!is.null(z)) {
    if (!is.character(z) || length(z) != 1L || !z %in% names(x))
      stop("'z' must name one column of 'x'.", call. = FALSE)
    if (is.null(y)) stop("'z' cannot be specified without 'y'.", call. = FALSE)
    if (z %in% y) stop("'z' must not also be in 'y'.", call. = FALSE)
  }

  # ---- remove rows, then the two groups ----------------------------------------
  if (!is.null(remove)) {
    if (!is.list(remove))
      stop("'remove' must be a list of formulas, e.g. list(\"col\" ~ c(\"level1\", \"level2\")).",
           call. = FALSE)
    for (f in remove) {
      if (!inherits(f, "formula") || length(f) != 3L)
        stop("Each element of 'remove' must be a formula \"col\" ~ c(\"level1\", ...).", call. = FALSE)
      col <- as.character(f[[2L]])
      src <- if (col %in% names(meta)) meta else if (col %in% names(x)) x else
        stop(sprintf("Column '%s' in 'remove' not found.", col), call. = FALSE)
      keep <- !as.character(src[[col]]) %in% as.character(eval(f[[3L]]))
      x <- x[keep, , drop = FALSE]
      meta <- meta[keep, , drop = FALSE]
    }
  }
  g  <- meta[[group]]
  lv <- if (is.factor(g)) levels(droplevels(g[!is.na(g)])) else sort(unique(as.character(g[!is.na(g)])))
  if (length(lv) != 2L)
    stop(sprintf("'group' must have exactly two groups; '%s' has %d (%s). Drop the others with 'remove'.",
                 group, length(lv), paste(utils::head(lv, 5L), collapse = ", ")), call. = FALSE)
  g <- as.character(g)

  # ---- variable pairs ----------------------------------------------------------
  num <- setdiff(names(x)[vapply(x, is.numeric, logical(1))], group)
  if (!is.null(y)) {
    bad <- setdiff(c(y, z), num)
    if (length(bad)) stop("Only numeric columns can be correlated. Not numeric: ",
                          paste(bad, collapse = ", "), ".", call. = FALSE)
  }
  pairs <- if (!is.null(z)) {
    lapply(y, function(v) c(v, z))
  } else {
    all_pairs <- if (length(num) >= 2L) utils::combn(num, 2L, simplify = FALSE) else list()
    if (is.null(y)) all_pairs else Filter(function(p) any(p %in% y), all_pairs)
  }
  if (!length(pairs)) stop("No pairs of numeric variables to compare.", call. = FALSE)

  # ---- compare each pair -------------------------------------------------------
  c_se <- if (method == "pearson") 1 else 1.06       # Fieller et al. (1957) for rho
  zc   <- stats::qnorm(0.975)
  one_group <- function(a, b, lvl) {
    i  <- !is.na(g) & g == lvl & stats::complete.cases(x[[a]], x[[b]])
    n  <- sum(i)
    r  <- if (n >= 3L) suppressWarnings(stats::cor(x[[a]][i], x[[b]][i], method = method)) else NA_real_
    zr <- if (!is.na(r) && abs(r) < 1 - 1e-12 && n > 3L) atanh(r) else NA_real_
    se <- if (n > 3L) sqrt(c_se / (n - 3)) else NA_real_
    list(r = r, n = n, z = zr, se = se, lo = tanh(zr - zc * se), hi = tanh(zr + zc * se))
  }
  rows <- lapply(pairs, function(p) {
    s <- lapply(lv, function(l) one_group(p[1L], p[2L], l))
    q <- s[[1L]]$z - s[[2L]]$z
    se_q <- sqrt(s[[1L]]$se^2 + s[[2L]]$se^2)
    if (verbose)
      message(sprintf("%s vs %s: r = %.3f (%s) vs %.3f (%s), q = %.3f", p[1L], p[2L],
                      s[[1L]]$r, lv[1L], s[[2L]]$r, lv[2L], q))
    list(pair = p, s = s, q = q, lo = q - zc * se_q, hi = q + zc * se_q, zstat = q / se_q,
         p = 2 * stats::pnorm(-abs(q / se_q)))
  })
  if (any(vapply(rows, function(r) is.na(r$q), logical(1))))
    warning("Some pairs have too few complete rows (4 per group) or a perfect correlation; ",
            "their q is NA.", call. = FALSE)

  sym <- if (method == "pearson") "r" else "rho"
  pull <- function(f) vapply(rows, f, numeric(1))
  out <- data.frame(`Variable 1` = vapply(rows, function(r) r$pair[1L], ""),
                    `Variable 2` = vapply(rows, function(r) r$pair[2L], ""),
                    check.names = FALSE, stringsAsFactors = FALSE)
  for (k in 1:2) {
    out[[sprintf("%s (%s)", sym, lv[k])]] <- pull(function(r) r$s[[k]]$r)
    out[[sprintf("n (%s)", lv[k])]]       <- pull(function(r) r$s[[k]]$n)
  }
  out[["Cohen's q"]]    <- pull(function(r) r$q)
  out[["95% CI lower"]] <- pull(function(r) r$lo)
  out[["95% CI upper"]] <- pull(function(r) r$hi)
  out$z                 <- pull(function(r) r$zstat)
  out[["p-value"]]      <- pull(function(r) r$p)
  p_use <- out[["p-value"]]
  if (nrow(out) > 1L) {
    p_use <- stats::p.adjust(p_use, method = p_adjust_method)
    out[["Adjusted p-value"]] <- p_use
  }
  out$Significance <- ifelse(is.na(p_use), "", ifelse(p_use < .001, "***",
                             ifelse(p_use < .01, "**", ifelse(p_use < .05, "*", ""))))
  out$Magnitude <- .es_label(out[["Cohen's q"]], "q")
  r1 <- out[[sprintf("%s (%s)", sym, lv[1L])]]
  r2 <- out[[sprintf("%s (%s)", sym, lv[2L])]]
  out$Interpretation <- ifelse(
    is.na(p_use), "Not tested",
    sprintf("%s: %s = %.2f in %s vs %.2f in %s",
            ifelse(p_use < sig_threshold, "Significantly different correlations",
                   "No significant difference"), sym, r1, lv[1L], r2, lv[2L]))

  long <- do.call(rbind, lapply(rows, function(r) data.frame(
    `Variable 1` = r$pair[1L], `Variable 2` = r$pair[2L], Group = lv,
    Correlation = vapply(r$s, `[[`, numeric(1), "r"), n = vapply(r$s, `[[`, numeric(1), "n"),
    `95% CI lower` = vapply(r$s, `[[`, numeric(1), "lo"),
    `95% CI upper` = vapply(r$s, `[[`, numeric(1), "hi"),
    check.names = FALSE, stringsAsFactors = FALSE)))

  vars <- unique(unlist(pairs))
  dat <- x[vars]
  dat$.group <- factor(g, levels = lv)
  dat <- dat[!is.na(dat$.group), , drop = FALSE]
  rownames(dat) <- NULL

  structure(list(
    comparisons  = out,
    correlations = long,
    data         = dat,
    parameters   = list(group = group, groups = lv, method = method,
                        p_adjust_method = p_adjust_method, sig_threshold = sig_threshold)
  ), class = "run_correldiff")
}


#' @export
print.run_correldiff <- function(x, digits = 3L, ...) {
  pa <- x$parameters
  d  <- x$comparisons
  cat("=== run_correldiff: Comparing Correlations Between Two Groups ===\n")
  cat(sprintf("  Group       : %s (%s vs %s)\n", pa$group, pa$groups[1L], pa$groups[2L]))
  cat(sprintf("  Correlation : %s; Fisher z test, effect size Cohen's q (Cohen, 1988)\n",
              if (pa$method == "pearson") "Pearson's r" else "Spearman's rho"))
  if (nrow(d) > 1L)
    cat(sprintf("  Pairs       : %d; p-values %s-adjusted\n", nrow(d), pa$p_adjust_method))
  pc  <- grepl("p-value", names(d), fixed = TRUE)
  num <- vapply(d, is.numeric, logical(1)) & !pc
  d[num] <- lapply(d[num], round, digits = digits)
  d[pc]  <- lapply(d[pc], function(p) vapply(p, .fmt_pval, character(1)))
  cat("\n")
  print(d[names(d) != "Interpretation"], row.names = FALSE)
  cat("\n", paste0("  * ", d[["Variable 1"]], " vs ", d[["Variable 2"]], ": ", d$Interpretation, "\n"),
      sep = "")
  invisible(x)
}
