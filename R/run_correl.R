# Internal helpers -------------------------------------------------------------

#' @noRd
.detect_binary <- function(v) {
  uv <- unique(stats::na.omit(v))
  length(uv) == 2L
}

#' @noRd
.detect_ordinal <- function(v) {
  is.ordered(v) && !.detect_binary(v)
}

# Unordered categories (factor, character or logical with more than 2 values)
#' @noRd
.detect_nominal <- function(v) {
  !is.numeric(v) && !is.ordered(v) && !.detect_binary(v)
}

#' @noRd
.is_continuous <- function(v) {
  is.numeric(v) && !.detect_binary(v)
}

#' @noRd
.count_ties <- function(v) {
  tb  <- table(v)
  sum(tb[tb > 1L])
}

#' @noRd
.interpret_correl <- function(r, method, scale, k = 2L) {
  if (is.na(r) || is.null(scale)) return(NA_character_)
  v <- abs(r)
  m <- tolower(method)

  # Effect size benchmarks (as in sampsizer): phi and Cramer's V as Cohen's w
  # (w = V * sqrt(k - 1), k = smaller table dimension); rank correlations
  # first converted to the equivalent Pearson r (Kruskal, 1958)
  if (scale %in% c("cohen1988", "funder2019")) {
    if (m %in% c("phi", "cramerv")) return(.es_label(v * sqrt(k - 1), "w"))
    v <- switch(m, kendall = sin(pi * v / 2), spearman = 2 * sin(pi * v / 6), v)
    return(.es_label(v, if (scale == "cohen1988") "r" else "r_funder"))
  }

  # Categorical interpretations (Phi and Cramer's V)
  if (m %in% c("phi", "cramerv")) {
    if (v > 0.25) return("Very strong")
    if (v > 0.15) return("Strong")
    if (v > 0.10) return("Moderate")
    if (v > 0.05) return("Weak")
    return("No or very weak")
  }

  # Scale-based interpretations (Pearson, Spearman, Kendall)
  if (m %in% c("pearson", "spearman", "kendall")) {
    if (scale == "psychology") {
      if (v >= 1.0) return("Perfect")
      if (v >= 0.7) return("Strong")
      if (v >= 0.4) return("Moderate")
      if (v >= 0.1) return("Weak")
      return("Zero")
    }
    if (scale == "politics") {
      if (v >= 1.0) return("Perfect")
      if (v >= 0.7) return("Very Strong")
      if (v >= 0.4) return("Strong")
      if (v >= 0.3) return("Moderate")
      if (v >= 0.2) return("Weak")
      if (v >= 0.1) return("Negligible")
      return("None")
    }
    if (scale == "medicine") {
      if (v >= 1.0) return("Perfect")
      if (v >= 0.8) return("Very Strong")
      if (v >= 0.6) return("Moderate")
      if (v >= 0.3) return("Fair")
      if (v >= 0.1) return("Poor")
      return("None")
    }
  }
  return(NA_character_)
}

#' @noRd
.auto_method <- function(vx, vy,
                          norm_result_x, norm_result_y,
                          no_kendall      = FALSE) {

  bin_x  <- .detect_binary(vx)
  bin_y  <- .detect_binary(vy)
  ord_x  <- .detect_ordinal(vx)
  ord_y  <- .detect_ordinal(vy)
  nom_x  <- .detect_nominal(vx)
  nom_y  <- .detect_nominal(vy)
  cont_x <- .is_continuous(vx)
  cont_y <- .is_continuous(vy)
  n      <- sum(!is.na(vx) & !is.na(vy))
  ties   <- (.count_ties(stats::na.omit(vx)) + .count_ties(stats::na.omit(vy))) / (2 * n)

  norm_x_viol <- isTRUE(norm_result_x$violated)
  norm_y_viol <- isTRUE(norm_result_y$violated)

  if (bin_x && bin_y)  return("phi")
  # Unordered categories have no direction: Cramer's V with other categories,
  # and no correlation with a numeric variable (compare groups instead)
  if (nom_x || nom_y) return(if (cont_x || cont_y) "none" else "cramerv")
  if (xor(bin_x, bin_y) && (cont_x || cont_y)) return("pointbiserial")
  # Ordered categories (a binary variable counts as two ordered categories):
  # polychoric or polyserial correlation
  if (ord_x || ord_y) {
    if (requireNamespace("polycor", quietly = TRUE)) return("poly")
    return("spearman")
  }
  if (cont_x && cont_y) {
    if (norm_x_viol || norm_y_viol) {
      if (!no_kendall && (n < 30 || ties > 0.2)) return("kendall")
      return("spearman")
    }
    return("pearson")
  }
  return("spearman")
}

#' @noRd
.correl_pair <- function(vx, vy, xname, yname, method,
                          sig_threshold, normality_method, alpha_normality,
                          cor_args, exact = NULL, no_kendall = FALSE) {

  complete_idx <- stats::complete.cases(vx, vy)
  vx_c <- vx[complete_idx]
  vy_c <- vy[complete_idx]
  n    <- length(vx_c)

  # Normality matters only for choosing among the methods for two numeric
  # variables (and shapiro.test() takes numbers only)
  norm <- function(v, nm)
    if (method == "auto" && .is_continuous(v))
      .check_normality(v, nm, normality_method, alpha_normality)
  resolved_method <- if (method == "auto") {
    .auto_method(vx_c, vy_c, norm(vx_c, xname), norm(vy_c, yname), no_kendall = no_kendall)
  } else method

  # Rank and product-moment methods use the level order of ordered factors
  # and of binary categories
  if (resolved_method %in% c("pearson", "spearman", "kendall")) {
    codes <- function(v)
      if (is.ordered(v) || (!is.numeric(v) && .detect_binary(v))) as.integer(factor(v)) else v
    vx_c <- codes(vx_c)
    vy_c <- codes(vy_c)
  }

  result <- tryCatch({
    switch(resolved_method,
      none = {
        warning(sprintf(paste0("'%s' and '%s': no correlation between unordered categories ",
                               "and a numeric variable; compare the groups with run_diff()."),
                        xname, yname), call. = FALSE)
        list(estimate = NA_real_, p.value = NA_real_, conf.int = c(NA_real_, NA_real_))
      },
      pearson = {
        args <- c(list(x = vx_c, y = vy_c, method = "pearson"), cor_args)
        do.call(stats::cor.test, args)
      },
      spearman = {
        # cor.test does not compute CIs for Spearman; use Fisher z on rho
        args_base <- list(x = vx_c, y = vy_c, method = "spearman")
        args_base$exact <- exact %||% if (anyDuplicated(vx_c) || anyDuplicated(vy_c)) FALSE
        args   <- c(args_base, cor_args)
        ct     <- do.call(stats::cor.test, args)
        # For 10 <= n < 1290 R's "exact" Spearman p uses the AS 89 Edgeworth
        # series, which underflows to exactly 0 for strong correlations
        # (e.g. n = 13, rho = 0.88); use the t approximation instead.
        if (isTRUE(ct$p.value <= 0))
          ct$p.value <- do.call(stats::cor.test, utils::modifyList(args, list(exact = FALSE)))$p.value
        n_obs  <- length(vx_c)
        rho    <- unname(ct$estimate)
        # Fisher z CI with the Fieller et al. (1957) SE for Spearman's rho
        # ponytail: Fisher z undefined at rho = ±1 (within floating-point tolerance);
        # exclude near-perfect correlations to avoid inf/NaN
        if (!is.na(rho) && abs(rho) < 0.9999999 && n_obs > 3) {
          z     <- atanh(rho)
          se_z  <- sqrt(1.06 / (n_obs - 3))
          z_crit <- stats::qnorm(1 - (1 - 0.95) / 2)
          ci_lo <- tanh(z - z_crit * se_z)
          ci_hi <- tanh(z + z_crit * se_z)
          ct$conf.int <- c(ci_lo, ci_hi)
        } else {
          ct$conf.int <- c(NA_real_, NA_real_)
        }
        ct
      },
      kendall = {
        # cor.test gives no CI for Kendall; Fisher z with the Fieller et al. (1957) SE
        args_base <- list(x = vx_c, y = vy_c, method = "kendall")
        args_base$exact <- exact %||% if (anyDuplicated(vx_c) || anyDuplicated(vy_c)) FALSE
        args  <- c(args_base, cor_args)
        ct    <- do.call(stats::cor.test, args)
        n_obs <- length(vx_c)
        tau   <- unname(ct$estimate)
        # ponytail: Fisher z undefined at tau = ±1 (within floating-point tolerance);
        # exclude near-perfect correlations to avoid inf/NaN
        if (!is.na(tau) && abs(tau) < 0.9999999 && n_obs > 4) {
          z     <- atanh(tau)
          se_z  <- sqrt(0.437 / (n_obs - 4))
          z_crit <- stats::qnorm(1 - (1 - 0.95) / 2)
          ci_lo <- tanh(z - z_crit * se_z)
          ci_hi <- tanh(z + z_crit * se_z)
          ct$conf.int <- c(ci_lo, ci_hi)
        } else {
          ct$conf.int <- c(NA_real_, NA_real_)
        }
        ct
      },
      pointbiserial = {
        if (.detect_binary(vx_c)) {
          vx_c <- as.integer(factor(vx_c)) - 1L
        } else {
          vy_c <- as.integer(factor(vy_c)) - 1L
        }
        args <- c(list(x = vx_c, y = vy_c, method = "pearson"), cor_args)
        do.call(stats::cor.test, args)
      },
      phi = {
        vx_c <- as.integer(factor(vx_c)) - 1L
        vy_c <- as.integer(factor(vy_c)) - 1L
        args <- c(list(x = vx_c, y = vy_c, method = "pearson"), cor_args)
        do.call(stats::cor.test, args)
      },
      cramerv = {
        tbl <- table(vx_c, vy_c)
        cs  <- suppressWarnings(stats::chisq.test(tbl, correct = FALSE))
        # Classic V with a two-sided interval
        v   <- effectsize::cramers_v(tbl, adjust = FALSE, ci = 0.95, alternative = "two.sided")
        list(estimate  = v[[1L]],
             p.value   = cs$p.value,
             conf.int  = c(v$CI_low, v$CI_high),
             method    = "Cramer's V",
             k         = min(dim(tbl)))
      },
      poly = {
        if (!requireNamespace("polycor", quietly = TRUE))
          stop("Package 'polycor' is required for method = 'poly'. ",
               "Install it with: install.packages('polycor')", call. = FALSE)
        # Polyserial when one variable is numeric with more than 2 values,
        # polychoric otherwise (a binary variable is two ordered categories)
        if (.is_continuous(vx_c) || .is_continuous(vy_c)) {
          cont <- .is_continuous(vx_c)
          res  <- polycor::polyserial(if (cont) vx_c else vy_c, if (cont) vy_c else vx_c,
                                      std.err = TRUE)
        } else {
          res <- polycor::polychor(vx_c, vy_c, std.err = TRUE)
        }
        # Wald test of rho = 0, and a Wald interval on the Fisher z scale
        # (delta method) so that it stays within -1 and 1
        se <- sqrt(res$var[1L, 1L])
        hw <- stats::qnorm(0.975) * se / (1 - res$rho^2)
        list(estimate = res$rho, p.value = 2 * stats::pnorm(-abs(res$rho / se)),
             conf.int = tanh(atanh(res$rho) + c(-hw, hw)))
      },
      stop("Unknown method: '", resolved_method, "'.", call. = FALSE)
    )
  }, error = function(e) {
    warning(sprintf("Correlation failed for '%s' vs '%s': %s",
                    xname, yname, conditionMessage(e)), call. = FALSE)
    list(estimate = NA_real_, p.value = NA_real_,
         conf.int = c(NA_real_, NA_real_), method = resolved_method)
  })

  est   <- if (is.list(result)) result$estimate   else result$estimate
  pval  <- if (is.list(result)) result$p.value     else result$p.value
  ci    <- if (is.list(result)) result$conf.int    else result$conf.int
  mused <- if (is.list(result)) result$method      else result$method

  if (is.null(ci) || all(is.na(ci))) ci <- c(NA_real_, NA_real_)

  list(
    estimate    = unname(est),
    p_value     = unname(pval),
    ci_lower    = ci[1L],
    ci_upper    = ci[2L],
    method_used = resolved_method,
    k           = as.integer(result[["k"]] %||% 2L),
    n           = n,
    sig         = !is.na(pval) && pval < sig_threshold,
    xname       = xname,
    yname       = yname
  )
}

# Main function ----------------------------------------------------------------

#' @title Perform Correlation Analysis
#'
#' @description
#' Computes pairwise or targeted correlation analysis between numeric, ordinal,
#' or binary variables in a data frame, tibble, or matrix. Supports automatic
#' method selection (Pearson, Spearman, Kendall, point-biserial, phi,
#' Cramer's V, polychoric, and polyserial) based on data characteristics.
#' Returns tidy output tables of correlation estimates, masked correlations,
#' confidence intervals, and p-values.
#'
#' @param x A data frame, tibble, or matrix whose columns are the variables
#'   to correlate. Column names may contain special characters.
#' @param y A character vector naming one or more columns in \code{x} to use as
#'   primary variables. When both \code{y} and \code{z} are \code{NULL},
#'   all pairwise correlations among the columns of \code{x} are computed,
#'   except character columns (convert categories to factors to include them).
#'   When only \code{y} is supplied, correlations among variables in \code{y}
#'   and between \code{y} and all other columns are returned.
#' @param z A single character string naming a second column in \code{x}.
#'   When supplied together with \code{y}, correlations between each element of
#'   \code{y} and \code{z} are computed.
#' @param metadata A data frame with the same number of rows as \code{x}
#'   containing sample-level metadata. Appended to the returned tidy tables
#'   when provided but not used in correlation computation.
#' @param remove A named list of one-sided formulas of the form
#'   \code{list("colname" ~ c("level1", "level2"))} specifying levels of a
#'   column in \code{x} to exclude before analysis. The left-hand side must be
#'   a single column name; the right-hand side may be a character vector of
#'   one or more levels.
#' @param method A single character string specifying the correlation method.
#'   One of \code{"auto"} (default), \code{"pearson"}, \code{"spearman"},
#'   \code{"kendall"}, \code{"pointbiserial"}, \code{"phi"}, \code{"cramerv"},
#'   or \code{"poly"}. When \code{"auto"}, the method is selected per variable
#'   pair based on data type, normality, and sample size.
#' @param force_test A list of two-element lists, each specifying a variable
#'   pair and the correlation method to use for that pair, overriding the
#'   global \code{method} argument. Each element must be of the form
#'   \code{list(c("var1", "var2"), "method")}. For example:
#'   \preformatted{force_test = list(
#'     list(c("var1", "var2"), "pearson"),
#'     list(c("var1", "var3"), "spearman")
#'   )}
#'   Valid methods are all values accepted by \code{method} except
#'   \code{"auto"}. Column names are order-insensitive within each pair.
#'   If a pair appears more than once, the last entry takes precedence with
#'   a warning. Pairs not listed here are analyzed using the global
#'   \code{method}. Default \code{NULL} (no overrides).
#' @param no_kendall Logical. If \code{TRUE}, the automatic method selection
#'   avoids Kendall's tau and uses Spearman's rho instead when assumptions for
#'   Pearson's are violated and sample size is small or ties are frequent.
#'   Note that specific tests provided in \code{force_test} take precedence.
#'   Default \code{FALSE}.
#' @param remove_y Logical. If \code{TRUE}, correlations between variables 
#'   within the \code{y} vector are excluded, focusing the analysis only 
#'   on \code{y} vs. other variables. 
#'   Default \code{TRUE}.
#' @param sig_threshold A single numeric value in \code{(0, 1)} specifying
#'   the significance threshold for p-values. Correlations with
#'   \code{p >= sig_threshold} are masked in the masked table. Default
#'   \code{0.05}.
#' @param normality_method A single character string, one of \code{"auto"}
#'   (default), \code{"shapiro"}, or \code{"lilliefors"}, controlling the
#'   normality test used in automatic method selection. \code{"auto"} applies
#'   Shapiro-Wilk for \eqn{n < 50} and Lilliefors otherwise.
#' @param alpha_normality A single numeric value in \code{(0, 1)} specifying
#'   the significance threshold used internally for normality and variance
#'   tests when \code{method = "auto"}. Default \code{0.05}.
#' @param interpretation Character string or \code{NULL}. If not \code{NULL},
#'   adds a qualitative interpretation column based on \code{"psychology"},
#'   \code{"politics"} or \code{"medicine"} thresholds (Akoglu, 2018), or on
#'   the effect size benchmarks of \code{"cohen1988"} (Cohen, 1988) or
#'   \code{"funder2019"} (Funder and Ozer, 2019). Default \code{NULL}.
#' @param summary_table_only Logical. If \code{TRUE}, returns only a single 
#'   data frame with all result columns. Default is \code{FALSE}.
#' @param p_adjust_method P-value adjustment method for multiple testing correction.
#'   One of \code{"holm"}, \code{"hochberg"}, \code{"hommel"}, \code{"bonferroni"},
#'   \code{"BH"} (default), \code{"BY"}, \code{"fdr"}, or \code{"none"}.
#'   Applied only when \code{summary_table_only = TRUE} and the number of 
#'   variable pairs is greater than 1. An \code{Adjusted p-value} column is
#'   added to the returned data frame when applicable. Default \code{"BH"}.
#' @param exact Logical or \code{NULL}. When \code{method} is \code{"spearman"} 
#'   or \code{"kendall"}, controls whether an exact p-value should be computed.
#'   Passed to \code{\link[stats]{cor.test}}. Default \code{NULL} (let \code{cor.test} decide).
#' @param method_in_row Logical. When summary_table_only = TRUE and 
#'   method_in_row = FALSE, the method column is removed. 
#'   Instead, correlation estimates are converted to strings with 
#'   alphabetical superscripts. Default \code{TRUE}.
#' @param verbose Logical. When \code{TRUE}, diagnostic messages about
#'   assumption checks and method selection are printed. Default \code{FALSE}.
#' @param ... Additional arguments passed to \code{\link[stats]{cor.test}}.
#'
#' @details
#' \strong{Automatic method selection} (\code{method = "auto"}):
#'
#' \tabular{ll}{
#'   \strong{Method} \tab \strong{Conditions} \cr
#'   Pearson         \tab Both continuous and normal \cr
#'   Spearman        \tab Ordinal or continuous, non-normal, \eqn{n \ge 30},
#'                        few ties \cr
#'   Kendall         \tab Ordinal or continuous, non-normal, \eqn{n < 30} or
#'                        many ties \cr
#'   Point-biserial  \tab One continuous, one binary variable \cr
#'   Phi             \tab Both binary \cr
#'   Cramer's V      \tab An unordered (nominal) factor with more than two
#'                        levels and another categorical variable \cr
#'   Polychoric      \tab An ordered factor and another ordered factor or a
#'                        binary variable (requires \pkg{polycor}) \cr
#'   Polyserial      \tab One ordered factor, one continuous
#'                        (requires \pkg{polycor}) \cr
#'   None            \tab A nominal factor and a numeric variable: no
#'                        correlation is defined (\code{NA} with a warning);
#'                        compare the groups with \code{\link{run_diff}} \cr
#' }
#' Numeric columns (integer or double) with more than two distinct values are
#' continuous; columns with two distinct values are binary. Without
#' \pkg{polycor}, Spearman's rho on the level order replaces the polychoric
#' and polyserial correlations.
#'
#' Normality is assessed via Shapiro-Wilk (\eqn{n < 50}) or Lilliefors
#' (\eqn{n \ge 50}; requires \pkg{nortest}). Confidence intervals for Spearman's
#' rho and Kendall's tau use the Fisher z transformation with the standard
#' errors of Fieller, Hartley and Pearson (1957).
#'
#' Cramer's V is the classic (unadjusted) index, with the two-sided interval of
#' \pkg{effectsize}. Polychoric and polyserial correlations are tested with
#' the Wald test of their standard error from \pkg{polycor}, and their
#' intervals are Wald intervals on the Fisher z scale. When
#' \code{summary_table_only = TRUE}, the function returns a flat data frame
#' instead of the structured list.
#'
#' \strong{P-value adjustment:} When \code{summary_table_only = TRUE} and the number
#' of variable pairs is greater than 1, p-values are adjusted using the method
#' specified in \code{p_adjust_method}, with results stored in an \code{Adjusted p-value}
#' column. This accounts for multiple comparisons across pairs.
#'
#' \strong{Exact p-values:} For Kendall's tau and Spearman's rho, the \code{exact}
#' parameter determines whether an exact p-value is computed. When \code{NULL} (default),
#' \code{cor.test} automatically decides based on sample size and ties; when \code{TRUE}
#' or \code{FALSE}, the choice is forced. See \code{\link[stats]{cor.test}} details
#' for the meaning of \code{NULL}.
#'
#' \strong{Interpretation thresholds} (\code{interpretation}):
#'
#' \emph{Psychology}:
#' \tabular{ll}{
#'   \strong{Absolute Correlation} \tab \strong{Interpretation} \cr
#'   1.0 \tab Perfect \cr
#'   0.7 to \eqn{<} 1.0 \tab Strong \cr
#'   0.4 to \eqn{<} 0.7 \tab Moderate \cr
#'   0.1 to \eqn{<} 0.4 \tab Weak \cr
#'   \eqn{<} 0.1 \tab Zero \cr
#' }
#'
#' \emph{Politics}:
#' \tabular{ll}{
#'   \strong{Absolute Correlation} \tab \strong{Interpretation} \cr
#'   1.0 \tab Perfect \cr
#'   0.7 to \eqn{<} 1.0 \tab Very Strong \cr
#'   0.4 to \eqn{<} 0.7 \tab Strong \cr
#'   0.3 to \eqn{<} 0.4 \tab Moderate \cr
#'   0.2 to \eqn{<} 0.3 \tab Weak \cr
#'   0.1 to \eqn{<} 0.2 \tab Negligible \cr
#'   \eqn{<} 0.1 \tab None \cr
#' }
#'
#' \emph{Medicine}:
#' \tabular{ll}{
#'   \strong{Absolute Correlation} \tab \strong{Interpretation} \cr
#'   1.0 \tab Perfect \cr
#'   0.8 to \eqn{<} 1.0 \tab Very Strong \cr
#'   0.6 to \eqn{<} 0.8 \tab Moderate \cr
#'   0.3 to \eqn{<} 0.6 \tab Fair \cr
#'   0.1 to \eqn{<} 0.3 \tab Poor \cr
#'   \eqn{<} 0.1 \tab None \cr
#' }
#'
#' \emph{Categorical (Phi and Cramer's V)}, for the three scales above:
#' \tabular{ll}{
#'   \strong{Value} \tab \strong{Interpretation} \cr
#'   \eqn{>} 0.25 \tab Very strong \cr
#'   \eqn{>} 0.15 \tab Strong \cr
#'   \eqn{>} 0.10 \tab Moderate \cr
#'   \eqn{>} 0.05 \tab Weak \cr
#'   0 to 0.05 \tab No or very weak \cr
#' }
#'
#' \emph{Effect size benchmarks} (\code{"cohen1988"} and \code{"funder2019"},
#' as in the \pkg{sampsizer} package). Cohen (1988): 0.1 small, 0.3 medium,
#' 0.5 large. Funder and Ozer (2019): 0.05 very small, 0.1 small, 0.2
#' medium, 0.3 large, 0.4 very large. A value within 1% of a benchmark takes
#' its name, a value between two is labelled with both (e.g.
#' \code{"small-to-medium"}), and a value below the first is labelled
#' \code{"below small"} (or \code{"below very small"}). Spearman's rho and
#' Kendall's tau are first converted to the equivalent Pearson r,
#' \eqn{r = 2\sin(\pi\rho/6)} and \eqn{r = \sin(\pi\tau/2)} (Kruskal, 1958),
#' because the benchmarks are for r. Phi and Cramer's V are read as Cohen's
#' w (\eqn{w = V\sqrt{k - 1}}, with \eqn{k} the smaller number of
#' categories) against Cohen's benchmarks for w (0.1, 0.3, 0.5) under both
#' options.
#'
#' @note
#' How to store each variable. Rows are subjects; missing values are dropped
#' pair by pair.
#'
#' | **Variable** | **Store it as** |
#' |---|---|
#' | Continuous | Numeric with 3 or more distinct values |
#' | Binary | Any type with exactly 2 distinct values |
#' | Ordinal | Ordered factor with 3 or more levels, e.g. `factor(x, ordered = TRUE)` |
#' | Nominal | Unordered factor with 3 or more levels |
#' | Identifiers, free text | Character: skipped unless `y` is given |
#'
#' Pairs: every pair of columns (default), each \code{y} with every other
#' column, or each \code{y} with \code{z}. Details give the method each pair
#' gets.
#'
#' @references
#' Akoglu H. User's guide to correlation coefficients. Turk J Emerg Med. 
#' 2018 Aug 7;18(3):91-93. doi: 10.1016/j.tjem.2018.08.001. PMID: 30191186; 
#' PMCID: PMC6107969.
#'
#' Fieller EC, Hartley HO, Pearson ES (1957). Tests for rank correlation
#'   coefficients. I. \emph{Biometrika}, 44(3/4), 470-481.
#'   \doi{10.1093/biomet/44.3-4.470}
#'
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Funder DC, Ozer DJ (2019). Evaluating effect size in psychological
#'   research: sense and nonsense. \emph{Advances in Methods and Practices in
#'   Psychological Science}, 2(2), 156-168. \doi{10.1177/2515245919847202}
#'
#' Kruskal WH (1958). Ordinal measures of association. \emph{Journal of the
#'   American Statistical Association}, 53(284), 814-861.
#'   \doi{10.1080/01621459.1958.10501481}
#'
#' @return When \code{summary_table_only = FALSE}, returns a named list of class
#'   \code{"run_correl"} with the following elements:
#'   \describe{
#'     \item{\code{correlations}}{A report-ready data frame of pairwise
#'       correlations with columns \code{Variable 1}, \code{Variable 2},
#'       \code{Correlation}, \code{Method}, and \code{n}.}
#'     \item{\code{correlations_masked}}{Same as \code{correlations} but
#'       \code{Correlation} is \code{NA} for pairs that are not significant at
#'       \code{sig_threshold}.}
#'     \item{\code{p_values}}{A data frame with columns \code{Variable 1},
#'       \code{Variable 2}, and \code{p-value}.}
#'     \item{\code{confidence_intervals}}{A data frame with columns
#'       \code{Variable 1}, \code{Variable 2}, \code{95\% CI lower}, and
#'       \code{95\% CI upper}.}
#'     \item{\code{sig_threshold}}{The significance threshold used.}
#'     \item{\code{method}}{The method argument as supplied.}
#'     \item{\code{call}}{The matched call.}
#'   }
#'   
#'   When \code{summary_table_only = TRUE}, returns a data frame of class 
#'   \code{"run_correl"} with columns \code{Variable 1}, \code{Variable 2},
#'   \code{Correlation}, \code{95\% CI lower}, \code{95\% CI upper},
#'   \code{p-value}, \code{Method} and \code{n}. When the number of variable
#'   pairs is greater than 1, an \code{Adjusted p-value} column is added, and
#'   an \code{Interpretation} column when requested.
#'
#' @examples
#' run_correl(mtcars)
#'
#' run_correl(mtcars, y = "mpg")
#'
#' run_correl(mtcars, y = "mpg", z = "wt")
#'
#' run_correl(mtcars, method = "spearman")
#'
#' run_correl(mtcars[c("mpg", "wt", "gear")], y = "mpg", remove = list("gear" ~ "5"))
#'
#' res <- run_correl(mtcars)
#' res$correlations
#' res$p_values
#' res$correlations_masked
#' @author John Lennon L. Calorio
#' @export
run_correl <- function(x,
                        y                = NULL,
                        z                = NULL,
                        metadata         = NULL,
                        remove           = NULL,
                        method           = "auto",
                        force_test       = NULL,
                        no_kendall       = FALSE,
                        remove_y         = TRUE,
                        sig_threshold    = 0.05,
                        normality_method = "auto",
                        alpha_normality  = 0.05,
                        exact            = NULL,
                        interpretation   = NULL,
                        summary_table_only = FALSE,
                        p_adjust_method  = "BH",
                        method_in_row    = TRUE,
                        verbose          = FALSE,
                        ...) {

  mc <- match.call()

  # --- Input validation -------------------------------------------------------

  if (!is.data.frame(x) && !is.matrix(x)) {
    stop("`x` must be a data frame, tibble, or matrix.",
         "\n  Supplied: ", class(x)[1L], call. = FALSE)
  }
  if (is.matrix(x)) x <- as.data.frame(x)
  if (ncol(x) < 1L) stop("`x` must have at least one column.", call. = FALSE)
  if (nrow(x) < 3L) stop("`x` must have at least 3 rows.", call. = FALSE)

  if (!is.null(y)) {
    if (!is.character(y))
      stop("`y` must be a character vector.", call. = FALSE)
    bad_y <- setdiff(y, names(x))
    if (length(bad_y) > 0L)
      stop("The following columns in `y` were not found in `x`: ",
           paste0('"', bad_y, '"', collapse = ", "), call. = FALSE)
  }
  if (!is.null(z)) {
    if (!is.character(z) || length(z) != 1L)
      stop("`z` must be a single character string.", call. = FALSE)
    if (!z %in% names(x))
      stop("`z` ('", z, "') is not a column in `x`.", call. = FALSE)
    if (is.null(y))
      stop("`z` cannot be specified without `y`.", call. = FALSE)
    if (z %in% y)
      stop("`z` ('", z, "') must not be present in the `y` vector.", call. = FALSE)
  }
  if (!is.null(metadata)) {
    if (!is.data.frame(metadata))
      stop("`metadata` must be a data frame.", call. = FALSE)
    if (nrow(metadata) != nrow(x))
      stop("`metadata` must have the same number of rows as `x` (",
           nrow(x), " rows). Supplied: ", nrow(metadata), " rows.", call. = FALSE)
  }

  valid_methods <- c("auto", "pearson", "spearman", "kendall",
                     "pointbiserial", "phi", "cramerv", "poly")
  if (!is.character(method) || length(method) != 1L ||
      !method %in% valid_methods) {
    stop("`method` must be one of: ",
         paste0('"', valid_methods, '"', collapse = ", "), ".", call. = FALSE)
  }
  if (!is.numeric(sig_threshold) || length(sig_threshold) != 1L ||
      sig_threshold <= 0 || sig_threshold >= 1) {
    stop("`sig_threshold` must be a single numeric value between 0 and 1 ",
         "(exclusive). Supplied: ", sig_threshold, call. = FALSE)
  }
  valid_norm <- c("auto", "shapiro", "lilliefors")
  if (!normality_method %in% valid_norm)
    stop("`normality_method` must be one of: ",
         paste0('"', valid_norm, '"', collapse = ", "), ".", call. = FALSE)
  if (!is.numeric(alpha_normality) || length(alpha_normality) != 1L ||
      alpha_normality <= 0 || alpha_normality >= 1)
    stop("`alpha_normality` must be a single numeric value between 0 and 1 ",
         "(exclusive).", call. = FALSE)

  if (!is.null(exact) && !is.logical(exact))
    stop("`exact` must be logical or NULL.", call. = FALSE)

  if (!is.null(interpretation)) {
    interpretation <- tolower(interpretation)
    scales <- c("psychology", "politics", "medicine", "cohen1988", "funder2019")
    if (!interpretation %in% scales) {
      stop("`interpretation` must be one of: ", paste0("'", scales, "'", collapse = ", "), ".",
           call. = FALSE)
    }
  }

  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L) {
    stop("`p_adjust_method` must be a single character string.", call. = FALSE)
  }
  valid_adjust_methods <- c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none")
  if (!p_adjust_method %in% valid_adjust_methods) {
    stop("`p_adjust_method` must be one of: ",
         paste0('"', valid_adjust_methods, '"', collapse = ", "), ".", call. = FALSE)
  }

  # --- Validate `force_test` --------------------------------------------------

  .ft_lookup <- list()  # will map "var1\rvar2" -> method string

  if (!is.null(force_test)) {
    if (!is.list(force_test))
      stop("`force_test` must be a list of two-element lists, e.g.:\n",
           '  list(list(c("var1", "var2"), "pearson"), list(c("var1", "var3"), "spearman"))',
           call. = FALSE)

    for (i in seq_along(force_test)) {
      item <- force_test[[i]]

      if (!is.list(item) || length(item) != 2L)
        stop("`force_test[[", i, "]]` must be a two-element list: ",
             'list(c("var1", "var2"), "method").', call. = FALSE)

      pair   <- item[[1L]]
      ft_mtd <- item[[2L]]

      if (!is.character(pair) || length(pair) != 2L)
        stop("The first element of `force_test[[", i, "]]` must be a ",
             "character vector of length 2 naming two columns.", call. = FALSE)
      if (!is.character(ft_mtd) || length(ft_mtd) != 1L ||
          !ft_mtd %in% valid_methods || ft_mtd == "auto")
        stop("The second element of `force_test[[", i, "]]` must be one of: ",
             paste0('"', setdiff(valid_methods, "auto"), '"', collapse = ", "),
             ".\n  Supplied in `force_test[[", i, "]]`: '", ft_mtd, "'.",
             call. = FALSE)
      if (!pair[1L] %in% names(x))
        stop("Column '", pair[1L], "' in `force_test[[", i, "]]` ",
             "not found in `x`.", call. = FALSE)
      if (!pair[2L] %in% names(x))
        stop("Column '", pair[2L], "' in `force_test[[", i, "]]` ",
             "not found in `x`.", call. = FALSE)

      # Store under a canonical sorted key so order doesn't matter
      key <- paste(sort(pair), collapse = "\r")
      if (key %in% names(.ft_lookup))
        warning(sprintf(
          "Duplicate `force_test` entry for pair ('%s', '%s'). ",
          pair[1L], pair[2L]
        ), "The last entry will be used.", call. = FALSE)
      .ft_lookup[[key]] <- ft_mtd
    }
  }  
  
  # --- Apply `remove` filters -------------------------------------------------

  if (!is.null(remove)) {
    if (!is.list(remove))
      stop("`remove` must be a list of formulas, e.g. ",
           'list("col" ~ c("level1", "level2")).', call. = FALSE)
    for (i in seq_along(remove)) {
      item <- remove[[i]]
      if (!inherits(item, "formula"))
        stop("`remove[[", i, "]]` must be a formula of the form ",
             '"colname" ~ c("level1", "level2").', call. = FALSE)
      lhs <- as.character(item[[2L]])
      rhs <- eval(item[[3L]])
      if (length(lhs) != 1L)
        stop("The left-hand side of `remove[[", i, "]]` must be a single ",
             "column name.", call. = FALSE)
      if (!lhs %in% names(x))
        stop("Column '", lhs, "' in `remove[[", i, "]]` not found in `x`.",
             call. = FALSE)
      keep <- !(as.character(x[[lhs]]) %in% as.character(rhs))
      x    <- x[keep, , drop = FALSE]
      if (!is.null(metadata)) metadata <- metadata[keep, , drop = FALSE]
      if (verbose)
        message(sprintf("Removed %d rows where `%s` %%in%% {%s}.",
                        sum(!keep), lhs,
                        paste0('"', rhs, '"', collapse = ", ")))
    }
    if (nrow(x) < 3L)
      stop("After applying `remove`, fewer than 3 rows remain. ",
           "Correlation analysis cannot proceed.", call. = FALSE)
  }

  # --- Determine variable pairs -----------------------------------------------

  extra_args <- list(...)
  col_names  <- names(x)

  pairs <- if (!is.null(y) && !is.null(z)) {
    lapply(y, function(v) c(v, z))
  } else {
    # Pairwise combinations of all columns; without `y`, character columns
    # (identifiers, free text) are skipped
    if (is.null(y)) {
      chr <- col_names[vapply(x, is.character, logical(1))]
      if (length(chr)) message("Skipping character column(s): ", paste(chr, collapse = ", "))
      col_names <- setdiff(col_names, chr)
    }
    combs <- if (length(col_names) >= 2L) utils::combn(col_names, 2L, simplify = FALSE) else list()
    if (!is.null(y)) {
      # Filter to pairs where at least one variable is in y
      Filter(function(p) {
        in_y <- p %in% y
        if (remove_y) {
          any(in_y) && !all(in_y)
        } else {
          any(in_y)
        }
      }, combs)
    } else {
      combs
    }
  }

  if (length(pairs) == 0L)
    stop("No variable pairs to correlate. ",
         "Ensure `x` has at least two columns.", call. = FALSE)

  # --- Compute correlations ---------------------------------------------------

  results <- vector("list", length(pairs))

  for (i in seq_along(pairs)) {
    vnames     <- pairs[[i]]
    xname      <- vnames[1L]
    yname      <- vnames[2L]
    vx         <- x[[xname]]
    vy         <- x[[yname]]

    # Resolve per-pair forced method (if any), else fall back to `method`
    ft_key      <- paste(sort(c(xname, yname)), collapse = "\r")
    pair_method <- if (!is.null(.ft_lookup[[ft_key]])) {
      if (verbose)
        message(sprintf("[%d/%d] %s vs %s - force_test override: '%s'",
                        i, length(pairs), xname, yname, .ft_lookup[[ft_key]]))
      .ft_lookup[[ft_key]]
    } else {
      method
    }

    results[[i]] <- .correl_pair(
      vx               = vx,
      vy               = vy,
      xname            = xname,
      yname            = yname,
      method           = pair_method,
      sig_threshold    = sig_threshold,
      normality_method = normality_method,
      alpha_normality  = alpha_normality,
      cor_args         = extra_args,
      exact            = exact,
      no_kendall       = no_kendall
    )

    if (verbose)
      message(sprintf("[%d/%d] %s vs %s - method: %s, r = %.4f, p = %.4f",
                      i, length(pairs), xname, yname,
                      results[[i]]$method_used,
                      results[[i]]$estimate %||% NA,
                      results[[i]]$p_value   %||% NA))
  }

  # --- Assemble tidy tables ---------------------------------------------------

  var1   <- vapply(results, `[[`, character(1L), "xname")
  var2   <- vapply(results, `[[`, character(1L), "yname")
  est    <- vapply(results, `[[`, numeric(1L),   "estimate")
  pval   <- vapply(results, `[[`, numeric(1L),   "p_value")
  ci_lo  <- vapply(results, `[[`, numeric(1L),   "ci_lower")
  ci_hi  <- vapply(results, `[[`, numeric(1L),   "ci_upper")
  mused  <- vapply(results, `[[`, character(1L), "method_used")
  k_used <- vapply(results, `[[`, integer(1L),   "k")
  n_used <- vapply(results, `[[`, integer(1L),   "n")
  sig    <- vapply(results, `[[`, logical(1L),   "sig")

  correlations <- data.frame(
    `Variable 1` = var1,
    `Variable 2` = var2,
    Correlation  = est,
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )

  if (!is.null(interpretation)) {
    correlations$Interpretation <- mapply(
      .interpret_correl, est, mused, k_used,
      MoreArgs = list(scale = interpretation),
      USE.NAMES = FALSE
    )
  }

  correlations$Method <- .correl_method_label(mused)
  correlations$n      <- n_used

  est_masked             <- est
  est_masked[!sig]       <- NA_real_

  correlations_masked <- data.frame(
    `Variable 1` = var1,
    `Variable 2` = var2,
    Correlation  = est_masked,
    Method       = .correl_method_label(mused),
    n            = n_used,
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )

  p_values <- data.frame(
    `Variable 1` = var1,
    `Variable 2` = var2,
    `p-value`    = pval,
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )

  confidence_intervals <- data.frame(
    `Variable 1`   = var1,
    `Variable 2`   = var2,
    `95% CI lower` = ci_lo,
    `95% CI upper` = ci_hi,
    check.names    = FALSE,
    stringsAsFactors = FALSE
  )


# --- summary_table_only = TRUE branch ---------------------------------------

  if (summary_table_only) {
    res_df <- data.frame(
      `Variable 1`   = var1,
      `Variable 2`   = var2,
      Correlation    = est,
      `95% CI lower` = ci_lo,
      `95% CI upper` = ci_hi,
      `p-value`      = pval,
      Method         = .correl_method_label(mused),
      n              = n_used,
      check.names    = FALSE,
      stringsAsFactors = FALSE
    )

    # Apply p-value adjustment when nrow > 1
    # ponytail: p-adjustment only added when multiple pairs present.
    # NA p-values pass through unchanged; stats::p.adjust preserves NA positions.
    if (nrow(res_df) > 1 && p_adjust_method != "none") {
      res_df[["Adjusted p-value"]] <- stats::p.adjust(res_df[["p-value"]], method = p_adjust_method)
    }

    if (!is.null(interpretation)) {
      res_df$Interpretation <- mapply(
        .interpret_correl, res_df$Correlation, mused, k_used,
        MoreArgs = list(scale = interpretation),
        USE.NAMES = FALSE
      )
    }

    footnote <- NULL
    method_superscripts <- NULL

    if (!method_in_row) {
      # Define preferred order for methods in footnote
      pref_order <- c("pearson", "spearman", "kendall", "pointbiserial",
                      "phi", "cramerv", "poly")
      m_present  <- unique(mused)
      m_unique   <- m_present[order(match(m_present, pref_order), m_present)]

      # Unicode superscript lowercase letters a-z (sans q, which has no Unicode
      # superscript codepoint); fall back to plain letters for > 25 methods.
      superscripts <- c(
        "\u1D43", "\u1D47", "\u1D9C", "\u1D48", "\u1D49", "\u1DA0",
        "\u1D4D", "\u02B0", "\u2071", "\u02B2", "\u1D4F", "\u02E1",
        "\u1D50", "\u207F", "\u1D52", "\u1D56", "\u02B3", "\u02E2",
        "\u1D57", "\u1D58", "\u1D5B", "\u02B7", "\u02E3", "\u02B8",
        "\u1DBB"
      )

      m_sup        <- if (length(m_unique) <= length(superscripts))
                        superscripts[seq_along(m_unique)]
                      else
                        letters[seq_along(m_unique)]
      names(m_sup) <- m_unique

      # Store method superscripts as attribute for reference (e.g. custom rendering)
      method_superscripts <- m_sup
      
      res_df$Method <- NULL
      
      display_names <- .correl_method_label(names(m_sup))

      footnote <- paste0(
        "Note: ",
        paste(paste0(m_sup, " = ", display_names), collapse = "; ")
      )

      # Encode estimate as "<value><superscript>" string; NA estimates stay NA
      res_df$Correlation <- ifelse(
        is.na(res_df$Correlation), NA_character_,
        paste0(sprintf("%.2f", res_df$Correlation), m_sup[mused])
      )
    }

    # Store footnote and method superscripts as named attributes (survives subsetting 
    # less well than a list slot, but is the idiomatic approach for data-frame subclasses).
    # Retrieve with:  attr(result, "footnote"), attr(result, "method_superscripts")
    # Render in gt:   use as_gt() / print() method below.
    attr(res_df, "footnote") <- footnote
    attr(res_df, "method_superscripts") <- method_superscripts
    class(res_df) <- c("run_correl", "data.frame")
    return(res_df)
  } else {
    # Return the full list of results when summary_table_only is FALSE
    result_list <- list(
      correlations         = correlations,
      correlations_masked  = correlations_masked,
      p_values             = p_values,
      confidence_intervals = confidence_intervals,
      sig_threshold        = sig_threshold,
      method               = method,
      call                 = mc
    )
    class(result_list) <- "run_correl"
    return(result_list)
  }
}

# S3 Methods -------------------------------------------------------------------

#' @keywords internal
# Display names for the correlation methods
.correl_method_label <- function(m) {
  labels <- c(pearson = "Pearson", spearman = "Spearman", kendall = "Kendall",
              pointbiserial = "Point-biserial", phi = "Phi", cramerv = "Cramer's V",
              poly = "Polychoric/Polyserial", none = "None")
  out <- unname(labels[m])
  out[is.na(out)] <- m[is.na(out)]
  out
}

.format_pval_display <- function(p) {
  format.pval(p, digits = max(1L, getOption("digits") - 3L),
              eps = .Machine$double.eps)
}

#' Print a run_correl object
#'
#' @param x A \code{\link{run_correl}} object.
#' @param format_p Logical. If \code{TRUE} (default), the p-value
#'   columns (when present) are displayed via
#'   \code{\link{format.pval}} so that values indistinguishable from zero at
#'   double precision print as \code{"< 2.2e-16"}, matching
#'   \code{stats::cor.test}'s convention. Purely cosmetic: the object
#'   returned (invisibly) is unchanged, so p-values remain numeric for
#'   downstream filtering.
#' @param ... Additional arguments passed to \code{print.data.frame}.
#' @return \code{x}, invisibly; called for its side effect of printing.
#' @export
print.run_correl <- function(x, format_p = TRUE, ...) {
  # Full-list results (summary_table_only = FALSE) display their long table
  tmp        <- if (is.data.frame(x)) x else x$correlations
  class(tmp) <- "data.frame"

  if (format_p) {
    for (col in intersect(c("p-value", "Adjusted p-value"), names(tmp))) {
      tmp[[col]] <- .format_pval_display(tmp[[col]])
    }
  }

  print(tmp, ...)

  # added exact = TRUE as a safety measure for attribute extraction
  fn <- attr(x, "footnote", exact = TRUE) 
  if (!is.null(fn)) cat("\n", fn, "\n", sep = "")

  invisible(x)
}

#' Convert a pondeR Result to a gt Table
#'
#' Renders pondeR tables as \code{\link[gt:gt]{gt}} tables. Any footnote or
#' p-value legend stored as an attribute (\code{"footnote"},
#' \code{"df_footnote"}, \code{"pvalue_legend"}) is appended as a source note
#' via \code{\link[gt]{tab_source_note}}.
#'
#' @details
#' pondeR's generic masks \code{\link[gtsummary]{as_gt}} when both packages
#' are attached, so \code{gtsummary} objects are forwarded unchanged to
#' \code{gtsummary::as_gt()}. A \code{gt_tbl} is returned as is; any other
#' object is coerced with \code{\link{as.data.frame}}.
#'
#' @param x An object to convert: a \code{\link{run_correl}} result, a
#'   \code{run_diff_summary} table from \code{\link{run_diff}}, a
#'   \code{gtsummary} table, a data frame/tibble (or anything coercible with
#'   \code{as.data.frame()}), or a \code{gt_tbl} (returned unchanged).
#' @param format_p Logical. If \code{TRUE} (default), the p-value
#'   columns (when present) are displayed via
#'   \code{\link{format.pval}} so that values indistinguishable from zero at
#'   double precision render as \code{"< 2.2e-16"}, matching
#'   \code{\link[stats]{cor.test}}'s convention. Cosmetic only; does not
#'   affect the source \code{x}.
#' @param ... Additional arguments forwarded to \code{\link[gt]{gt}} (or to
#'   \code{\link[gtsummary]{as_gt}} for gtsummary objects).
#'
#' @return A \code{gt_tbl} object.
#'
#' @references
#' Iannone R, Cheng J, Schloerke B, et al. (2024). \emph{gt: Easily Create
#' Presentation-Ready Display Tables}. R package.
#' \url{https://CRAN.R-project.org/package=gt}
#'
#' @seealso \code{\link{run_correl}}, \code{\link{run_diff}},
#'   \code{\link{run_summarytable}}
#'
#' @examples
#' if (requireNamespace("gt", quietly = TRUE)) {
#'   as_gt(head(mtcars))
#'   as_gt(run_correl(mtcars[, 1:4], y = "mpg"))
#' }
#' @export
as_gt <- function(x, ...) UseMethod("as_gt")

#' @rdname as_gt
#' @export
as_gt.gtsummary <- function(x, ...) gtsummary::as_gt(x, ...)

#' @rdname as_gt
#' @export
as_gt.data.frame <- function(x, ...) {
  if (!requireNamespace("gt", quietly = TRUE))
    stop("Package 'gt' is required. Install it with: install.packages('gt')", call. = FALSE)
  notes <- c(attr(x, "df_footnote", exact = TRUE), attr(x, "pvalue_legend", exact = TRUE))
  tmp <- as.data.frame(x)
  tbl <- gt::gt(tmp, ...)
  for (n in notes) tbl <- gt::tab_source_note(tbl, source_note = n)
  tbl
}

#' @rdname as_gt
#' @export
as_gt.default <- function(x, ...) {
  if (inherits(x, "gt_tbl")) return(x)
  tmp <- tryCatch(as.data.frame(x), error = function(e)
    stop("Cannot convert an object of class '", class(x)[1], "' to a gt table.", call. = FALSE))
  as_gt.data.frame(tmp, ...)
}

#' @rdname as_gt
#' @export
as_gt.run_correl <- function(x, format_p = TRUE, ...) {
  if (!requireNamespace("gt", quietly = TRUE))
    stop("Package 'gt' is required. Install it with: install.packages('gt')",
         call. = FALSE)

  fn  <- attr(x, "footnote", exact = TRUE)

  # Strip the subclass before handing to gt so it sees a plain data frame;
  # full-list results (summary_table_only = FALSE) render their long table
  tmp        <- if (is.data.frame(x)) x else x$correlations
  class(tmp) <- "data.frame"

  if (format_p) {
    for (col in intersect(c("p-value", "Adjusted p-value"), names(tmp))) {
      tmp[[col]] <- .format_pval_display(tmp[[col]])
    }
  }

  tbl <- gt::gt(tmp, ...)

  if (!is.null(fn)) {
    tbl <- gt::tab_source_note(tbl, source_note = fn)
  }

  tbl
}

