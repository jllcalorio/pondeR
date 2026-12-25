#' @title Perform Linear Regression with Assumption Checks and Effect Sizes
#'
#' @description
#' Fits ordinary least squares linear regression (\code{\link[stats]{lm}}) of a
#' continuous outcome and reports, for each predictor, the coefficient, its
#' standardized coefficient, 95% confidence interval, Cohen's f-squared with
#' its magnitude, and the variance inflation factor; for each model, R-squared,
#' adjusted R-squared, the F test, Cohen's f-squared, the residual standard
#' error, AIC and BIC; and checks of the six regression assumptions. The
#' arguments follow \code{\link{run_logreg}}: predictors are given as
#' \code{confounders} and \code{indep}, and the function can fit crude (one
#' predictor at a time) models, every combination of \code{indep}, or a
#' VIF-based backward elimination. Plot the result with
#' \code{\link{plot_linreg}}.
#'
#' @param x A data frame, matrix, or tibble containing the dataset. A
#'   \code{dimsprepr::run_DIpreprocess()} result is also accepted: its
#'   metadata and preprocessed features are combined and its QC samples
#'   dropped, so \code{y} or the predictors can be features.
#' @param y A string naming the numeric outcome column in \code{x}. For a
#'   binary outcome use \code{\link{run_logreg}}.
#' @param confounders A character vector of column names of \code{x} adjusted
#'   for in every model, and never removed by \code{stepwise}. Ignored (with a
#'   warning) when \code{crude = TRUE}. A column also in \code{indep} stays a
#'   predictor only (with a warning). Default \code{NULL}.
#' @param indep A character vector of column names of \code{x} used as
#'   independent variables. Numeric columns enter as they are; factor,
#'   character and logical columns are dummy coded against their first level
#'   (see \code{ref_levels}). When \code{crude = TRUE}, each variable is
#'   modelled on its own. Default \code{NULL}.
#' @param ref_levels A list of two-sided formulas mapping categorical
#'   predictor column names to their reference categories, e.g.
#'   \code{list("Sex" ~ "Female", "District" ~ "North")}. Default \code{NULL}.
#' @param remove A list of two-sided formulas giving categories of predictor
#'   columns whose rows are dropped before analysis, e.g.
#'   \code{list("Sex" ~ "Unknown")}. Several formulas may name the same
#'   column. Default \code{NULL}.
#' @param iterate Logical; if \code{TRUE}, fits one model for every
#'   combination of \code{indep} (each with all \code{confounders}). For
#'   \code{indep = c("A", "B")} the models are \code{A}, \code{B} and
#'   \code{A + B}. All models use the rows complete for \code{y} and every
#'   predictor, so that their fit statistics are comparable. Ignored when
#'   \code{crude = TRUE}. Default \code{FALSE}.
#' @param crude Logical; if \code{TRUE}, fits a separate simple regression for
#'   each variable in \code{indep}, giving unadjusted (crude) coefficients.
#'   \code{confounders}, \code{iterate} and \code{stepwise} are then ignored
#'   (with a warning). Default \code{FALSE}.
#' @param add_vif Logical; if \code{TRUE} (default), adds variance inflation
#'   factors from \code{car::vif()}: the usual VIF, or for a categorical
#'   predictor with more than one dummy the generalized VIF raised to the
#'   power 1/df (\eqn{GVIF^{1/df}}, Fox and Monette, 1992), repeated on each
#'   of its rows. \eqn{GVIF^{1/df}} is on the scale of an ordinary VIF, so the
#'   threshold of 5 suits every predictor. VIF needs at least two predictors
#'   and is \code{NA} otherwise.
#' @param robust Logical; if \code{TRUE}, the standard errors, confidence
#'   intervals, t and p values and the overall F test use the HC3
#'   heteroscedasticity-consistent covariance matrix (\code{car::hccm()};
#'   Long and Ervin, 2000). Use it when the homoscedasticity check fails. The
#'   estimates, R-squared and Cohen's f-squared do not change. Default
#'   \code{FALSE}.
#' @param stepwise Logical; if \code{TRUE}, performs VIF-based backward
#'   elimination on \code{indep} before the final model is fitted. At each
#'   step one VIF per variable is computed for the current
#'   \code{confounders + indep} set, and the \code{step_n} \code{indep}
#'   variable(s) with the highest VIF at or above 5 are dropped. It stops when
#'   no \code{indep} variable has VIF of 5 or more, or when one remains.
#'   \code{confounders} are never removed. Cannot be combined with
#'   \code{iterate}. Default \code{FALSE}.
#' @param step_n A positive integer (default \code{1}), at most
#'   \code{length(indep) + length(confounders)}: how many variables are
#'   removed per step when \code{stepwise = TRUE}.
#' @param normality_method Test for the normality of the residuals:
#'   \code{"auto"} (default; Shapiro-Wilk for fewer than 50 residuals,
#'   Lilliefors otherwise), \code{"shapiro"}, or \code{"lilliefors"}.
#' @param alpha_assumptions Significance level of the assumption tests
#'   (linearity, normality, homoscedasticity). Default \code{0.05}.
#' @param verbose Logical; if \code{TRUE}, reports each model as it is
#'   fitted. Default \code{FALSE}.
#'
#' @details
#' \strong{Coefficients.} \code{Estimate} is the change in \code{y} per unit
#' of a numeric predictor, or the difference from the reference category for
#' a dummy. \code{Std. beta} is the standardized coefficient,
#' \eqn{\beta = b \cdot s_x / s_y}, computed from the model matrix as in SPSS
#' (a dummy is standardized as a 0/1 variable). Confidence intervals are
#' \eqn{b \pm t_{0.975, df} \cdot SE}.
#'
#' \strong{Effect sizes.} \code{Partial f2} is Cohen's f-squared of each
#' predictor, the variance it explains beyond all other predictors relative
#' to the unexplained variance, \eqn{f^2 = (R^2_{full} - R^2_{reduced}) /
#' (1 - R^2_{full})}, computed from the F test of dropping the predictor
#' (\code{\link[stats]{drop1}}). For a factor it covers all its dummies and
#' is repeated on each of their rows. The model's \code{f2} is
#' \eqn{R^2 / (1 - R^2)}. \code{Magnitude} uses the benchmarks of Cohen
#' (1988), as in the \pkg{sampsizer} package: f-squared 0.02 small, 0.15
#' medium, 0.35 large; R-squared 0.02, 0.13, 0.26. A value within 1% of a
#' benchmark takes its name, a value between two is labelled with both (e.g.
#' \code{"small-to-medium"}), and a value below the first is
#' \code{"below small"}.
#'
#' \strong{Assumption checks.} One row per check in \code{assumptions}:
#' \itemize{
#'   \item \strong{Linearity}: Ramsey's RESET test, which adds the squared
#'     fitted values to the model (Ramsey, 1969). Not applicable when every
#'     predictor is categorical.
#'   \item \strong{Normality of residuals}: Shapiro-Wilk or Lilliefors test
#'     (see \code{normality_method}).
#'   \item \strong{Homoscedasticity}: Breusch-Pagan score test of
#'     non-constant variance against the fitted values (\code{car::ncvTest()};
#'     Breusch and Pagan, 1979; Cook and Weisberg, 1983).
#'   \item \strong{Independence of residuals}: Durbin-Watson statistic
#'     (Durbin and Watson, 1950), flagged outside 1.5 to 2.5. It is only
#'     meaningful when the rows are in time or collection order.
#'   \item \strong{Multicollinearity}: the largest VIF, violated at 5 or more
#'     (the threshold used by \code{stepwise}).
#'   \item \strong{Influential observations}: Cook's distance (Cook, 1977),
#'     violated when any observation exceeds 1 and to be checked when any
#'     exceeds \eqn{4/n}.
#' }
#' \code{Decision} is \code{"OK"}, \code{"VIOLATED"}, \code{"CHECK"} (a rule
#' of thumb is exceeded) or \code{"N/A"}. With large samples, small
#' departures make the tests significant although the regression remains
#' valid, so read them with \code{\link{plot_linreg}}.
#'
#' \strong{Significance codes:} \code{***} \eqn{p < .001}, \code{**}
#' \eqn{p < .01}, \code{*} \eqn{p < .05}.
#'
#' @return A list of class \code{"run_linreg"}:
#' \describe{
#'   \item{\code{coefficients}}{One row per coefficient and model:
#'     \code{Model}, \code{Predictor}, \code{Estimate}, \code{Std. error},
#'     \code{Std. beta}, \code{t}, \code{p-value}, \code{Significance},
#'     \code{95\% CI lower}, \code{95\% CI upper}, \code{Partial f2},
#'     \code{Magnitude}, and \code{VIF} (when \code{add_vif = TRUE}).}
#'   \item{\code{fit}}{One row per model: \code{Model}, \code{N},
#'     \code{R2}, \code{Adjusted R2}, \code{F}, \code{df1}, \code{df2},
#'     \code{p-value}, \code{f2}, \code{Magnitude} (of R-squared),
#'     \code{Residual SE}, \code{AIC} and \code{BIC}.}
#'   \item{\code{assumptions}}{One row per check and model: \code{Model},
#'     \code{Check}, \code{Result}, \code{p-value} and \code{Decision}.}
#'   \item{\code{models}}{The fitted \code{lm} objects, named by model.}
#'   \item{\code{vcov}}{The covariance matrix of each model's coefficients
#'     (HC3 when \code{robust = TRUE}).}
#'   \item{\code{stepwise_removed}}{When \code{stepwise = TRUE}, the
#'     variables removed at each step with their VIF; otherwise \code{NULL}.}
#'   \item{\code{parameters}}{The inputs.}
#' }
#' Models are named by their predictors (\code{"wt + hp"}); with
#' \code{crude = TRUE} by the variable, and with \code{iterate = TRUE} by the
#' combination of \code{indep}.
#'
#' @note
#' Data needed. Every model type (adjusted, \code{crude}, \code{iterate},
#' \code{stepwise}) takes the same layout.
#'
#' | **Input** | **Form needed** |
#' |---|---|
#' | Rows | One per subject (independent observations) |
#' | `y` | Numeric; for a binary outcome use [run_logreg()] |
#' | Numeric predictors | Enter as they are: the change in `y` per unit |
#' | Categorical predictors | Factor, character or logical; reference: first level or `ref_levels` |
#' | Missing values | Rows missing `y` or a predictor are dropped |
#'
#' Repeated measurements of the same subjects need [run_mixedmodel()] or
#' [run_gee()].
#'
#' @references
#' Breusch TS, Pagan AR (1979). A simple test for heteroscedasticity and
#'   random coefficient variation. \emph{Econometrica}, 47(5), 1287-1294.
#'   \doi{10.2307/1911963}
#'
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Cook RD (1977). Detection of influential observation in linear
#'   regression. \emph{Technometrics}, 19(1), 15-18.
#'   \doi{10.1080/00401706.1977.10489493}
#'
#' Cook RD, Weisberg S (1983). Diagnostics for heteroscedasticity in
#'   regression. \emph{Biometrika}, 70(1), 1-10. \doi{10.1093/biomet/70.1.1}
#'
#' Durbin J, Watson GS (1950). Testing for serial correlation in least
#'   squares regression. I. \emph{Biometrika}, 37(3/4), 409-428.
#'   \doi{10.2307/2332391}
#'
#' Fox J, Monette G (1992). Generalized collinearity diagnostics. \emph{Journal
#'   of the American Statistical Association}, 87(417), 178-183.
#'   \doi{10.1080/01621459.1992.10475190}
#'
#' Fox J, Weisberg S (2019). \emph{An R Companion to Applied Regression}, 3rd
#'   ed. Sage.
#'
#' Long JS, Ervin LH (2000). Using heteroscedasticity consistent standard
#'   errors in the linear regression model. \emph{The American Statistician},
#'   54(3), 217-224. \doi{10.1080/00031305.2000.10474549}
#'
#' Ramsey JB (1969). Tests for specification errors in classical linear
#'   least-squares regression analysis. \emph{Journal of the Royal Statistical
#'   Society: Series B}, 31(2), 350-371.
#'   \doi{10.1111/j.2517-6161.1969.tb00796.x}
#'
#' @seealso \code{\link{plot_linreg}}, \code{\link{run_logreg}},
#'   \code{\link{run_mixedmodel}}
#'
#' @examples
#' d <- mtcars
#' d$am <- factor(d$am, labels = c("auto", "manual"))
#'
#' fit <- run_linreg(d, y = "mpg", confounders = "am", indep = c("wt", "hp"))
#' fit
#' fit$coefficients
#' fit$assumptions
#'
#' run_linreg(d, y = "mpg", indep = c("wt", "hp"), robust = TRUE)$coefficients
#'
#' crude <- run_linreg(d, y = "mpg", indep = c("wt", "hp", "am"), crude = TRUE)
#' crude$fit
#'
#' run_linreg(d, y = "mpg", indep = c("wt", "hp", "qsec"), iterate = TRUE)$fit
#' @author John Lennon L. Calorio
#'
#' @export
run_linreg <- function(x, y, confounders = NULL, indep = NULL, ref_levels = NULL,
                       remove = NULL, iterate = FALSE, crude = FALSE, add_vif = TRUE,
                       robust = FALSE, stepwise = FALSE, step_n = 1L,
                       normality_method = c("auto", "shapiro", "lilliefors"),
                       alpha_assumptions = 0.05, verbose = FALSE) {

  # --- Integration with run_DIpreprocess ---
  if (.is_di(x)) {
    di <- .di_unpack(x)
    # QC samples are not study samples: drop them
    keep <- !(as.character(di$metadata[[di$group]]) %in% di$qc)
    x <- cbind(di$metadata, di$data)[keep, , drop = FALSE]
  }
  if (is.matrix(x)) x <- as.data.frame(x)

  # ---- input validation ------------------------------------------------------
  if (!is.data.frame(x)) stop("'x' must be a data frame, matrix, or tibble.", call. = FALSE)
  x <- as.data.frame(x)
  normality_method <- match.arg(normality_method)
  for (nm in c("iterate", "crude", "add_vif", "robust", "stepwise", "verbose"))
    if (!isTRUE(get(nm)) && !isFALSE(get(nm)))
      stop(sprintf("'%s' must be TRUE or FALSE.", nm), call. = FALSE)
  if (!is.numeric(alpha_assumptions) || length(alpha_assumptions) != 1L ||
      is.na(alpha_assumptions) || alpha_assumptions <= 0 || alpha_assumptions >= 1)
    stop("'alpha_assumptions' must be a single number between 0 and 1.", call. = FALSE)
  if (!is.character(y) || length(y) != 1L || !y %in% names(x))
    stop("'y' must name one column of 'x'.", call. = FALSE)
  if (!is.numeric(x[[y]]))
    stop(sprintf("Outcome '%s' must be numeric; for a binary outcome use run_logreg().", y),
         call. = FALSE)

  if (crude) {
    if (!length(indep)) stop("'indep' must be specified when 'crude = TRUE'.", call. = FALSE)
    if (!is.null(confounders))
      warning("'confounders' is ignored when 'crude = TRUE'. Crude models are unadjusted ",
              "(simple) regressions for each variable in 'indep'.", call. = FALSE)
    if (iterate) warning("'iterate' is ignored when 'crude = TRUE'.", call. = FALSE)
    if (stepwise)
      warning("'stepwise' is ignored when 'crude = TRUE'. Crude models have a single ",
              "predictor each, so VIF-based removal does not apply.", call. = FALSE)
    confounders <- NULL
  } else if (!length(confounders) && !length(indep)) {
    stop("Both 'confounders' and 'indep' cannot be NULL at the same time.", call. = FALSE)
  }
  confounders <- .split_confounders(confounders, indep)
  all_vars <- c(confounders, indep)
  missing_vars <- setdiff(all_vars, names(x))
  if (length(missing_vars))
    stop("Predictors not found in data: ", paste(missing_vars, collapse = ", "), call. = FALSE)
  if (y %in% all_vars) stop("'y' cannot also be a predictor.", call. = FALSE)
  if (!crude && (iterate || stepwise) && !length(indep))
    stop(sprintf("'%s = TRUE' requires 'indep' variables to be specified.",
                 if (iterate) "iterate" else "stepwise"), call. = FALSE)
  if (!crude && stepwise) {
    if (iterate)
      stop("'stepwise' and 'iterate' cannot both be TRUE; choose one variable-selection strategy.",
           call. = FALSE)
    if (!is.numeric(step_n) || length(step_n) != 1L || is.na(step_n) ||
        step_n != as.integer(step_n) || step_n < 1L || step_n > length(all_vars))
      stop(sprintf("'step_n' must be a single positive integer of at most %d.", length(all_vars)),
           call. = FALSE)
  }

  x <- .apply_level_maps(x, remove, "remove")
  x <- .apply_level_maps(x, ref_levels, "ref_levels")

  # ---- models to fit -----------------------------------------------------------
  # Models compared by AIC or R2 must share their rows
  if (iterate && !crude) {
    cc <- stats::complete.cases(x[c(y, all_vars)])
    if (!all(cc)) message(sprintf("iterate: %d row(s) with a missing value in 'y' or a predictor ",
                                  sum(!cc)), "are left out of every model.")
    x <- x[cc, , drop = FALSE]
  }
  fit_lm <- function(pv)
    stats::lm(stats::as.formula(paste0("`", y, "` ~ ", paste0("`", pv, "`", collapse = " + "))),
              data = x)

  removed <- NULL
  working <- indep
  if (!crude && stepwise) {
    repeat {
      v <- .lr_vif(fit_lm(c(confounders, working)))[working]
      off <- names(sort(v[!is.na(v) & v >= 5], decreasing = TRUE))
      n_drop <- min(step_n, length(off), length(working) - 1L)
      if (n_drop <= 0L) break
      drop <- off[seq_len(n_drop)]
      removed <- rbind(removed, data.frame(Step = if (is.null(removed)) 1L else max(removed$Step) + 1L,
                                           Removed = drop, VIF = unname(v[drop])))
      if (verbose)
        message(sprintf("Stepwise: removing %s (VIF = %s)", paste(drop, collapse = ", "),
                        paste(round(v[drop], 2), collapse = ", ")))
      working <- setdiff(working, drop)
    }
    if (is.null(removed)) removed <- data.frame(Step = integer(0), Removed = character(0),
                                                VIF = numeric(0))
  }

  specs <- if (crude) {
    stats::setNames(as.list(indep), indep)
  } else if (iterate) {
    combos <- unlist(lapply(seq_along(indep), function(i) utils::combn(indep, i, simplify = FALSE)),
                     recursive = FALSE)
    stats::setNames(lapply(combos, function(cb) c(confounders, cb)),
                    vapply(combos, paste, character(1), collapse = " + "))
  } else {
    pv <- c(confounders, working)
    stats::setNames(list(pv), paste(pv, collapse = " + "))
  }

  # ---- fit and summarise each model -------------------------------------------
  out <- list()
  for (i in seq_along(specs)) {
    nm <- names(specs)[i]
    fit <- tryCatch(fit_lm(specs[[i]]), error = function(e) {
      warning(sprintf("Model '%s' could not be fitted: %s", nm, conditionMessage(e)), call. = FALSE)
      NULL
    })
    if (is.null(fit)) next
    if (stats::df.residual(fit) < 1L) {
      warning(sprintf("Model '%s' skipped: no residual degrees of freedom (too few observations).",
                      nm), call. = FALSE)
      next
    }
    out[[nm]] <- .lr_summarise(fit, nm, add_vif, robust, normality_method, alpha_assumptions)
    if (verbose)
      message(sprintf("%d/%d | %s | n = %d, R2 = %.3f", i, length(specs), nm,
                      out[[nm]]$fit$N, out[[nm]]$fit$R2))
  }
  if (!length(out)) stop("No model could be fitted.", call. = FALSE)

  bind <- function(part) {
    d <- do.call(rbind, lapply(out, `[[`, part))
    rownames(d) <- NULL
    d
  }
  structure(list(
    coefficients     = bind("coefficients"),
    fit              = bind("fit"),
    assumptions      = bind("assumptions"),
    models           = lapply(out, `[[`, "model"),
    vcov             = lapply(out, `[[`, "vcov"),
    stepwise_removed = removed,
    parameters       = list(y = y, confounders = confounders, indep = indep, crude = crude,
                            iterate = iterate, stepwise = stepwise, robust = robust,
                            add_vif = add_vif, normality_method = normality_method,
                            alpha_assumptions = alpha_assumptions)
  ), class = "run_linreg")
}


# ---- S3 methods ---------------------------------------------------------------

#' @export
print.run_linreg <- function(x, digits = 3L, ...) {
  pa <- x$parameters
  f  <- x$fit
  rnd <- function(d) {
    pc  <- names(d) == "p-value"
    num <- vapply(d, is.numeric, logical(1)) & !pc
    d[num] <- lapply(d[num], round, digits = digits)
    d[pc]  <- lapply(d[pc], function(p) vapply(p, .fmt_pval, character(1)))
    d
  }
  cat("=== run_linreg: Linear Regression (OLS) ===\n")
  cat(sprintf("  Outcome      : %s\n", pa$y))
  cat(sprintf("  Std. errors  : %s\n", if (pa$robust) "HC3 robust" else "OLS"))
  if (nrow(f) == 1L) {
    cat(sprintf("  Predictors   : %s (n = %d)\n", f$Model, f$N))
    cat(sprintf("  Fit          : R2 = %.3f, adjusted R2 = %.3f, F(%d, %d) = %.2f, p %s\n",
                f$R2, f[["Adjusted R2"]], f$df1, f$df2, f$F,
                if (f[["p-value"]] < 0.001) "< 0.001" else paste("=", .fmt_pval(f[["p-value"]]))))
    cat(sprintf("  Effect size  : f2 = %.3f; R2 is %s (%s)\n", f$f2, f$Magnitude,
                .es_source(f$Magnitude, "R2")))
    cat("\n-- Coefficients --\n")
    print(rnd(x$coefficients[names(x$coefficients) != "Model"]), row.names = FALSE)
  } else {
    cat(sprintf("  Models       : %d (%s)\n", nrow(f),
                if (pa$crude) "crude, one predictor each" else "every combination of 'indep'"))
    cat("\n-- Model fit --\n")
    print(rnd(f), row.names = FALSE)
    cat("\n-- Coefficients (intercepts omitted) --\n")
    cf <- x$coefficients[x$coefficients$Predictor != "(Intercept)", , drop = FALSE]
    print(rnd(cf[intersect(c("Model", "Predictor", "Estimate", "Std. beta", "95% CI lower",
                             "95% CI upper", "p-value", "Significance", "Partial f2", "Magnitude"),
                           names(cf))]), row.names = FALSE)
  }
  if (!is.null(x$stepwise_removed) && nrow(x$stepwise_removed))
    cat(sprintf("\nStepwise removal: %s\n", paste(sprintf("%s (VIF %.2f)", x$stepwise_removed$Removed,
                                                          x$stepwise_removed$VIF), collapse = ", ")))

  a <- x$assumptions
  cat("\n-- Assumption checks --\n")
  print(rnd(if (nrow(f) == 1L) a[names(a) != "Model"] else a[a$Decision != "OK", , drop = FALSE]),
        row.names = FALSE)
  advice <- c(
    Linearity = "consider transforming predictors or adding polynomial or spline terms",
    `Normality of residuals` = "large samples are robust to this; otherwise consider transforming the outcome",
    Homoscedasticity = if (pa$robust) "HC3 robust standard errors are already used" else
      "consider robust = TRUE (HC3 standard errors)",
    `Independence of residuals` = "only meaningful when rows are in time or collection order",
    Multicollinearity = "consider removing or combining predictors, or stepwise = TRUE",
    `Influential observations` = "inspect them with plot_linreg(); refit without them to see their effect"
  )
  flag <- unique(a$Check[a$Decision %in% c("VIOLATED", "CHECK")])
  if (length(flag)) cat("\n", paste0("  * ", flag, ": ", advice[flag], "\n"), sep = "")
  if (nrow(f) > 1L) cat("\nFull results: $coefficients, $fit, $assumptions\n")
  invisible(x)
}


# ---- internal helpers -----------------------------------------------------------

# One (G)VIF per predictor variable, named by the variable (NULL with fewer
# than two predictors or a rank-deficient model).
.lr_vif <- function(fit) {
  v <- tryCatch(car::vif(fit), error = function(e) NULL)
  if (is.null(v)) return(NULL)
  # GVIF^(1/Df) for factors with several dummies: on the scale of an ordinary
  # VIF, so one threshold suits every predictor (Fox and Monette, 1992)
  if (is.matrix(v)) v <- v[, "GVIF^(1/(2*Df))"]^2
  stats::setNames(as.numeric(v), gsub("`", "", names(v)))
}

# Coefficient, fit and assumption tables of one lm fit.
.lr_summarise <- function(fit, name, add_vif, robust, normality_method, alpha) {
  b_all <- stats::coef(fit)
  if (anyNA(b_all))
    warning(sprintf("Model '%s': %d aliased term(s) dropped (perfect collinearity): %s.", name,
                    sum(is.na(b_all)), paste(names(b_all)[is.na(b_all)], collapse = ", ")),
            call. = FALSE)
  b   <- b_all[!is.na(b_all)]
  dfr <- stats::df.residual(fit)
  V   <- if (robust) car::hccm(fit, type = "hc3") else stats::vcov(fit, complete = FALSE)
  se  <- sqrt(diag(V))
  tv  <- b / se
  p   <- 2 * stats::pt(-abs(tv), dfr)
  crit <- stats::qt(0.975, dfr)
  X   <- stats::model.matrix(fit)
  asg <- attr(X, "assign")[match(names(b), colnames(X))]
  X   <- X[, names(b), drop = FALSE]
  yv  <- stats::model.response(stats::model.frame(fit))
  tl  <- attr(stats::terms(fit), "term.labels")
  term <- c(NA, gsub("`", "", tl))[asg + 1L]        # predictor variable of each coefficient

  # Cohen's f2 of each term: F of dropping it (OLS) x its df / residual df
  d1 <- stats::drop1(fit, test = "F")
  f2 <- c(NA_real_, d1[tl, "F value"] * d1[tl, "Df"] / dfr)[asg + 1L]

  beta <- b * apply(X, 2, stats::sd) / stats::sd(yv)
  beta[asg == 0L] <- NA_real_
  coefs <- data.frame(
    Model = name, Predictor = gsub("`", "", names(b)), Estimate = unname(b),
    `Std. error` = unname(se), `Std. beta` = unname(beta), t = unname(tv),
    `p-value` = unname(p),
    Significance = ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))),
    `95% CI lower` = unname(b - crit * se), `95% CI upper` = unname(b + crit * se),
    `Partial f2` = f2, Magnitude = .es_label(f2, "f2"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  vif <- if (length(tl) >= 2L) .lr_vif(fit)
  if (add_vif) coefs$VIF <- if (is.null(vif)) NA_real_ else unname(vif[term])

  # Overall F: Wald test of all slopes with V (the usual F test when V is OLS)
  j  <- asg != 0L
  q  <- sum(j)
  Fm <- if (q) drop(crossprod(b[j], solve(V[j, j, drop = FALSE], b[j]))) / q else NA_real_
  s  <- summary(fit)
  r2 <- s$r.squared
  fit_row <- data.frame(
    Model = name, N = length(yv), R2 = r2, `Adjusted R2` = s$adj.r.squared, F = Fm,
    df1 = q, df2 = dfr, `p-value` = stats::pf(Fm, q, dfr, lower.tail = FALSE),
    f2 = r2 / (1 - r2), Magnitude = .es_label(r2, "R2"), `Residual SE` = s$sigma,
    AIC = stats::AIC(fit), BIC = stats::BIC(fit), check.names = FALSE, stringsAsFactors = FALSE
  )

  # ---- assumption checks ----------------------------------------------------
  e  <- stats::residuals(fit)
  n  <- length(e)
  fv <- stats::fitted(fit)
  # Ramsey's RESET: does fitted^2 add to the model? Not testable when fitted^2
  # is collinear with the predictors (all predictors categorical).
  X2 <- cbind(X, fv^2)
  reset <- if (qr(X2)$rank > ncol(X) && dfr > 1L) {
    rss2 <- sum(stats::lm.fit(X2, yv)$residuals^2)
    Fr <- (sum(e^2) - rss2) / (rss2 / (dfr - 1L))
    c(Fr, stats::pf(Fr, 1, dfr - 1L, lower.tail = FALSE))
  }
  nrm <- .check_normality(e, method = normality_method, alpha_normality = alpha)
  bp  <- tryCatch(car::ncvTest(fit), error = function(err) NULL)
  dw  <- sum(diff(e)^2) / sum(e^2)
  vmax <- if (is.null(vif)) NA_real_ else max(vif, na.rm = TRUE)
  cd  <- stats::cooks.distance(fit)
  cmax <- max(cd, na.rm = TRUE)
  n4  <- sum(cd > 4 / n, na.rm = TRUE)
  dec <- function(pv) if (is.na(pv)) "N/A" else if (pv < alpha) "VIOLATED" else "OK"

  checks <- data.frame(
    Model = name,
    check = c("Linearity", "Normality of residuals", "Homoscedasticity",
              "Independence of residuals", "Multicollinearity", "Influential observations"),
    result = c(
      if (is.null(reset)) "Not applicable: all predictors are categorical"
      else sprintf("Ramsey RESET: F(1, %d) = %.3f", dfr - 1L, reset[1]),
      nrm$method,
      if (is.null(bp)) "Breusch-Pagan test failed"
      else sprintf("Breusch-Pagan: chi-square(%d) = %.3f", as.integer(bp$Df), bp$ChiSquare),
      sprintf("Durbin-Watson d = %.3f", dw),
      if (is.na(vmax)) "Not applicable: one predictor" else sprintf("Max VIF = %.2f", vmax),
      sprintf("Max Cook's D = %.3f; %d of %d above 4/n", cmax, n4, n)
    ),
    p_value = c(if (is.null(reset)) NA_real_ else reset[2], nrm$p_value,
                if (is.null(bp)) NA_real_ else bp$p, NA, NA, NA),
    stringsAsFactors = FALSE
  )
  checks$decision <- c(
    dec(checks$p_value[1]), dec(checks$p_value[2]), dec(checks$p_value[3]),
    if (dw < 1.5 || dw > 2.5) "CHECK" else "OK",
    if (is.na(vmax)) "N/A" else if (vmax >= 5) "VIOLATED" else "OK",
    if (cmax > 1) "VIOLATED" else if (n4 > 0L) "CHECK" else "OK"
  )

  list(coefficients = coefs, fit = fit_row, assumptions = .report_names(checks),
       model = fit, vcov = V)
}
