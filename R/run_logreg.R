#' @title Perform Binary Logistic Regression (Standard or Firth-Corrected) with Iterative Feature Combinations
#'
#' @description
#' A robust wrapper for \code{\link[stats]{glm}} (standard logistic regression) and
#' \code{\link[logistf]{logistf}} (Firth's bias-reduced penalized-likelihood logistic regression)
#' that performs binary logistic regression. It automatically handles column names with spaces,
#' computes advanced model fit metrics, maps specific reference categories, removes specified
#' categories from predictor variables, and optionally iterates through all possible combinations
#' of independent variables. When \code{apply_firth = TRUE}, Firth's correction is applied
#' selectively - only to models where at least one predictor-outcome cross-tabulation contains a
#' zero cell, which is the primary condition warranting penalized likelihood. A column in the
#' output indicates whether Firth's correction was applied to each model. Output is formatted as
#' a clean data frame.
#'
#' When \code{crude = TRUE}, a separate simple logistic regression is fitted for each variable
#' in \code{indep} against \code{y}, producing unadjusted (crude) odds ratios. Results are
#' stacked into a single tidy data frame. The \code{confounders} and \code{iterate} arguments
#' are ignored in this mode.
#'
#' @param x A data frame, matrix, or tibble containing the dataset.
#' @param y A string specifying the valid, categorical column name in \code{x} to be used as the dependent variable.
#' @param confounders A character vector of valid column names in \code{x} to be used as confounding factors.
#'   Ignored when \code{crude = TRUE} (a warning is emitted). A column also in \code{indep}
#'   stays a predictor only (with a warning). Default is \code{NULL}.
#' @param indep A character vector of valid column names in \code{x} to be used as independent variables.
#'   When \code{crude = TRUE}, each variable is modelled individually against \code{y}.
#'   Default is \code{NULL}.
#' @param ref A string specifying the valid category of \code{y} to be used as the reference category.
#' @param ref_levels A list of two-sided formulas mapping categorical predictor column names to their
#'   desired reference categories. The left-hand side must be a valid column name of \code{x} (quoted
#'   as a string), and the right-hand side must be a valid category of that column
#'   (e.g., \code{list("Sex" ~ "Female", "District" ~ "North")}). Applied in both standard and
#'   crude modes. Default is \code{NULL}.
#' @param remove A list of two-sided formulas specifying categories to drop from predictor variables
#'   before analysis. The left-hand side must be a valid column name of \code{x} (quoted as a string),
#'   and the right-hand side must be a valid category of that column to be removed. Multiple mappings
#'   may target the same column to remove multiple categories
#'   (e.g., \code{list("Sex" ~ "Unknown", "District" ~ "Other")}). Applied in both standard and
#'   crude modes. Default is \code{NULL}.
#' @param exclude A character vector of categories in \code{y} to drop before analysis. Applied in
#'   both standard and crude modes. Default is \code{NULL}.
#' @param iterate Logical; if \code{FALSE} (default), combines \code{confounders} and \code{indep}
#'   into a single model. If \code{TRUE}, fits separate models for all possible combinations of
#'   \code{indep} added to \code{confounders}. Ignored when \code{crude = TRUE}.
#' @param crude Logical; if \code{TRUE}, fits a separate simple (unadjusted) logistic regression
#'   for each variable in \code{indep} against \code{y}, producing crude odds ratios. Results are
#'   stacked into a single tidy data frame with the same column structure as the standard output.
#'   \code{confounders} and \code{iterate} are ignored in this mode (a warning is emitted if
#'   \code{confounders} is non-\code{NULL}). All other parameters (\code{ref}, \code{ref_levels},
#'   \code{remove}, \code{exclude}, \code{add_vif}, \code{apply_firth},
#'   \code{force_apply_firth}) remain applicable. Default is \code{FALSE}.
#' @param add_vif Logical; if \code{TRUE} (default), adds Variance Inflation Factor (VIF) values
#'   to the output. VIFs are computed via \code{car::vif()}: the usual VIF, or for a categorical
#'   predictor with more than one dummy \eqn{GVIF^{1/df}} (see Details).
#'   Note that VIF is computed from a standard \code{glm()} fit even when Firth's correction is
#'   applied, as \code{car::vif()} does not support \code{logistf} objects. In crude mode,
#'   VIF is not meaningful for simple (one-predictor) models and will be \code{NA} throughout.
#' @param apply_firth Logical; if \code{TRUE} (default), Firth's bias-reduced penalized-likelihood
#'   logistic regression (\code{logistf::logistf()}) is applied \emph{selectively} - only to models
#'   where at least one predictor variable has a zero cell count in its cross-tabulation with the
#'   outcome, or where the standard \code{glm()} fit shows separation (fitted probabilities of 0
#'   or 1, or no convergence; e.g. a continuous predictor that perfectly splits the outcome). Other
#'   models are fitted using standard \code{glm()} regardless of this setting. A logical column \code{Firth Corrected} is added to the output indicating whether
#'   Firth's correction was applied to each model. Applicable in both standard and crude modes.
#' @param force_apply_firth Logical; if \code{TRUE} (default \code{FALSE}), overrides the dynamic
#'   zero-cell detection of \code{apply_firth} and applies Firth's correction to \emph{all} models
#'   regardless of whether zero cells are present. Ignored if \code{apply_firth = FALSE}.
#'   Applicable in both standard and crude modes.
#' @param firth_control Optional \code{\link[logistf]{logistf.control}} object passed through to
#'   \code{logistf()}'s \code{control} argument, governing the iterative fitting algorithm (e.g.
#'   \code{logistf::logistf.control(maxit = 200)}). Use this when a Firth-corrected model reports
#'   "Maximum number of iterations ... exceeded" for the main fit. Ignored for \code{glm()} models
#'   and when no model in the run requires Firth's correction. Default is \code{NULL} (logistf's
#'   own default control).
#' @param firth_plcontrol Optional \code{\link[logistf]{logistf.control}} object (despite the name,
#'   built the same way as \code{firth_control}) passed through to \code{logistf()}'s
#'   \code{plcontrol} argument, governing convergence of the profile-likelihood confidence
#'   intervals. Use this when a Firth-corrected model reports "Nonconverged PL confidence limits".
#'   Default is \code{NULL} (logistf's own default control).
#' @param stepwise Logical; if \code{TRUE} (default \code{FALSE}), performs VIF-based backward
#'   elimination on \code{indep} before the final model is fitted. At each step, a VIF is computed
#'   per variable (via a parallel \code{glm()} fit, one value per variable rather than per dummy
#'   level of a factor) for the current \code{confounders + indep} set; if any \code{indep}
#'   variable has \code{VIF >= 5}, the \code{step_n} variable(s) with the highest VIF are dropped
#'   and the process repeats. It stops once no remaining \code{indep} variable has \code{VIF >= 5},
#'   or when only one \code{indep} variable remains (VIF is undefined for a single predictor).
#'   \code{confounders} are never removed. Mutually exclusive with \code{iterate} (an error is
#'   raised if both are \code{TRUE}) and ignored (with a warning) when \code{crude = TRUE}. Forces
#'   \code{add_vif = TRUE} if it was set to \code{FALSE}.
#' @param step_n A positive integer (default \code{1}), at most \code{length(indep) + length(confounders)},
#'   giving how many high-VIF \code{indep} variables are removed per step when \code{stepwise = TRUE}.
#'   Ignored otherwise.
#' @param verbose Logical; if \code{TRUE} (default \code{FALSE}), prints progress messages via
#'   \code{message()}. When \code{iterate = TRUE}, a running \code{X/Y} counter (completed
#'   combinations out of the total) is printed as each combination finishes fitting. When
#'   \code{iterate = FALSE} (and \code{crude = FALSE}), a single message reports the number of
#'   observations used and whether Firth's correction was applied to the base model.
#'
#' @details
#' \strong{Crude odds ratios (\code{crude = TRUE}):} Each variable in \code{indep} is fitted in
#' a separate simple logistic regression model with \code{y} as the only outcome and no
#' covariates, yielding unadjusted (crude) odds ratios. All preprocessing steps - category
#' exclusion (\code{exclude}), predictor category removal (\code{remove}), dependent variable
#' releveling (\code{ref}), and predictor releveling (\code{ref_levels}) - are applied before
#' each model is fitted. The results are stacked row-wise into a single tidy data frame. Each
#' variable's rows are separated by a blank spacer row to visually group the predictors.
#' Inline model-fit metrics (Deviance, AIC, BIC, and R2 measures) are placed in the first row
#' of each variable's block (aligned with its intercept row), and \code{NA} elsewhere. Because
#' each model contains only one predictor, VIF is not meaningful and the \code{VIF} column
#' will be \code{NA} for all rows. \code{confounders} and \code{iterate} are silently ignored
#' after emitting a warning.
#'
#' When \code{iterate = TRUE}, the function generates all possible combinations (the power set)
#' of the \code{indep} vector. For example, if \code{indep = c("A", "B", "C")}, the combinations
#' evaluated alongside \code{confounders} will be: \code{A}, \code{B}, \code{C}, \code{A+B},
#' \code{A+C}, \code{B+C}, and \code{A+B+C}. Every model uses the rows complete for \code{y},
#' the \code{confounders} and all of \code{indep}, so that their AIC, BIC and R2 are comparable.
#'
#' \strong{Firth's correction (\code{apply_firth}):} Firth's penalized-likelihood method
#' (\code{logistf::logistf()}) addresses the monotone likelihood problem caused by complete or
#' quasi-complete separation, which arises when a predictor level perfectly predicts one outcome
#' group - typically evidenced by a zero cell in the cross-tabulation. When \code{apply_firth = TRUE},
#' the function checks each model's predictors against the outcome for zero cells, and checks the
#' \code{glm()} fit for separation (fitted probabilities of 0 or 1, or no convergence). If either is found,
#' \code{logistf()} is used in place of \code{glm()} for that model. If \code{force_apply_firth = TRUE},
#' this check is skipped and all models are fitted with \code{logistf()}. The \code{Firth Corrected}
#' column in the output records which models received the correction. Note that Firth-corrected
#' models report profile likelihood confidence intervals rather than Wald intervals, consistent with
#' \code{logistf}'s default behavior.
#'
#' \strong{Category removal (\code{remove}):} Rows where the specified predictor variable equals
#' the given category are dropped from \code{x} before any model is fitted. This is applied after
#' \code{exclude} but before factor releveling. Multiple formulas targeting the same column are
#' each applied in sequence, allowing several categories to be removed from one variable.
#'
#' \strong{Aliased coefficients:} When standard \code{glm()} cannot estimate a coefficient because
#' of perfect collinearity among the predictors (e.g. a factor level that occurs only together
#' with a level of another predictor), it sets that coefficient to \code{NA}. \code{summary()}
#' silently omits these aliased rows while \code{confint.default()} retains them, causing a
#' row-count mismatch. \code{\link{run_logreg}()} detects this automatically, aligns both objects to
#' their shared row names, and emits a warning naming every dropped aliased term. This situation
#' is largely avoided when \code{apply_firth = TRUE} since such models will be routed to
#' \code{logistf()} instead.
#'
#' \strong{VIF computation:} This function uses \code{car::vif()}. For categorical predictors
#' with more than one degree of freedom, \code{car::vif()} returns the generalized VIF (GVIF) and
#' its degree-of-freedom-adjusted form \eqn{GVIF^{1/(2\cdot df)}} (Fox and Monette, 1992). The
#' value stored in the \code{VIF} column is the square of the latter, \eqn{GVIF^{1/df}}, which is
#' on the scale of an ordinary VIF (and equals it for continuous and binary predictors), so the
#' threshold of 5 used by \code{stepwise} and \code{vif_filtered_Tables} suits every predictor;
#' the raw GVIF grows with the number of levels of a factor. Because \code{car::vif()} does not support \code{logistf} objects, VIF for
#' Firth-corrected models is computed from a parallel standard \code{glm()} fit on the same
#' formula and data.
#'
#' \strong{Odds ratio magnitude:} The \code{Magnitude} column labels the odds ratio of each
#' categorical predictor (a factor, character or logical column, or a numeric column with two
#' values) with the benchmarks of Chen, Cohen and Chen (2010), as used by the \pkg{sampsizer}
#' package: 1.68 small, 3.47 medium, 6.71 large, with odds ratios below 1 inverted (so 0.5 is
#' read as 2). A value within 1% of a benchmark takes its name, a value between two is
#' labelled with both (e.g. \code{"small-to-medium"}), and a value below 1.68 is
#' \code{"below small"}. Continuous predictors get \code{NA}: their odds ratio is per unit,
#' so its size depends on the unit (per year or per decade of age).
#'
#' \strong{Significance codes:} The \code{Significance} column uses the conventional scheme:
#' \code{***} if \eqn{p < .001}, \code{**} if \eqn{p < .01}, \code{*} if \eqn{p < .05},
#' and blank otherwise.
#'
#' \strong{Inline model metrics:} Model-fit statistics (Deviance, AIC, BIC, McFadden R2,
#' CoxSnell R2, Nagelkerke R2, Tjur R2, Firth Corrected) are appended as additional columns to
#' the right of the \code{VIF} column. Values are placed only in the first row of each model
#' block (aligned with the intercept); all subsequent rows contain \code{NA} for these columns.
#'
#' @return
#' If \code{crude = TRUE}, returns a single tidy data frame with rows for all \code{indep}
#' variables stacked sequentially (separated by blank spacer rows). Columns: Predictor, Log Odds,
#' Std. error, p-value, Significance, OR, 95% CI Low, 95% CI High, Magnitude, VIF (all \code{NA}),
#' Deviance, AIC, BIC, McFadden R2, CoxSnell R2, Nagelkerke R2, Tjur R2, Firth Corrected.
#' Inline model metrics are placed in the first (intercept) row of each variable's block.
#'
#' If \code{crude = FALSE} and \code{iterate = FALSE}, returns a data frame containing Predictor,
#' Log Odds, Std. error, p-value, Significance, OR, 95% CIs, Magnitude, VIF, and inline model metrics
#' (Deviance, AIC, BIC, McFadden R2, CoxSnell R2, Nagelkerke R2, Tjur R2, Firth Corrected) in
#' the first row. Model metrics are also attached as \code{attr(result, "model_metrics")}. When
#' \code{stepwise = TRUE}, the variables removed at each step (and their triggering VIF) are
#' additionally attached as \code{attr(result, "stepwise_removed")}.
#'
#' If \code{crude = FALSE} and \code{iterate = TRUE}, returns a named list containing:
#' \describe{
#'   \item{Tables}{A named list of result data frames, each with inline model metrics in row 1.}
#'   \item{Metrics}{A data frame comparing model metrics across all combinations.}
#'   \item{filtered_Tables}{A subset of \code{Tables} excluding only models where \emph{all}
#'     non-intercept \code{95\% CI Low} values or \emph{all} non-intercept \code{95\% CI High}
#'     values are \code{Inf}.}
#'   \item{p_filtered_Tables}{A subset of \code{filtered_Tables} retaining only models where at
#'     least one non-intercept \code{p-value} is less than .05.}
#'   \item{vif_filtered_Tables}{A subset of \code{p_filtered_Tables} retaining only models where
#'     all non-\code{NA} VIF values are less than 5, ensuring no violation of multicollinearity.}
#' }
#'
#' @examples
#' d <- mtcars
#' d$am <- factor(d$am, labels = c("auto", "manual"))
#' d$vs <- factor(d$vs, labels = c("V", "S"))
#'
#' fit <- run_logreg(d, y = "am", confounders = "wt", indep = "hp", ref = "auto")
#' fit
#' attr(fit, "model_metrics")
#'
#' run_logreg(d, y = "am", indep = c("wt", "hp", "vs"), ref = "auto",
#'            ref_levels = list("vs" ~ "V"), crude = TRUE)
#' @author John Lennon L. Calorio
#'
#' @note
#' Data needed. Every model type (standard, \code{crude}, \code{iterate},
#' \code{stepwise}) takes the same layout.
#'
#' | **Input** | **Form needed** |
#' |---|---|
#' | Rows | One per subject (independent observations) |
#' | `y` | Two categories after `exclude`; `ref` names the reference (non-event) |
#' | Numeric predictors | Enter as they are: the odds ratio per unit |
#' | Categorical predictors | Factor, character or logical; reference: first level or `ref_levels` |
#' | Zero cells, separation | Fitted with Firth's correction (`apply_firth = TRUE`) |
#'
#' \code{y} may be a factor, character, logical or 0/1 column. Repeated
#' measurements of the same subjects need [run_gee()] (binomial).
#'
#' @references
#' Chen H, Cohen P, Chen S (2010). How big is a big odds ratio? Interpreting the magnitudes of
#' odds ratios in epidemiological studies. \emph{Communications in Statistics - Simulation and
#' Computation}, 39(4), 860-864. \doi{10.1080/03610911003650383}
#'
#' Fox J, Monette G (1992). Generalized collinearity diagnostics. \emph{Journal
#'   of the American Statistical Association}, 87(417), 178-183.
#'   \doi{10.1080/01621459.1992.10475190}
#'
#' Fox J, Weisberg S (2019). \emph{An R Companion to Applied Regression}, 3rd ed. Sage.
#'
#' Firth D (1993). "Bias reduction of maximum likelihood estimates." \emph{Biometrika}, 80(1),
#' 27-38. \doi{10.1093/biomet/80.1.27}
#'
#' Heinze G, Schemper M (2002). "A solution to the problem of separation in logistic regression."
#' \emph{Statistics in Medicine}, 21(16), 2409-2419. \doi{10.1002/sim.1047}
#'
#' Heinze G, Ploner M, Jiricka L, Steuer A (2024). \emph{logistf: Firth's Bias-Reduced Logistic
#' Regression}. R package. \url{https://CRAN.R-project.org/package=logistf}
#'
#' Lüdecke D, Ben-Shachar MS, Patil I, Waggoner P, Makowski D (2021). "performance: An R Package
#' for Assessment, Comparison and Testing of Statistical Models." \emph{Journal of Open Source Software},
#' 6(60), 3139. \doi{10.21105/joss.03139}
#'
#' @export
run_logreg <- function(x, y, confounders = NULL, indep = NULL, ref, ref_levels = NULL,
                       remove = NULL, exclude = NULL, iterate = FALSE, crude = FALSE,
                       add_vif = TRUE, apply_firth = TRUE, force_apply_firth = FALSE,
                       firth_control = NULL, firth_plcontrol = NULL,
                       stepwise = FALSE, step_n = 1L,
                       verbose = FALSE) {

  # --- Integration with run_DIpreprocess ---
  if (.is_di(x)) {
    di <- .di_unpack(x)
    # QC samples are not study samples: drop them
    keep <- !(as.character(di$metadata[[di$group]]) %in% di$qc)
    x <- cbind(di$metadata, di$data)[keep, , drop = FALSE]
  }
  if (is.matrix(x)) x <- as.data.frame(x)

  # ---------------------------------------------------------------------------
  # 1. Error Handling & Input Validation
  # ---------------------------------------------------------------------------
  if (!is.data.frame(x)) stop("'x' must be a data frame, matrix, or tibble.")
  x <- as.data.frame(x)

  if (!(y %in% names(x))) stop(sprintf("Dependent variable '%s' not found in data.", y))

  if (crude) {
    if (is.null(indep)) {
      stop("'indep' must be specified when 'crude = TRUE'.")
    }
    if (!is.null(confounders)) {
      warning(
        "'confounders' is ignored when 'crude = TRUE'. ",
        "Crude models are unadjusted (simple) regressions for each variable in 'indep'.",
        call. = FALSE
      )
    }
    if (iterate) {
      warning(
        "'iterate' is ignored when 'crude = TRUE'.",
        call. = FALSE
      )
    }
    if (stepwise) {
      warning(
        "'stepwise' is ignored when 'crude = TRUE'. ",
        "Crude models have a single predictor each, so VIF-based removal does not apply.",
        call. = FALSE
      )
    }
  } else {
    if (is.null(confounders) && is.null(indep)) {
      stop("Both 'confounders' and 'indep' cannot be NULL at the same time.")
    }
  }

  if (!crude) confounders <- .split_confounders(confounders, indep)
  all_vars <- c(confounders, indep)
  missing_vars <- setdiff(all_vars, names(x))
  if (length(missing_vars) > 0) {
    stop(sprintf("Predictors not found in data: %s", paste(missing_vars, collapse = ", ")))
  }

  if (!crude && stepwise) {
    if (iterate) {
      stop("'stepwise' and 'iterate' cannot both be TRUE; choose one variable-selection strategy.")
    }
    if (is.null(indep) || length(indep) == 0) {
      stop("'stepwise = TRUE' requires 'indep' variables to be specified (confounders are never removed).")
    }
    if (!is.numeric(step_n) || length(step_n) != 1L || is.na(step_n) ||
        step_n != as.integer(step_n) || step_n < 1L) {
      stop("'step_n' must be a single positive integer.")
    }
    step_n <- as.integer(step_n)
    if (step_n > length(all_vars)) {
      stop(sprintf(
        "'step_n' (%d) cannot exceed the number of variables in 'indep' + 'confounders' (%d).",
        step_n, length(all_vars)
      ))
    }
    if (!add_vif) {
      message("Note: 'add_vif' forced to TRUE because 'stepwise = TRUE' relies on VIF diagnostics.")
      add_vif <- TRUE
    }
  }

  # ---------------------------------------------------------------------------
  # 2. Data Preparation
  # ---------------------------------------------------------------------------

  # Drop specified categories from the dependent variable
  if (!is.null(exclude)) {
    x <- x[!x[[y]] %in% exclude, , drop = FALSE]
  }

  # Drop specified categories from predictor variables via 'remove'
  x <- .apply_level_maps(x, remove, "remove")

  # Factorize and set reference level for dependent variable
  x[[y]] <- as.factor(x[[y]])
  valid_levels <- levels(x[[y]])

  if (!(ref %in% valid_levels)) {
    stop(sprintf("Reference category '%s' not found in '%s'.", ref, y))
  }
  if (length(valid_levels) != 2) {
    stop(sprintf(
      "Dependent variable '%s' must have exactly 2 categories after exclusions.", y
    ))
  }
  x[[y]] <- stats::relevel(x[[y]], ref = ref)

  # Apply reference levels to predictor variables
  x <- .apply_level_maps(x, ref_levels, "ref_levels")

  # ---------------------------------------------------------------------------
  # Helper: wrap column names in backticks for safe formula building
  # ---------------------------------------------------------------------------
  wrap_backticks <- function(vars) {
    if (is.null(vars) || length(vars) == 0) return(NULL)
    paste0("`", vars, "`")
  }

  # ---------------------------------------------------------------------------
  # Helper: significance stars from p-value
  # ---------------------------------------------------------------------------
  sig_stars <- function(p) {
    ifelse(p < .001, "***",
      ifelse(p < .01, "**",
        ifelse(p < .05, "*", "")))
  }

  # ---------------------------------------------------------------------------
  # Helper: detect zero cells between a set of predictors and the outcome.
  # ---------------------------------------------------------------------------
  has_zero_cells <- function(pred_vars, data, y_var) {
    for (v in pred_vars) {
      col <- data[[v]]
      # ponytail: numeric 0/1-coded indicator columns (common for yes/no clinical
      # flags) are categorical in spirit; without this branch a numeric binary
      # predictor with a zero cell silently skips Firth detection.
      is_binary_numeric <- is.numeric(col) && length(unique(col[!is.na(col)])) <= 2L
      if (is.factor(col) || is.character(col) || is_binary_numeric) {
        tbl <- table(col, data[[y_var]], useNA = "no")
        if (any(tbl == 0L)) return(TRUE)
      }
    }
    FALSE
  }

  # ---------------------------------------------------------------------------
  # Helper: extract model-fit metrics into a one-row data frame.
  # ---------------------------------------------------------------------------
  get_metrics <- function(model, model_name, firth_used) {
    n_obs <- tryCatch(as.numeric(stats::nobs(model)), error = function(e) NA_real_)

    extract_num <- function(val) {
      if (is.null(val) || length(val) == 0) return(NA_real_)
      as.numeric(val[[1]])
    }

    if (inherits(model, "logistf")) {
      # logistf has no logLik method; derive metrics directly from stored slots.
      # ponytail: R2 values use Firth penalized log-likelihoods, not directly
      #   comparable to glm R2; upgrade path is a logLik.logistf S3 method.
      ll_null      <- model$loglik[1]
      ll_fit       <- model$loglik[2]
      k            <- length(model$coefficients)
      deviance_val <- -2 * ll_fit
      aic_val      <- deviance_val + 2 * k
      bic_val      <- deviance_val + log(model$n) * k
      r2_cs_val    <- 1 - exp(2 * (ll_null - ll_fit) / model$n)
      r2_max       <- 1 - exp(2 * ll_null / model$n)
      r2_mcf_val   <- 1 - ll_fit / ll_null
      r2_nag_val   <- if (isTRUE(r2_max != 0)) r2_cs_val / r2_max else NA_real_
      r2_tjr_val   <- tryCatch(
        as.numeric(performance::r2_tjur(model)[[1]]),
        error = function(e) NA_real_
      )
    } else {
      suppressWarnings({
        r2_mcf <- tryCatch(performance::r2_mcfadden(model),   error = function(e) list(NA_real_))
        r2_cs  <- tryCatch(performance::r2_coxsnell(model),   error = function(e) list(NA_real_))
        r2_nag <- tryCatch(performance::r2_nagelkerke(model), error = function(e) list(NA_real_))
        r2_tjr <- tryCatch(performance::r2_tjur(model),       error = function(e) list(NA_real_))
      })
      r2_mcf_val   <- extract_num(r2_mcf)
      r2_cs_val    <- extract_num(r2_cs)
      r2_nag_val   <- extract_num(r2_nag)
      r2_tjr_val   <- extract_num(r2_tjr)
      deviance_val <- tryCatch(as.numeric(model$deviance), error = function(e) NA_real_)
      if (is.null(deviance_val) || length(deviance_val) == 0) deviance_val <- NA_real_
      aic_val      <- tryCatch(as.numeric(stats::AIC(model)), error = function(e) NA_real_)
      bic_val      <- tryCatch(as.numeric(stats::BIC(model)), error = function(e) NA_real_)
    }

    data.frame(
      Model              = model_name,
      N                  = n_obs,
      Deviance           = deviance_val,
      AIC                = aic_val,
      BIC                = bic_val,
      `McFadden R2`      = r2_mcf_val,
      `CoxSnell R2`      = r2_cs_val,
      `Nagelkerke R2`    = r2_nag_val,
      `Tjur R2`          = r2_tjr_val,
      `Firth Corrected`  = firth_used,
      stringsAsFactors   = FALSE,
      check.names        = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Helper: append inline metric columns to a result table.
  # Metric values are placed only in row 1 (intercept row); all other rows
  # receive NA. The Model and N columns from the metrics row are intentionally
  # excluded — only the fit statistics are appended.
  # ---------------------------------------------------------------------------
  append_metrics <- function(tbl, metrics_row) {
    metric_cols <- c("Deviance", "AIC", "BIC",
                     "McFadden R2", "CoxSnell R2", "Nagelkerke R2",
                     "Tjur R2", "Firth Corrected")

    n_rows <- nrow(tbl)

    for (col in metric_cols) {
      val <- metrics_row[[col]]

      if (is.logical(val)) {
        tbl[[col]] <- NA
        tbl[[col]] <- as.logical(tbl[[col]])
      } else {
        tbl[[col]] <- NA_real_
      }

      tbl[[col]][1] <- val
    }

    tbl
  }

  # ---------------------------------------------------------------------------
  # Helper: build the result table from a fitted model (glm or logistf).
  # ---------------------------------------------------------------------------
  build_table <- function(mod, combo_name = NULL, pred_vars, data, firth_used) {

    is_firth <- inherits(mod, "logistf")

    if (is_firth) {
      coef_est <- mod$coefficients
      ci_low   <- exp(mod$ci.lower)
      ci_high  <- exp(mod$ci.upper)
      p_vals   <- mod$prob
      std_err  <- sqrt(diag(mod$var))
      terms_used <- names(coef_est)

      res_df <- data.frame(
        Predictor    = terms_used,
        `Log Odds`   = as.numeric(coef_est),
        `Std. error`  = as.numeric(std_err),
        `p-value`    = as.numeric(p_vals),
        Significance = sig_stars(as.numeric(p_vals)),
        OR           = exp(as.numeric(coef_est)),
        `95% CI lower` = as.numeric(ci_low),
        `95% CI upper`= as.numeric(ci_high),
        stringsAsFactors = FALSE,
        check.names  = FALSE
      )

    } else {
      coefs <- summary(mod)$coefficients
      ci    <- suppressMessages(stats::confint.default(mod))

      # --- Aliasing fix -------------------------------------------------------
      shared_rows   <- intersect(rownames(coefs), rownames(ci))
      aliased_terms <- setdiff(rownames(ci), rownames(coefs))

      if (length(aliased_terms) > 0) {
        model_label <- if (!is.null(combo_name)) sprintf(" [Model: %s]", combo_name) else ""
        warning(
          sprintf(
            "%d aliased term(s)%s detected and excluded from output due to ",
            length(aliased_terms), model_label
          ),
          "perfect collinearity among the predictors. ",
          "Excluded term(s): ", paste(aliased_terms, collapse = ", "), ".",
          call. = FALSE
        )
        coefs <- coefs[shared_rows, , drop = FALSE]
        ci    <- ci[shared_rows,    , drop = FALSE]
      }
      # ------------------------------------------------------------------------

      res_df <- data.frame(
        Predictor    = rownames(coefs),
        `Log Odds`   = coefs[, "Estimate"],
        `Std. error`  = coefs[, "Std. Error"],
        `p-value`    = coefs[, "Pr(>|z|)"],
        Significance = sig_stars(coefs[, "Pr(>|z|)"]),
        OR           = exp(coefs[, "Estimate"]),
        `95% CI lower` = exp(ci[, 1]),
        `95% CI upper`= exp(ci[, 2]),
        stringsAsFactors = FALSE,
        check.names  = FALSE
      )
    }

    # --- OR magnitude (Chen et al., 2010) --------------------------------------
    # Only for categorical predictors (factor, character, logical, or a numeric
    # with two values): a continuous predictor's OR is per unit, so its size
    # depends on the unit chosen.
    form   <- stats::formula(mod)
    mm     <- stats::model.matrix(form, data)
    labs   <- gsub("`", "", attr(stats::terms(form), "term.labels"))
    term_i <- attr(mm, "assign")[match(res_df$Predictor, colnames(mm))]
    var_i  <- labs[replace(term_i, term_i %in% 0L, NA)]
    is_cat <- vapply(var_i, function(v) {
      col <- if (is.na(v)) NULL else data[[v]]
      !is.null(col) && (!is.numeric(col) || length(unique(col[!is.na(col)])) <= 2L)
    }, logical(1))
    res_df$Magnitude <- ifelse(is_cat, .es_label(res_df$OR, "or"), NA_character_)

    # --- VIF ------------------------------------------------------------------
    if (add_vif) {
      res_df$VIF <- NA_real_

      # VIF requires >= 2 predictors; single-predictor models (crude mode) will
      # always produce NA without attempting a car::vif() call.
      if (length(pred_vars) >= 2) {
        vif_mod <- if (is_firth) {
          tryCatch(
            stats::glm(mod$formula, data = data, family = stats::binomial(link = "logit")),
            error = function(e) NULL
          )
        } else {
          mod
        }

        if (!is.null(vif_mod)) {
          tryCatch({
            vif_raw <- car::vif(vif_mod)

            if (is.matrix(vif_raw)) {
              vif_vec <- setNames(vif_raw[, "GVIF^(1/(2*Df))"]^2, rownames(vif_raw))
            } else {
              vif_vec <- vif_raw
            }

            mm          <- stats::model.matrix(vif_mod)
            assign_idx  <- attr(mm, "assign")
            term_labels <- attr(stats::terms(vif_mod), "term.labels")

            clean_labels    <- gsub("`", "", term_labels)
            clean_vif_names <- gsub("`", "", names(vif_vec))

            for (i in seq_len(nrow(res_df))) {
              cname <- res_df$Predictor[i]
              if (cname == "(Intercept)") next

              mm_col_idx <- match(cname, colnames(mm))
              if (is.na(mm_col_idx)) next

              t_idx <- assign_idx[mm_col_idx]
              if (t_idx == 0) next

              actual_label <- clean_labels[t_idx]
              v_idx        <- match(actual_label, clean_vif_names)

              if (!is.na(v_idx)) res_df$VIF[i] <- vif_vec[v_idx]
            }
          }, error = function(e) {
            warning(
              "Could not compute VIF for model with predictors [",
              paste(pred_vars, collapse = ", "), "]. ",
              "Perfect multicollinearity or a rank-deficient model matrix is likely. ",
              "Consider removing or combining collinear predictors.",
              call. = FALSE
            )
          })
        }
      }
    }
    # --------------------------------------------------------------------------

    rownames(res_df) <- NULL
    return(res_df)
  }

  # ---------------------------------------------------------------------------
  # Helper: one VIF value per (whole) predictor variable, keyed by the plain
  # variable name -- unlike build_table()'s per-coefficient VIF, this collapses
  # multi-level factors to a single value so stepwise removal can rank variables
  # rather than dummy levels. Always fit via glm() (car::vif() doesn't support
  # logistf), mirroring the Firth VIF fallback already used elsewhere.
  # ---------------------------------------------------------------------------
  compute_variable_vif <- function(pred_vars, data) {
    na_out <- stats::setNames(rep(NA_real_, length(pred_vars)), pred_vars)
    if (length(pred_vars) < 2) return(na_out)

    form_str <- paste0("`", y, "` ~ ", paste(wrap_backticks(pred_vars), collapse = " + "))
    vmod <- tryCatch(
      stats::glm(stats::as.formula(form_str), data = data, family = stats::binomial(link = "logit")),
      error = function(e) NULL
    )
    if (is.null(vmod)) return(na_out)

    vif_raw <- tryCatch(car::vif(vmod), error = function(e) NULL)
    if (is.null(vif_raw)) return(na_out)

    vif_vec <- if (is.matrix(vif_raw)) {
      stats::setNames(vif_raw[, "GVIF^(1/(2*Df))"]^2, rownames(vif_raw))
    } else {
      vif_raw
    }
    names(vif_vec) <- gsub("`", "", names(vif_vec))

    matched <- intersect(pred_vars, names(vif_vec))
    na_out[matched] <- vif_vec[matched]
    na_out
  }

  # ---------------------------------------------------------------------------
  # Helper: fit a single model (glm or logistf).
  # ---------------------------------------------------------------------------
  fit_model <- function(form_str, pred_vars, data, combo_name) {
    use_firth <- FALSE

    degenerate <- vapply(pred_vars, function(v) {
      col <- data[[v]]
      if (is.factor(col) || is.character(col) || is.numeric(col)) {
        length(unique(col[!is.na(col)])) < 2L
      } else {
        FALSE
      }
    }, logical(1))

    if (any(degenerate)) {
      bad <- pred_vars[degenerate]
      warning(
        sprintf(
          "Model '%s' skipped. The following predictor(s) have fewer than ",
          combo_name
        ),
        "2 unique levels in the working data and cannot be used in regression: ",
        paste(bad, collapse = ", "), ".",
        call. = FALSE
      )
      return(list(mod = NULL, firth_used = FALSE))
    }

    if (apply_firth) {
      use_firth <- force_apply_firth || has_zero_cells(pred_vars, data, y)
      # A continuous predictor can also separate the outcome (no zero cell to
      # find): glm() then pushes fitted probabilities to 0/1 or fails to converge.
      if (!use_firth) {
        g <- tryCatch(suppressWarnings(stats::glm(stats::as.formula(form_str), data = data,
                                                  family = stats::binomial(link = "logit"))),
                      error = function(e) NULL)
        use_firth <- !is.null(g) && (!isTRUE(g$converged) ||
                                       any(g$fitted.values < 1e-8 | g$fitted.values > 1 - 1e-8))
      }
    }

    if (use_firth) {
      logistf_args <- list(formula = stats::as.formula(form_str), data = data)
      if (!is.null(firth_control))   logistf_args$control   <- firth_control
      if (!is.null(firth_plcontrol)) logistf_args$plcontrol <- firth_plcontrol

      mod <- tryCatch(
        do.call(logistf::logistf, logistf_args),
        error = function(e) {
          warning(sprintf(
            "Firth model failed for '%s'. Falling back to glm(). Error: %s",
            combo_name, e$message
          ), call. = FALSE)
          NULL
        }
      )
      if (is.null(mod)) {
        mod <- tryCatch(
          stats::glm(stats::as.formula(form_str), data = data,
                     family = stats::binomial(link = "logit")),
          error = function(e) {
            warning(sprintf(
              "glm fallback also failed for '%s'. Error: %s",
              combo_name, e$message
            ), call. = FALSE)
            NULL
          }
        )
        use_firth <- FALSE
      }
    } else {
      mod <- tryCatch(
        stats::glm(stats::as.formula(form_str), data = data,
                   family = stats::binomial(link = "logit")),
        error = function(e) {
          warning(sprintf(
            "Model failed for combination '%s'. Error: %s",
            combo_name, e$message
          ), call. = FALSE)
          NULL
        }
      )
    }

    list(mod = mod, firth_used = use_firth)
  }

  # ---------------------------------------------------------------------------
  # Helper: build a blank spacer row with the same columns as a result table.
  # Used in crude mode to visually separate blocks across indep variables.
  # ---------------------------------------------------------------------------
  make_spacer_row <- function(tbl) {
    spacer <- tbl[NA_integer_, , drop = FALSE]
    spacer[1, ] <- NA
    spacer$Predictor <- ""
    rownames(spacer) <- NULL
    spacer
  }

  # ---------------------------------------------------------------------------
  # 3. Model Execution
  # ---------------------------------------------------------------------------

  # ============================================================
  # CRUDE MODE: one simple model per indep variable
  # ============================================================
  if (crude) {

    crude_blocks <- vector("list", length(indep))

    for (i in seq_along(indep)) {
      v          <- indep[i]
      pred_vars  <- v
      form_str   <- paste0("`", y, "` ~ `", v, "`")

      fit        <- fit_model(form_str, pred_vars, x, combo_name = v)
      mod        <- fit$mod
      firth_used <- fit$firth_used

      if (is.null(mod)) {
        # Skipped model: emit a minimal NA block so the variable is still
        # represented in the output
        na_row <- data.frame(
          Predictor    = v,
          `Log Odds`   = NA_real_,
          `Std. error`  = NA_real_,
          `p-value`    = NA_real_,
          Significance = NA_character_,
          OR           = NA_real_,
          `95% CI lower` = NA_real_,
          `95% CI upper`= NA_real_,
          Magnitude    = NA_character_,
          VIF          = NA_real_,
          Deviance     = NA_real_,
          AIC          = NA_real_,
          BIC          = NA_real_,
          `McFadden R2`   = NA_real_,
          `CoxSnell R2`   = NA_real_,
          `Nagelkerke R2` = NA_real_,
          `Tjur R2`       = NA_real_,
          `Firth Corrected` = NA,
          stringsAsFactors = FALSE,
          check.names  = FALSE
        )
        crude_blocks[[i]] <- na_row
        next
      }

      tbl         <- build_table(mod, combo_name = v, pred_vars = pred_vars,
                                 data = x, firth_used = firth_used)
      metrics_row <- get_metrics(mod, model_name = v, firth_used = firth_used)
      tbl         <- append_metrics(tbl, metrics_row)

      crude_blocks[[i]] <- tbl
    }

    # Stack blocks, inserting a spacer row between each variable's block
    stacked <- vector("list", length(crude_blocks) * 2 - 1)
    for (i in seq_along(crude_blocks)) {
      stacked[[2 * i - 1]] <- crude_blocks[[i]]
      if (i < length(crude_blocks)) {
        stacked[[2 * i]] <- make_spacer_row(crude_blocks[[i]])
      }
    }

    out <- do.call(rbind, stacked)
    rownames(out) <- NULL
    return(out)
  }

  # ============================================================
  # STANDARD MODE (unchanged from original)
  # ============================================================
  if (!iterate) {

    working_indep  <- indep
    stepwise_steps <- list()

    # -------------------------------------------------------------------------
    # Stepwise (backward) removal: repeatedly drop the 'step_n' indep
    # variable(s) with the highest VIF, as long as any remaining indep
    # variable has VIF >= 5. Confounders are never removed. Each removal
    # shrinks 'working_indep' by at least one variable, so the loop always
    # terminates (worst case: one variable left, where VIF is undefined).
    # -------------------------------------------------------------------------
    if (stepwise) {
      step_i <- 0L
      repeat {
        vif_now   <- compute_variable_vif(c(confounders, working_indep), x)[working_indep]
        offenders <- names(vif_now)[!is.na(vif_now) & vif_now >= 5]
        if (length(offenders) == 0) break

        offenders <- offenders[order(vif_now[offenders], decreasing = TRUE)]
        n_drop    <- min(step_n, length(offenders), length(working_indep) - 1L)
        if (n_drop <= 0) break
        to_drop   <- offenders[seq_len(n_drop)]

        step_i <- step_i + 1L
        stepwise_steps[[step_i]] <- data.frame(
          Step    = step_i,
          Removed = to_drop,
          VIF     = as.numeric(vif_now[to_drop]),
          stringsAsFactors = FALSE
        )

        if (verbose) {
          message(sprintf(
            "Stepwise step %d: removing %s (VIF = %s)",
            step_i, paste(to_drop, collapse = ", "),
            paste(round(vif_now[to_drop], 2), collapse = ", ")
          ))
        }

        working_indep <- setdiff(working_indep, to_drop)
      }
    }

    pred_vars  <- c(confounders, working_indep)
    predictors <- wrap_backticks(pred_vars)
    form_str   <- paste0("`", y, "` ~ ", paste(predictors, collapse = " + "))

    fit        <- fit_model(form_str, pred_vars, x, combo_name = "Base Model")
    mod        <- fit$mod
    firth_used <- fit$firth_used

    tbl_out     <- build_table(mod, combo_name = NULL, pred_vars = pred_vars,
                               data = x, firth_used = firth_used)
    metrics_out <- get_metrics(mod, model_name = "Base Model", firth_used = firth_used)

    tbl_out <- append_metrics(tbl_out, metrics_out)

    attr(tbl_out, "model_metrics") <- metrics_out
    if (stepwise) {
      attr(tbl_out, "stepwise_removed") <- if (length(stepwise_steps) > 0) {
        do.call(rbind, stepwise_steps)
      } else {
        data.frame(Step = integer(0), Removed = character(0), VIF = numeric(0))
      }
    }

    if (verbose) {
      message(sprintf(
        "Base Model fitted | n = %s observations | Firth's correction: %s",
        format(metrics_out$N), ifelse(firth_used, "applied", "not applied")
      ))
    }

    return(tbl_out)

  } else {

    if (is.null(indep)) {
      stop("'iterate = TRUE' requires 'indep' variables to be specified.")
    }

    combo_list <- unlist(
      lapply(seq_along(indep), function(i) utils::combn(indep, i, simplify = FALSE)),
      recursive = FALSE
    )
    # Models compared by AIC or R2 must share their rows
    cc <- stats::complete.cases(x[c(y, confounders, indep)])
    if (!all(cc)) message(sprintf("iterate: %d row(s) with a missing value in 'y' or a predictor ",
                                  sum(!cc)), "are left out of every model.")
    x <- x[cc, , drop = FALSE]

    results_tables <- list()
    metrics_list   <- list()
    n_combos       <- length(combo_list)

    for (i in seq_along(combo_list)) {
      combo      <- combo_list[[i]]
      combo_name <- paste(combo, collapse = " + ")
      pred_vars  <- c(confounders, combo)
      predictors <- wrap_backticks(pred_vars)
      form_str   <- paste0("`", y, "` ~ ", paste(predictors, collapse = " + "))

      fit        <- fit_model(form_str, pred_vars, x, combo_name)
      mod        <- fit$mod
      firth_used <- fit$firth_used

      if (!is.null(mod)) {
        metrics_row <- get_metrics(mod, model_name = combo_name, firth_used = firth_used)
        metrics_list[[combo_name]] <- metrics_row

        tbl <- build_table(
          mod, combo_name = combo_name, pred_vars = pred_vars,
          data = x, firth_used = firth_used
        )

        tbl <- append_metrics(tbl, metrics_row)

        results_tables[[combo_name]] <- tbl
      }

      if (verbose) {
        message(sprintf("%d/%d | %s", i, n_combos, combo_name))
      }
    }

    metrics_df <- do.call(rbind, metrics_list)
    rownames(metrics_df) <- NULL

    metrics_df$`Has Significant Predictor` <- vapply(
      names(results_tables),
      function(nm) {
        tbl     <- results_tables[[nm]]
        non_int <- tbl[tbl$Predictor != "(Intercept)", ]
        any(non_int$`p-value` < 0.05, na.rm = TRUE)
      },
      logical(1)
    )

    filtered_tables <- Filter(function(tbl) {
      non_int <- tbl[tbl$Predictor != "(Intercept)", ]
      low     <- non_int$`95% CI lower`
      high    <- non_int$`95% CI upper`
      !(all(is.infinite(low)  | low  == 0) |
        all(is.infinite(high) | high == 0))
    }, results_tables)

    p_filtered_tables <- Filter(function(tbl) {
      non_int <- tbl[tbl$Predictor != "(Intercept)", ]
      any(non_int$`p-value` < 0.05, na.rm = TRUE)
    }, filtered_tables)

    vif_filtered_tables <- Filter(function(tbl) {
      non_int  <- tbl[tbl$Predictor != "(Intercept)", ]
      vif_vals <- non_int$VIF[!is.na(non_int$VIF)]
      length(vif_vals) > 0 && all(vif_vals < 5)
    }, p_filtered_tables)

    return(list(
      Tables              = results_tables,
      Metrics             = metrics_df,
      filtered_Tables     = filtered_tables,
      p_filtered_Tables   = p_filtered_tables,
      vif_filtered_Tables = vif_filtered_tables
    ))
  }
}
