#' @title Perform Linear Mixed-Effects Model Analysis
#'
#' @description
#' Fits Linear Mixed-Effects Models (LMEMs) across all features (columns) in a
#' data matrix or data frame, using metadata for model covariates and grouping
#' structure. Results are structured to support downstream diagnostic and effect
#' visualizations including residuals vs. fitted, Q-Q plots, observed vs.
#' predicted, effect plots, and random effects caterpillar plots.
#'
#' @param x A data frame, tibble, or matrix of numeric features to be modeled
#'   (e.g., metabolites, genes). Rows must correspond to observations; columns
#'   to features. Special characters in column names are supported.
#' @param metadata A data frame or tibble with the same number of rows as
#'   \code{x}, containing covariates, grouping variables, and subject
#'   identifiers used in the model formula.
#' @param formula A character string specifying the LMEM formula. The response
#'   variable should be written as \code{.feature} as a placeholder, which will
#'   be substituted for each column in \code{x} during iteration (e.g.,
#'   \code{".feature ~ time + (1 | subject_id)"}). All variables referenced in
#'   the formula (other than \code{.feature}) must be present in
#'   \code{metadata}.
#' @param subject_col A single character string specifying the column name in
#'   \code{metadata} for subject identifiers used as random effects. Defaults
#'   to \code{NULL}, which triggers automatic detection by searching for columns
#'   named \code{"ID"}, \code{"id"}, \code{"SubjectID"}, or \code{"subject_id"}
#'   in that order. A warning is issued if no match is found and
#'   \code{subject_col} remains \code{NULL}.
#' @param group A single character string specifying a column name in
#'   \code{metadata} that encodes group membership (e.g., treatment arm,
#'   timepoint). Used for structuring summaries and downstream visualizations.
#'   Defaults to \code{NULL}.
#' @param p_adjust_method A character string specifying the p-value adjustment
#'   method for the combined tables (\code{combined_fixed_effects} and
#'   \code{combined_anova}). Passed to
#'   \code{\link[stats]{p.adjust}}. One of \code{"holm"}, \code{"hochberg"},
#'   \code{"hommel"}, \code{"bonferroni"}, \code{"BH"}, \code{"BY"},
#'   \code{"fdr"}, or \code{"none"}. Default is \code{"BH"}.
#' @param exclude A character vector of column names present in \code{x},
#'   \code{metadata}, or both, to be removed before any analysis. Defaults to
#'   \code{NULL} (no exclusions).
#' @param verbose Logical. If \code{TRUE}, emits a message for each feature as
#'   it is processed. Default is \code{FALSE}.
#'
#' @details
#' The function iterates over all columns in \code{x} (after exclusions),
#' binding each as the response variable into a combined analysis data frame
#' alongside \code{metadata}. The model formula is constructed by substituting
#' the literal token \code{.feature} with the backtick-quoted column name of
#' the current feature. This allows formulas with arbitrary fixed and random
#' effects structures to be reused across all features without modification.
#'
#' Models are fit using \code{\link[lmerTest:lmer]{lmerTest::lmer}} with REML
#' estimation, which provides Satterthwaite-approximated degrees of freedom and
#' p-values for fixed effects.
#'
#' For each successfully fitted model, the following diagnostic data are
#' extracted and stored to support downstream visualization:
#' \itemize{
#'   \item \strong{Residuals vs. Fitted}: raw residuals and fitted values.
#'   \item \strong{Q-Q plot}: standardized residuals and theoretical quantiles.
#'   \item \strong{Observed vs. Predicted}: response vector alongside fitted values.
#'   \item \strong{Effect plots}: fixed effect estimates with 95% CIs.
#'   \item \strong{Random effects (caterpillar)}: conditional modes and
#'     conditional standard deviations per random effect grouping factor.
#' }
#'
#' \strong{Confidence intervals and omnibus tests.} The 95% confidence
#' interval of a coefficient is \eqn{\hat\beta \pm t_{0.975,\nu} SE}, with
#' \eqn{\nu} the Satterthwaite degrees of freedom of its t-test, so the
#' interval excludes zero exactly when the p-value is below .05. A factor with
#' more than two levels has one coefficient per non-reference level;
#' \code{combined_anova} tests each term as a whole (Type III F-test with
#' Satterthwaite degrees of freedom; Kuznetsova et al., 2017), which is the
#' test to report for such a factor or an interaction.
#'
#' Adjusted p-values in \code{combined_fixed_effects} and
#' \code{combined_anova} are computed separately within each term across all
#' features, using the method specified in \code{p_adjust_method}.
#'
#' \strong{Dyads.} A random intercept forces the correlation within a cluster
#' to be zero or positive. In two-member clusters, such as couples or
#' mother-child pairs, the correlation can be negative: the intercept variance
#' is then estimated as zero (\code{"boundary (singular) fit"} in
#' \code{convergence_warnings}) and the members are treated as independent,
#' which can make tests too liberal or too conservative (Kenny et al., 2006;
#' Loeys and Molenberghs, 2013). For dyadic data, \code{\link{run_apim}} (with
#' \code{family = "gaussian"} for continuous features) estimates the
#' within-dyad correlation without this restriction.
#'
#' @return A named list of class \code{c("run_mixedmodel", "list")} with the 
#' following top-level components:
#' \describe{
#'   \item{\code{<feature_name>}}{
#'     One entry per feature in \code{x}. Each is a list with:
#'     \describe{
#'       \item{\code{status}}{Character string - \code{"success"} or failure reason.}
#'       \item{\code{model}}{Fitted \code{lmerModLmerTest} object or \code{NULL}.}
#'       \item{\code{fixed_effects}}{Data frame of fixed effects.}
#'       \item{\code{anova}}{Data frame of omnibus F-tests, one row per term:
#'         \code{Term}, \code{Num. df}, \code{Den. df}, \code{F},
#'         \code{p-value}.}
#'       \item{\code{random_effects}}{From \code{\link[lme4]{VarCorr}}.}
#'       \item{\code{n_subjects}}{Integer.}
#'       \item{\code{n_obs}}{Integer.}
#'       \item{\code{convergence_warnings}}{Character vector or \code{NULL}.}
#'       \item{\code{plot_data}}{
#'         A list of plotting data:
#'         \describe{
#'           \item{\code{resid_vs_fitted}}{Columns: \code{fitted}, \code{residuals}.}
#'           \item{\code{qq}}{Columns: \code{theoretical}, \code{sample}.}
#'           \item{\code{obs_vs_pred}}{Columns: \code{observed}, \code{predicted}.}
#'           \item{\code{effects}}{Effect estimates with CIs.}
#'           \item{\code{ranef_caterpillar}}{Random effects summaries.}
#'         }
#'       }
#'     }
#'   }
#'   \item{\code{combined_fixed_effects}}{
#'     Data frame combining fixed effects from all successful models, with
#'     adjusted p-values and significance codes.
#'   }
#'   \item{\code{combined_anova}}{
#'     Data frame combining the omnibus F-tests of all successful models,
#'     with adjusted p-values and significance codes.
#'   }
#'   \item{\code{parameters}}{
#'     List of input parameters for reproducibility.
#'   }
#'   \item{\code{processing_summary}}{
#'     Summary with \code{n_features}, \code{n_success}, 
#'     \code{n_failed}, and \code{success_rate}.
#'   }
#' }
#'
#' @note
#' The data each design needs. \code{x} holds the numeric features (one model
#' per column) and \code{metadata} the formula variables, with one row per
#' observation in the same order (long format).
#'
#' \tabular{lll}{
#'   \strong{Design} \tab \strong{Formula, e.g.} \tab \strong{Data needed} \cr
#'   Repeated measures \tab \code{.feature ~ time + (1 | id)} \tab One row per subject and time \cr
#'   Groups over time \tab \code{.feature ~ arm * time + (1 | id)} \tab Each subject in one arm \cr
#'   Random slopes \tab \code{.feature ~ time + (time | id)} \tab 3 or more times per subject \cr
#'   Clustered or nested \tab \code{.feature ~ arm + (1 | site/id)} \tab A column per nesting level \cr
#' }
#'
#' Random slopes need a numeric \code{time}.
#'
#' @references
#' Bates D, Machler M, Bolker B, Walker S (2015). Fitting linear mixed-effects
#'   models using lme4. \emph{Journal of Statistical Software}, 67(1), 1-48.
#'   \doi{10.18637/jss.v067.i01}
#'
#' Kuznetsova A, Brockhoff PB, Christensen RHB (2017). lmerTest package: tests
#'   in linear mixed effects models. \emph{Journal of Statistical Software},
#'   82(13), 1-26. \doi{10.18637/jss.v082.i13}
#'
#' Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
#'   practical and powerful approach to multiple testing. \emph{Journal of the
#'   Royal Statistical Society: Series B}, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}
#'
#' Kenny DA, Kashy DA, Cook WL (2006). \emph{Dyadic Data Analysis}. Guilford
#'   Press.
#'
#' Loeys T, Molenberghs G (2013). Modeling actor and partner effects in
#'   dyadic data when outcomes are categorical. \emph{Psychological Methods},
#'   18(2), 220-236. \doi{10.1037/a0030640}
#'
#' @seealso \code{\link{plot_mixedmodel}}, \code{\link{run_apim}}
#'
#' @examplesIf requireNamespace("lmerTest", quietly = TRUE)
#' set.seed(42)
#' n_subj  <- 20
#' n_times <- 2
#' n       <- n_subj * n_times
#'
#' metadata <- data.frame(
#'   subject_id = factor(rep(seq_len(n_subj), each = n_times)),
#'   time       = rep(c("pre", "post"), n_subj),
#'   age        = rep(round(runif(n_subj, 25, 60)), each = n_times),
#'   stringsAsFactors = FALSE
#' )
#'
#' x <- data.frame(
#'   glucose   = rnorm(n, mean = ifelse(metadata$time == "post", 5.5, 5.0), sd = 0.5),
#'   insulin   = rnorm(n, mean = ifelse(metadata$time == "post", 90,  80 ), sd = 10),
#'   `PA O-28:1` = rnorm(n, mean = 1.2, sd = 0.3),
#'   check.names = FALSE
#' )
#'
#' result <- run_mixedmodel(
#'   x        = x,
#'   metadata = metadata,
#'   formula  = ".feature ~ time + age + (1 | subject_id)",
#'   group    = "time"
#' )
#'
#' print(result)
#' summary(result)
#' head(result$combined_fixed_effects)
#' @author John Lennon L. Calorio
#'
#'
#' @export
run_mixedmodel <- function(
    x,
    metadata,
    formula,
    subject_col       = NULL,
    group             = NULL,
    p_adjust_method   = "BH",
    exclude           = NULL,
    verbose           = FALSE
) {

  # --- Integration with run_DIpreprocess ---
  if (.is_di(x)) {
    di <- .di_unpack(x)
    if (missing(metadata) || is.null(metadata)) metadata <- di$metadata
    # QC samples are not study samples: drop them from both x and metadata
    keep <- !(as.character(di$metadata[[di$group]]) %in% di$qc)
    if (is.data.frame(metadata) && nrow(metadata) == length(keep))
      metadata <- metadata[keep, , drop = FALSE]
    x <- di$data[keep, , drop = FALSE]
  }

  # ---- soft dependencies ---------------------------------------------------
  if (!requireNamespace("lme4",     quietly = TRUE))
    stop("Package 'lme4' is required. Install it with install.packages('lme4').")
  if (!requireNamespace("lmerTest", quietly = TRUE))
    stop("Package 'lmerTest' is required. Install it with install.packages('lmerTest').")

  # ---- input validation: x -------------------------------------------------
  if (!(is.data.frame(x) || is.matrix(x)))
    stop("'x' must be a data frame, tibble, or matrix.")
  if (is.matrix(x)) x <- as.data.frame(x)
  if (ncol(x) == 0L)
    stop("'x' has no columns. Provide at least one feature column.")
  if (nrow(x) == 0L)
    stop("'x' has no rows.")

  # ---- input validation: metadata ------------------------------------------
  if (!is.data.frame(metadata))
    stop("'metadata' must be a data frame or tibble.")
  if (nrow(metadata) != nrow(x))
    stop(sprintf(
      "'metadata' must have the same number of rows as 'x' (%d), but has %d.",
      nrow(x), nrow(metadata)
    ))

  # ---- input validation: formula -------------------------------------------
  if (!is.character(formula) || length(formula) != 1L || !nzchar(trimws(formula)))
    stop("'formula' must be a single non-empty character string.")
  if (!grepl("\\.feature", formula))
    stop(
      "'formula' must contain the placeholder '.feature' as the response variable.\n",
      "  Example: \".feature ~ time + (1 | subject_id)\""
    )

  # ---- input validation: p_adjust_method -----------------------------------
  valid_adj <- c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none")
  if (!p_adjust_method %in% valid_adj)
    stop(sprintf(
      "'p_adjust_method' must be one of: %s.",
      paste(valid_adj, collapse = ", ")
    ))

  # ---- input validation: verbose -------------------------------------------
  if (!is.logical(verbose) || length(verbose) != 1L)
    stop("'verbose' must be a single logical value (TRUE or FALSE).")

  # ---- exclude columns -----------------------------------------------------
  if (!is.null(exclude)) {
    if (!is.character(exclude))
      stop("'exclude' must be a character vector of column names.")
    bad_excl <- setdiff(exclude, c(names(x), names(metadata)))
    if (length(bad_excl))
      warning(sprintf(
        "The following names in 'exclude' were not found in 'x' or 'metadata' and will be ignored: %s.",
        paste(bad_excl, collapse = ", ")
      ))
    x        <- x[,        !names(x)        %in% exclude, drop = FALSE]
    metadata <- metadata[, !names(metadata) %in% exclude, drop = FALSE]
    if (ncol(x) == 0L)
      stop("All columns in 'x' were removed by 'exclude'. Provide at least one feature.")
  }

  # ---- subject_col auto-detection ------------------------------------------
  if (is.null(subject_col)) {
    candidates <- c("ID", "id", "SubjectID", "subject_id")
    found      <- candidates[candidates %in% names(metadata)]
    if (length(found)) {
      subject_col <- found[[1L]]
      if (verbose) message(sprintf("'subject_col' not specified; using detected column: '%s'.", subject_col))
    } else {
      warning(
        "'subject_col' is NULL and no default column (ID, id, SubjectID, subject_id) ",
        "was found in 'metadata'. Random effects depending on subject identity may ",
        "fail unless the formula specifies a valid grouping factor explicitly."
      )
    }
  } else {
    if (!is.character(subject_col) || length(subject_col) != 1L)
      stop("'subject_col' must be a single character string.")
    if (!subject_col %in% names(metadata))
      stop(sprintf(
        "'subject_col' (\"%s\") was not found in 'metadata'. Available columns: %s.",
        subject_col, paste(names(metadata), collapse = ", ")
      ))
  }

  # ---- group validation ----------------------------------------------------
  if (!is.null(group)) {
    if (!is.character(group) || length(group) != 1L)
      stop("'group' must be a single character string.")
    if (!group %in% names(metadata))
      stop(sprintf(
        "'group' (\"%s\") was not found in 'metadata'. Available columns: %s.",
        group, paste(names(metadata), collapse = ", ")
      ))
  }

  # ---- parse formula variables (excluding .feature) -----------------------
  formula_vars <- all.vars(as.formula(sub("\\.feature", "RESPONSE_PLACEHOLDER", formula)))
  formula_vars <- setdiff(formula_vars, "RESPONSE_PLACEHOLDER")
  missing_from_meta <- setdiff(formula_vars, names(metadata))
  if (length(missing_from_meta))
    stop(sprintf(
      "The following variables appear in 'formula' but are absent from 'metadata': %s.",
      paste(missing_from_meta, collapse = ", ")
    ))

  # ---- feature names -------------------------------------------------------
  feature_names <- names(x)

  # ---- internal helpers ----------------------------------------------------

  # Safely wrap a column name in backticks for formula construction
  .bt <- function(nm) paste0("`", nm, "`")

  # Extract caterpillar data for all random grouping factors
  .ranef_caterpillar <- function(model) {
    re      <- lme4::ranef(model, condVar = TRUE)
    result  <- vector("list", length(re))
    names(result) <- names(re)

    for (grp in names(re)) {
      re_df   <- re[[grp]]
      cvar    <- attr(re[[grp]], "postVar")  # 3-D array: [q, q, n_levels]
      n_terms <- ncol(re_df)
      n_lvls  <- nrow(re_df)

      rows <- vector("list", n_terms * n_lvls)
      idx  <- 0L
      for (j in seq_len(n_terms)) {
        term_nm <- colnames(re_df)[j]
        for (i in seq_len(n_lvls)) {
          se_val <- if (!is.null(cvar)) sqrt(cvar[j, j, i]) else NA_real_
          idx    <- idx + 1L
          rows[[idx]] <- data.frame(
            level    = rownames(re_df)[i],
            term     = term_nm,
            estimate = re_df[i, j],
            se       = se_val,
            ci_lower = re_df[i, j] - 1.96 * se_val,
            ci_upper = re_df[i, j] + 1.96 * se_val,
            stringsAsFactors = FALSE
          )
        }
      }
      result[[grp]] <- do.call(rbind, rows)
    }
    result
  }

  # Extract and standardise the fixed-effects coefficient table
  .fixed_effects_df <- function(model_summary) {
    fe  <- as.data.frame(model_summary$coefficients)
    # Standardise column names defensively
    col_map <- c(
      "Estimate"   = "estimate",
      "Std. Error" = "std_error",
      "df"         = "df",
      "t value"    = "t_value",
      "Pr(>|t|)"   = "p_value"
    )
    for (orig in names(col_map)) {
      if (orig %in% names(fe)) names(fe)[names(fe) == orig] <- col_map[[orig]]
    }
    fe$term <- rownames(fe)
    rownames(fe) <- NULL
    # lme4's summary (lmerTest's fallback) has no df or p-value
    for (nm in setdiff(c("df", "p_value"), names(fe))) fe[[nm]] <- NA_real_
    # 95% CI from the t distribution with the Satterthwaite df of the p-value,
    # so the two agree (normal quantile when there is no df)
    q <- stats::qt(0.975, ifelse(is.na(fe$df), Inf, fe$df))
    fe$ci_lower <- fe$estimate - q * fe$std_error
    fe$ci_upper <- fe$estimate + q * fe$std_error
    fe[, c("term", "estimate", "std_error", "df", "t_value", "p_value", "ci_lower", "ci_upper")]
  }

  # ---- main loop -----------------------------------------------------------
  all_results   <- vector("list", length(feature_names))
  names(all_results) <- feature_names

  n_success <- 0L
  n_failed  <- 0L

  for (feat in feature_names) {

    if (verbose) message(sprintf("  Processing: %s", feat))

    result_stub <- list(
      status              = NULL,
      model               = NULL,
      fixed_effects       = NULL,
      anova               = NULL,
      random_effects      = NULL,
      plot_data           = NULL,
      n_subjects          = NA_integer_,
      n_obs               = NA_integer_,
      convergence_warnings = NULL
    )

    # -- build analysis data frame -------------------------------------------
    feat_vec <- x[[feat]]

    if (!is.numeric(feat_vec)) {
      result_stub$status <- "skipped: feature is not numeric"
      all_results[[feat]] <- result_stub
      n_failed <- n_failed + 1L
      if (verbose) message(sprintf("    Skipped (non-numeric): %s", feat))
      next
    }

    df_model <- cbind(
      data.frame(.feature = feat_vec, stringsAsFactors = FALSE),
      metadata
    )

    # Remove incomplete cases restricted to formula variables
    vars_needed  <- c(".feature", formula_vars)
    vars_present <- intersect(vars_needed, names(df_model))
    complete_idx <- stats::complete.cases(df_model[, vars_present, drop = FALSE])
    df_model     <- df_model[complete_idx, , drop = FALSE]

    if (nrow(df_model) == 0L) {
      result_stub$status <- "skipped: no complete cases"
      all_results[[feat]] <- result_stub
      n_failed <- n_failed + 1L
      next
    }

    n_obs  <- nrow(df_model)
    n_subj <- if (!is.null(subject_col)) length(unique(df_model[[subject_col]])) else NA_integer_

    if (!is.null(subject_col) && !is.na(n_subj) && n_subj < 3L) {
      result_stub$status    <- sprintf("skipped: too few subjects (%d; need >= 3)", n_subj)
      result_stub$n_subjects <- n_subj
      result_stub$n_obs      <- n_obs
      all_results[[feat]]    <- result_stub
      n_failed <- n_failed + 1L
      next
    }

    # -- build formula with backtick-safe response ---------------------------
    feat_formula_str <- sub("\\.feature", ".feature", formula)  # .feature already in df
    feat_formula_obj <- tryCatch(
      as.formula(feat_formula_str),
      error = function(e)
        stop(sprintf("Could not parse formula for feature '%s': %s", feat, e$message))
    )

    # -- fit model -----------------------------------------------------------
    fit <- tryCatch({
      if (verbose) {
        lmerTest::lmer(feat_formula_obj, data = df_model, REML = TRUE)
      } else {
        suppressMessages(suppressWarnings(
          lmerTest::lmer(feat_formula_obj, data = df_model, REML = TRUE)
        ))
      }
    }, error = function(e) {
      structure(list(message = e$message), class = "lmer_error")
    })

    if (inherits(fit, "lmer_error")) {
      result_stub$status    <- paste("failed: model fitting error -", fit$message)
      result_stub$n_subjects <- n_subj
      result_stub$n_obs      <- n_obs
      all_results[[feat]]    <- result_stub
      n_failed <- n_failed + 1L
      next
    }

    # -- convergence warnings ------------------------------------------------
    conv_msgs <- fit@optinfo$conv$lme4$messages
    if (length(conv_msgs) == 0L) conv_msgs <- NULL

    # -- summary object ------------------------------------------------------
    fit_summary <- summary(fit)

    # -- fixed effects -------------------------------------------------------
    fe_df <- tryCatch(.fixed_effects_df(fit_summary), error = function(e) NULL)

    # -- omnibus tests: Type III F with Satterthwaite df, one row per term ---
    aov_df <- tryCatch({
      a <- as.data.frame(stats::anova(fit))
      if (!is.null(a[["Pr(>F)"]]))
        data.frame(term = rownames(a), num_df = a$NumDF, den_df = a$DenDF,
                   f_value = a[["F value"]], p_value = a[["Pr(>F)"]], row.names = NULL)
    }, error = function(e) NULL)

    # -- random effects ------------------------------------------------------
    re_df <- tryCatch(
      as.data.frame(lme4::VarCorr(fit)),
      error = function(e) NULL
    )

    # -- plot_data assembly --------------------------------------------------

    # 1. residuals vs fitted
    raw_resid   <- stats::resid(fit)
    fitted_vals <- stats::fitted(fit)

    resid_vs_fitted <- data.frame(
      fitted    = fitted_vals,
      residuals = raw_resid
    )

    # 2. Q-Q (standardised residuals)
    std_resid <- tryCatch(
      stats::resid(fit, scaled = TRUE),
      error = function(e) as.vector(scale(raw_resid))
    )
    dof_resid <- tryCatch(stats::df.residual(fit), error = function(e) length(std_resid) - 1L)
    qq_data <- data.frame(
      theoretical = stats::qt(stats::ppoints(length(std_resid)), df = dof_resid),
      sample      = sort(std_resid)
    )

    # 3. observed vs predicted
    obs_vs_pred <- data.frame(
      observed  = df_model[[".feature"]],
      predicted = fitted_vals
    )

    # 4. effect plot data (fixed effect CIs, excluding intercept)
    effects_data <- if (!is.null(fe_df)) {
      fe_excl <- fe_df[fe_df$term != "(Intercept)", , drop = FALSE]
      fe_excl[, intersect(c("term","estimate","ci_lower","ci_upper"), names(fe_excl)), drop = FALSE]
    } else NULL

    # 5. random effects caterpillar
    ranef_data <- tryCatch(.ranef_caterpillar(fit), error = function(e) NULL)

    plot_data <- list(
      resid_vs_fitted  = resid_vs_fitted,
      qq               = qq_data,
      obs_vs_pred      = obs_vs_pred,
      effects          = effects_data,
      ranef_caterpillar = ranef_data
    )

    # -- store ---------------------------------------------------------------
    all_results[[feat]] <- list(
      status               = "success",
      model                = fit,
      fixed_effects        = fe_df,
      anova                = aov_df,
      random_effects       = re_df,
      plot_data            = plot_data,
      n_subjects           = n_subj,
      n_obs                = n_obs,
      convergence_warnings = conv_msgs
    )
    n_success <- n_success + 1L
  }

  # ---- combined tables ---------------------------------------------------
  successful <- Filter(function(r) isTRUE(r$status == "success"), all_results)
  if (!length(successful))
    warning("No successful models were produced. 'combined_fixed_effects' is empty.")

  # Stack one table of every model; adjust p-values per term across features
  .combine <- function(slot) {
    rows <- Filter(Negate(is.null), lapply(names(successful), function(feat) {
      d <- successful[[feat]][[slot]]
      if (!is.null(d) && nrow(d)) cbind(feature = feat, d)
    }))
    if (!length(rows)) return(data.frame())
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out$p_adj <- out$p_value
    if (p_adjust_method != "none") {
      for (trm in unique(out$term)) {
        idx <- out$term == trm & !is.na(out$p_value)
        if (any(idx)) out$p_adj[idx] <- stats::p.adjust(out$p_value[idx], method = p_adjust_method)
      }
    }
    out$stars <- ifelse(
      is.na(out$p_adj), "",
      ifelse(out$p_adj < 0.001, "***",
             ifelse(out$p_adj < 0.01, "**",
                    ifelse(out$p_adj < 0.05, "*", "")))
    )
    out
  }
  combined_fe    <- .combine("fixed_effects")
  combined_anova <- .combine("anova")

  # ---- report-ready column names -------------------------------------------
  .report_names <- function(d) {
    if (is.null(d) || !nrow(d)) return(d)
    header <- c(feature = "Feature", term = "Term", estimate = "Estimate",
                std_error = "Std. error", t_value = "t", p_value = "p-value",
                num_df = "Num. df", den_df = "Den. df", f_value = "F",
                ci_lower = "95% CI lower", ci_upper = "95% CI upper",
                p_adj = "Adjusted p-value", stars = "Significance")
    hit <- names(d) %in% names(header)
    names(d)[hit] <- header[names(d)[hit]]
    d
  }
  combined_fe    <- .report_names(combined_fe)
  combined_anova <- .report_names(combined_anova)
  for (feat in names(successful)) {
    all_results[[feat]]$fixed_effects <- .report_names(all_results[[feat]]$fixed_effects)
    all_results[[feat]]$anova         <- .report_names(all_results[[feat]]$anova)
  }

  # ---- assemble return object ----------------------------------------------
  out_list <- c(
    all_results,
    list(
      combined_fixed_effects = combined_fe,
      combined_anova         = combined_anova,
      parameters = list(
        formula         = formula,
        subject_col     = subject_col,
        group           = group,
        p_adjust_method = p_adjust_method,
        exclude         = exclude,
        n_features_in   = length(feature_names)
      ),
      processing_summary = list(
        n_features   = length(feature_names),
        n_success    = n_success,
        n_failed     = n_failed,
        success_rate = round(n_success / length(feature_names) * 100, 2)
      )
    )
  )

  class(out_list) <- c("run_mixedmodel", "list")

  if (verbose)
    message(sprintf("run_mixedmodel complete: %d/%d features fitted successfully.",
                    n_success, length(feature_names)))

  out_list
}


# ---- S3 methods -------------------------------------------------------------

#' @export
print.run_mixedmodel <- function(x, ...) {
  ps <- x$processing_summary
  cat("=== run_mixedmodel ===\n")
  cat(sprintf("  Features analysed : %d\n", ps$n_features))
  cat(sprintf("  Successful models : %d\n", ps$n_success))
  cat(sprintf("  Failed / skipped  : %d\n", ps$n_failed))
  cat(sprintf("  Success rate      : %.1f%%\n", ps$success_rate))
  invisible(x)
}

#' @export
summary.run_mixedmodel <- function(object, n = 10L, ...) {
  cfe <- object$combined_fixed_effects
  if (!is.null(cfe) && nrow(cfe) > 0L && "Adjusted p-value" %in% names(cfe)) {
    top <- head(cfe[order(cfe[["Adjusted p-value"]], na.last = TRUE), ], n)
  } else {
    top <- data.frame()
  }
  ans <- list(
    processing_summary = object$processing_summary,
    parameters         = object$parameters,
    top_effects        = top
  )
  class(ans) <- "summary.run_mixedmodel"
  ans
}

#' @export
print.summary.run_mixedmodel <- function(x, ...) {
  ps <- x$processing_summary
  cat("---------------------------------------\n")
  cat("run_mixedmodel - Analysis Summary\n")
  cat("---------------------------------------\n")
  cat(sprintf("  Formula       : %s\n", x$parameters$formula))
  cat(sprintf("  Subject col   : %s\n", x$parameters$subject_col %||% "(not specified)"))
  cat(sprintf("  P-adj method  : %s\n", x$parameters$p_adjust_method))
  cat(sprintf("  Features in   : %d\n", ps$n_features))
  cat(sprintf("  Converged     : %d\n", ps$n_success))
  cat(sprintf("  Failed        : %d\n", ps$n_failed))
  cat("\n-- Top Features by Adjusted P-value --\n")
  if (nrow(x$top_effects) > 0L) {
    print(x$top_effects[, intersect(
      c("Feature", "Term", "Estimate", "p-value", "Adjusted p-value", "Significance"),
      names(x$top_effects)
    )], row.names = FALSE)
  } else {
    cat("  No significant effects found.\n")
  }
  invisible(x)
}

