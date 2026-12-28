# =============================================================================
#  SECTION 1 — Internal helpers (unexported)
# =============================================================================

# -----------------------------------------------------------------------------
#' Check normality of a numeric vector
#'
#' @param data_vector Numeric vector to test.
#' @param group_label Optional label for the group (used in the returned label).
#' @param method One of \code{"auto"}, \code{"shapiro"}, \code{"lilliefors"}.
#' @param alpha_normality Significance level.
#' @param warnings_list Character vector of accumulated warnings; updated
#'   in-place via explicit return (no superassignment).
#'
#' @return A named list with elements \code{violated}, \code{p_value},
#'   \code{method}, \code{label}, and \code{warnings_list}.
#' @noRd
.check_normality <- function(data_vector,
                             group_label    = NULL,
                             method         = "auto",
                             alpha_normality = 0.05,
                             warnings_list  = character(0)) {

  label <- if (!is.null(group_label))
    sprintf("Normality: %s", group_label) else "Normality"

  n <- length(data_vector)
  if (n < 3)
    return(list(violated = TRUE, p_value = NA_real_,
                method = "Insufficient data", label = label,
                warnings_list = warnings_list))

  if (length(unique(data_vector)) < 2) {
    msg <- if (!is.null(group_label))
      sprintf("All values in group '%s' are identical; normality assumption violated.",
              group_label)
    else
      "All values are identical; normality assumption violated."
    warnings_list <- c(warnings_list, msg)
    return(list(violated = TRUE, p_value = NA_real_,
                method = "Skipped (zero variance)", label = label,
                warnings_list = warnings_list))
  }

  use_method <- if (method == "auto") {
    if (n < 50) "shapiro" else "lilliefors"
  } else method
  # shapiro.test() takes 3 to 5000 values, lillie.test() more than 4
  if (use_method == "shapiro" && n > 5000) use_method <- "lilliefors"
  if (use_method == "lilliefors" && n < 5) use_method <- "shapiro"

  if (use_method == "shapiro") {
    res   <- stats::shapiro.test(data_vector)
    p_val <- res$p.value
    return(list(violated = p_val < alpha_normality, p_value = p_val,
                method = "Shapiro-Wilk test", label = label,
                warnings_list = warnings_list))
  }

  res   <- nortest::lillie.test(data_vector)
  p_val <- res$p.value
  list(violated = p_val < alpha_normality, p_value = p_val,
       method = "Lilliefors (K-S) test", label = label,
       warnings_list = warnings_list)
}


# -----------------------------------------------------------------------------
#' Run normality checks in parallel (or sequentially)
#'
#' Encapsulates the Windows / POSIX branching so it is not duplicated between
#' \code{\link{run_diff}} and \code{.run_diff_single}.
#'
#' @param groups Character vector of group labels.
#' @param y Numeric outcome vector.
#' @param grp Factor grouping vector (same length as \code{y}).
#' @param normality_method Passed to \code{.check_normality}.
#' @param alpha_normality Passed to \code{.check_normality}.
#' @param num_cores Number of cores to use.
#'
#' @return A list of normality-check result lists, one per group.
#'   Each element carries its own \code{warnings_list} slot; callers
#'   must harvest these.
#' @noRd
.parallel_normality <- function(groups, y, grp,
                                normality_method, alpha_normality,
                                num_cores) {

  run_one <- function(g)
    .check_normality(y[grp == g], g, normality_method, alpha_normality)

  if (num_cores > 1) {
    if (.Platform$OS.type == "windows") {
      cl <- parallel::makeCluster(num_cores)
      on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
      parallel::clusterExport(
        cl,
        varlist = c("y", "grp", ".check_normality",
                    "normality_method", "alpha_normality"),
        envir   = environment()
      )
      parallel::parLapply(cl, groups, run_one)
    } else {
      parallel::mclapply(groups, run_one, mc.cores = num_cores)
    }
  } else {
    lapply(groups, run_one)
  }
}


# -----------------------------------------------------------------------------
#' Run the variance-homogeneity test (Levene's test centred at the median,
#' i.e. the Brown-Forsythe variant, car's default)
#'
#' @param y Numeric outcome vector.
#' @param grp Factor grouping vector.
#' @param alpha_variance Significance level.
#' @param verbose Logical.
#' @param warnings_list Character vector of accumulated warnings.
#'
#' @return A list with \code{p_value}, \code{test_name}, \code{violated},
#'   and \code{warnings_list}.
#' @noRd
.check_variance <- function(y, grp, alpha_variance,
                            verbose, warnings_list) {

  p <- tryCatch(car::leveneTest(y, grp)$`Pr(>F)`[1], error = function(e) NA_real_)
  # Without a p-value, assume unequal variances: the Welch tests stay valid
  # when the variances are equal, the Student tests do not when they differ
  if (is.na(p)) {
    msg <- "Levene's test could not be computed; unequal variances assumed (Welch)."
    warnings_list <- c(warnings_list, msg)
    if (verbose) message(msg)
  }

  list(p_value       = p,
       test_name     = "Levene's test",
       violated      = is.na(p) || p < alpha_variance,
       warnings_list = warnings_list)
}


# -----------------------------------------------------------------------------
#' Build the standard assumptions data frame row from a normality result
#' @noRd
.assumption_row <- function(label, method_name, p_value, violated) {
  data.frame(
    check    = label,
    result   = method_name,
    p_value  = p_value,
    decision = ifelse(violated, "VIOLATED", "OK"),
    stringsAsFactors = FALSE
  )
}


# -----------------------------------------------------------------------------
#' Format a degrees-of-freedom string consistently across test types
#'
#' For t-tests / Wilcoxon the \code{parameter} slot is a single named number;
#' for ANOVA-like tests it is a named vector of length 2 or more.
#'
#' @param parameter Named numeric vector from an \code{htest} or equivalent.
#' @return A single character string, e.g.
#'   \code{"df = 18"} or \code{"DFn = 2, DFd = 27"}.
#' @noRd
.format_df <- function(parameter) {
  if (is.null(parameter) || length(parameter) == 0)
    return(NA_character_)
  paste(names(parameter), round(as.numeric(parameter), 4),
        sep = " = ", collapse = ", ")
}


# =============================================================================
#  SECTION 2 — Test-execution helpers (unexported)
#  Each returns list(test_used, test_result, fitted_model, parametric,
#                    warnings_list)
# =============================================================================

# -----------------------------------------------------------------------------
#' Execute an independent two-sample test
#' @noRd
.run_independent_two_sample <- function(y, groups, grp,
                                        normality_violated,
                                        variance_violated,
                                        test_type,
                                        warnings_list) {

  parametric    <- TRUE
  fitted_model  <- NULL
  test_used     <- NULL
  test_result   <- NULL

  if (test_type %in% c("auto", "nonparametric")) {
    do_nonpar <- (test_type == "nonparametric") ||
                 (test_type == "auto" && normality_violated)
    if (do_nonpar) {
      label <- if (test_type == "nonparametric")
        "Mann-Whitney U test (forced)" else "Mann-Whitney U test (Wilcoxon rank-sum)"
      res <- withCallingHandlers(
        stats::wilcox.test(x = y[grp == groups[1]], y = y[grp == groups[2]]),
        warning = function(w) {
          if (grepl("ties", conditionMessage(w), ignore.case = TRUE))
            warnings_list <<- c(warnings_list, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      return(list(test_used = label, test_result = res,
                  fitted_model = NULL, parametric = FALSE,
                  warnings_list = warnings_list))
    }
  }

  # parametric branch
  if (test_type == "auto" && variance_violated) {
    return(list(test_used    = "Welch's t-test",
                test_result  = stats::t.test(x = y[grp == groups[1]],
                                             y = y[grp == groups[2]],
                                             var.equal = FALSE),
                fitted_model = NULL, parametric = TRUE,
                warnings_list = warnings_list))
  }

  label <- if (test_type == "parametric") "Student's t-test (forced)" else "Student's t-test"
  list(test_used    = label,
       test_result  = stats::t.test(x = y[grp == groups[1]],
                                    y = y[grp == groups[2]],
                                    var.equal = TRUE),
       fitted_model = NULL, parametric = TRUE,
       warnings_list = warnings_list)
}


# -----------------------------------------------------------------------------
#' Execute a paired two-sample test
#' @noRd
.run_paired_two_sample <- function(y, groups, grp,
                                   normality_violated,
                                   test_type,
                                   warnings_list) {

  g1 <- y[grp == groups[1]]
  g2 <- y[grp == groups[2]]

  if (test_type %in% c("auto", "nonparametric")) {
    do_nonpar <- (test_type == "nonparametric") ||
                 (test_type == "auto" && normality_violated)
    if (do_nonpar) {
      label <- if (test_type == "nonparametric")
        "Wilcoxon signed-rank test (forced)" else "Wilcoxon signed-rank test"
      res <- withCallingHandlers(
        stats::wilcox.test(g1, g2, paired = TRUE),
        warning = function(w) {
          if (grepl("ties", conditionMessage(w), ignore.case = TRUE))
            warnings_list <<- c(warnings_list, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      return(list(test_used = label, test_result = res,
                  fitted_model = NULL, parametric = FALSE,
                  warnings_list = warnings_list))
    }
  }

  label <- if (test_type == "parametric") "Paired t-test (forced)" else "Paired t-test"
  list(test_used    = label,
       test_result  = stats::t.test(g1, g2, paired = TRUE),
       fitted_model = NULL, parametric = TRUE,
       warnings_list = warnings_list)
}


# -----------------------------------------------------------------------------
#' Execute an independent ANOVA-family test
#' @noRd
.run_independent_anova <- function(y, grp,
                                   normality_violated,
                                   variance_violated,
                                   test_type,
                                   warnings_list) {

  if (test_type %in% c("auto", "nonparametric")) {
    do_nonpar <- (test_type == "nonparametric") ||
                 (test_type == "auto" && normality_violated)
    if (do_nonpar) {
      label <- if (test_type == "nonparametric")
        "Kruskal-Wallis test (forced)" else "Kruskal-Wallis test"
      return(list(test_used = label,
                  test_result  = stats::kruskal.test(x = y, g = grp),
                  fitted_model = NULL, parametric = FALSE,
                  warnings_list = warnings_list))
    }
  }

  if (test_type == "auto" && variance_violated) {
    return(list(test_used    = "Welch's ANOVA",
                test_result  = stats::oneway.test(stats::formula(y ~ grp),
                                                  var.equal = FALSE),
                fitted_model = NULL, parametric = TRUE,
                warnings_list = warnings_list))
  }

  label        <- if (test_type == "parametric") "One-way ANOVA (forced)" else "One-way ANOVA"
  fitted_model <- stats::aov(y ~ grp)
  sa           <- summary(fitted_model)[[1]]
  test_result  <- list(
    statistic = stats::setNames(sa$`F value`[1], "F value"),
    parameter = stats::setNames(c(sa$Df[1], sa$Df[2]), c("df1", "df2")),
    p.value   = sa$`Pr(>F)`[1],
    method    = label,
    data.name = deparse(substitute(y))
  )
  list(test_used = label, test_result = test_result,
       fitted_model = fitted_model, parametric = TRUE,
       warnings_list = warnings_list)
}


# =============================================================================
#  SECTION 3 — Post-hoc construction helper (unexported)
# =============================================================================

# -----------------------------------------------------------------------------
#' Build a standardised post-hoc result data frame
#'
#' Accepts the raw output from any of \code{rstatix::tukey_hsd},
#' \code{rstatix::games_howell_test}, or \code{rstatix::dunn_test} and adds
#' \code{n1}, \code{n2}, \code{mean1}, \code{mean2}, formatted p columns,
#' \code{significant}, \code{p.adj.signif}, and \code{interpretation}.
#'
#' @param ph Raw data frame from rstatix.
#' @param posthoc_label Character string naming the post-hoc test used.
#' @param y Numeric outcome vector.
#' @param grp Factor grouping vector.
#' @param group_ns Named integer table of per-group n.
#' @param groups Character vector of group names (levels).
#' @param parametric Logical - use mean-based interpretation when \code{TRUE}.
#' @param test_alpha Significance threshold.
#'
#' @return A data frame with a standardised column set.
#' @noRd
.build_posthoc_df <- function(ph, posthoc_label, y, grp,
                              group_ns, groups, parametric,
                              test_alpha) {

  ph <- as.data.frame(ph)
  ph$posthoc_test <- posthoc_label

  # Drop rstatix's hardcoded p.adj.signif so we can recompute with test_alpha
  ph$p.adj.signif <- NULL

  # ---- ensure n1, n2 ----
  if (!all(c("n1", "n2") %in% names(ph))) {
    n_lookup <- stats::setNames(as.numeric(group_ns), names(group_ns))
    ph$n1    <- n_lookup[match(ph$group1, names(n_lookup))]
    ph$n2    <- n_lookup[match(ph$group2, names(n_lookup))]
  }

  # ---- raw p ----
  if (!"p" %in% names(ph))  ph$p <- NA_real_
  ph$p.format <- ifelse(
    is.na(ph$p), NA_character_,
    ifelse(ph$p < 0.001, "p < 0.001", sprintf("p = %.3f", ph$p))
  )

  # ---- p.adj ----
  if (!"p.adj" %in% names(ph)) ph$p.adj <- NA_real_
  ph$p.adj.format <- ifelse(
    is.na(ph$p.adj), NA_character_,
    ifelse(ph$p.adj < 0.001, "p < 0.001", sprintf("p = %.3f", ph$p.adj))
  )

  ph$significant <- !is.na(ph$p.adj) & ph$p.adj < test_alpha

  ph$p.adj.signif <- ifelse(
    ph$significant,
    ifelse(ph$p.adj < 0.001, "***",
    ifelse(ph$p.adj < 0.01,  "**",
    ifelse(ph$p.adj < 0.05,  "*",
           sprintf("* (p<%.2f)", test_alpha)))),
    "ns"
  )

  # ---- means ----
  summary_stats <- data.frame(
    group = groups,
    mean  = as.numeric(tapply(y, grp, mean)),
    stringsAsFactors = FALSE
  )
  ph$mean1 <- summary_stats$mean[match(ph$group1, summary_stats$group)]
  ph$mean2 <- summary_stats$mean[match(ph$group2, summary_stats$group)]

  # ---- interpretation ----
  if (parametric) {
    ph$interpretation <- ifelse(
      !ph$significant,
      "No significant difference between groups",
      ifelse(ph$mean1 < ph$mean2,
             paste0(ph$group1, " has lower mean than ",  ph$group2),
             paste0(ph$group1, " has higher mean than ", ph$group2))
    )
  } else {
    rks        <- rank(y)
    mean_ranks <- tapply(rks, grp, mean)
    ph$interpretation <- mapply(
      function(g1, g2, sig) {
        if (!isTRUE(sig)) return("No significant difference between groups")
        if (mean_ranks[g1] < mean_ranks[g2])
          paste0(g1, " tends to have smaller values than ", g2)
        else
          paste0(g1, " tends to have larger values than ", g2)
      },
      ph$group1, ph$group2, ph$significant,
      SIMPLIFY = TRUE, USE.NAMES = FALSE
    )
  }

  # ---- canonical column order ----
  final_cols <- c("group1", "group2", "n1", "n2", "statistic",
                  "p", "p.adj", "posthoc_test",
                  "p.format", "p.adj.format", "p.adj.signif",
                  "significant", "mean1", "mean2", "interpretation")
  for (col in final_cols) if (!col %in% names(ph)) ph[[col]] <- NA
  ph[, final_cols]
}


# =============================================================================
#  SECTION 4 — RM / Mixed-ANOVA helper (unexported)
# =============================================================================

# Pairwise t-tests for one significant RM / mixed ANOVA effect (one or two
# factors). Each subject gives one value per cell of the effect (its mean over
# the other within factors), so a main effect compares marginal means and a
# two-way interaction compares the levels of one factor (a within factor when
# there is one) at each level of the other: simple effects, with p-values
# adjusted within each level. Paired tests match values by subject, not by
# row order. Expects every subject to have every within cell.
.rm_posthoc <- function(df, dv, subject, eff, within, p_adjust_method) {
  target <- c(intersect(eff, within), eff)[1]
  by     <- setdiff(eff, target)
  paired <- target %in% within
  agg <- stats::aggregate(df[dv], df[c(subject, eff)], mean)
  agg <- agg[do.call(order, unname(agg[c(by, subject, target)])), , drop = FALSE]
  cm  <- stats::aggregate(agg[dv], agg[c(target, by)], mean)
  key <- do.call(paste, c(cm[c(target, by)], sep = "\r"))
  f   <- stats::as.formula(paste0("`", dv, "` ~ `", target, "`"))
  if (length(by)) agg <- dplyr::group_by(agg, dplyr::across(dplyr::all_of(by)))
  ph <- as.data.frame(rstatix::pairwise_t_test(agg, f, paired = paired,
                                               p.adjust.method = p_adjust_method,
                                               detailed = TRUE))
  at <- if (length(by)) paste0("\r", ph[[by]]) else ""
  ph$mean1 <- cm[[dv]][match(paste0(ph$group1, at), key)]
  ph$mean2 <- cm[[dv]][match(paste0(ph$group2, at), key)]
  ph$posthoc_test <- if (paired) "Pairwise t-test (paired)" else "Pairwise t-test (independent)"
  ph
}

# -----------------------------------------------------------------------------
#' Execute RM or mixed ANOVA and return a full run_diff-compatible result list
#'
#' Called exclusively from the single-outcome path of \code{\link{run_diff}} when
#' \code{within} is non-NULL.
#'
#' @return A list of class \code{"run_diff"}.
#' @noRd
.run_rm_anova <- function(x, metadata, outcome, group, within, subject_id,
                          test_family,
                          normality_method, alpha_normality,
                          alpha_sphericity,
                          type_sosquares, rm_effect_size, correction,
                          test_alpha, perform_posthoc, p_adjust_method,
                          verbose, warnings_list, parameters) {

  # ---- 0.  Build analysis data frame ----------------------------------------
  # Merge outcome from numeric x and factor columns from metadata
  df_rm <- metadata[, unique(c(subject_id, within, if (!is.null(group)) group)), drop = FALSE]
  df_rm[[outcome]] <- x[[outcome]]

  for (wf in within) df_rm[[wf]] <- as.factor(df_rm[[wf]])
  if (!is.null(group)) df_rm[[group]] <- as.factor(df_rm[[group]])
  df_rm[[subject_id]] <- as.factor(df_rm[[subject_id]])

  cc_rm <- stats::complete.cases(df_rm)
  if (sum(!cc_rm) > 0) {
    msg <- sprintf("Removing %d rows with missing values (RM/Mixed ANOVA).",
                   sum(!cc_rm))
    warnings_list <- c(warnings_list, msg)
    if (verbose) message(msg)
  }
  df_rm <- droplevels(df_rm[cc_rm, , drop = FALSE])

  # anova_test() silently drops subjects without a value in every within cell;
  # drop them here so the post hoc tests and the summary use the same subjects
  cell     <- interaction(df_rm[within], drop = TRUE)
  complete <- tapply(cell, df_rm[[subject_id]], function(v) all(levels(cell) %in% v))
  if (any(!complete, na.rm = TRUE)) {
    msg <- sprintf("Removing %d subject(s) without a value at every level of %s.",
                   sum(!complete, na.rm = TRUE), paste(within, collapse = " x "))
    warnings_list <- c(warnings_list, msg)
    if (verbose) message(msg)
    df_rm <- droplevels(df_rm[df_rm[[subject_id]] %in% names(complete)[complete %in% TRUE], , drop = FALSE])
  }

  # Safe internal column name to avoid formula-parsing issues
  safe_outcome         <- ".outcome_internal_"
  df_rm[[safe_outcome]] <- df_rm[[outcome]]

  # ---- 1.  Normality of residuals -------------------------------------------
  assumptions_rm <- data.frame(
    check = character(), result = character(),
    p_value = numeric(), decision = character(),
    stringsAsFactors = FALSE
  )

  rhs        <- paste(paste0("`", c(if (!is.null(group)) group, within), "`"),
                      collapse = " * ")
  lm_formula <- stats::as.formula(paste(safe_outcome, "~", rhs))
  lm_fit     <- tryCatch(stats::lm(lm_formula, data = df_rm), error = function(e) NULL)

  if (!is.null(lm_fit)) {
    nc <- .check_normality(lm_fit$residuals, NULL, normality_method,
                           alpha_normality, warnings_list)
    warnings_list <- nc$warnings_list
    nc$label      <- "Normality of residuals"
    assumptions_rm <- rbind(assumptions_rm,
                             .assumption_row(nc$label, nc$method,
                                             nc$p_value, nc$violated))
    if (nc$violated) {
      msg <- "Normality of residuals violated; interpret RM/mixed ANOVA results with caution."
      warnings_list <- c(warnings_list, msg)
      if (verbose) message("Warning: ", msg)
    }
  }

  # ---- 2.  rstatix::anova_test ----------------------------------------------
  anova_args <- list(
    data        = df_rm,
    dv          = safe_outcome,
    wid         = subject_id,
    within      = within,
    type        = type_sosquares,
    effect.size = rm_effect_size[1],
    detailed    = TRUE
  )
  if (test_family == "mixed_anova") anova_args[["between"]] <- group

  aov_res <- tryCatch(
    do.call(rstatix::anova_test, anova_args),
    error = function(e) stop("rstatix::anova_test failed: ", e$message)
  )

  aov_tbl <- as.data.frame(rstatix::get_anova_table(
    aov_res, correction = if (correction == "auto") "none" else correction))
  # rstatix's own "auto" corrects when Mauchly's p < 0.05; correct each effect
  # whose p is below alpha_sphericity instead
  sph_tbl  <- aov_res$`Mauchly's Test for Sphericity`
  violated <- if (correction == "auto" && !is.null(sph_tbl))
    as.character(sph_tbl$Effect[!is.na(sph_tbl$p) & sph_tbl$p < alpha_sphericity])
  if (length(violated)) {
    gg  <- as.data.frame(rstatix::get_anova_table(aov_res, correction = "GG"))
    row <- match(violated, aov_tbl$Effect)
    aov_tbl[row, ] <- gg[match(violated, gg$Effect), names(aov_tbl)]
  }

  # Second effect-size pass when both "ges" and "pes" requested
  if (length(rm_effect_size) == 2) {
    second_es        <- rm_effect_size[2]
    anova_args2      <- anova_args
    anova_args2$effect.size <- second_es
    aov_res2 <- tryCatch(
      do.call(rstatix::anova_test, anova_args2),
      error = function(e) {
        msg <- paste0("Second effect size ('", second_es, "') pass failed: ", e$message)
        warnings_list <<- c(warnings_list, msg)
        if (verbose) message("Warning: ", msg)
        NULL
      }
    )
    if (!is.null(aov_res2)) {
      aov_tbl2 <- as.data.frame(
        rstatix::get_anova_table(aov_res2, correction = correction)
      )
      if (second_es %in% names(aov_tbl2) && !second_es %in% names(aov_tbl)) {
        idx              <- match(aov_tbl$Effect, aov_tbl2$Effect)
        aov_tbl[[second_es]] <- aov_tbl2[[second_es]][idx]
      }
    }
  }

  # ---- 3.  Sphericity (Mauchly) ---------------------------------------------
  if (!is.null(aov_res$`Mauchly's Test for Sphericity`)) {
    mauchly_tbl <- as.data.frame(aov_res$`Mauchly's Test for Sphericity`)
    for (i in seq_len(nrow(mauchly_tbl))) {
      sph_p   <- mauchly_tbl$p[i]
      sph_eff <- as.character(mauchly_tbl$Effect[i])
      sph_dec <- ifelse(!is.na(sph_p) & sph_p < alpha_sphericity, "VIOLATED", "OK")
      assumptions_rm <- rbind(assumptions_rm, data.frame(
        check    = paste0("Sphericity (Mauchly): ", sph_eff),
        result   = sprintf("W = %.4f", mauchly_tbl$W[i]),
        p_value  = sph_p,
        decision = sph_dec,
        stringsAsFactors = FALSE
      ))
      if (sph_dec == "VIOLATED") {
        msg <- sprintf("Sphericity violated for '%s' (Mauchly p = %.4f); %s.", sph_eff, sph_p,
                       switch(correction, auto = , GG = "Greenhouse-Geisser correction applied",
                              HF = "Huynh-Feldt correction applied",
                              "no correction applied (correction = \"none\")"))
        warnings_list <- c(warnings_list, msg)
        if (verbose) message("Warning: ", msg)
      }
    }
    if (!is.null(aov_res$`Sphericity Corrections`)) {
      sph_cor <- as.data.frame(aov_res$`Sphericity Corrections`)
      for (i in seq_len(nrow(sph_cor))) {
        assumptions_rm <- rbind(assumptions_rm, data.frame(
          check    = paste0("GG epsilon: ", sph_cor$Effect[i]),
          result   = sprintf("eps = %.4f", sph_cor$GGe[i]),
          p_value  = sph_cor$`p[GG]`[i],
          decision = "INFO",
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  # ---- 4.  Effect size (primary / last effect) ------------------------------
  primary_row    <- aov_tbl[nrow(aov_tbl), ]
  primary_es_col <- rm_effect_size[1]

  es_rm <- if (primary_es_col %in% names(aov_tbl) &&
               !is.na(primary_row[[primary_es_col]])) {
    es_val   <- as.numeric(primary_row[[primary_es_col]])
    es_label <- if (primary_es_col == "ges") "Generalized eta-squared (ges)"
                else                         "Partial eta-squared (pes)"
    .es_entry(es_val, NA_real_, NA_real_, "eta2", es_label)
  } else NULL

  # ---- 5.  Post-hoc ----------------------------------------------------------
  posthoc_rm  <- NULL
  sig_effects <- aov_tbl$Effect[!is.na(aov_tbl$p) & aov_tbl$p < test_alpha]

  if (perform_posthoc && requireNamespace("rstatix", quietly = TRUE) &&
      length(sig_effects) > 0) {

    ph_list <- list()
    for (eff in sig_effects) {
      eff_factors <- trimws(strsplit(eff, ":")[[1]])
      if (!all(eff_factors %in% c(within, group))) next   # "(Intercept)"
      if (length(eff_factors) > 2) {
        warnings_list <- c(warnings_list, sprintf(
          "No post hoc tests for the interaction '%s'; analyse subsets of the data.", eff))
        next
      }

      ph_one <- tryCatch(
        .rm_posthoc(df_rm, safe_outcome, subject_id, eff_factors, within, p_adjust_method),
        error = function(e) {
          msg <- paste0("Post-hoc failed for effect '", eff, "': ", e$message)
          warnings_list <<- c(warnings_list, msg)
          if (verbose) message(msg)
          NULL
        })

      if (!is.null(ph_one) && nrow(ph_one) > 0) {
        ph_one$effect  <- eff
        ph_list[[eff]] <- ph_one
      }
    }

    if (length(ph_list) > 0) {
      all_cols <- unique(unlist(lapply(ph_list, names)))
      ph_list  <- lapply(ph_list, function(df) {
        for (cn in setdiff(all_cols, names(df))) df[[cn]] <- NA
        df[, all_cols, drop = FALSE]
      })
      posthoc_rm           <- do.call(rbind, ph_list)
      rownames(posthoc_rm) <- NULL

      if ("p.adj" %in% names(posthoc_rm)) {
        posthoc_rm$significant <- posthoc_rm$p.adj < test_alpha
        posthoc_rm$p.adj.signif <- ifelse(
          posthoc_rm$p.adj < test_alpha,
          ifelse(posthoc_rm$p.adj < 0.001, "***",
          ifelse(posthoc_rm$p.adj < 0.01,  "**",
          ifelse(posthoc_rm$p.adj < 0.05,  "*",
                 sprintf("* (p<%.2f)", test_alpha)))),
          "ns"
        )
        posthoc_rm$p.adj.format <- ifelse(
          posthoc_rm$p.adj < 0.001, "p < 0.001",
          sprintf("p = %.3f", posthoc_rm$p.adj)
        )
      }
      if ("p" %in% names(posthoc_rm)) {
        posthoc_rm$p.format <- ifelse(
          is.na(posthoc_rm$p), NA_character_,
          ifelse(posthoc_rm$p < 0.001, "p < 0.001",
                 sprintf("p = %.3f", posthoc_rm$p))
        )
      }

      posthoc_rm$interpretation <- ifelse(
        !posthoc_rm$significant %in% TRUE,
        "No significant difference",
        ifelse(!is.na(posthoc_rm$mean1) & !is.na(posthoc_rm$mean2) &
                 posthoc_rm$mean1 < posthoc_rm$mean2,
               paste0(posthoc_rm$group1, " has lower mean than ",  posthoc_rm$group2),
               paste0(posthoc_rm$group1, " has higher mean than ", posthoc_rm$group2))
      )
    }
  }

  # ---- 6.  Data summary ------------------------------------------------------
  summary_factors <- if (test_family == "mixed_anova") c(group, within) else within

  ds_rm <- tryCatch({
    agg <- stats::aggregate(
      stats::as.formula(
        paste(safe_outcome, "~",
              paste(paste0("`", summary_factors, "`"), collapse = " + "))
      ),
      data = df_rm,
      FUN  = function(v) c(n      = length(v),
                            mean   = mean(v),
                            sd     = stats::sd(v),
                            se     = stats::sd(v) / sqrt(length(v)),
                            median = stats::median(v),
                            q25    = stats::quantile(v, 0.25, names = FALSE),
                            q75    = stats::quantile(v, 0.75, names = FALSE),
                            min    = min(v),
                            max    = max(v))
    )
    stats_mat        <- as.data.frame(agg[[safe_outcome]])
    names(stats_mat) <- c("n", "mean", "sd", "se", "median",
                          "q25", "q75", "min", "max")
    cbind(agg[, summary_factors, drop = FALSE], stats_mat)
  }, error = function(e) {
    warning("Could not build data_summary for RM/mixed ANOVA: ", e$message)
    NULL
  })

  # ---- 7.  Verbose output ----------------------------------------------------
  if (verbose) {
    message("\n--- RM/Mixed ANOVA Results ---")
    message(sprintf("Design: %s", test_family))
    show <- function(d) message(paste(utils::capture.output(print(d)), collapse = "\n"))
    show(aov_tbl)
    if (!is.null(posthoc_rm) && nrow(posthoc_rm) > 0) {
      message(sprintf("\n--- Post-Hoc (Pairwise t-test, adj: %s) ---", p_adjust_method))
      sig_ph <- posthoc_rm[posthoc_rm$significant %in% TRUE, ]
      if (nrow(sig_ph) > 0) show(sig_ph) else message("No significant pairwise differences.")
    }
  }

  # ---- 8.  test_result stub (compatibility with print/summary) ---------------
  test_result_rm <- list(
    statistic   = stats::setNames(as.numeric(primary_row$F), "F value"),
    parameter   = stats::setNames(
      c(as.numeric(primary_row$DFn), as.numeric(primary_row$DFd)),
      c("DFn", "DFd")
    ),
    p.value     = as.numeric(primary_row$p),
    method      = test_family,
    anova_table = aov_tbl
  )

  # ---- 9.  Return ------------------------------------------------------------
  result_rm <- list(
    test_used      = switch(test_family,
      one_way_rm_anova = "One-way Repeated Measures ANOVA",
      two_way_rm_anova = "Two-way Repeated Measures ANOVA",
      mixed_anova      = "Two-way Mixed ANOVA"
    ),
    test_result    = test_result_rm,
    effect_size    = es_rm,
    posthoc_result = posthoc_rm,
    assumptions    = assumptions_rm,
    parametric     = TRUE,
    data_summary   = ds_rm,
    anova_table    = aov_tbl,
    sphericity     = aov_res$`Mauchly's Test for Sphericity`,
    sphericity_corrections = aov_res$`Sphericity Corrections`,
    outcome        = outcome,
    group_var      = group,
    within_vars    = within,
    subject_id_var = subject_id,
    paired         = FALSE,
    test_type      = parameters$test_type,
    test_alpha     = test_alpha,
    subgroup_analysis = NULL,
    warnings       = warnings_list,
    parameters     = parameters,
    raw_data       = df_rm
  )
  class(result_rm) <- "run_diff"
  result_rm
}


# =============================================================================
#  SECTION 5 — Effect-size helper (unexported)
# =============================================================================

# One effect size with its benchmark magnitude (see .es_bench); `extra` is
# appended inside the brackets of the interpretation.
.es_entry <- function(est, lo, hi, type, metric, extra = "") {
  mag <- .es_label(est, type)
  list(estimate = est, ci_low = lo, ci_high = hi, magnitude = mag, metric = metric,
       interpretation = sprintf("Effect size: %s (%s = %.3f%s; %s)", mag, metric, est,
                                extra, .es_source(mag, type)))
}

# -----------------------------------------------------------------------------
#' Compute the appropriate effect size for a classical run_diff result
#'
#' @return A list with \code{estimate}, \code{ci_low}, \code{ci_high},
#'   \code{magnitude}, \code{metric}, and \code{interpretation}.
#' @noRd
.compute_effect_size <- function(y, grp, groups,
                                 test_family, parametric_used,
                                 variance_violated,
                                 fitted_model,
                                 warnings_list) {

  if (!requireNamespace("effectsize", quietly = TRUE))
    return(list(result = NULL, warnings_list = warnings_list))

  es_result <- tryCatch({
    if (test_family %in% c("independent_two_sample", "paired_two_sample")) {
      is_paired_fam <- (test_family == "paired_two_sample")
      if (parametric_used) {
        es     <- effectsize::cohens_d(
                    x         = y[grp == groups[1]],
                    y         = y[grp == groups[2]],
                    pooled_sd = !variance_violated,
                    paired    = is_paired_fam,
                    verbose   = FALSE
                  )
        .es_entry(es$Cohens_d, es$CI_low, es$CI_high, if (is_paired_fam) "dz" else "d",
                  if (is_paired_fam) "Cohen's d (paired)" else "Cohen's d")
      } else {
        es     <- effectsize::rank_biserial(
                    x       = y[grp == groups[1]],
                    y       = y[grp == groups[2]],
                    paired  = is_paired_fam,
                    verbose = FALSE
                  )
        .es_entry(es$r_rank_biserial, es$CI_low, es$CI_high, "r",
                  if (is_paired_fam) "Rank-biserial correlation (paired)"
                  else "Rank-biserial correlation")
      }
    } else {
      # independent_anova
      if (parametric_used) {
        es_model <- if (is.null(fitted_model)) {
          warnings_list <<- c(warnings_list,
            "Eta-squared calculated from standard ANOVA (Welch's ANOVA used for test).")
          stats::aov(y ~ grp)
        } else fitted_model
        # Two-sided intervals, like those of d and r (effectsize defaults
        # to one-sided intervals for squared indices, with upper bound 1)
        es     <- effectsize::eta_squared(es_model, ci = 0.95, alternative = "two.sided",
                                          verbose = FALSE)
        # Cohen's f (f^2 = eta2 / (1 - eta2)) is what G*Power asks for
        .es_entry(es$Eta2, es$CI_low, es$CI_high, "eta2", "Eta-squared",
                  sprintf(", Cohen's f = %.3f", sqrt(es$Eta2 / (1 - es$Eta2))))
      } else {
        es     <- effectsize::rank_epsilon_squared(x = y, groups = grp, ci = 0.95,
                                                   alternative = "two.sided", verbose = FALSE)
        .es_entry(es$rank_epsilon_squared, es$CI_low %||% NA_real_,
                  es$CI_high %||% NA_real_, "eta2", "Rank epsilon-squared")
      }
    }
  }, error = function(e) {
    msg <- paste("Could not calculate effect size:", e$message)
    warnings_list <<- c(warnings_list, msg)
    NULL
  })

  list(result = es_result, warnings_list = warnings_list)
}


# =============================================================================
#  SECTION 6 — Public API
# =============================================================================

#' Automatic Statistical Comparison with Comprehensive Analysis
#'
#' @title Automatic Statistical Comparison with Comprehensive Analysis
#'
#' @description
#' Performs an automatic comparison of a numeric outcome variable across two or
#' more groups. Intelligently selects the appropriate statistical test
#' (parametric or non-parametric) based on checks for normality (of data or
#' residuals) and homogeneity of variances, calculates effect sizes, and
#' performs post-hoc tests when appropriate.
#'
#' When \code{outcome} is a character vector of length > 1 and
#' \code{summary_table = TRUE}, an additional \code{$summary_table} element is
#' returned alongside the per-outcome list.
#'
#' When \code{subgroup} is also specified and \code{summary_table = TRUE},
#' additional named elements \code{$summary_table_<subgroup_var>} (one per
#' subgroup variable) are appended; each is a named list of per-level summary
#' tables, e.g. \code{$summary_table_Gender$Male}.
#'
#' @details
#' \strong{Test Family Selection:}
#' If \code{paired = FALSE}, independent groups are compared. With 2 groups an
#' independent or paired two-sample test is chosen; with > 2 groups an
#' ANOVA-family test is used.
#'
#' \strong{Assumption Checking (\code{test_type = "auto"}):}
#' \itemize{
#'   \item \strong{Normality:} Shapiro-Wilk (n < 50) or Lilliefors (n >= 50)
#'     under \code{"auto"}. Per-group for 2-group comparisons; on model
#'     residuals for > 2 groups.
#'   \item \strong{Homogeneity of Variance:} Levene's test centred at the
#'     median (the Brown-Forsythe variant; \code{car::leveneTest()}). When it
#'     cannot be computed, unequal variances are assumed (Welch tests).
#'   \item \strong{Sphericity (RM / mixed ANOVA):} Mauchly's test; with
#'     \code{correction = "auto"} the Greenhouse-Geisser correction is applied
#'     to each within-subject effect whose Mauchly p-value is below
#'     \code{alpha_sphericity}.
#' }
#'
#' \strong{Test Selection Logic (\code{test_type = "auto"}):}
#' \itemize{
#'   \item Independent two-sample: Mann-Whitney U (normality violated) ->
#'     Welch's t (variance violated) -> Student's t.
#'   \item Paired two-sample: Wilcoxon signed-rank (normality violated) ->
#'     Paired t.
#'   \item Independent > 2 groups: Kruskal-Wallis (normality violated) ->
#'     Welch's ANOVA (variance violated) -> One-way ANOVA.
#' }
#'
#' \strong{Post-Hoc Tests (> 2 groups, significant omnibus):}
#' Tukey HSD (ANOVA), Games-Howell (Welch's ANOVA), Dunn's test
#' (Kruskal-Wallis), Pairwise t-test (RM / Mixed ANOVA).
#'
#' \strong{Effect Sizes:}
#' Cohen's d / paired Cohen's d (t-tests), rank-biserial correlation
#' (Wilcoxon/Mann-Whitney), eta-squared (ANOVA; Cohen's f is added to the
#' interpretation), epsilon-squared (Kruskal-Wallis), generalized or partial
#' eta-squared (RM / Mixed ANOVA).
#'
#' \strong{Effect Size Magnitude:} the absolute estimate is compared with
#' the benchmarks of Cohen (1988), as used by the \pkg{sampsizer} package:
#' d (also paired d) 0.2 small, 0.5 medium, 0.8 large, extended with 0.01
#' very small, 1.2 very large and 2.0 huge (Sawilowsky, 2009); correlations
#' (rank-biserial) 0.1, 0.3, 0.5; eta-squared, epsilon-squared and partial or
#' generalized eta-squared 0.01, 0.06, 0.14, extended with 0.265 very large
#' and 0.5 huge (Sawilowsky's d benchmarks converted). A value within 1% of
#' a benchmark takes its name, a value between two benchmarks is labelled
#' with both (e.g. \code{"small-to-medium"}), and a value below the first is
#' \code{"below small"} (or \code{"below very small"}).
#'
#' \strong{Non-Parametric Interpretation (Stochastic Dominance):}
#' For non-parametric tests the \code{interpretation} column reads
#' "X tends to have larger/smaller values than Y".
#'
#' @param x A data frame (or an object of class \code{"run_DIpreprocess"})
#'   containing at least the numeric outcome column(s). Non-numeric columns
#'   are permitted and ignored; only the column(s) named in \code{outcome}
#'   must be numeric. When \code{metadata} is \code{NULL}, \code{x} is also
#'   used as the metadata source (single data-frame workflow).
#' @param metadata A data frame containing sample-level metadata (e.g.,
#'   grouping, subgroups, subject IDs). When \code{NULL} (default),
#'   \code{x} is used for both feature values and metadata - useful when a
#'   single data frame holds all columns (see Examples).
#' @param outcome A character string or character vector naming the numeric
#'   outcome variable(s) found in \code{x}. Missing or \code{NULL}: every
#'   numeric column of \code{x} except \code{group}, \code{within} and
#'   \code{subject_id}.
#' @param group A character string naming the grouping variable found in
#'   \code{metadata}. May be \code{NULL} for pure within-subjects designs.
#' @param filter Optional character vector of levels in \code{group} to exclude
#'   from the analysis. If \code{x} is a \code{run_DIpreprocess} object,
#'   defaults to the identified QC types.
#' @param within Character vector of within-subject factor column name(s)
#'   found in \code{metadata}.
#'   When supplied, \code{subject_id} must also be provided. Triggers
#'   repeated-measures or mixed-ANOVA logic.
#' @param subject_id Character string naming the subject identifier column
#'   found in \code{metadata}. Used in two contexts:
#'   \enumerate{
#'     \item \strong{Repeated-measures / mixed ANOVA} (\code{within} is
#'       non-\code{NULL}): required.
#'     \item \strong{Paired two-sample test} (\code{paired = TRUE},
#'       two groups): optional but strongly recommended. When supplied,
#'       rows are sorted by subject within each group so that
#'       \code{group1[i]} and \code{group2[i]} refer to the same subject,
#'       and subjects not measured in both groups are dropped. Without
#'       \code{subject_id}, row order is assumed to define the pairing
#'       (a warning is issued).
#'   }
#' @param paired Logical; whether to treat observations as paired (two-sample
#'   designs only). Default \code{FALSE}.
#'   \itemize{
#'     \item Normality is assessed on the \strong{within-subject differences}
#'       rather than per group.
#'     \item Homogeneity of variance is not tested (irrelevant for paired
#'       designs).
#'     \item Provide \code{subject_id} to guarantee correct pair alignment
#'       when rows are not already sorted by subject within each group.
#'   }
#' @param test_type One of \code{"auto"} (default), \code{"parametric"}, or
#'   \code{"nonparametric"}.
#' @param normality_method One of \code{"auto"} (default), \code{"shapiro"},
#'   or \code{"lilliefors"}.
#' @param alpha_normality Significance level for normality tests. Default
#'   \code{0.05}.
#' @param alpha_variance Significance level for the variance-homogeneity test.
#'   Default \code{0.05}.
#' @param alpha_sphericity Significance level for Mauchly's test. Default
#'   \code{0.05}.
#' @param type_sosquares Integer (1, 2, or 3) specifying the sums-of-squares
#'   type for RM / mixed ANOVA. Default \code{2}.
#' @param rm_effect_size Character vector; one or both of \code{"ges"}
#'   (generalized eta-squared, default) and \code{"pes"} (partial
#'   eta-squared). Generalized eta-squared is the default because it is
#'   directly comparable across designs that differ in the number of within-
#'   and between-subject factors. Use \code{"pes"} when matching output from
#'   software such as SPSS. Specify \code{c("ges", "pes")} to compute both;
#'   the first listed metric is treated as primary. Applies only to RM / mixed
#'   ANOVA designs.
#' @param correction Sphericity correction: \code{"auto"} (default; applies
#'   Greenhouse-Geisser when sphericity is violated), \code{"GG"},
#'   \code{"HF"}, or \code{"none"}. Applies only to RM / mixed ANOVA.
#' @param test_alpha Significance level for the final test. Default \code{0.05}.
#' @param min_n_threshold Minimum per-group sample size. Default \code{3}.
#' @param calculate_effect_size Logical. Default \code{TRUE}.
#' @param perform_posthoc Logical. Default \code{TRUE}.
#' @param p_adjust_method P-value adjustment method for multiple testing correction.
#'   Applied to post-hoc comparison p-values (when available) and to main test 
#'   p-values in summary tables when multiple outcomes are analyzed.
#'   Default \code{"BH"}.
#' @param group_order Optional character vector specifying group level order.
#' @param subgroup Optional character vector of column names in \code{metadata}
#'   for stratified analysis.
#' @param summary_table Logical; when \code{outcome} has length > 1 and
#'   \code{TRUE}, appends \code{$summary_table} (and subgroup summary tables)
#'   to the returned list. Default \code{FALSE}.
#' @param simplify Logical; when \code{summary_table = TRUE}, controls whether
#'   \code{$summary_table} (and subgroup tables) are post-processed into a
#'   compact, presentation-ready form (class \code{"run_diff_summary"}, with
#'   an \code{\link{as_gt}} method): values are formatted, the effect size and
#'   its confidence interval are merged, and superscripts on the p-values
#'   identify the test used. Default \code{TRUE}.
#' @param n_digits_pvalues Numeric or \code{NULL}; decimal places for
#'   the p-value columns in \code{$summary_table} when
#'   \code{simplify = TRUE}. \code{NULL} auto-formats (3 d.p. when
#'   \eqn{p < 0.10}, otherwise 1 d.p.), matching \code{\link{run_summarytable}}'s
#'   \code{n_digits_pvalues}. Default \code{3}.
#' @param n_digits Integer; decimal places for numeric \code{$summary_table}
#'   columns (statistic, group means, effect-size estimate/CI) when
#'   \code{simplify = TRUE}. Default \code{2}.
#' @param zero_as_exp Logical; when \code{TRUE} (default) and
#'   \code{simplify = TRUE}, numeric \code{$summary_table} values that round
#'   to \code{0} at \code{n_digits} but are genuinely non-zero are shown in
#'   scientific notation, matching \code{\link{run_summarytable}}'s \code{zero_as_exp}.
#' @param verbose Logical. Print progress messages. Default \code{FALSE}.
#' @param num_cores Integer or \code{"max"} (all cores but two). With several
#'   outcomes, the outcomes are analysed in parallel on this many cores (one
#'   core per outcome; random streams follow the caller's seed); with one
#'   outcome, the per-group normality checks are. Default \code{1}.
#'
#' @return When \code{outcome} is a single string, a list of class
#'   \code{"run_diff"} containing: \code{test_used}, \code{test_result},
#'   \code{effect_size}, \code{posthoc_result}, \code{assumptions},
#'   \code{parametric}, \code{data_summary}, \code{outcome},
#'   \code{group_var}, \code{within_vars} (RM only), \code{subject_id_var}
#'   (RM only), \code{anova_table} (RM only), \code{sphericity} (RM only),
#'   \code{sphericity_corrections} (RM only), \code{paired}, \code{test_type},
#'   \code{test_alpha}, \code{subgroup_analysis}, \code{warnings},
#'   \code{parameters}, \code{raw_data}.
#'
#'   When \code{outcome} is length > 1, a named list of \code{"run_diff"}
#'   objects, optionally with \code{$summary_table} and
#'   \code{$summary_table_<sg>} elements. The summary table is ready for
#'   reports, with columns \code{Variable}, \code{Statistic}, \code{df}, one
#'   \code{Mean (<group>)} per group, \code{ES measure}, \code{ES (95\% CI)},
#'   \code{Magnitude}, \code{Significant pairs}, \code{Pairs tested},
#'   \code{p-value}, \code{Adjusted p-value}, \code{Significant} and
#'   \code{Interpretation}. With \code{simplify = FALSE} it also has
#'   \code{Test}, and \code{ES}, \code{ES CI lower} and \code{ES CI upper}
#'   replace \code{ES (95\% CI)}.
#'
#'
#' @author John Lennon L. Calorio
#'
#' @seealso \code{\link[dimsprepr]{run_DIpreprocess}}, \code{\link{run_summarytable}}, \code{\link{get_volcanodata}}
#' 
#' @note
#' The data each design needs. The \code{outcome} is always numeric. All
#' columns may sit in one data frame, or the outcomes in \code{x} and the
#' design columns in \code{metadata}, with rows in the same order. Paired and
#' repeated designs are in long format.
#'
#' | **Design** | **Arguments** | **Data needed** |
#' |---|---|---|
#' | 2 independent groups | `group` | One row per subject; 2 `group` levels |
#' | 3 or more groups | `group` | One row per subject; 3 or more `group` levels |
#' | 2 paired groups | `paired`, `subject_id` | One row per subject per group |
#' | Repeated measures | `within`, `subject_id` | One row per subject per `within` level |
#' | Mixed design | plus `group` | As above; each subject in one `group` level |
#'
#' Paired groups (\code{paired = TRUE}): with \code{subject_id}, both groups
#' are sorted by subject and subjects not measured in both are dropped (with a
#' warning); without it, the k-th rows of the two groups form a pair, so both
#' groups need the same number of rows (a warning is given). Normality is then
#' tested on the within-subject differences (see the second example).
#' Repeated measures: subjects without a value at every level of
#' \code{within} are dropped. A group with fewer than \code{min_n_threshold}
#' (3) observations gives a warning.
#'
#' @references
#' Shapiro SS, Wilk MB (1965). An analysis of variance test for normality
#'   (complete samples). \emph{Biometrika}, 52(3-4), 591-611.
#'   \doi{10.1093/biomet/52.3-4.591}
#'
#' Lilliefors HW (1967). On the Kolmogorov-Smirnov test for normality with
#'   mean and variance unknown. \emph{Journal of the American Statistical
#'   Association}, 62(318), 399-402. \doi{10.1080/01621459.1967.10482916}
#'
#' Levene H (1960). Robust tests for equality of variances. In I. Olkin (Ed.),
#'   \emph{Contributions to Probability and Statistics} (pp. 278-292).
#'   Stanford University Press.
#'
#' Brown MB, Forsythe AB (1974). Robust tests for the equality of variances.
#'   \emph{Journal of the American Statistical Association}, 69(346), 364-367.
#'   \doi{10.1080/01621459.1974.10482955}
#'
#' Mauchly JW (1940). Significance test for sphericity of a normal n-variate
#'   distribution. \emph{The Annals of Mathematical Statistics}, 11(2),
#'   204-209. \doi{10.1214/aoms/1177731915}
#'
#' Greenhouse SW, Geisser S (1959). On methods in the analysis of profile
#'   data. \emph{Psychometrika}, 24(2), 95-112. \doi{10.1007/BF02289823}
#'
#' Welch BL (1947). The generalization of 'Student's' problem when several
#'   different population variances are involved. \emph{Biometrika}, 34(1-2),
#'   28-35. \doi{10.1093/biomet/34.1-2.28}
#'
#' Welch BL (1951). On the comparison of several mean values: an alternative
#'   approach. \emph{Biometrika}, 38(3-4), 330-336.
#'   \doi{10.1093/biomet/38.3-4.330}
#'
#' Mann HB, Whitney DR (1947). On a test of whether one of two random
#'   variables is stochastically larger than the other. \emph{The Annals of
#'   Mathematical Statistics}, 18(1), 50-60. \doi{10.1214/aoms/1177730491}
#'
#' Wilcoxon F (1945). Individual comparisons by ranking methods.
#'   \emph{Biometrics Bulletin}, 1(6), 80-83. \doi{10.2307/3001968}
#'
#' Kruskal WH, Wallis WA (1952). Use of ranks in one-criterion variance
#'   analysis. \emph{Journal of the American Statistical Association},
#'   47(260), 583-621. \doi{10.1080/01621459.1952.10483441}
#'
#' Tukey JW (1949). Comparing individual means in the analysis of variance.
#'   \emph{Biometrics}, 5(2), 99-114. \doi{10.2307/3001913}
#'
#' Games PA, Howell JF (1976). Pairwise multiple comparison procedures with
#'   unequal n's and/or variances: a Monte Carlo study. \emph{Journal of
#'   Educational Statistics}, 1(2), 113-125. \doi{10.3102/10769986001002113}
#'
#' Dunn OJ (1964). Multiple comparisons using rank sums. \emph{Technometrics},
#'   6(3), 241-252. \doi{10.1080/00401706.1964.10490181}
#'
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Olejnik S, Algina J (2003). Generalized eta and omega squared statistics:
#'   measures of effect size for some common research designs.
#'   \emph{Psychological Methods}, 8(4), 434-447.
#'   \doi{10.1037/1082-989X.8.4.434}
#'
#' Sawilowsky SS (2009). New effect size rules of thumb. \emph{Journal of
#'   Modern Applied Statistical Methods}, 8(2), 597-599.
#'   \doi{10.22237/jmasm/1257035100}
#'
#' Ben-Shachar MS, Ludecke D, Makowski D (2020). effectsize: Estimation of
#'   effect size indices and standardized parameters. \emph{Journal of Open
#'   Source Software}, 5(56), 2815. \doi{10.21105/joss.02815}
#'
#' Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
#'   practical and powerful approach to multiple testing. \emph{Journal of the
#'   Royal Statistical Society: Series B}, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}
#'
#' @examples
#' res_iris <- run_diff(iris, outcome = "Sepal.Length", group = "Species")
#' res_iris
#' res_iris$posthoc_result
#'
#' run_diff(sleep, outcome = "extra", group = "group",
#'          paired = TRUE, subject_id = "ID")
#'
#' \donttest{
#' outcomes <- c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width")
#' res_multi <- run_diff(iris[outcomes], iris["Species"], outcomes, "Species",
#'                       summary_table = TRUE)
#' res_multi$summary_table
#'
#' set.seed(1)
#' df_long <- data.frame(
#'   ID        = factor(rep(1:12, each = 3)),
#'   Time      = factor(rep(c("T1", "T2", "T3"), 12)),
#'   Group     = rep(c("A", "B"), each = 18),
#'   HeartRate = rnorm(36, 70, 5) + rep(c(0, 3, 6), 12)
#' )
#' run_diff(df_long, outcome = "HeartRate", within = "Time", subject_id = "ID")
#' run_diff(df_long, outcome = "HeartRate", group = "Group",
#'          within = "Time", subject_id = "ID")
#' }
#' @export
run_diff <- function(
    x,
    metadata              = NULL,
    outcome,
    group                 = NULL,
    filter                = NULL,
    within                = NULL,
    subject_id            = NULL,
    paired                = FALSE,
    test_type             = c("auto", "parametric", "nonparametric"),
    normality_method      = c("auto", "shapiro", "lilliefors"),
    alpha_normality       = 0.05,
    alpha_variance        = 0.05,
    alpha_sphericity      = 0.05,
    type_sosquares        = 2,
    rm_effect_size        = "ges",
    correction            = "auto",
    test_alpha            = 0.05,
    min_n_threshold       = 3,
    calculate_effect_size = TRUE,
    perform_posthoc       = TRUE,
    p_adjust_method       = "BH",
    group_order           = NULL,
    subgroup              = NULL,
    summary_table         = FALSE,
    simplify              = TRUE,
    n_digits_pvalues      = 3,
    n_digits              = 2,
    zero_as_exp           = TRUE,
    verbose               = FALSE,
    num_cores             = 1
) {

  # --- run_DIpreprocess integration ------------------------------------------
  if (.is_di(x)) {
    di <- .di_unpack(x)
    if (is.null(metadata)) metadata <- di$metadata
    if (missing(outcome) || is.null(outcome)) outcome <- names(di$data)
    if (is.null(group)) group <- di$group
    if (is.null(filter)) filter <- di$qc
    x <- di$data
  }
  if (is.matrix(x)) x <- as.data.frame(x)

  # --- Default outcome: every numeric column except the design columns ---
  if (missing(outcome) || is.null(outcome)) {
    outcome <- setdiff(names(x)[vapply(x, is.numeric, logical(1))],
                       c(group, within, subject_id))
  }

  # --- Basic Alignment Validation --------------------------------------------
  if (!is.data.frame(x)) stop("'x' must be a data frame or matrix of features.")
  # Allow metadata = NULL: treat x as its own metadata (single-df usage).
  if (is.null(metadata)) metadata <- x
  if (nrow(x) != nrow(metadata)) {
    stop(sprintf("Row mismatch: 'x' has %d rows, but 'metadata' has %d rows.", 
                 nrow(x), nrow(metadata)))
  }

  # --- Validate that the requested outcome column(s) are numeric -------------
  # We only enforce this on the outcome column(s); non-outcome columns in x
  # are ignored so a caller can pass a mixed data frame as x.
  check_cols <- intersect(outcome, names(x))
  non_numeric_cols <- check_cols[!vapply(x[check_cols], is.numeric, logical(1))]
  if (length(non_numeric_cols) > 0) {
    stop(sprintf("Outcome column(s) in 'x' must be numeric. Non-numeric: %s",
                 paste(non_numeric_cols, collapse = ", ")))
  }

  # --- Filtering -------------------------------------------------------------
  if (!is.null(group) && !is.null(filter)) {
    if (!is.character(filter)) stop("'filter' must be a character vector.")
    if (!group %in% names(metadata)) {
      stop(paste0("Group variable '", group, "' not found in 'metadata'."))
    }

    grp_raw <- as.character(metadata[[group]])
    keep_rows <- !grp_raw %in% filter

    if (sum(keep_rows) == 0L) stop("After applying 'filter', no rows remain.")
    if (sum(!keep_rows) > 0L) {
      x <- x[keep_rows, , drop = FALSE]
      metadata <- metadata[keep_rows, , drop = FALSE]
      if (verbose) message(sprintf("Filtered out %d rows based on 'filter' levels.", sum(!keep_rows)))
    }
  }

  # ===========================================================================
  #  Multi-outcome dispatch
  # ===========================================================================
  if (length(outcome) > 1) {
    if (!is.logical(summary_table) || length(summary_table) != 1L)
      stop("'summary_table' must be a single logical value (TRUE or FALSE).")
    if (!is.logical(simplify) || length(simplify) != 1L)
      stop("'simplify' must be a single logical value (TRUE or FALSE).")
    if (!is.null(n_digits_pvalues) &&
        (!is.numeric(n_digits_pvalues) || n_digits_pvalues <= 0))
      stop("'n_digits_pvalues' must be a positive numeric value or NULL.")
    if (!is.numeric(n_digits) || length(n_digits) != 1L || n_digits < 0)
      stop("'n_digits' must be a single non-negative numeric value.")
    if (!is.logical(zero_as_exp) || length(zero_as_exp) != 1L)
      stop("'zero_as_exp' must be TRUE or FALSE.")

    # With several outcomes, num_cores parallelises across outcomes (each
    # outcome then runs on one core). A failed outcome returns its message.
    args <- list(
      x = x, metadata = metadata, group = group, within = within,
      subject_id = subject_id, paired = paired,
      test_type = test_type, normality_method = normality_method,
      alpha_normality = alpha_normality, alpha_variance = alpha_variance,
      alpha_sphericity = alpha_sphericity,
      type_sosquares = type_sosquares, rm_effect_size = rm_effect_size,
      correction = correction, test_alpha = test_alpha,
      min_n_threshold = min_n_threshold,
      calculate_effect_size = calculate_effect_size,
      perform_posthoc = perform_posthoc, p_adjust_method = p_adjust_method,
      group_order = group_order, subgroup = subgroup,
      verbose = verbose, num_cores = 1L
    )
    one <- function(oc) tryCatch(do.call(.run_diff_single, c(args, list(outcome = oc))),
                                 error = function(e) conditionMessage(e))
    # Ship only `args` to the workers, not this whole frame
    environment(one) <- list2env(list(args = args), parent = environment(run_diff))
    n_cores <- if (identical(num_cores, "max"))
      max(1L, parallel::detectCores() - 2L, na.rm = TRUE) else as.integer(num_cores)
    n_cores <- min(n_cores, length(outcome))
    results <- if (n_cores > 1L) {
      cl <- parallel::makeCluster(n_cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      # Reproducible random streams (bootstrap CIs) given the caller's seed
      parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1L))
      parallel::parLapply(cl, outcome, one)
    } else {
      lapply(outcome, one)
    }
    failed <- vapply(results, is.character, logical(1))
    for (i in which(failed))
      warning(paste0("run_diff failed for outcome '", outcome[i], "': ", results[[i]]),
              call. = FALSE)
    results[failed] <- list(NULL)
    names(results) <- outcome

    if (summary_table) {
      results[["summary_table"]] <- .build_summary_table(
        results, outcome, test_alpha, p_adjust_method,
        simplify = simplify, n_digits_pvalues = n_digits_pvalues,
        n_digits = n_digits, zero_as_exp = zero_as_exp
      )

      if (!is.null(subgroup)) {
        for (sg in subgroup) { # Subgroup analysis for multi-outcome summary table
          sg_levels <- if (is.factor(metadata[[sg]])) {
            levels(droplevels(as.factor(metadata[[sg]])))
          } else {
            sort(unique(na.omit(as.character(metadata[[sg]]))))
          }
          sg_tables <- lapply(
            stats::setNames(sg_levels, sg_levels),
            function(lvl) {
              level_results <- stats::setNames(
                lapply(outcome, function(oc) {
                  res <- results[[oc]]
                  if (is.null(res)) return(NULL)
                  res$subgroup_analysis[[sg]][[lvl]]
                }),
                outcome
              )
              .build_summary_table(
                level_results, outcome, test_alpha, p_adjust_method,
                simplify = simplify, n_digits_pvalues = n_digits_pvalues,
                n_digits = n_digits, zero_as_exp = zero_as_exp
              )
            }
          )
          results[[paste0("summary_table_", sg)]] <- sg_tables
        }
      }
    }
    results[outcome] <- lapply(results[outcome], .report_tables)
    attr(results, "test_alpha") <- test_alpha
    class(results) <- c("run_diff", "list")
    return(results)
  }

  # ===========================================================================
  #  Single-outcome path - now calls .run_diff_single
  # ===========================================================================

  # All parameters are already validated and x/metadata are filtered.
  # Just need to pass them to .run_diff_single.
  result <- .run_diff_single(
    x = x,
    metadata = metadata,
    outcome = outcome,
    group = group,
    within = within,
    subject_id = subject_id,
    paired = paired,
    test_type = test_type,
    normality_method = normality_method,
    alpha_normality = alpha_normality,
    alpha_variance = alpha_variance,
    alpha_sphericity = alpha_sphericity,
    type_sosquares = type_sosquares,
    rm_effect_size = rm_effect_size,
    correction = correction,
    test_alpha = test_alpha,
    min_n_threshold = min_n_threshold,
    calculate_effect_size = calculate_effect_size,
    perform_posthoc = perform_posthoc,
    p_adjust_method = p_adjust_method,
    group_order = group_order,
    subgroup = subgroup,
    verbose = verbose,
    num_cores = num_cores
  )

  .report_tables(result)
}

# The engine keeps short column names for its internal callers; what run_diff()
# hands back to the user carries report-ready headers.
.report_tables <- function(res) {
  if (is.null(res)) return(NULL)
  for (tb in c("data_summary", "assumptions", "posthoc_result"))
    if (is.data.frame(res[[tb]])) res[[tb]] <- .report_names(res[[tb]])
  if (!is.null(res$subgroup_analysis))
    res$subgroup_analysis <- lapply(res$subgroup_analysis,
                                    function(s) lapply(s, .report_tables))
  res
}

# =============================================================================
#  SECTION 7 — S3 methods
# =============================================================================

#' Print method for run_diff objects
#' @param x An object from \code{\link{run_diff}}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{x}, invisibly; called for its side effect of printing.
#' @export
print.run_diff <- function(x, ...) {
  # Multi-outcome result: show its summary table, or list the outcomes
  if (is.null(x[["test_used"]])) {
    st <- x[["summary_table"]]
    if (is.data.frame(st)) {
      notes <- c(attr(st, "df_footnote", exact = TRUE),
                 attr(st, "pvalue_legend", exact = TRUE))
      class(st) <- "data.frame"
      print(st, row.names = FALSE)
      if (length(notes)) cat("\n", paste(notes, collapse = "\n"), "\n", sep = "")
    } else {
      oc <- setdiff(names(x), grep("^summary_table", names(x), value = TRUE))
      cat(sprintf("run_diff results for %d outcomes: %s\n", length(oc),
                  paste(oc, collapse = ", ")))
      cat("Use `summary_table = TRUE` for a combined table.\n")
    }
    return(invisible(x))
  }
  cat("\n=== Automatic Statistical Comparison ===\n\n")
  cat(sprintf("Test Used: %s\n", x$test_used))
  cat(sprintf("Parametric: %s\n\n", x$parametric))
  cat("Test Results:\n")
  cat(sprintf("  Statistic: %.4f\n", x$test_result$statistic[[1]]))
  if (!is.null(x$test_result$p.value)) {
    if (x$test_result$p.value < 0.001) {
      cat("  P-value: < 0.001 ***\n")
    } else {
      cat(sprintf("  P-value: %.4f", x$test_result$p.value))
      if      (x$test_result$p.value < 0.01) cat(" **")
      else if (x$test_result$p.value < 0.05) cat(" *")
      cat("\n")
    }
  }
  if (!is.null(x$effect_size))
    cat(sprintf("  %s\n", x$effect_size$interpretation))
  cat("\n")

  if (!is.null(x$anova_table)) {
    cat("ANOVA Table (all effects):\n")
    print(x$anova_table, row.names = FALSE)
  } else if (!is.null(x$data_summary)) {
    cat("Data Summary:\n")
    show_cols <- intersect(c("Group", "n", "Mean", "SD", "Median"),
                           names(x$data_summary))
    if (length(show_cols) >= 2)
      print(x$data_summary[, show_cols, drop = FALSE], row.names = FALSE)
    else
      print(x$data_summary, row.names = FALSE)
  }

  if (!is.null(x$posthoc_result)) {
    cat(sprintf("\n\nPost-Hoc Tests (%s):\n",
                paste(unique(x$posthoc_result$Test), collapse = ", ")))
    sig_only <- x$posthoc_result[x$posthoc_result$Significant %in% TRUE, , drop = FALSE]
    ph_show  <- intersect(c("Group 1", "Group 2", "Effect", "Adjusted p-value", "Significance"),
                          names(sig_only))
    if (nrow(sig_only) > 0) {
      cat("Significant comparisons:\n")
      print(sig_only[, ph_show, drop = FALSE], row.names = FALSE)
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


#' Summary method for run_diff objects
#' @param object An object from \code{\link{run_diff}}.
#' @param ... Further arguments passed to or from other methods.
#' @return \code{object}, invisibly; called for its side effect of printing.
#' @export
summary.run_diff <- function(object, ...) {
  if (is.null(object[["test_used"]])) return(print(object))
  cat("\n=== Detailed Statistical Comparison Summary ===\n\n")
  cat(sprintf("Outcome Variable:  %s\n", object$outcome))
  cat(sprintf("Grouping Variable: %s\n", object$group_var))
  cat(sprintf("Paired Analysis:   %s\n", object$paired))
  cat(sprintf("Test Strategy:     %s (alpha = %.2f)\n",
              object$test_type, object$test_alpha))
  cat(sprintf("Test Selected:     %s\n\n", object$test_used))
  if (!is.null(object$within_vars))
    cat(sprintf("Within-Subject Factor(s): %s\n",
                paste(object$within_vars, collapse = ", ")))
  if (!is.null(object$subject_id_var))
    cat(sprintf("Subject ID Variable:      %s\n", object$subject_id_var))

  cat("--- Descriptive Statistics ---\n")
  print(object$data_summary, row.names = FALSE)
  cat("\n--- Assumption Checks ---\n")
  print(object$assumptions, row.names = FALSE)

  if (!is.null(object$anova_table)) {
    cat("\n--- Full ANOVA Table (all effects) ---\n")
    print(object$anova_table, row.names = FALSE)
  }
  if (!is.null(object$sphericity)) {
    cat("\n--- Mauchly's Test for Sphericity ---\n")
    print(as.data.frame(object$sphericity), row.names = FALSE)
  }
  if (!is.null(object$sphericity_corrections)) {
    cat("\n--- Sphericity Corrections (GG / HF) ---\n")
    print(as.data.frame(object$sphericity_corrections), row.names = FALSE)
  }

  cat("\n--- Statistical Test Results ---\n")
  if (is.null(object$anova_table)) {
    print(object$test_result)
  } else {
    tr <- object$test_result
    cat(sprintf("Primary effect: F(%s, %s) = %.4f, p = %s\n",
                tr$parameter["DFn"], tr$parameter["DFd"],
                tr$statistic[[1]],
                if (tr$p.value < 0.001) "< 0.001"
                else sprintf("%.4f", tr$p.value)))
  }

  if (!is.null(object$effect_size)) {
    cat("\n--- Effect Size ---\n")
    cat(sprintf("Metric:    %s\n", object$effect_size$metric))
    cat(sprintf("Estimate:  %.3f", object$effect_size$estimate))
    if (!is.na(object$effect_size$ci_low))
      cat(sprintf(" [95%% CI: %.3f, %.3f]",
                  object$effect_size$ci_low, object$effect_size$ci_high))
    cat("\n")
    cat(sprintf("Magnitude: %s\n", object$effect_size$magnitude))
  }

  if (!is.null(object$posthoc_result)) {
    cat(sprintf("\n--- Post-Hoc Pairwise Comparisons (%s) ---\n",
                paste(unique(object$posthoc_result$Test), collapse = ", ")))
    cat(sprintf("P-value adjustment method: %s\n\n", object$parameters$p_adjust_method))
    cols_to_show <- intersect(
      c("Group 1", "Group 2", "n (group 1)", "n (group 2)", "Statistic", "p-value",
        "Adjusted p-value", "Significance", "Interpretation"),
      names(object$posthoc_result)
    )
    print(object$posthoc_result[, cols_to_show], row.names = FALSE)
  }

  cat("\n--- Interpretation ---\n")
  if (object$test_result$p.value < object$test_alpha) {
    cat(sprintf("Result: SIGNIFICANT difference detected (p < %.2f).\n", object$test_alpha))
    if (!is.null(object$effect_size))
      cat(sprintf("Effect size is %s (%s = %.3f).\n",
                  tolower(object$effect_size$magnitude),
                  object$effect_size$metric,
                  object$effect_size$estimate))
  } else {
    cat(sprintf("Result: NO significant difference (p >= %.2f).\n", object$test_alpha))
  }

  if (length(object$warnings) > 0) {
    cat("\n--- Warnings ---\n")
    for (w in object$warnings) cat(sprintf("  - %s\n", w))
  }
  invisible(object)
}


# =============================================================================
#  SECTION 8 — .run_diff_single (internal; used by plot_diff)
# =============================================================================

#' Internal single-outcome run_diff for plot_diff
#'
#' A lighter version of \code{\link{run_diff}} that returns a rich list suitable for
#' downstream use by \code{\link{plot_diff}}. Not intended for direct use.
#'
#' @noRd
.run_diff_single <- function(
    x,
    metadata              = NULL,
    outcome,
    group                 = NULL,
    within                = NULL,
    subject_id            = NULL,
    paired                = FALSE,
    test_type             = c("auto", "parametric", "nonparametric"),
    normality_method      = c("auto", "shapiro", "lilliefors"),
    alpha_normality       = 0.05,
    alpha_variance        = 0.05,
    alpha_sphericity      = 0.05,
    type_sosquares        = 2,
    rm_effect_size        = "ges",
    correction            = "auto",
    test_alpha            = 0.05,
    min_n_threshold       = 3,
    calculate_effect_size = TRUE,
    perform_posthoc       = TRUE,
    p_adjust_method       = "BH",
    group_order           = NULL,
    subgroup              = NULL,
    verbose               = FALSE,
    num_cores             = 1L
) {
  # --- 1. Initialization & Validation ----------------------------------------
  if (is.null(metadata)) metadata <- x
  test_type         <- match.arg(test_type)
  normality_method  <- match.arg(normality_method)
  rm_effect_size    <- match.arg(rm_effect_size, c("ges", "pes"), several.ok = TRUE)
  correction        <- match.arg(correction, c("auto", "GG", "HF", "none"))
  warnings_list     <- character(0)
  
  # Capture parameters for return object
  parameters <- list(
    test_type = test_type, normality_method = normality_method,
    alpha_normality = alpha_normality, alpha_variance = alpha_variance,
    alpha_sphericity = alpha_sphericity, type_sosquares = type_sosquares,
    rm_effect_size = rm_effect_size, correction = correction,
    test_alpha = test_alpha, p_adjust_method = p_adjust_method,
    paired = paired, subgroup = subgroup
  )

  if (identical(num_cores, "max")) {
    avail_cores <- tryCatch(parallel::detectCores(), error = function(e) 1L)
    if (is.na(avail_cores)) avail_cores <- 1L
    num_cores <- max(1L, avail_cores - 2L)
  }
  num_cores <- as.integer(num_cores)

  if (!is.data.frame(x)) stop("'x' must be a data frame.")
  if (!outcome %in% names(x)) stop(paste0("Outcome variable '", outcome, "' not found in 'x'."))
  if (!is.null(group) && !group %in% names(metadata))
    stop(paste0("Group variable '", group, "' not found in 'metadata'."))

  # --- 2. Design Logic (RM vs Classical) -------------------------------------
  is_rm_design <- !is.null(within)
  
  if (is_rm_design) {
    test_family <- if (!is.null(group) && length(unique(na.omit(as.character(metadata[[group]])))) > 1)
      "mixed_anova" else "one_way_rm_anova"
    
    rm_out <- .run_rm_anova(
      x = x, metadata = metadata, outcome = outcome, group = group, within = within,
      subject_id = subject_id, test_family = test_family,
      normality_method = normality_method, alpha_normality = alpha_normality,
      alpha_sphericity = alpha_sphericity, type_sosquares = type_sosquares,
      rm_effect_size = rm_effect_size, correction = correction,
      test_alpha = test_alpha, perform_posthoc = perform_posthoc,
      p_adjust_method = p_adjust_method, verbose = verbose,
      warnings_list = warnings_list, parameters = parameters
    )
    if (!calculate_effect_size) rm_out$effect_size <- NULL
    if (!is.null(subgroup))
      rm_out$warnings <- c(rm_out$warnings, "'subgroup' is ignored in repeated-measures designs.")
    return(rm_out)
  }

  # --- 3. Classical Path -----------------------------------------------------
  y   <- x[[outcome]]
  if (!is.numeric(y)) stop("Outcome variable must be numeric.")
  
  if (is.null(group)) stop("A grouping variable must be provided via 'group'.")
  grp <- as.factor(metadata[[group]])
  
  if (!is.null(group_order)) {
    if (!all(group_order %in% levels(grp))) stop("'group_order' levels not present in metadata.")
    grp <- factor(grp, levels = group_order)
  }

  # Without subject_id, the k-th rows of the two groups are a pair: number the
  # pairs before rows with missing values go, so a missing value drops its pair
  row_pairs <- paired && is.null(subject_id)
  if (row_pairs) {
    if (length(unique(table(droplevels(grp)))) > 1L)
      stop("Without 'subject_id', paired tests need the same number of rows in each ",
           "group (pairs are matched by row order); supply 'subject_id'.")
    subject_id <- ".pair_"
    metadata[[subject_id]] <- stats::ave(seq_along(grp), grp, FUN = seq_along)
  }

  cc <- stats::complete.cases(y, grp)
  if (sum(!cc) > 0) {
    msg           <- sprintf("Removing %d rows with missing values.", sum(!cc))
    warnings_list <- c(warnings_list, msg)
  }
  y   <- y[cc]
  grp <- droplevels(grp[cc])

  if (nlevels(grp) < 2)
    stop("Grouping factor must have at least 2 levels after removing missing values.")

  metadata_cc <- metadata[cc, , drop = FALSE]
  groups   <- levels(grp)
  n_groups <- length(groups)

  if (n_groups == 2) {
    test_family <- if (paired) "paired_two_sample" else "independent_two_sample"
  } else {
    if (paired) stop("For three or more paired groups, use `within` and `subject_id`.")
    test_family <- "independent_anova"
  }

  # --- Pair alignment by subject_id ------------------------------------------
  # When paired = TRUE, rows must be sorted so g1[i] <-> g2[i] is the same
  # subject. With subject_id, each group is sorted by subject and subjects not
  # measured in both groups are dropped. Without it, row order is assumed to
  # define the pairing (a warning is emitted).
  if (paired) {
    if (row_pairs)
      warnings_list <- c(warnings_list,
        paste0("paired = TRUE but 'subject_id' was not supplied. Pairs are assumed to be",
               " defined by row order within each group. Provide 'subject_id' to guarantee",
               " correct alignment."))
    if (!subject_id %in% names(metadata_cc))
      stop(sprintf("subject_id column '%s' not found in metadata.", subject_id))
    subj_vec <- as.character(metadata_cc[[subject_id]])
    subj1    <- subj_vec[grp == groups[1]]
    subj2    <- subj_vec[grp == groups[2]]
    if (anyDuplicated(stats::na.omit(subj1)) || anyDuplicated(stats::na.omit(subj2)))
      stop("Each subject must have at most one row per group for a paired analysis.")
    both   <- sort(intersect(stats::na.omit(subj1), stats::na.omit(subj2)))
    n_drop <- length(subj_vec) - 2L * length(both)
    if (n_drop > 0)
      warnings_list <- c(warnings_list, sprintf(
        "Removing %d row(s) of subjects not measured in both groups.", n_drop))
    idx1        <- which(grp == groups[1])[match(both, subj1)]
    idx2        <- which(grp == groups[2])[match(both, subj2)]
    y           <- y[c(idx1, idx2)]
    grp         <- grp[c(idx1, idx2)]
    metadata_cc <- metadata_cc[c(idx1, idx2), , drop = FALSE]
  }

  group_ns <- table(grp)
  min_n    <- min(group_ns)
  if (paired && min_n < 2)
    stop("Paired tests need at least 2 subjects measured in both groups.")
  if (min_n < min_n_threshold)
    warnings_list <- c(warnings_list,
                       sprintf("Min sample size (%d) below threshold (%d).",
                               min_n, min_n_threshold))

  # --- Assumption checks -----------------------------------------------------
  normality_violated <- FALSE
  variance_violated  <- FALSE
  norm_results_raw   <- list()
  variance_p         <- NA_real_
  variance_method    <- NA_character_

  if (test_type == "auto") {
    if (n_groups == 2 && paired) {
      # For paired designs, normality of the within-subject *differences* is
      # what matters, not per-group normality.
      g1_vals  <- y[grp == groups[1]]
      g2_vals  <- y[grp == groups[2]]
      diffs    <- g1_vals - g2_vals
      nr_diff  <- .check_normality(
        diffs,
        sprintf("differences (%s \u2212 %s)", groups[1], groups[2]),
        normality_method, alpha_normality
      )
      norm_results_raw <- list(nr_diff)
    } else if (n_groups == 2) {
      norm_results_raw <- .parallel_normality(
        groups, y, grp, normality_method, alpha_normality, num_cores
      )
    } else {
      fit              <- stats::lm(y ~ grp)
      nr               <- .check_normality(fit$residuals, "residuals",
                                           normality_method, alpha_normality)
      norm_results_raw <- list(nr)
    }
    for (nr in norm_results_raw) {
      if (inherits(nr, "try-error")) next
      warnings_list <- c(warnings_list, nr$warnings_list)
      if (isTRUE(nr$violated)) normality_violated <- TRUE
    }

    if (!paired) {
      vc            <- .check_variance(y, grp, alpha_variance, verbose, warnings_list)
      warnings_list <- vc$warnings_list
      variance_p    <- vc$p_value
      variance_method <- vc$test_name
      variance_violated <- vc$violated
    }
  }

  # --- Test execution --------------------------------------------------------
  test_exec <- switch(
    test_family,
    independent_two_sample = .run_independent_two_sample(
      y, groups, grp, normality_violated, variance_violated, test_type, warnings_list
    ),
    paired_two_sample = .run_paired_two_sample(
      y, groups, grp, normality_violated, test_type, warnings_list
    ),
    independent_anova = .run_independent_anova(
      y, grp, normality_violated, variance_violated, test_type, warnings_list
    )
  )
  test_used       <- test_exec$test_used
  test_result     <- test_exec$test_result
  fitted_model    <- test_exec$fitted_model
  parametric_used <- test_exec$parametric
  warnings_list   <- test_exec$warnings_list

  # --- Assumptions data frame ------------------------------------------------
  assumptions <- data.frame(
    check    = character(), result   = character(),
    p_value  = numeric(),  decision = character(),
    stringsAsFactors = FALSE
  )
  for (nr in norm_results_raw) {
    if (!inherits(nr, "try-error"))
      assumptions <- rbind(assumptions,
        .assumption_row(nr$label, nr$method, nr$p_value, nr$violated))
  }
  if (!paired && !is.na(variance_p))
    assumptions <- rbind(assumptions,
      .assumption_row("Homogeneity of variance", variance_method,
                      variance_p, variance_violated))

  # --- Effect size -----------------------------------------------------------
  es_result <- NULL
  if (calculate_effect_size) {
    es_out <- .compute_effect_size(
      y, grp, groups, test_family, parametric_used,
      variance_violated, fitted_model, warnings_list
    )
    es_result     <- es_out$result
    warnings_list <- es_out$warnings_list
  }

  # --- Post-hoc --------------------------------------------------------------
  posthoc_result <- NULL
  if (perform_posthoc && n_groups > 2 && isTRUE(test_result$p.value < test_alpha)) {
    posthoc_result <- tryCatch({
      td <- data.frame(y = y, grp = grp)
      ph <- NULL
      if (test_used %in% c("One-way ANOVA", "One-way ANOVA (forced)")) {
        ph <- rstatix::tukey_hsd(td, y ~ grp)
        ph <- .build_posthoc_df(ph, "Tukey HSD", y, grp, group_ns, groups,
                                parametric_used, test_alpha)
      } else if (test_used == "Welch's ANOVA") {
        ph <- rstatix::games_howell_test(td, y ~ grp)
        ph <- .build_posthoc_df(ph, "Games-Howell", y, grp, group_ns, groups,
                                parametric_used, test_alpha)
      } else if (test_used %in% c("Kruskal-Wallis test", "Kruskal-Wallis test (forced)")) {
        ph <- rstatix::dunn_test(td, y ~ grp, p.adjust.method = p_adjust_method)
        ph <- .build_posthoc_df(ph, "Dunn's test", y, grp, group_ns, groups,
                                parametric_used, test_alpha)
      }
      ph
    }, error = function(e) {
      warnings_list <<- c(warnings_list, paste("Post-hoc failed:", e$message))
      NULL
    })
  }

  # --- Data summary ----------------------------------------------------------
  dg <- droplevels(grp)
  data_summary <- data.frame(
    group     = levels(dg),
    n         = as.numeric(table(dg)),
    mean      = as.numeric(tapply(y, dg, mean)),
    sd        = as.numeric(tapply(y, dg, stats::sd)),
    se        = as.numeric(tapply(y, dg,
                  function(v) stats::sd(v) / sqrt(length(v)))),
    median    = as.numeric(tapply(y, dg, stats::median)),
    q25       = as.numeric(tapply(y, dg, function(v) stats::quantile(v, 0.25))),
    q75       = as.numeric(tapply(y, dg, function(v) stats::quantile(v, 0.75))),
    min       = as.numeric(tapply(y, dg, min)),
    max       = as.numeric(tapply(y, dg, max)),
    row.names = NULL
  )

  # --- 4. Subgroup Analysis --------------------------------------------------
  subgroup_results <- NULL
  if (!is.null(subgroup)) {
    subgroup_results <- list()
    for (sg_var in subgroup) {
      if (!sg_var %in% names(metadata))
        stop(sprintf("Subgroup variable '%s' not found in 'metadata'.", sg_var))
      sg_levels <- sort(unique(na.omit(as.character(metadata[[sg_var]]))))
      lvl_list  <- list()
      for (lvl in sg_levels) {
        idx <- which(as.character(metadata[[sg_var]]) == lvl)
        if (length(idx) < 2) next
        # Same settings as the whole-sample analysis; subgroup = NULL ends the
        # recursion, and group_order keeps the groups present in the subgroup
        lvl_list[[lvl]] <- tryCatch({
          .run_diff_single(
            x = x[idx, , drop = FALSE], metadata = metadata[idx, , drop = FALSE],
            outcome = outcome, group = group, subject_id = subject_id, paired = paired,
            test_type = test_type, normality_method = normality_method,
            alpha_normality = alpha_normality, alpha_variance = alpha_variance,
            test_alpha = test_alpha, min_n_threshold = min_n_threshold,
            calculate_effect_size = calculate_effect_size,
            perform_posthoc = perform_posthoc, p_adjust_method = p_adjust_method,
            group_order = if (!is.null(group_order))
              intersect(group_order, as.character(metadata[[group]][idx])),
            subgroup = NULL, verbose = FALSE
          )
        }, error = function(e) {
          warnings_list <<- c(warnings_list, sprintf("Subgroup %s = %s not analysed: %s",
                                                     sg_var, lvl, conditionMessage(e)))
          NULL
        })
      }
      subgroup_results[[sg_var]] <- lvl_list
    }
  }

  # --- 5. Final Result Object ------------------------------------------------
  res <- list(
    test_used          = test_used,
    test_result        = test_result,
    effect_size        = es_result,
    posthoc_result     = posthoc_result,
    assumptions        = assumptions,
    norm_results       = norm_results_raw,
    variance_p         = variance_p,
    variance_method    = variance_method,
    normality_violated = normality_violated,
    variance_violated  = variance_violated,
    parametric         = parametric_used,
    data_summary       = data_summary,
    outcome            = outcome,
    group_var          = group,
    within_vars        = within,
    subject_id_var     = if (!row_pairs) subject_id,
    groups             = groups,
    n_groups           = n_groups,
    group_ns           = group_ns,
    paired             = paired,
    test_type          = test_type,
    test_alpha         = test_alpha,
    subgroup_analysis  = subgroup_results,
    warnings           = warnings_list,
    parameters         = parameters,
    raw_data           = data.frame(outcome = y, group = grp)
  )
  class(res) <- c("run_diff", "list")
  res
}


# =============================================================================
#  SECTION 9 — .build_summary_table (internal)
# =============================================================================

#' Build a summary_table data frame from a list of run_diff objects
#'
#' Used by the multi-outcome dispatch in \code{\link{run_diff}} to construct the
#' \code{$summary_table} element and subgroup-level summary tables.
#'
#' @param results_list Named list of \code{"run_diff"} objects (one per outcome).
#' @param outcome_names Character vector of outcome names (defines row order).
#' @param test_alpha Significance threshold for the \code{significant} column.
#' @param simplify Logical. When \code{TRUE} (default), the table is
#'   post-processed into a compact, presentation-ready form via
#'   \code{\link{.simplify_summary_table}}: \code{df} drops its
#'   \code{name = } labels (meanings moved to a footnote), \code{p_value} /
#'   \code{p_value_adj} are formatted per \code{n_digits_pvalues} and carry
#'   test-identity superscripts (in place of the dropped \code{test_used}
#'   column), numeric columns are formatted per \code{n_digits} /
#'   \code{zero_as_exp}, effect-size columns are compacted into a single
#'   \code{"ES (95\% CI)"} column with symbolic metric notation, and
#'   \code{interpretation} line-breaks at each \code{"; "}.
#' @param n_digits_pvalues Passed to \code{\link{.simplify_summary_table}}.
#' @param n_digits Passed to \code{\link{.simplify_summary_table}}.
#' @param zero_as_exp Passed to \code{\link{.simplify_summary_table}}.
#'
#' @return A data frame with one row per outcome.
#' @noRd
.build_summary_table <- function(results_list, outcome_names, test_alpha,
                                 p_adjust_method  = "BH",
                                 simplify         = TRUE,
                                 n_digits_pvalues = 3,
                                 n_digits         = 2,
                                 zero_as_exp      = TRUE) {

  # Collect the union of all group names across outcomes for average_* columns
  all_groups <- character(0)
  for (oc in outcome_names) {
    res <- results_list[[oc]]
    if (!is.null(res) && !is.null(res$data_summary))
      all_groups <- union(all_groups, as.character(res$data_summary$group))
  }
  avg_col_names <- if (length(all_groups) > 0)
    paste0("mean_", all_groups) else character(0)

  # ---- Pass 1: raw p-values per outcome, so adjustment can gate interpretation
  raw_parts <- lapply(outcome_names, function(oc) results_list[[oc]])
  p_raw <- vapply(raw_parts, function(res) {
    if (is.null(res) || is.null(res$test_result$p.value))
      NA_real_ else res$test_result$p.value
  }, numeric(1))
  has_adj <- length(p_raw) > 1
  p_adj   <- if (has_adj) stats::p.adjust(p_raw, method = p_adjust_method) else p_raw

  # Builds the "interpretation" text, gated by whichever p-value (adjusted
  # when available, raw otherwise) decides significance.
  .interp_for <- function(gate_p, res, ph, ds) {
    if (is.na(gate_p) || gate_p >= test_alpha) return("No significant difference")
    if (!is.null(ph) && nrow(ph) > 0) {
      sig_interps <- ph$interpretation[
        ph$significant %in% TRUE &
        ph$interpretation != "No significant difference between groups"
      ]
      return(if (length(sig_interps) > 0)
        paste(sig_interps, collapse = "; ")
      else
        "No significant difference in post hoc")
    }
    if (!is.null(ds) && nrow(ds) == 2 && "group" %in% names(ds)) {
      gn <- as.character(ds$group)
      if (isTRUE(res$parametric)) {
        return(if (ds$mean[1] < ds$mean[2])
          paste0(gn[1], " has lower mean than ",  gn[2])
        else
          paste0(gn[1], " has higher mean than ", gn[2]))
      }
      y_raw <- res$raw_data$outcome
      g_raw <- res$raw_data$group
      rks   <- rank(y_raw)
      mr    <- tapply(rks, g_raw, mean)
      return(if (mr[gn[1]] < mr[gn[2]])
        paste0(gn[1], " tends to have smaller values than ", gn[2])
      else
        paste0(gn[1], " tends to have larger values than ", gn[2]))
    }
    "No significant difference"
  }

  tbl_rows <- lapply(seq_along(outcome_names), function(i) {
    oc  <- outcome_names[i]
    res <- results_list[[oc]]

    # Skeleton row for failed/NULL outcomes — column set must match the
    # populated-row branch below (rbind.data.frame matches by name, not position).
    if (is.null(res)) {
      base <- data.frame(
        outcome               = oc,
        test_used             = NA_character_,
        statistic             = NA_real_,
        df                    = NA_character_,
        posthoc_pairs         = NA_integer_,
        n_significant_posthoc = NA_integer_,
        p_value               = NA_real_,
        significant           = NA,
        effect_size_metric    = NA_character_,
        effect_size_estimate  = NA_real_,
        effect_size_ci_low    = NA_real_,
        effect_size_ci_high   = NA_real_,
        effect_size_magnitude = NA_character_,
        interpretation        = NA_character_,
        stringsAsFactors      = FALSE
      )
      for (cn in avg_col_names) base[[cn]] <- NA_real_
      return(base)
    }

    tr <- res$test_result
    es <- res$effect_size
    ph <- res$posthoc_result
    ds <- res$data_summary

    # Consistent df formatting via .format_df
    df_val <- .format_df(tr$parameter)

    gate_p     <- if (has_adj) p_adj[i] else p_raw[i]
    interp_val <- .interp_for(gate_p, res, ph, ds)

    # Post-hoc counts only reported when gate_p indicates significance
    n_sig_ph <- if (!is.na(gate_p) && gate_p < test_alpha && !is.null(ph) && nrow(ph) > 0)
      sum(ph$significant, na.rm = TRUE) else NA_integer_
    total_ph <- if (!is.na(gate_p) && gate_p < test_alpha && !is.null(ph) && nrow(ph) > 0)
      nrow(ph) else NA_integer_

    # Per-group averages
    avg_vals <- stats::setNames(
      vector("list", length(avg_col_names)), avg_col_names
    )
    for (cn in avg_col_names) {
      grp_label    <- sub("^mean_", "", cn)
      avg_vals[[cn]] <- if (!is.null(ds) && grp_label %in% ds$group)
        ds$mean[ds$group == grp_label] else NA_real_
    }

    row <- data.frame(
      outcome          = oc,
      test_used        = res$test_used,
      statistic        = if (!is.null(tr$statistic)) as.numeric(tr$statistic[[1]]) else NA_real_,
      df               = df_val,
      stringsAsFactors = FALSE
    )
    for (cn in avg_col_names) row[[cn]] <- as.numeric(avg_vals[[cn]])
    row$posthoc_pairs         <- total_ph
    row$n_significant_posthoc <- n_sig_ph
    row$p_value               <- p_raw[i]
    row$significant           <- if (!is.na(gate_p)) gate_p < test_alpha else NA
    row$effect_size_metric    <- if (!is.null(es)) es$metric    else NA_character_
    row$effect_size_estimate  <- if (!is.null(es)) es$estimate  else NA_real_
    row$effect_size_ci_low    <- if (!is.null(es)) es$ci_low    else NA_real_
    row$effect_size_ci_high   <- if (!is.null(es)) es$ci_high   else NA_real_
    row$effect_size_magnitude <- if (!is.null(es)) es$magnitude else NA_character_
    row$interpretation        <- interp_val
    row
  })

  tbl           <- do.call(rbind, tbl_rows)
  rownames(tbl) <- NULL

  # ponytail: p-value adjustment only added when nrow > 1.
  # Downstream functions that need adjusted p-values should check for this column.
  if (has_adj) tbl$p_value_adj <- p_adj

  # ---- canonical column order: df | means | effect size | posthoc counts |
  #      p_value (+ p_value_adj) | significant | interpretation (last) ----
  col_order <- c("outcome", "test_used", "statistic", "df", avg_col_names,
                 "effect_size_metric", "effect_size_estimate",
                 "effect_size_ci_low", "effect_size_ci_high",
                 "effect_size_magnitude",
                 "n_significant_posthoc", "posthoc_pairs",
                 "p_value", if (has_adj) "p_value_adj",
                 "significant", "interpretation")
  tbl <- tbl[, intersect(col_order, names(tbl)), drop = FALSE]
  # No effect size for any outcome (e.g. calculate_effect_size = FALSE): no empty columns
  if (all(is.na(tbl$effect_size_estimate)))
    tbl <- tbl[, !startsWith(names(tbl), "effect_size_"), drop = FALSE]

  if (isTRUE(simplify))
    tbl <- .simplify_summary_table(tbl, n_digits_pvalues = n_digits_pvalues,
                                   n_digits = n_digits, zero_as_exp = zero_as_exp)

  # Report-ready column names
  header <- c(outcome = "Variable", test_used = "Test", statistic = "Statistic",
              effect_size_metric = "ES measure", ES_metric = "ES measure",
              effect_size_estimate = "ES", effect_size_ci_low = "ES CI lower",
              effect_size_ci_high = "ES CI upper", effect_size_magnitude = "Magnitude",
              ES_magnitude = "Magnitude", n_significant_posthoc = "Significant pairs",
              posthoc_pairs = "Pairs tested", p_value = "p-value",
              p_value_adj = "Adjusted p-value", significant = "Significant",
              interpretation = "Interpretation")
  nm  <- names(tbl)
  hit <- nm %in% names(header)
  nm[hit] <- header[nm[hit]]
  is_mean <- startsWith(nm, "mean_")
  nm[is_mean] <- paste0("Mean (", substring(nm[is_mean], 6L), ")")
  names(tbl) <- nm

  tbl
}


# -----------------------------------------------------------------------------
#' Format a single numeric value, falling back to scientific notation when it
#' would otherwise round to zero (mirrors run_summarytable's zero_as_exp).
#' @noRd
.format_num_simplify <- function(v, dig = 2, zero_as_exp = TRUE) {
  if (is.na(v)) return(NA_character_)
  if (zero_as_exp && v != 0 && round(v, dig) == 0) {
    sci <- formatC(v, digits = dig, format = "e")
    sci <- sub("e\\+0*", "e",  sci)
    sci <- sub("e-0*",   "e-", sci)
    return(sci)
  }
  formatC(v, format = "f", digits = dig)
}


# -----------------------------------------------------------------------------
#' Format a p-value string (mirrors run_summarytable's n_digits_pvalues logic)
#' @noRd
.format_pvalue_simplify <- function(p, n_digits_pvalues = 3) {
  if (is.na(p)) return(NA_character_)
  dig <- if (is.null(n_digits_pvalues)) (if (p < 0.10) 3 else 1) else n_digits_pvalues
  if (p == 1 || round(p, dig) >= 1)
    return(paste0(">.", strrep("9", dig)))
  if (p < 0.001) return("<.001")
  formatted_p <- if (is.null(n_digits_pvalues)) {
    if (p < 0.10) formatC(p, digits = 3, format = "f") else formatC(p, digits = 1, format = "f")
  } else {
    formatC(p, digits = n_digits_pvalues, format = "f")
  }
  sub("^0\\.", ".", formatted_p)
}


# -----------------------------------------------------------------------------
#' Strip "name = " labels from a .format_df() string and reformat the
#' numbers per n_digits / zero_as_exp, e.g. "df1 = 2, df2 = 27" -> "2, 27",
#' or "num df = 2, denom df = 24.316" -> "2, 24.32" (n_digits = 2). Needed
#' because non-integer df (e.g. Welch's ANOVA denom df) otherwise keeps
#' .format_df()'s fixed 4-decimal rounding regardless of n_digits.
#' @noRd
.strip_df_labels <- function(x, dig = 2, zero_as_exp = TRUE) {
  if (is.na(x)) return(x)
  parts <- strsplit(x, ",\\s*")[[1]]
  nums  <- suppressWarnings(as.numeric(sub("^.*=\\s*", "", parts)))
  # Whole df (counts) are shown bare
  paste(vapply(nums, function(v)
    if (!is.na(v) && v == round(v)) formatC(v, format = "d")
    else .format_num_simplify(v, dig, zero_as_exp), character(1)),
    collapse = ", ")
}


# -----------------------------------------------------------------------------
#' Footnote explaining what the (now unlabelled) df column holds, per test family
#' @noRd
.df_footnote_for_tests <- function(test_used_vec) {
  tu    <- unique(stats::na.omit(test_used_vec))
  notes <- character(0)
  if (any(grepl("Kruskal-Wallis", tu)))
    notes <- c(notes, "Kruskal-Wallis test: df")
  if (any(grepl("^One-way ANOVA", tu)))
    notes <- c(notes, "One-way ANOVA: df1 (between-groups), df2 (within-groups)")
  if (any(grepl("Welch's ANOVA", tu)))
    notes <- c(notes, "Welch's ANOVA: num df, denom df")
  if (any(grepl("t-test", tu)))
    notes <- c(notes, "t-test: df")
  if (length(notes) == 0) return(NULL)
  paste0("df: ", paste(notes, collapse = "; "))
}


# -----------------------------------------------------------------------------
#' Unicode superscript letters a-z, for marking p-values with their test
#' identity in place of the dropped test_used column. Unicode has no
#' superscript "q"; it falls back to a parenthesised "(q)".
#' @noRd
.superscript_letters <- stats::setNames(
  c("\u1d43","\u1d47","\u1d9c","\u1d48","\u1d49","\u1da0","\u1d4d","\u02b0",
    "\u2071","\u02b2","\u1d4f","\u02e1","\u1d50","\u207f","\u1d52","\u1d56",
    "(q)","\u02b3","\u02e2","\u1d57","\u1d58","\u1d5b","\u02b7","\u02e3",
    "\u02b8","\u1dbb"),
  letters
)


# -----------------------------------------------------------------------------
#' Symbolic notation for effect-size metric names, to keep columns narrow
#' @noRd
.es_metric_symbol <- c(
  "Cohen's d"                          = "d",
  "Cohen's d (paired)"                 = "d (paired)",
  "Rank-biserial correlation"          = "r (rb)",
  "Rank-biserial correlation (paired)" = "r (rb, paired)",
  "Eta-squared"                        = "\u03b7\u00b2",
  "Rank epsilon-squared"               = "\u03b5\u00b2",
  "Generalized eta-squared (ges)"      = "\u03b7\u00b2G",
  "Partial eta-squared (pes)"          = "\u03b7\u00b2p"
)


# -----------------------------------------------------------------------------
#' Simplify a run_diff $summary_table into a compact, presentation-ready table
#'
#' Called by \code{\link{.build_summary_table}} when \code{simplify = TRUE}.
#' Strips verbose \code{df} labels (meaning moved to a footnote), formats
#' p-values / numeric columns, compacts effect-size columns into a single
#' \code{"ES (95\% CI)"} column with symbolic metric notation, drops
#' \code{test_used} in favour of superscript markers on \code{p_value} /
#' \code{p_value_adj}, and line-breaks \code{interpretation} at each \code{"; "}.
#' The table's footnotes are attached as the \code{"df_footnote"} and
#' \code{"pvalue_legend"} attributes, rendered by \code{\link{as_gt.run_diff_summary}}.
#'
#' @param tbl A \code{summary_table} data frame as built by
#'   \code{\link{.build_summary_table}} (pre-simplification column order).
#' @noRd
.simplify_summary_table <- function(tbl, n_digits_pvalues = 3,
                                    n_digits = 2, zero_as_exp = TRUE) {

  test_used_vec <- tbl$test_used

  # ---- df: strip "name = " labels and reformat numbers per n_digits ----
  if ("df" %in% names(tbl))
    tbl$df <- vapply(tbl$df, .strip_df_labels, character(1),
                     dig = n_digits, zero_as_exp = zero_as_exp)
  df_footnote <- .df_footnote_for_tests(test_used_vec)

  # ---- p_value / p_value_adj: format + superscript test-identity marker
  #      (replaces the dropped test_used column) ----
  distinct_tests <- unique(stats::na.omit(test_used_vec))
  letters_map    <- stats::setNames(letters[seq_along(distinct_tests)], distinct_tests)
  sup_map        <- stats::setNames(.superscript_letters[letters_map], distinct_tests)
  # ponytail: 26 distinct tests max (letters a-z; Unicode has no superscript
  # "q", which falls back to a parenthesised "(q)"); extend if ever needed.

  .add_marker <- function(p_str, test_nm) {
    if (is.na(p_str) || is.na(test_nm) || !test_nm %in% names(sup_map)) return(p_str)
    paste0(p_str, sup_map[[test_nm]])
  }

  for (pcol in intersect(c("p_value", "p_value_adj"), names(tbl))) {
    fmt <- vapply(tbl[[pcol]], .format_pvalue_simplify, character(1),
                 n_digits_pvalues = n_digits_pvalues)
    tbl[[pcol]] <- mapply(.add_marker, fmt, test_used_vec, USE.NAMES = FALSE)
  }
  tbl$test_used <- NULL

  pvalue_legend <- if (length(letters_map) > 0)
    paste0("Test used: ", paste(paste0(sup_map, " = ", names(sup_map)), collapse = "; "))
  else NULL

  # ---- statistic / mean_* : zero_as_exp numeric formatting ----
  for (cn in grep("^statistic$|^mean_", names(tbl), value = TRUE)) {
    tbl[[cn]] <- vapply(tbl[[cn]], .format_num_simplify, character(1),
                        dig = n_digits, zero_as_exp = zero_as_exp)
  }

  # ---- effect size: format + merge estimate/CI into "ES (95% CI)" ----
  es_cols <- c("effect_size_estimate", "effect_size_ci_low", "effect_size_ci_high")
  if (all(es_cols %in% names(tbl))) {
    est <- vapply(tbl$effect_size_estimate, .format_num_simplify, character(1), dig = n_digits, zero_as_exp = zero_as_exp)
    lo  <- vapply(tbl$effect_size_ci_low,   .format_num_simplify, character(1), dig = n_digits, zero_as_exp = zero_as_exp)
    hi  <- vapply(tbl$effect_size_ci_high,  .format_num_simplify, character(1), dig = n_digits, zero_as_exp = zero_as_exp)
    es_merged  <- ifelse(is.na(tbl$effect_size_estimate), NA_character_,
                         sprintf("%s (%s, %s)", est, lo, hi))
    insert_pos <- which(names(tbl) == "effect_size_estimate") - 1L
    tbl[es_cols] <- NULL
    tbl <- as.data.frame(
      append(tbl, stats::setNames(list(es_merged), "ES (95% CI)"), after = insert_pos),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }

  if ("effect_size_magnitude" %in% names(tbl))
    names(tbl)[names(tbl) == "effect_size_magnitude"] <- "ES_magnitude"

  if ("effect_size_metric" %in% names(tbl)) {
    sym <- .es_metric_symbol[tbl$effect_size_metric]
    sym[is.na(sym)] <- tbl$effect_size_metric[is.na(sym)]
    tbl$effect_size_metric <- unname(sym)
    names(tbl)[names(tbl) == "effect_size_metric"] <- "ES_metric"
  }

  # ---- interpretation: break onto a new line after each "; " ----
  if ("interpretation" %in% names(tbl))
    tbl$interpretation <- gsub("; ", ";\n", tbl$interpretation, fixed = TRUE)

  attr(tbl, "df_footnote")   <- df_footnote
  attr(tbl, "pvalue_legend") <- pvalue_legend
  class(tbl) <- c("run_diff_summary", "data.frame")
  tbl
}


# -----------------------------------------------------------------------------
#' Subset a run_diff_summary table while keeping its footnote attributes
#'
#' Base \code{`[.data.frame`} keeps \code{class} on subsetting but drops
#' other attributes, so a plain \code{tbl[rows, ]} (e.g. filtering to
#' significant rows) silently loses the \code{df_footnote} /
#' \code{pvalue_legend} attributes that \code{\link{as_gt.run_diff_summary}}
#' relies on even though \code{class(tbl)} still reads
#' \code{"run_diff_summary"}. This method re-attaches them after subsetting.
#' It does not help across \code{rbind()} / \code{dplyr} verbs /
#' \code{as.data.frame()}, which bypass this method entirely; recombine
#' \code{run_diff_summary} tables \emph{after} calling \code{\link{as_gt}} on
#' each (or re-attach the attributes manually) if you need the footnotes to
#' survive a merge.
#'
#' @param x A \code{run_diff_summary} data frame.
#' @param ... Forwarded to \code{`[.data.frame`}.
#' @return The subset, re-classed as \code{run_diff_summary} when the result
#'   is still a data frame.
#' @export
`[.run_diff_summary` <- function(x, ...) {
  df_fn <- attr(x, "df_footnote",   exact = TRUE)
  pv_fn <- attr(x, "pvalue_legend", exact = TRUE)
  out   <- NextMethod()
  if (is.data.frame(out)) {
    attr(out, "df_footnote")   <- df_fn
    attr(out, "pvalue_legend") <- pv_fn
    class(out) <- c("run_diff_summary", "data.frame")
  }
  out
}


# -----------------------------------------------------------------------------
#' Convert a simplified run_diff summary_table to a gt table
#'
#' Renders the \code{df_footnote} and \code{pvalue_legend} attributes
#' of the simplified table as source notes, mirroring
#' \code{\link{as_gt.run_correl}}'s footnote pattern. Row-subsetting via
#' \code{`[`} (see \code{\link{[.run_diff_summary}}) preserves these
#' attributes; operations that bypass it (\code{rbind()}, \code{dplyr}
#' verbs, \code{as.data.frame()}) do not, even though \code{class(x)} still
#' reads \code{"run_diff_summary"} - in that case a generic fallback note is
#' shown instead of nothing.
#'
#' @param x A \code{run_diff_summary} data frame (i.e. \code{$summary_table}
#'   from \code{run_diff(..., summary_table = TRUE)} with \code{simplify = TRUE}).
#' @param ... Additional arguments forwarded to \code{gt::gt()}.
#' @return A \code{gt_tbl} object.
#' @export
as_gt.run_diff_summary <- function(x, ...) {
  if (!requireNamespace("gt", quietly = TRUE))
    stop("Package 'gt' is required. Install it with: install.packages('gt')",
         call. = FALSE)

  df_fn <- attr(x, "df_footnote",   exact = TRUE)
  pv_fn <- attr(x, "pvalue_legend", exact = TRUE)

  # ponytail: df_footnote/pvalue_legend are plain attributes — anything that
  # doesn't dispatch through `[.run_diff_summary` (rbind(), dplyr verbs,
  # as.data.frame()) drops them while leaving class(x) untouched. Fall back
  # to a generic note rather than silently showing no footnote at all.
  if (is.null(df_fn) && "df" %in% names(x))
    df_fn <- paste("df: meaning depends on the test used per row (see run_diff()",
                   "documentation); specific wording was lost when this table was",
                   "reshaped (e.g. via rbind(), dplyr verbs) after being built by run_diff().")
  if (is.null(pv_fn) && "p-value" %in% names(x) && any(!is.na(x[["p-value"]])))
    pv_fn <- paste("Superscripts in the p-value columns denote the test used per row;",
                   "the letter-to-test legend was lost when this table was reshaped",
                   "after being built by run_diff().")

  tmp        <- x
  class(tmp) <- "data.frame"

  tbl <- gt::gt(tmp, ...)
  if (!is.null(df_fn)) tbl <- gt::tab_source_note(tbl, source_note = df_fn)
  if (!is.null(pv_fn)) tbl <- gt::tab_source_note(tbl, source_note = pv_fn)
  tbl
}
