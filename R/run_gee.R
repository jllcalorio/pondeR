#' @title Generalized Estimating Equations for Repeated Measurements
#'
#' @description
#' Compares groups over repeated measurements of the same experimental units
#' (arenas, plots, patients) with generalized estimating equations (GEE;
#' Liang and Zeger, 1986). The outcome can be binomial (events out of a
#' number of trials, such as ants inside a zone out of those released), a
#' count, or continuous. The repeated measurements of a unit are handled by a
#' working correlation and robust (sandwich) standard errors, by default with
#' the small-sample bias correction of Mancl and DeRouen (2001), which keeps
#' tests honest when there are few units. The function tests the group, time,
#' and group-by-time effects, and compares groups at each time.
#'
#' @param x A data frame or tibble in long format: one row per unit and time.
#' @param y A single column name: the outcome. For \code{family = "binomial"},
#'   the number of events (whole numbers from 0 to \code{trials}) or a 0/1
#'   outcome; for \code{"poisson"}, non-negative whole numbers; for
#'   \code{"gaussian"}, any numbers.
#' @param group A single column name: the groups compared.
#' @param time A single column name: the (numeric) observation time.
#' @param id A single column name identifying the unit measured repeatedly
#'   (the cluster). Each unit may have at most one row per time.
#' @param trials For \code{family = "binomial"}: the number of trials per row,
#'   a single number (e.g. \code{20}) or a column name. Default \code{NULL},
#'   allowed only for a 0/1 outcome.
#' @param covariates Optional character vector of further fixed-effect columns,
#'   such as the block of a randomized complete block design, included
#'   additively. GEE has no random effects: blocks enter here.
#' @param family \code{"binomial"} (default, logit link), \code{"poisson"}
#'   (log link), or \code{"gaussian"} (identity link).
#' @param corstr Working correlation of the repeated measurements of a unit:
#'   \code{"exchangeable"} (default; the same correlation between any two
#'   times), \code{"ar1"} (first-order autoregressive: the correlation decays
#'   with the number of observation steps apart), or \code{"independence"}.
#' @param time_effect How time enters the model: \code{"factor"} (default; one
#'   effect per time, no assumed shape), \code{"log"} (linear in log time, on
#'   the link scale), or \code{"linear"}.
#' @param interaction Logical. If \code{TRUE} (default), includes the
#'   group-by-time interaction, so the groups may change differently over
#'   time.
#' @param ref The reference group, the baseline of \code{comparisons =
#'   "reference"}. Defaults to the first factor level, or the first value
#'   alphabetically.
#' @param comparisons Which groups to compare at each time:
#'   \code{"reference"} (default, each group against \code{ref}), \code{"all"},
#'   or a list of pairs such as \code{list(c("T1", "Blank"))}, each read as
#'   first vs second.
#' @param small_sample Logical. If \code{TRUE} (default), uses the
#'   Mancl-DeRouen bias-corrected sandwich covariance with t and F reference
#'   distributions on \eqn{K - p} degrees of freedom (\eqn{K} units,
#'   \eqn{p} parameters). If \code{FALSE}, the usual robust sandwich with
#'   normal and chi-square references.
#' @param reduction Optional group name. If given, the \code{descriptives}
#'   table adds the percentage reduction of each group's mean relative to
#'   this group at the same time (Abbott, 1925).
#' @param p_adjust_method Method passed to \code{\link[stats]{p.adjust}} to
#'   adjust the pairwise p-values within each time: \code{"holm"},
#'   \code{"hochberg"}, \code{"hommel"}, \code{"bonferroni"} (default),
#'   \code{"BH"}, \code{"BY"}, \code{"fdr"}, or \code{"none"}.
#' @param sig Significance level used by \code{Interpretation}. Default
#'   \code{0.05}.
#'
#' @details
#' \strong{Model.} The marginal (population-averaged) model is
#' \deqn{g\{E(y_{it})\} = \beta_{g} + \tau_t + (\beta\tau)_{gt} +
#'   \mathbf{x}_i'\boldsymbol\gamma}
#' for unit \eqn{i} in group \eqn{g} at time \eqn{t}, with \eqn{g} the logit,
#' log, or identity link. With \code{time_effect = "log"} or \code{"linear"},
#' \eqn{\tau_t} and \eqn{(\beta\tau)_{gt}} are a slope and group-specific
#' slopes in centred log time or time. The binomial variance is
#' \eqn{\phi\,\mu(1-\mu)/n}, with the scale \eqn{\phi} estimated, so
#' overdispersion between units is allowed for.
#'
#' \strong{Estimation.} The working correlation is estimated by the moment
#' estimators of Liang and Zeger (1986) from the Pearson residuals, with the
#' number of parameters subtracted (as SAS and glmtoolbox; geepack differs in
#' the third decimal). For \code{"ar1"}, steps are counted between the
#' distinct observation times, so unequal spacing (e.g. 5, 15, 30, 60, 120
#' minutes) is treated as equal steps. The estimates are consistent and the
#' robust standard errors valid even if the working correlation is wrong
#' (Liang and Zeger, 1986). An unstructured working correlation is not
#' offered: with the few units typical of designed experiments its many
#' parameters are unstable.
#'
#' \strong{Few units.} The robust sandwich underestimates the variance when
#' there are fewer than about 40 units, making tests too liberal. The
#' Mancl-DeRouen correction removes most of this bias; tests then use
#' \eqn{F(q, K - p)} and \eqn{t(K - p)} (Li and Redden, 2015). The model also
#' needs fewer parameters than units, or the robust covariance cannot be
#' estimated: a group-by-time interaction with time as a factor has
#' (groups x times) parameters, which can exceed the number of units. Use
#' \code{time_effect = "log"} or \code{"linear"} to spend fewer.
#'
#' \strong{Tests.} \code{tests} gives joint Wald tests of each term with
#' sum-to-zero coding and centred time, so the group and time effects are
#' averaged over the other factor (Type III). A significant group-by-time
#' interaction means the groups change differently over time; the
#' \code{contrasts} at each time then show when they differ. These are
#' computed with factor covariates averaged over their levels (Searle et al.,
#' 1980), and their p-values are adjusted within each time. A group with no
#' events at any time (complete separation) has infinite estimates and
#' cannot be fitted by GEE: the function stops and names it.
#'
#' \strong{Descriptives.} \code{descriptives} summarizes the observed outcome
#' by group and time with the unit as the replicate: the percentage of events
#' per unit (binomial) or the value, its mean, SD, standard error, and t-based
#' 95% confidence interval on \eqn{n - 1} degrees of freedom, \eqn{n} being
#' the number of units. With few units this interval can extend below 0% or
#' above 100%; the model-based interval in \code{estimates} cannot.
#'
#' @return A list of class \code{"run_gee"}:
#' \describe{
#'   \item{\code{tests}}{One row per term: \code{Term}, \code{F}, \code{df1},
#'     \code{df2} (with \code{small_sample = TRUE}) or \code{Wald chi-square},
#'     \code{df}, then \code{p-value}, \code{Significance} and
#'     \code{Interpretation}.}
#'   \item{\code{contrasts}}{One row per time and pair: \code{Time},
#'     \code{Comparison}, \code{Group 1}, \code{Group 2}, \code{Estimate}
#'     (log odds ratio, log rate ratio, or difference), \code{Std. error},
#'     \code{Odds ratio} or \code{Rate ratio} (not gaussian), \code{95\% CI
#'     lower}, \code{95\% CI upper}, \code{p-value}, \code{Adjusted p-value},
#'     \code{Significance} and \code{Interpretation}. \code{Time} is
#'     \code{NA} without the interaction, when the comparison is the same at
#'     every time.}
#'   \item{\code{estimates}}{Model-based \code{Estimate (\%)} (binomial) or
#'     \code{Estimate} per group and time, with 95% CI.}
#'   \item{\code{descriptives}}{Observed summaries per group and time (see
#'     Details).}
#'   \item{\code{coefficients}}{The model coefficients (treatment coding,
#'     centred numeric time): \code{Term}, \code{Estimate}, \code{Std. error},
#'     ratio (not gaussian), 95% CI and \code{p-value}.}
#'   \item{\code{model}}{Units (\code{Clusters}), \code{Observations},
#'     \code{Parameters}, \code{df} (\eqn{K - p}), the working correlation and
#'     its estimate, the \code{Scale}, the \code{Variance} estimator, and
#'     convergence.}
#'   \item{\code{data}, \code{fit}}{The data analysed and the fitted
#'     coefficients and covariance, used by \code{\link{plot_gee}}.}
#'   \item{\code{parameters}}{The inputs and the groups.}
#' }
#'
#' @note
#' The outcome each family needs:
#'
#' | **Outcome** | **`family`** | **`y`** | **`trials`** |
#' |---|---|---|---|
#' | Events out of trials | `"binomial"` | Whole numbers, 0 to `trials` | A number or a column |
#' | Yes/no | `"binomial"` | 0/1 | `NULL` |
#' | Count | `"poisson"` | Non-negative whole numbers | `NULL` |
#' | Continuous | `"gaussian"` | Numbers | `NULL` |
#'
#' Long format: one row per unit (\code{id}) and time, at most one row per
#' unit and time. \code{time} is numeric with two or more distinct values
#' (positive for \code{time_effect = "log"}), \code{group} has two or more
#' groups, and \code{covariates} are numeric or categorical. The model needs
#' fewer parameters than units; with time as a factor and the interaction it
#' has groups x times.
#'
#' @references
#' Abbott WS (1925). A method of computing the effectiveness of an
#'   insecticide. \emph{Journal of Economic Entomology}, 18(2), 265-267.
#'   \doi{10.1093/jee/18.2.265a}
#'
#' Li P, Redden DT (2015). Small sample performance of bias-corrected sandwich
#'   estimators for cluster-randomized trials with binary outcomes.
#'   \emph{Statistics in Medicine}, 34(2), 281-296. \doi{10.1002/sim.6344}
#'
#' Liang KY, Zeger SL (1986). Longitudinal data analysis using generalized
#'   linear models. \emph{Biometrika}, 73(1), 13-22.
#'   \doi{10.1093/biomet/73.1.13}
#'
#' Mancl LA, DeRouen TA (2001). A covariance estimator for GEE with improved
#'   small-sample properties. \emph{Biometrics}, 57(1), 126-134.
#'   \doi{10.1111/j.0006-341X.2001.00126.x}
#'
#' Searle SR, Speed FM, Milliken GA (1980). Population marginal means in the
#'   linear model: an alternative to least squares means. \emph{The American
#'   Statistician}, 34(4), 216-221. \doi{10.1080/00031305.1980.10483031}
#'
#' @seealso \code{\link{plot_gee}}, \code{\link{run_glmm}} for a single time,
#'   \code{\link{run_apim}} for dyads
#'
#' @examples
#' set.seed(1)
#' d <- expand.grid(time = c(5, 15, 30, 60, 120),
#'                  condition = c("Untreated", "Blank", "Product", "Positive"),
#'                  colony = paste0("C", 1:5), stringsAsFactors = FALSE)
#' d$arena <- paste(d$colony, d$condition)
#' shift <- c(Untreated = 0, Blank = -0.2, Product = -1, Positive = -2)[d$condition]
#' d$inside <- rbinom(nrow(d), 20, plogis(-1 + shift + 0.3 * log(d$time / 30) +
#'                                       rnorm(20, 0, 0.4)[as.integer(factor(d$arena))]))
#'
#' res <- run_gee(d, y = "inside", group = "condition", time = "time", id = "arena",
#'                trials = 20, covariates = "colony", time_effect = "log",
#'                ref = "Blank", reduction = "Untreated")
#' res
#' res$contrasts[res$contrasts$Time == 120, ]
#' @author John Lennon L. Calorio
#'
#' @export
run_gee <- function(x, y, group, time, id, trials = NULL, covariates = NULL,
                    family = c("binomial", "poisson", "gaussian"),
                    corstr = c("exchangeable", "ar1", "independence"),
                    time_effect = c("factor", "log", "linear"), interaction = TRUE,
                    ref = NULL, comparisons = "reference", small_sample = TRUE,
                    reduction = NULL, p_adjust_method = "bonferroni", sig = 0.05) {

  # ---- input validation ------------------------------------------------------
  if (!is.data.frame(x)) stop("'x' must be a data frame or tibble.", call. = FALSE)
  x <- as.data.frame(x)
  family      <- match.arg(family)
  corstr      <- match.arg(corstr)
  time_effect <- match.arg(time_effect)
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)
  if (!is.numeric(sig) || length(sig) != 1L || is.na(sig) || sig <= 0 || sig >= 1)
    stop("'sig' must be a single number between 0 and 1.", call. = FALSE)
  for (a in c("interaction", "small_sample"))
    if (!isTRUE(get(a)) && !isFALSE(get(a))) stop(sprintf("'%s' must be TRUE or FALSE.", a), call. = FALSE)
  for (a in c("y", "group", "time", "id"))
    if (!is.character(get(a)) || length(get(a)) != 1L || is.na(get(a)))
      stop(sprintf("'%s' must be a single column name.", a), call. = FALSE)
  if (!is.null(covariates) && (!is.character(covariates) || anyNA(covariates)))
    stop("'covariates' must be a character vector of column names.", call. = FALSE)
  trials_col <- is.character(trials)
  if (family != "binomial" && !is.null(trials))
    stop("'trials' is only used with family = \"binomial\".", call. = FALSE)
  if (!is.null(trials) && !(trials_col && length(trials) == 1L) &&
      !(is.numeric(trials) && length(trials) == 1L && !is.na(trials) && trials > 0))
    stop("'trials' must be a single positive number or a single column name.", call. = FALSE)
  cols <- c(y, group, time, id, covariates, if (trials_col) trials)
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop("Column(s) not found in 'x': ", paste(miss, collapse = ", "), ".", call. = FALSE)
  if (anyDuplicated(cols))
    stop("'y', 'group', 'time', 'id', 'covariates' and 'trials' must name different columns.", call. = FALSE)
  for (a in c(y, time, if (trials_col) trials))
    if (!is.numeric(x[[a]])) stop(sprintf("Column '%s' must be numeric.", a), call. = FALSE)

  g  <- x[[group]]
  lv <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g[!is.na(g)])))
  if (length(lv) < 2L) stop("'group' must have at least two groups.", call. = FALSE)
  if (is.null(ref)) ref <- lv[1L]
  if (!is.character(ref) || length(ref) != 1L || !ref %in% lv)
    stop("'ref' must be one of the groups: ", paste(lv, collapse = ", "), ".", call. = FALSE)
  if (!is.null(reduction) && (!is.character(reduction) || length(reduction) != 1L || !reduction %in% lv))
    stop("'reduction' must be one of the groups: ", paste(lv, collapse = ", "), ".", call. = FALSE)
  lv <- c(ref, setdiff(lv, ref))
  pairs <- .group_pairs(lv, comparisons, ref)

  # ---- model data ------------------------------------------------------------------
  d <- data.frame(.y = x[[y]], .group = factor(as.character(g), levels = lv), .time = x[[time]],
                  .id = as.character(x[[id]]),
                  .n = if (is.null(trials)) 1 else if (trials_col) x[[trials]] else trials)
  cv <- sprintf(".cov%d", seq_along(covariates))   # character(0) when NULL, unlike paste0()
  for (k in seq_along(covariates)) {
    v <- x[[covariates[k]]]
    d[[cv[k]]] <- if (is.numeric(v)) v else factor(v)
  }
  d <- droplevels(d[stats::complete.cases(d), , drop = FALSE])
  if (nlevels(d$.group) < length(lv))
    stop("Some groups have no complete rows: ", paste(setdiff(lv, levels(d$.group)), collapse = ", "),
         ".", call. = FALSE)
  if (anyDuplicated(d[c(".id", ".time")]))
    stop("Each unit ('id') may have only one row per time.", call. = FALSE)
  if (family != "gaussian" && any(d$.y < 0 | d$.y != round(d$.y)))
    stop("The outcome must hold non-negative whole numbers for family = \"", family, "\".", call. = FALSE)
  if (family == "binomial") {
    if (is.null(trials) && any(d$.y > 1))
      stop("Give 'trials' (the number of trials per row) for an outcome that is not 0/1.", call. = FALSE)
    if (any(d$.y > d$.n)) stop("Some events exceed 'trials'.", call. = FALSE)
  }
  if (time_effect == "log" && any(d$.time <= 0))
    stop("time_effect = \"log\" needs positive times.", call. = FALSE)
  d  <- d[order(d$.id, d$.time), , drop = FALSE]
  tl <- sort(unique(d$.time))
  if (length(tl) < 2L) stop("'time' must have at least two distinct values.", call. = FALSE)
  d$.wave <- match(d$.time, tl)
  tc <- switch(time_effect, factor = NA_real_, log = mean(log(d$.time)), linear = mean(d$.time))
  tf <- function(t) switch(time_effect, factor = factor(t, levels = tl), log = log(t) - tc, linear = t - tc)
  d$.t <- tf(d$.time)
  rhs <- stats::as.formula(paste("~", paste(c(if (interaction) ".group * .t" else ".group + .t", cv),
                                            collapse = " + ")))
  X <- stats::model.matrix(rhs, d)
  K <- length(unique(d$.id))
  p <- ncol(X)
  if (qr(X)$rank < p)
    stop("The model cannot be estimated: some terms are collinear (e.g. a covariate that is ",
         "constant within a group).", call. = FALSE)
  if (p >= K)
    stop(sprintf(paste0("The model has %d parameters but only %d units ('id'), so the robust ",
                        "covariance cannot be estimated. Spend fewer parameters: %s."), p, K,
                 if (time_effect == "factor" && interaction)
                   "time_effect = \"log\" or \"linear\" fits one slope per group instead of one mean per group and time"
                 else "drop covariates or the interaction"), call. = FALSE)
  if (family != "gaussian") {
    cell <- if (time_effect == "factor" && interaction)
      interaction(d$.group, d$.time, sep = " at time ", drop = TRUE) else d$.group
    bad <- tapply(d$.y, cell, function(v) all(v == 0))
    if (family == "binomial") bad <- bad | tapply(d$.y == d$.n, cell, all)
    if (any(bad))
      stop("Complete separation: no events (or only events) in every unit of ",
           paste(names(bad)[bad], collapse = ", "), ", so its estimates are infinite and the GEE ",
           "cannot be fitted. Leave it out of 'x' and report it from the descriptives (run_glmm() ",
           "compares it at a single time with likelihood-ratio tests)",
           if (time_effect == "factor" && interaction) ", or use time_effect = \"log\"" else "", ".",
           call. = FALSE)
  }

  # ---- fit ---------------------------------------------------------------------------
  fam <- switch(family, binomial = stats::binomial(), poisson = stats::poisson(), gaussian = stats::gaussian())
  yy  <- if (family == "binomial") d$.y / d$.n else d$.y
  w   <- if (family == "binomial") d$.n else rep(1, nrow(d))
  fit <- .gee_fit(X, yy, w, d$.id, d$.wave, fam, corstr, small_sample)
  df2 <- K - p
  crit <- if (small_sample) stats::qt(0.975, df2) else stats::qnorm(0.975)
  pval <- function(stat) 2 * if (small_sample) stats::pt(-abs(stat), df2) else stats::pnorm(-abs(stat))

  # ---- labels -------------------------------------------------------------------------
  tlab <- if (time_effect == "log") sprintf("log(%s)", time) else time
  relab <- function(nm, sep) vapply(strsplit(nm, ":", fixed = TRUE), function(s) {
    s <- sub("^\\.group", group, s)
    s <- sub("^\\.t", tlab, s)
    for (k in rev(seq_along(cv))) s <- sub(paste0("^\\", cv[k]), covariates[k], s)
    paste(s, collapse = sep)
  }, character(1))
  ratio <- switch(family, binomial = "Odds ratio", poisson = "Rate ratio", gaussian = NULL)
  inv   <- switch(family, binomial = function(e) 100 * stats::plogis(e), poisson = exp, gaussian = identity)

  # ---- Type III tests (sum-to-zero coding) ---------------------------------------------
  sum_c <- lapply(Filter(is.factor, d[c(".group", ".t", cv)]), function(f) "contr.sum")
  X3   <- stats::model.matrix(rhs, d, contrasts.arg = sum_c)
  fit3 <- .gee_fit(X3, yy, w, d$.id, d$.wave, fam, corstr, small_sample)
  terms_lab <- attr(stats::terms(rhs), "term.labels")
  tests <- do.call(rbind, lapply(seq_along(terms_lab), function(j) {
    k <- which(attr(X3, "assign") == j)
    W <- drop(fit3$beta[k] %*% solve(fit3$vcov[k, k, drop = FALSE], fit3$beta[k]))
    if (small_sample)
      data.frame(Term = relab(terms_lab[j], " x "), F = W / length(k), df1 = length(k), df2 = df2,
                 `p-value` = stats::pf(W / length(k), length(k), df2, lower.tail = FALSE), check.names = FALSE)
    else data.frame(Term = relab(terms_lab[j], " x "), `Wald chi-square` = W, df = length(k),
                    `p-value` = stats::pchisq(W, length(k), lower.tail = FALSE), check.names = FALSE)
  }))
  at_t <- switch(time_effect, factor = "averaged over time", log = "at the geometric mean time",
                 linear = "at the mean time")
  s <- tests[["p-value"]] < sig
  tests$Significance <- .sig_stars(tests[["p-value"]])
  tests$Interpretation <- vapply(seq_along(terms_lab), function(j) switch(
    sub("^(\\.cov)[0-9]+$", "\\1", terms_lab[j]),
    .group = if (s[j]) sprintf("%s groups differ significantly in %s%s", group, y,
                               if (interaction) paste0(" (", at_t, ")") else "")
             else sprintf("No significant difference in %s among %s groups%s", y, group,
                          if (interaction) paste0(" (", at_t, ")") else ""),
    .t = if (s[j]) sprintf("%s changes significantly over time%s", y,
                           if (interaction) sprintf(" (%s groups averaged)", group) else "")
         else sprintf("No significant change in %s over time%s", y,
                      if (interaction) sprintf(" (%s groups averaged)", group) else ""),
    `.group:.t` = if (s[j]) sprintf("The change in %s over time differs significantly among %s groups", y, group)
                  else sprintf("No significant difference among %s groups in how %s changes over time", group, y),
    .cov = if (s[j]) sprintf("%s has a significant effect on %s", tests$Term[j], y)
           else sprintf("No significant effect of %s on %s", tests$Term[j], y)
  ), character(1))

  # ---- coefficients ---------------------------------------------------------------------
  se <- sqrt(diag(fit$vcov))
  coefs <- data.frame(Term = relab(colnames(X), ":"), Estimate = fit$beta, `Std. error` = se,
                      check.names = FALSE, row.names = NULL)
  ci <- cbind(fit$beta - crit * se, fit$beta + crit * se)
  if (!is.null(ratio)) {
    coefs[[ratio]] <- exp(fit$beta)
    ci <- exp(ci)
  }
  coefs[["95% CI lower"]] <- ci[, 1L]
  coefs[["95% CI upper"]] <- ci[, 2L]
  coefs[["p-value"]] <- pval(fit$beta / se)

  # ---- estimates and contrasts at each time -----------------------------------------------
  tv <- if (time_effect == "factor") factor(tl, levels = tl) else tf(tl)
  cells <- data.frame(.group = factor(rep(lv, length(tl)), levels = lv), .t = rep(tv, each = length(lv)))
  L   <- .design_rows(rhs, d, cells)
  eta <- drop(L %*% fit$beta)
  se  <- sqrt(rowSums((L %*% fit$vcov) * L))
  est <- data.frame(Group = cells$.group, Time = rep(tl, each = length(lv)), Estimate = inv(eta),
                    `95% CI lower` = inv(eta - crit * se), `95% CI upper` = inv(eta + crit * se),
                    check.names = FALSE)
  if (family == "binomial") names(est)[3L] <- "Estimate (%)"
  times <- if (interaction) seq_along(tl) else 1L
  cmp <- do.call(rbind, lapply(times, function(ti) do.call(rbind, lapply(pairs, function(pr) {
    l <- L[(ti - 1L) * length(lv) + match(pr[1L], lv), ] - L[(ti - 1L) * length(lv) + match(pr[2L], lv), ]
    e <- sum(l * fit$beta)
    s <- sqrt(drop(l %*% fit$vcov %*% l))
    r <- data.frame(Time = if (interaction) tl[ti] else NA_real_, Comparison = paste(pr[1L], "vs", pr[2L]),
                    `Group 1` = pr[1L], `Group 2` = pr[2L], Estimate = e, `Std. error` = s,
                    check.names = FALSE)
    lo <- e - crit * s
    hi <- e + crit * s
    if (!is.null(ratio)) {
      r[[ratio]] <- exp(e)
      lo <- exp(lo)
      hi <- exp(hi)
    }
    r[["95% CI lower"]] <- lo
    r[["95% CI upper"]] <- hi
    r[["p-value"]] <- pval(e / s)
    r
  }))))
  cmp[["Adjusted p-value"]] <- stats::ave(cmp[["p-value"]], if (interaction) cmp$Time else rep(1, nrow(cmp)),
                                          FUN = function(p) stats::p.adjust(p, method = p_adjust_method))
  cmp$Significance   <- .sig_stars(cmp[["Adjusted p-value"]])
  cmp$Interpretation <- .pair_interpret(cmp[["Group 1"]], cmp[["Group 2"]], cmp$Estimate,
                                        cmp[["Adjusted p-value"]], sig, family, y)
  rownames(cmp) <- NULL

  # ---- observed summaries ----------------------------------------------------------------
  v <- if (family == "binomial") 100 * d$.y / d$.n else d$.y
  desc <- .unit_summary(v, data.frame(Group = d$.group, Time = d$.time), reduction,
                        pct = family == "binomial")

  model <- data.frame(Clusters = K, Observations = nrow(d), Parameters = p, df = df2,
                      `Working correlation` = corstr, Correlation = fit$rho, Scale = fit$phi,
                      Variance = if (small_sample) "Mancl-DeRouen bias-corrected sandwich" else "robust sandwich",
                      Iterations = fit$iterations, Converged = fit$converged, check.names = FALSE)

  structure(list(
    tests        = tests,
    contrasts    = cmp,
    estimates    = est,
    descriptives = desc,
    coefficients = coefs,
    model        = model,
    data         = d,
    fit          = list(coefficients = fit$beta, vcov = fit$vcov, rhs = rhs, crit = crit,
                        time_center = tc, times = tl),
    parameters   = list(y = y, group = group, groups = lv, time = time, id = id, ref = ref,
                        trials = trials, covariates = covariates, family = family, corstr = corstr,
                        time_effect = time_effect, interaction = interaction,
                        small_sample = small_sample, reduction = reduction,
                        p_adjust_method = p_adjust_method, sig = sig)
  ), class = "run_gee")
}


#' @export
print.run_gee <- function(x, digits = 3L, n = 10L, ...) {
  pa <- x$parameters
  m  <- x$model
  cat("=== run_gee: Generalized Estimating Equations ===\n")
  cat(sprintf("  Outcome      : %s (%s)\n", pa$y, switch(pa$family, binomial = "binomial, logit link",
                                                       poisson = "Poisson, log link",
                                                       gaussian = "gaussian, identity link")))
  cat(sprintf("  Design       : %d units ('%s') x %d times; %s = %s (reference %s)\n", m$Clusters, pa$id,
              length(x$fit$times), pa$group, paste(pa$groups, collapse = ", "), pa$ref))
  cat(sprintf("  Time         : %s%s\n", switch(pa$time_effect, factor = "factor",
                                               log = "log(time), centred", linear = "linear, centred"),
              if (pa$interaction) sprintf(", with %s x time interaction", pa$group) else ""))
  cat(sprintf("  Correlation  : %s working correlation%s; scale = %.3f\n", m[["Working correlation"]],
              if (m[["Working correlation"]] == "independence") "" else sprintf(" = %.3f", m$Correlation),
              m$Scale))
  cat(sprintf("  Inference    : %s; %s\n", m$Variance,
              if (pa$small_sample) sprintf("F and t tests on %d df (units - parameters)", m$df)
              else "chi-square and z tests"))
  cat("\n-- Tests of model terms (Type III) --\n")
  t <- x$tests
  t[["p-value"]] <- vapply(t[["p-value"]], .fmt_pval, character(1))
  num <- vapply(t, is.numeric, logical(1))
  t[num] <- lapply(t[num], round, digits = digits)
  print(t[names(t) != "Interpretation"], row.names = FALSE)
  cat("\n", paste0("  * ", x$tests$Interpretation, "\n"), sep = "")

  cat(sprintf("\n-- Observed %s by time (mean over units) --\n",
              if (pa$family == "binomial") "percentage" else "mean"))
  ds <- x$descriptives
  wide <- tapply(ds[[4L]], list(ds$Group, ds$Time), sum)   # one value per cell
  colnames(wide) <- paste0("t = ", colnames(wide))
  print(round(wide, 1L))

  c1 <- x$contrasts
  hits <- c1[c1[["Adjusted p-value"]] < pa$sig, , drop = FALSE]
  cat(sprintf("\n-- Significant comparisons (%s-adjusted within each time): %d of %d --\n",
              pa$p_adjust_method, nrow(hits), nrow(c1)))
  if (nrow(hits)) {
    top <- utils::head(hits, n)
    fp <- vapply(top[["Adjusted p-value"]], .fmt_pval, character(1))
    cat(paste0("  * ", ifelse(is.na(top$Time), "", paste0("t = ", top$Time, ": ")), top$Interpretation,
               ", adjusted p ", ifelse(startsWith(fp, "<"), fp, paste("=", fp)), "\n"), sep = "")
    if (nrow(hits) > n) cat(sprintf("  ... and %d more\n", nrow(hits) - n))
  }
  cat("\nFull results: $tests, $contrasts, $estimates, $descriptives, $coefficients\n")
  if (!m$Converged) cat("\nWarning: the GEE did not converge.\n")
  invisible(x)
}


# ---- internal: GEE engine --------------------------------------------------------

# GEE by Fisher scoring (Liang & Zeger, 1986), re-estimating the scale and the
# working correlation at each step by the moment estimators with the number of
# parameters subtracted. Clusters are the unique `id` values, rows sorted by
# time within cluster; `wave` is each row's position among the distinct times.
# Returns the estimates and the robust covariance, Mancl-DeRouen corrected when
# `small_sample` (the residuals of cluster i become (I - H_ii)^-1 e_i).
# Checked against glmtoolbox::glmgee (robust and "bias-corrected" vcov) and
# geepack::geeglm.
.gee_fit <- function(X, y, w, id, wave, fam, corstr, small_sample) {
  N <- length(y)
  p <- ncol(X)
  idx <- split(seq_len(N), factor(id, levels = unique(id)))
  max_n <- max(lengths(idx))
  beta <- suppressWarnings(stats::glm.fit(X, y, weights = w, family = fam))$coefficients
  pieces <- function(beta) {
    eta <- drop(X %*% beta)
    mu  <- fam$linkinv(eta)
    sdv <- sqrt(fam$variance(mu) / w)
    e   <- (y - mu) / sdv                       # Pearson residuals
    Z   <- X * (fam$mu.eta(eta) / sdv)          # A^(-1/2) D
    phi <- sum(e^2) / (N - p)
    rho <- 0
    if (corstr != "independence") {
      num <- den <- 0
      for (i in idx) {
        if (corstr == "exchangeable") {
          num <- num + (sum(e[i])^2 - sum(e[i]^2)) / 2
          den <- den + length(i) * (length(i) - 1) / 2
        } else {
          k <- which(diff(wave[i]) == 1L)
          num <- num + sum(e[i][k] * e[i][k + 1L])
          den <- den + length(k)
        }
      }
      if (den <= p) stop("Too few repeated measurements to estimate the working correlation.", call. = FALSE)
      rho <- num / (phi * (den - p))
      lo  <- if (corstr == "exchangeable") -1 / (max_n - 1) else -1
      if (!is.finite(rho) || rho <= lo || rho >= 1)
        stop(sprintf("The estimated working correlation (%.3f) is not valid; try corstr = \"independence\".",
                     rho), call. = FALSE)
    }
    Ri <- lapply(idx, function(i) {
      n <- length(i)
      solve(switch(corstr, independence = diag(n),
                   exchangeable = (1 - rho) * diag(n) + rho,
                   ar1 = rho^abs(outer(wave[i], wave[i], "-"))))
    })
    U <- numeric(p)
    B <- matrix(0, p, p)
    for (k in seq_along(idx)) {
      Zi <- Z[idx[[k]], , drop = FALSE]
      U  <- U + crossprod(Zi, Ri[[k]] %*% e[idx[[k]]])
      B  <- B + crossprod(Zi, Ri[[k]] %*% Zi)
    }
    list(e = e, Z = Z, phi = phi, rho = rho, Ri = Ri, U = drop(U), B = B)
  }
  conv <- FALSE
  for (it in seq_len(100L)) {
    pc   <- pieces(beta)
    step <- solve(pc$B, pc$U)
    beta <- beta + step
    if (max(abs(step) / (abs(beta) + 1)) < 1e-8) {
      conv <- TRUE
      break
    }
  }
  if (!conv) warning("The GEE did not converge; estimates may be unreliable.", call. = FALSE)
  pc <- pieces(beta)
  Bi <- solve(pc$B)
  M  <- matrix(0, p, p)
  for (k in seq_along(idx)) {
    i  <- idx[[k]]
    Zi <- pc$Z[i, , drop = FALSE]
    ei <- pc$e[i]
    if (small_sample) ei <- solve(diag(length(i)) - Zi %*% Bi %*% t(Zi) %*% pc$Ri[[k]], ei)
    M  <- M + tcrossprod(crossprod(Zi, pc$Ri[[k]] %*% ei))
  }
  V <- Bi %*% M %*% Bi
  dimnames(V) <- list(colnames(X), colnames(X))
  list(beta = beta, vcov = V, rho = pc$rho, phi = pc$phi, iterations = it, converged = conv)
}
