#' @title Time-to-Event Analysis: Kaplan-Meier, Log-Rank and Cox Model
#'
#' @description
#' Compares the time until an event between groups, with right-censoring:
#' Kaplan-Meier curves with median and restricted mean times per group, the
#' log-rank test across groups, and hazard ratios from a Cox
#' proportional-hazards model, each tested by the Wald and the log-rank
#' (score) test. With a block, such as the source colony of a randomized
#' complete block design, the log-rank tests and the Cox model are stratified
#' by it. Examples: the time until the first ant crosses a treated barrier
#' (censored at the end of observation when none does), time to death, or
#' time to relapse.
#'
#' @param x A data frame or tibble with one row per unit (individual, arena).
#' @param time A single column name: the follow-up time (numeric, at least 0).
#' @param event A single column name: 1 (or \code{TRUE}) if the event was
#'   observed at \code{time}, 0 (or \code{FALSE}) if the unit was censored
#'   then, e.g. still no crossing at the end of a 120-minute observation.
#' @param group A single column name: the groups compared.
#' @param strata Optional single column name of a blocking factor. The
#'   log-rank tests and the Cox model are then stratified by it (each block
#'   has its own baseline hazard). Default \code{NULL}.
#' @param ref The reference group of the hazard ratios. Defaults to the first
#'   factor level, or the first value alphabetically.
#' @param comparisons Which hazard ratios to report: \code{"reference"}
#'   (default, each group against \code{ref}), \code{"all"}, or a list of pairs
#'   such as \code{list(c("T1", "Blank"))}, each read as first vs second.
#' @param tau The time horizon of the restricted mean survival time (RMST).
#'   Defaults to the largest time at which every group's Kaplan-Meier curve is
#'   still estimated (see Details).
#' @param p_adjust_method Method passed to \code{\link[stats]{p.adjust}} to
#'   adjust the log-rank and RMST p-values of the pairwise comparisons:
#'   \code{"holm"}, \code{"hochberg"}, \code{"hommel"}, \code{"bonferroni"}
#'   (default), \code{"BH"}, \code{"BY"}, \code{"fdr"}, or \code{"none"}.
#' @param sig Significance level used by \code{Interpretation}. Default
#'   \code{0.05}.
#'
#' @details
#' \strong{Kaplan-Meier.} The curves estimate the probability of no event by
#' each time, with log-transformed 95% confidence intervals (Kaplan and
#' Meier, 1958). The median time is \code{NA} ("not reached") when the curve
#' stays above 0.5, as when most units are censored. The restricted mean
#' survival time (RMST) is the area under the curve up to \code{tau}: the
#' mean time to the event within the first \code{tau} time units (Royston and
#' Parmar, 2013). It needs no proportional hazards and stays defined when the
#' median is not reached. By default \code{tau} is the smallest, over groups,
#' of the last follow-up time, ignoring groups whose curve has dropped to 0.
#' The curves pool blocks.
#'
#' \strong{Tests.} The log-rank test (Mantel, 1966) compares all groups; the
#' Cox model (Cox, 1972; Efron's method for tied times) gives each hazard
#' ratio with a Wald 95% CI and p-value. A hazard ratio below 1 means the
#' event happens more slowly in the first group of the pair. Each pair is
#' also tested by the log-rank test on those two groups, which is the score
#' test of the same hazard ratio. When a group has no events (every unit
#' censored), its hazard ratio is 0 or infinite: the Cox likelihood is
#' monotone, the Wald CI and p-value are meaningless, yet the log-rank test
#' remains valid (Heinze and Schemper, 2001). The log-rank p-values therefore
#' drive \code{Adjusted p-value}, \code{Significance} and
#' \code{Interpretation}. The proportional-hazards assumption is checked with
#' the scaled Schoenfeld residuals (Grambsch and Therneau, 1994).
#'
#' \strong{RMST differences.} Each pair is also compared by the difference
#' in RMST up to \code{tau}, with a 95% CI and z-test from the two groups'
#' standard errors (Royston and Parmar, 2013). It needs no proportional
#' hazards, so it is the comparison to report when the assumption fails, and
#' it is read in time units: how much longer, on average, the first group
#' goes without the event within \code{tau}. Like the curves, it pools
#' blocks.
#'
#' \strong{Blocks with one unit per group.} When each block holds one unit of
#' each group (a randomized complete block design), a stratified pairwise
#' log-rank test compares matched pairs: with \eqn{b} blocks its p-value
#' cannot fall below \eqn{2\Phi(-\sqrt{b})}, about 0.025 for 5 blocks, so
#' after adjusting several comparisons none may reach significance however
#' large the effect. The overall stratified test is less affected. With few
#' blocks, consider \code{strata = NULL}, which ignores the (balanced) blocks
#' and remains valid, at some loss of efficiency if blocks differ strongly.
#'
#' @return A list of class \code{"run_survival"}:
#' \describe{
#'   \item{\code{km}}{One row per group: \code{Group}, \code{N},
#'     \code{Events}, \code{Censored}, \code{Median} with \code{95\% CI lower}
#'     and \code{95\% CI upper} (\code{NA} = not reached), \code{RMST} and
#'     \code{RMST SE}.}
#'   \item{\code{logrank}}{The test across all groups: \code{Test},
#'     \code{Chi-square}, \code{df}, \code{p-value}, \code{Significance},
#'     \code{Interpretation}.}
#'   \item{\code{hazard_ratios}}{One row per pair: \code{Comparison},
#'     \code{Group 1}, \code{Group 2}, \code{Hazard ratio}, \code{95\% CI
#'     lower}, \code{95\% CI upper}, \code{Wald p-value}, \code{Log-rank
#'     p-value}, \code{Adjusted p-value}, \code{Significance} and
#'     \code{Interpretation}.}
#'   \item{\code{rmst}}{One row per pair: \code{Comparison},
#'     \code{RMST difference} (first minus second group), \code{95\% CI
#'     lower}, \code{95\% CI upper}, \code{p-value}, \code{Adjusted
#'     p-value} and \code{Significance}.}
#'   \item{\code{model}}{\code{N}, \code{Events}, \code{Strata},
#'     \code{tau}, \code{PH test p-value} (global) and \code{Warning}.}
#'   \item{\code{curves}}{The Kaplan-Meier step data used by
#'     \code{\link{plot_survival}}.}
#'   \item{\code{data}, \code{parameters}}{The data analysed and the inputs.}
#' }
#'
#' @note
#' Data needed, one row per unit:
#'
#' | **Column** | **Form needed** |
#' |---|---|
#' | `time` | Numeric, 0 or more: time to the event or to censoring |
#' | `event` | 1 or `TRUE` if the event was observed at `time`; 0 or `FALSE` if censored |
#' | `group` | Two or more groups |
#' | `strata` | Optional block factor; the log-rank tests and Cox model are stratified by it |
#'
#' The data need at least one event.
#'
#' @references
#' Cox DR (1972). Regression models and life-tables. \emph{Journal of the
#'   Royal Statistical Society: Series B}, 34(2), 187-220.
#'   \doi{10.1111/j.2517-6161.1972.tb00899.x}
#'
#' Grambsch PM, Therneau TM (1994). Proportional hazards tests and
#'   diagnostics based on weighted residuals. \emph{Biometrika}, 81(3),
#'   515-526. \doi{10.1093/biomet/81.3.515}
#'
#' Heinze G, Schemper M (2001). A solution to the problem of monotone
#'   likelihood in Cox regression. \emph{Biometrics}, 57(1), 114-119.
#'   \doi{10.1111/j.0006-341X.2001.00114.x}
#'
#' Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete
#'   observations. \emph{Journal of the American Statistical Association},
#'   53(282), 457-481. \doi{10.1080/01621459.1958.10501452}
#'
#' Mantel N (1966). Evaluation of survival data and two new rank order
#'   statistics arising in its consideration. \emph{Cancer Chemotherapy
#'   Reports}, 50(3), 163-170.
#'
#' Royston P, Parmar MKB (2013). Restricted mean survival time: an
#'   alternative to the hazard ratio for the design and analysis of
#'   randomized trials with a time-to-event outcome. \emph{BMC Medical
#'   Research Methodology}, 13, 152. \doi{10.1186/1471-2288-13-152}
#'
#' Therneau TM, Grambsch PM (2000). \emph{Modeling Survival Data: Extending
#'   the Cox Model}. Springer. \doi{10.1007/978-1-4757-3294-8}
#'
#' @seealso \code{\link{plot_survival}}
#'
#' @examplesIf requireNamespace("survival", quietly = TRUE)
#' set.seed(3)
#' arenas <- expand.grid(condition = c("Untreated", "Blank", "Product"),
#'                       colony = paste0("C", 1:5), stringsAsFactors = FALSE)
#' rate <- c(Untreated = 0.5, Blank = 0.3, Product = 0.02)[arenas$condition]
#' t <- round(rexp(15, rate), 1)
#' arenas$latency <- pmin(t, 120)
#' arenas$crossed <- as.integer(t <= 120)
#'
#' res <- run_survival(arenas, time = "latency", event = "crossed", group = "condition",
#'                     strata = "colony", ref = "Blank")
#' res
#' res$km
#' @author John Lennon L. Calorio
#'
#' @export
run_survival <- function(x, time, event, group, strata = NULL, ref = NULL,
                         comparisons = "reference", tau = NULL,
                         p_adjust_method = "bonferroni", sig = 0.05) {

  if (!requireNamespace("survival", quietly = TRUE))
    stop("Package 'survival' is required. Install it with install.packages('survival').", call. = FALSE)

  # ---- input validation ------------------------------------------------------
  if (!is.data.frame(x)) stop("'x' must be a data frame or tibble.", call. = FALSE)
  x <- as.data.frame(x)
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)
  if (!is.numeric(sig) || length(sig) != 1L || is.na(sig) || sig <= 0 || sig >= 1)
    stop("'sig' must be a single number between 0 and 1.", call. = FALSE)
  for (a in c("time", "event", "group"))
    if (!is.character(get(a)) || length(get(a)) != 1L || is.na(get(a)))
      stop(sprintf("'%s' must be a single column name.", a), call. = FALSE)
  if (!is.null(strata) && (!is.character(strata) || length(strata) != 1L))
    stop("'strata' must be a single column name.", call. = FALSE)
  cols <- c(time, event, group, strata)
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop("Column(s) not found in 'x': ", paste(miss, collapse = ", "), ".", call. = FALSE)
  if (anyDuplicated(cols)) stop("'time', 'event', 'group' and 'strata' must name different columns.", call. = FALSE)
  if (!is.numeric(x[[time]]) || any(x[[time]] < 0, na.rm = TRUE))
    stop("'time' must be a numeric column of non-negative times.", call. = FALSE)
  ev <- x[[event]]
  if (is.logical(ev)) ev <- as.numeric(ev)
  if (!is.numeric(ev) || !all(ev %in% c(0, 1, NA)))
    stop("'event' must be coded 1 (event observed) or 0 (censored), or TRUE/FALSE.", call. = FALSE)

  g  <- x[[group]]
  lv <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g[!is.na(g)])))
  if (length(lv) < 2L) stop("'group' must have at least two groups.", call. = FALSE)
  if (is.null(ref)) ref <- lv[1L]
  if (!is.character(ref) || length(ref) != 1L || !ref %in% lv)
    stop("'ref' must be one of the groups: ", paste(lv, collapse = ", "), ".", call. = FALSE)
  lv <- c(ref, setdiff(lv, ref))
  pairs <- .group_pairs(lv, comparisons, ref)

  d <- data.frame(.time = x[[time]], .event = ev, .group = factor(as.character(g), levels = lv))
  if (!is.null(strata)) d$.strata <- factor(x[[strata]])
  d <- d[stats::complete.cases(d), , drop = FALSE]
  if (nlevels(droplevels(d$.group)) < length(lv))
    stop("Some groups have no complete rows: ",
         paste(setdiff(lv, as.character(unique(d$.group))), collapse = ", "), ".", call. = FALSE)
  if (!any(d$.event == 1)) stop("No events were observed, so there is nothing to compare.", call. = FALSE)
  # Surv() and strata() must resolve without attaching survival; strata() keeps
  # its name, which coxph() and survdiff() recognise as stratification
  fenv <- list2env(list(Surv = survival::Surv, strata = survival::strata), parent = environment())
  st   <- if (is.null(strata)) "" else " + strata(.strata)"
  fml  <- function(rhs) stats::as.formula(paste("Surv(.time, .event) ~", rhs, st), env = fenv)

  # ---- Kaplan-Meier ----------------------------------------------------------------
  km <- survival::survfit(stats::as.formula("Surv(.time, .event) ~ .group", env = fenv), data = d,
                          conf.type = "log")
  tmax <- tapply(d$.time, d$.group, max)
  last <- vapply(lv, function(l) utils::tail(km[match(l, lv)]$surv, 1L), numeric(1))
  if (is.null(tau)) tau <- if (any(last > 0)) min(tmax[last > 0]) else max(d$.time)
  if (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0)
    stop("'tau' must be a single positive number.", call. = FALSE)
  tb <- summary(km, rmean = tau)$table
  km_tab <- data.frame(Group = lv, N = tb[, "n.start"], Events = tb[, "events"],
                       Censored = tb[, "n.start"] - tb[, "events"], Median = tb[, "median"],
                       `95% CI lower` = tb[, "0.95LCL"], `95% CI upper` = tb[, "0.95UCL"],
                       RMST = tb[, "rmean"], `RMST SE` = tb[, "se(rmean)"],
                       check.names = FALSE, row.names = NULL)

  # ---- log-rank across groups ---------------------------------------------------------
  lr_p <- function(dd) {
    s <- survival::survdiff(fml(".group"), data = dd)
    c(chisq = s$chisq, df = length(unique(dd$.group)) - 1L,
      p = stats::pchisq(s$chisq, length(unique(dd$.group)) - 1L, lower.tail = FALSE))
  }
  lr <- lr_p(d)
  logrank <- data.frame(Test = if (is.null(strata)) "Log-rank" else sprintf("Log-rank stratified by %s", strata),
                        `Chi-square` = lr[["chisq"]], df = lr[["df"]], `p-value` = lr[["p"]],
                        Significance = .sig_stars(lr[["p"]]),
                        Interpretation = if (lr[["p"]] < sig)
                          sprintf("%s differs significantly among %s groups", time, group)
                        else sprintf("No significant difference in %s among %s groups", time, group),
                        check.names = FALSE)

  # ---- Cox model and pairwise hazard ratios ------------------------------------------
  w <- character(0)
  cox <- withCallingHandlers(survival::coxph(fml(".group"), data = d, ties = "efron"),
                             warning = function(cnd) {
                               w <<- c(w, conditionMessage(cnd))
                               invokeRestart("muffleWarning")
                             })
  b <- c(0, stats::coef(cox))
  V <- rbind(0, cbind(0, stats::vcov(cox)))
  z <- stats::qnorm(0.975)
  hr <- do.call(rbind, lapply(pairs, function(pr) {
    l <- (lv == pr[1L]) - (lv == pr[2L])
    e <- sum(l * b)
    s <- sqrt(drop(l %*% V %*% l))
    sub2 <- droplevels(d[d$.group %in% pr, , drop = FALSE])
    data.frame(Comparison = paste(pr[1L], "vs", pr[2L]), `Group 1` = pr[1L], `Group 2` = pr[2L],
               `Hazard ratio` = exp(e), `95% CI lower` = exp(e - z * s), `95% CI upper` = exp(e + z * s),
               `Wald p-value` = 2 * stats::pnorm(-abs(e / s)), `Log-rank p-value` = lr_p(sub2)[["p"]],
               .est = e, check.names = FALSE)
  }))
  hr[["Adjusted p-value"]] <- stats::p.adjust(hr[["Log-rank p-value"]], method = p_adjust_method)
  hr$Significance <- .sig_stars(hr[["Adjusted p-value"]])
  hr$Interpretation <- ifelse(
    hr[["Adjusted p-value"]] < sig,
    sprintf("Significantly %s %s in %s than in %s (HR = %s)", ifelse(hr$.est < 0, "longer", "shorter"),
            time, hr[["Group 1"]], hr[["Group 2"]], .fmt_ratio(hr[["Hazard ratio"]])),
    sprintf("No significant difference in %s between %s and %s", time, hr[["Group 1"]], hr[["Group 2"]]))
  hr$.est <- NULL
  rownames(hr) <- NULL

  # ---- pairwise RMST differences (independent groups) ---------------------------------
  rmst <- do.call(rbind, lapply(pairs, function(pr) {
    i <- match(pr, lv)
    e <- km_tab$RMST[i[1L]] - km_tab$RMST[i[2L]]
    s <- sqrt(sum(km_tab[["RMST SE"]][i]^2))
    data.frame(Comparison = paste(pr[1L], "vs", pr[2L]), `RMST difference` = e,
               `95% CI lower` = e - z * s, `95% CI upper` = e + z * s,
               `p-value` = if (s > 0) 2 * stats::pnorm(-abs(e / s)) else NA_real_, check.names = FALSE)
  }))
  rmst[["Adjusted p-value"]] <- stats::p.adjust(rmst[["p-value"]], method = p_adjust_method)
  rmst$Significance <- .sig_stars(rmst[["Adjusted p-value"]])
  rownames(rmst) <- NULL

  none <- km_tab$Group[km_tab$Events == 0]
  if (length(none))
    w <- c(w, sprintf("no events in %s: hazard ratios against it are 0 or infinite (use the log-rank p-values)",
                      paste(none, collapse = ", ")))
  ph <- tryCatch(survival::cox.zph(cox)$table["GLOBAL", "p"], error = function(e) NA_real_)
  if (length(w)) warning(paste(unique(w), collapse = "; "), call. = FALSE)

  # ---- curves for plotting ----------------------------------------------------------------
  sv <- summary(km, censored = TRUE)
  grp <- sub("^\\.group=", "", as.character(sv$strata))
  curves <- rbind(
    data.frame(Group = lv, time = 0, surv = 1, lower = 1, upper = 1, n.censor = 0),
    data.frame(Group = grp, time = sv$time, surv = sv$surv, lower = sv$lower, upper = sv$upper,
               n.censor = sv$n.censor))
  curves$Group <- factor(curves$Group, levels = lv)
  curves <- curves[order(curves$Group, curves$time), , drop = FALSE]
  rownames(curves) <- NULL

  structure(list(
    km            = km_tab,
    logrank       = logrank,
    hazard_ratios = hr,
    rmst          = rmst,
    model         = data.frame(N = nrow(d), Events = sum(d$.event), Strata = if (is.null(strata)) 1L
                               else nlevels(d$.strata), tau = tau, `PH test p-value` = ph,
                               Warning = paste(unique(w), collapse = "; "), check.names = FALSE),
    curves        = curves,
    data          = d,
    parameters    = list(time = time, event = event, group = group, groups = lv, strata = strata,
                         ref = ref, tau = tau, p_adjust_method = p_adjust_method, sig = sig)
  ), class = "run_survival")
}


#' @export
print.run_survival <- function(x, digits = 3L, ...) {
  pa <- x$parameters
  fmt <- function(d, ratio_ci = FALSE) .fmt_table(d[names(d) != "Interpretation"], digits, ratio_ci)
  cat("=== run_survival: Time-to-Event Analysis ===\n")
  cat(sprintf("  Time / event : %s / %s (%d events in %d units)\n", pa$time, pa$event,
              x$model$Events, x$model$N))
  cat(sprintf("  Groups       : %s = %s (reference %s)\n", pa$group, paste(pa$groups, collapse = ", "), pa$ref))
  if (!is.null(pa$strata)) cat(sprintf("  Stratified by: %s (%d strata)\n", pa$strata, x$model$Strata))
  cat(sprintf("\n-- Kaplan-Meier (median NR = not reached; RMST up to %s) --\n", format(pa$tau)))
  k <- fmt(x$km)
  k$Median <- ifelse(is.na(x$km$Median), "NR", k$Median)
  print(k, row.names = FALSE)
  l <- x$logrank
  cat(sprintf("\n%s: chi-square = %.2f, df = %d, %s\n  * %s\n", l$Test, l[["Chi-square"]], l$df,
              .p_eq(l[["p-value"]]), l$Interpretation))
  cat(sprintf("\n-- Hazard ratios (Cox, Efron ties); log-rank p-values %s-adjusted --\n", pa$p_adjust_method))
  print(fmt(x$hazard_ratios[!names(x$hazard_ratios) %in% c("Group 1", "Group 2")], ratio_ci = TRUE),
        row.names = FALSE)
  cat("\n", paste0("  * ", x$hazard_ratios$Interpretation, "\n"), sep = "")
  if (!is.null(x$rmst)) {
    cat(sprintf("\n-- RMST differences up to %s (no proportional hazards needed); %s-adjusted --\n",
                format(pa$tau), pa$p_adjust_method))
    print(fmt(x$rmst), row.names = FALSE)
  }
  if (!is.null(pa$strata) && all(table(x$data$.strata, x$data$.group) <= 1L))
    cat(sprintf(paste0("\nNote: one unit per %s and group, so each stratified pairwise test is a matched-pairs ",
                       "test whose p-value cannot fall below %s with %d strata (before adjustment).\n"),
                pa$strata, .fmt_pval(2 * stats::pnorm(-sqrt(x$model$Strata))), x$model$Strata))
  ph <- x$model[["PH test p-value"]]
  if (!is.na(ph))
    cat(sprintf("\nProportional hazards (Schoenfeld residuals): global p = %s%s\n", .fmt_pval(ph),
                if (ph < 0.05) " - the assumption is doubtful; compare groups by the RMST differences" else ""))
  if (nzchar(x$model$Warning)) cat("\nWarning:", x$model$Warning, "\n")
  invisible(x)
}
