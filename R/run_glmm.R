#' @title Generalized Linear Mixed Model for Group Comparisons
#'
#' @description
#' Compares groups (treatments, conditions) on a count outcome with a
#' generalized linear mixed model (GLMM; Breslow and Clayton, 1993): binomial
#' (events out of a number of trials, logit link) or Poisson (counts, log
#' link), with random intercepts for blocks such as source colonies, litters,
#' or batches. This is the analysis of a randomized complete block design
#' with a binomial or count response (Bolker et al., 2009). The function
#' tests the overall group effect, compares groups pairwise with adjusted
#' p-values, and reports model-estimated and observed group summaries.
#'
#' Several outcomes can be analysed in one call, for example the numbers of
#' immobilized, trapped, and dead insects out of those released: each is
#' fitted separately with the same model.
#'
#' @param x A data frame or tibble with one row per experimental unit (for
#'   example, one row per arena, pot, or cage).
#' @param y A character vector naming one or more outcome columns of \code{x}:
#'   for \code{family = "binomial"}, the number of events per unit (whole
#'   numbers from 0 to \code{trials}) or a 0/1 outcome; for \code{"poisson"},
#'   non-negative whole numbers. Each is analysed separately.
#' @param group A single column name: the groups compared (fixed effect).
#' @param trials For \code{family = "binomial"}: the number of trials per unit,
#'   either a single number (e.g. \code{20} insects released per arena) or a
#'   column name (e.g. the number alive). Default \code{NULL}, allowed only
#'   for a 0/1 outcome. Must be \code{NULL} for \code{"poisson"}.
#' @param random Optional character vector of column names, each given a
#'   random intercept (e.g. \code{"colony"}). Give nested factors unique labels
#'   across their parent (e.g. \code{"C1-arena1"}).
#' @param covariates Optional character vector of further fixed-effect columns
#'   (numeric or categorical), included additively. A block can be entered
#'   here as a fixed effect instead of in \code{random}.
#' @param family \code{"binomial"} (default) or \code{"poisson"}.
#' @param ref The reference group: the baseline of \code{comparisons =
#'   "reference"} and the first level listed. Defaults to the first factor
#'   level, or the first value alphabetically.
#' @param comparisons Which groups to compare: \code{"all"} (default, every
#'   pair), \code{"reference"} (each group against \code{ref}), or a list of
#'   pairs such as \code{list(c("T1", "Blank"), c("T2", "Blank"))}, each read
#'   as first vs second.
#' @param overdispersion Logical. If \code{TRUE} (default), adds a random
#'   intercept for each unit (an observation-level random effect; Harrison,
#'   2014), which absorbs variation between units beyond the binomial or
#'   Poisson. Ignored for 0/1 outcomes, where it cannot be estimated.
#' @param reduction Optional group name. If given, the \code{descriptives}
#'   table adds the percentage reduction of each group's mean relative to
#'   this group (Abbott, 1925), such as a deterrence or efficacy index against
#'   an untreated control.
#' @param test The test behind \code{Adjusted p-value}, \code{Significance}
#'   and \code{Interpretation}: \code{"lrt"} (default, likelihood ratio) or
#'   \code{"wald"}. Both p-values are always reported.
#' @param p_adjust_method Method passed to \code{\link[stats]{p.adjust}} to
#'   adjust the pairwise p-values within each outcome: \code{"holm"},
#'   \code{"hochberg"}, \code{"hommel"}, \code{"bonferroni"} (default),
#'   \code{"BH"}, \code{"BY"}, \code{"fdr"}, or \code{"none"}.
#' @param sig Significance level used by \code{Interpretation}. Default
#'   \code{0.05}.
#' @param verbose Logical. If \code{TRUE}, reports progress for each outcome.
#'   Default \code{FALSE}.
#'
#' @details
#' \strong{Model.} For unit \eqn{i} in group \eqn{g} and block \eqn{b}, the
#' binomial model is
#' \deqn{\mathrm{logit}(\pi_{i}) = \beta_g + \mathbf{x}_i'\boldsymbol\gamma +
#'   u_b + e_i,}
#' with \eqn{u_b \sim N(0, \sigma^2_b)} for each \code{random} column and
#' \eqn{e_i \sim N(0, \sigma^2_e)} the unit-level effect when
#' \code{overdispersion = TRUE}. The Poisson model uses the log link. Models are
#' fitted by maximum likelihood (Laplace approximation) with
#' \code{\link[lme4]{glmer}} and the bobyqa optimizer.
#'
#' \strong{Why the unit-level effect.} Individuals tested together, such as
#' ants in one arena, influence one another (ants recruit nestmates along
#' trails), so counts vary between units more than the binomial allows. Left
#' unmodelled, this overdispersion makes standard errors too small and
#' p-values too low (Harrison, 2014). With one unit per block and group, the
#' unit-level effect is the block-by-group interaction.
#'
#' \strong{Tests.} The overall group effect is tested by the likelihood ratio
#' (LRT) of the models with and without \code{group}, and by the Wald test.
#' Each pairwise comparison \eqn{a} vs \eqn{b} is tested by the Wald z test of
#' \eqn{\beta_a - \beta_b} and by the LRT against the model in which \eqn{a}
#' and \eqn{b} are merged into one group. The LRT is preferred
#' (\code{test = "lrt"}): Wald tests of GLMM fixed effects are too liberal
#' with few blocks (Bolker et al., 2009), and they break down under complete
#' separation, when a group has no events (or only events) in every unit:
#' its estimate then diverges, and the Wald p-value approaches 1 however
#' large the difference (the Hauck-Donner effect; Hauck and Donner, 1977).
#' The LRT stays valid. With fewer than about five blocks even the LRT can be
#' liberal; a parametric bootstrap is then safer.
#'
#' \strong{Estimates.} \code{estimates} gives each group's model-based
#' probability (or expected count) with a 95% Wald interval, for a typical
#' block and unit (random effects at zero) and with factor covariates
#' averaged over their levels and numeric ones at their mean (Searle et al.,
#' 1980). Odds and rate ratios are conditional on the block and unit, and the
#' model-based probability can differ from the observed mean percentage,
#' which averages over units.
#'
#' \strong{Descriptives.} \code{descriptives} summarizes the observed outcome
#' with the unit as the replicate: the percentage of events per unit
#' (binomial) or the count (Poisson), its mean, SD, standard error and t-based
#' 95% confidence interval on \eqn{n - 1} degrees of freedom, where \eqn{n}
#' is the number of units, not of individuals. With few units this interval
#' can extend below 0% or above 100%; the model-based interval in
#' \code{estimates} cannot. \code{Events} and \code{Trials} are the totals
#' over units.
#'
#' @return A list of class \code{"run_glmm"}:
#' \describe{
#'   \item{\code{tests}}{The overall group test, one row per outcome:
#'     \code{Outcome}, \code{df}, \code{LRT chi-square}, \code{LRT p-value},
#'     \code{Wald chi-square}, \code{Wald p-value}, \code{Significance} and
#'     \code{Interpretation}.}
#'   \item{\code{comparisons}}{One row per outcome and pair: \code{Outcome},
#'     \code{Comparison}, \code{Group 1}, \code{Group 2}, \code{Estimate}
#'     (log odds or log rate ratio), \code{Std. error}, \code{Odds ratio} or
#'     \code{Rate ratio}, \code{95\% CI lower}, \code{95\% CI upper} (of the
#'     ratio, unadjusted), \code{Wald p-value}, \code{LRT p-value},
#'     \code{Adjusted p-value}, \code{Significance} and
#'     \code{Interpretation}.}
#'   \item{\code{estimates}}{Model-based \code{Estimate (\%)} (binomial) or
#'     \code{Estimate} (expected count) per outcome and group, with 95% CI.}
#'   \item{\code{descriptives}}{Observed summaries per outcome and group (see
#'     Details), with \code{Reduction vs <group> (\%)} when \code{reduction}
#'     is given.}
#'   \item{\code{models}}{One row per outcome: \code{Outcome}, \code{Status},
#'     \code{Units}, the random-effect standard deviations (\code{SD (unit)}
#'     for the unit-level effect), \code{Singular} (a variance estimated as
#'     zero) and \code{Warning}.}
#'   \item{\code{data}}{The data analysed, one row per unit, with
#'     \code{.group}.}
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
#'
#' One row per experimental unit (arena, pot, cage). \code{group} has two or
#' more groups. Each \code{random} column (a block, such as a colony) gets a
#' random intercept; label nested blocks uniquely (e.g. "C1-arena1"). A
#' yes/no outcome needs \code{random}, as its unit-level effect cannot be
#' estimated.
#'
#' @references
#' Abbott WS (1925). A method of computing the effectiveness of an
#'   insecticide. \emph{Journal of Economic Entomology}, 18(2), 265-267.
#'   \doi{10.1093/jee/18.2.265a}
#'
#' Bates D, Machler M, Bolker B, Walker S (2015). Fitting linear mixed-effects
#'   models using lme4. \emph{Journal of Statistical Software}, 67(1), 1-48.
#'   \doi{10.18637/jss.v067.i01}
#'
#' Bolker BM, Brooks ME, Clark CJ, Geange SW, Poulsen JR, Stevens MHH,
#'   White JSS (2009). Generalized linear mixed models: a practical guide for
#'   ecology and evolution. \emph{Trends in Ecology & Evolution}, 24(3),
#'   127-135. \doi{10.1016/j.tree.2008.10.008}
#'
#' Breslow NE, Clayton DG (1993). Approximate inference in generalized linear
#'   mixed models. \emph{Journal of the American Statistical Association},
#'   88(421), 9-25. \doi{10.1080/01621459.1993.10594284}
#'
#' Harrison XA (2014). Using observation-level random effects to model
#'   overdispersion in count data in ecology and evolution. \emph{PeerJ}, 2,
#'   e616. \doi{10.7717/peerj.616}
#'
#' Hauck WW, Donner A (1977). Wald's test as applied to hypotheses in logit
#'   analysis. \emph{Journal of the American Statistical Association},
#'   72(360), 851-853. \doi{10.1080/01621459.1977.10479969}
#'
#' Searle SR, Speed FM, Milliken GA (1980). Population marginal means in the
#'   linear model: an alternative to least squares means. \emph{The American
#'   Statistician}, 34(4), 216-221. \doi{10.1080/00031305.1980.10483031}
#'
#' @seealso \code{\link{plot_glmm}}, \code{\link{run_gee}} for repeated
#'   observations of the same units, \code{\link{run_survival}},
#'   \code{\link{run_logreg}}, \code{\link{run_mixedmodel}}
#'
#' @examplesIf requireNamespace("lme4", quietly = TRUE)
#' set.seed(1)
#' arenas <- expand.grid(condition = c("Untreated", "Blank", "Product", "Positive"),
#'                       colony = paste0("C", 1:5), stringsAsFactors = FALSE)
#' shift <- c(Untreated = 0, Blank = -0.2, Product = -1.2, Positive = -2.5)
#' p <- plogis(-0.5 + shift[arenas$condition] +
#'             rnorm(5, 0, 0.3)[as.integer(factor(arenas$colony))] + rnorm(20, 0, 0.3))
#' arenas$inside   <- rbinom(20, 20, p)
#' arenas$immobile <- rbinom(20, 20, ifelse(arenas$condition == "Positive", 0.3, 0.03))
#'
#' res <- run_glmm(arenas, y = "inside", group = "condition", trials = 20,
#'                 random = "colony", ref = "Blank", reduction = "Untreated")
#' res
#' res$descriptives
#'
#' run_glmm(arenas, y = c("inside", "immobile"), group = "condition", trials = 20,
#'          random = "colony", comparisons = list(c("Product", "Blank"),
#'                                                c("Product", "Untreated")))
#' @author John Lennon L. Calorio
#'
#' @export
run_glmm <- function(x, y, group, trials = NULL, random = NULL, covariates = NULL,
                     family = c("binomial", "poisson"), ref = NULL, comparisons = "all",
                     overdispersion = TRUE, reduction = NULL, test = c("lrt", "wald"),
                     p_adjust_method = "bonferroni", sig = 0.05, verbose = FALSE) {

  if (!requireNamespace("lme4", quietly = TRUE))
    stop("Package 'lme4' is required. Install it with install.packages('lme4').", call. = FALSE)

  # ---- input validation ------------------------------------------------------
  if (!is.data.frame(x)) stop("'x' must be a data frame or tibble.", call. = FALSE)
  x <- as.data.frame(x)
  family <- match.arg(family)
  test   <- match.arg(test)
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)
  if (!is.numeric(sig) || length(sig) != 1L || is.na(sig) || sig <= 0 || sig >= 1)
    stop("'sig' must be a single number between 0 and 1.", call. = FALSE)
  for (a in c("overdispersion", "verbose"))
    if (!isTRUE(get(a)) && !isFALSE(get(a))) stop(sprintf("'%s' must be TRUE or FALSE.", a), call. = FALSE)
  if (!is.character(y) || !length(y) || anyNA(y))
    stop("'y' must be a character vector of outcome column names.", call. = FALSE)
  if (!is.character(group) || length(group) != 1L)
    stop("'group' must be a single column name.", call. = FALSE)
  for (a in c("random", "covariates"))
    if (!is.null(get(a)) && (!is.character(get(a)) || anyNA(get(a))))
      stop(sprintf("'%s' must be a character vector of column names.", a), call. = FALSE)
  trials_col <- is.character(trials)
  if (family == "poisson" && !is.null(trials))
    stop("'trials' is only used with family = \"binomial\".", call. = FALSE)
  if (!is.null(trials) && !(trials_col && length(trials) == 1L) &&
      !(is.numeric(trials) && length(trials) == 1L && !is.na(trials) && trials > 0))
    stop("'trials' must be a single positive number or a single column name.", call. = FALSE)
  cols <- c(y, group, random, covariates, if (trials_col) trials)
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop("Column(s) not found in 'x': ", paste(miss, collapse = ", "), ".", call. = FALSE)
  if (anyDuplicated(cols))
    stop("'y', 'group', 'random', 'covariates' and 'trials' must name different columns.", call. = FALSE)
  if (!is.null(trials) && (trials_col && !is.numeric(x[[trials]])))
    stop("The 'trials' column must be numeric.", call. = FALSE)
  is_num <- vapply(x[y], is.numeric, logical(1))
  if (!all(is_num)) stop("Outcome(s) must be numeric: ", paste(y[!is_num], collapse = ", "), ".", call. = FALSE)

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

  # ---- model data: safe internal names ----------------------------------------
  md <- data.frame(.group = factor(as.character(g), levels = lv))
  cv <- sprintf(".cov%d", seq_along(covariates))   # character(0) when NULL, unlike paste0()
  rv <- sprintf(".re%d", seq_along(random))
  for (k in seq_along(covariates)) {
    v <- x[[covariates[k]]]
    md[[cv[k]]] <- if (is.numeric(v)) v else factor(v)
  }
  for (k in seq_along(random)) md[[rv[k]]] <- factor(x[[random[k]]])
  n_all <- if (is.null(trials)) rep(1, nrow(x)) else if (trials_col) x[[trials]] else rep(trials, nrow(x))
  rhs <- stats::as.formula(paste("~", paste(c(".group", cv), collapse = " + ")))

  # ---- fit each outcome ----------------------------------------------------------
  fit_one <- function(yname) {
    yv <- x[[yname]]
    ok <- stats::complete.cases(yv, n_all, md)
    d  <- md[ok, , drop = FALSE]
    d$.y <- yv[ok]
    d$.n <- n_all[ok]
    if (any(d$.y < 0 | d$.y != round(d$.y)))
      stop("the outcome must hold non-negative whole numbers.", call. = FALSE)
    if (family == "binomial") {
      if (is.null(trials) && any(d$.y > 1))
        stop("give 'trials' (the number of trials per unit) for an outcome that is not 0/1.", call. = FALSE)
      if (any(d$.y > d$.n)) stop("some events exceed 'trials'.", call. = FALSE)
    }
    if (length(unique(d$.group)) < length(lv))
      stop("some groups have no complete rows: ",
           paste(setdiff(lv, unique(as.character(d$.group))), collapse = ", "), ".", call. = FALSE)
    d <- droplevels(d)
    d$.unit <- factor(seq_len(nrow(d)))
    olre <- overdispersion && !(family == "binomial" && all(d$.n == 1))
    re <- c(rv, if (olre) ".unit")
    if (!length(re))
      stop("nothing is random: give 'random' or set overdispersion = TRUE. For a model without ",
           "random effects, use run_logreg().", call. = FALSE)
    lhs <- if (family == "binomial") "cbind(.y, .n - .y)" else ".y"
    fml <- function(fixed) stats::as.formula(paste(lhs, "~", paste(c(fixed, sprintf("(1 | %s)", re)),
                                                                   collapse = " + ")))
    fam <- if (family == "binomial") stats::binomial() else stats::poisson()
    fit_on <- function(fixed, dd) suppressMessages(lme4::glmer(
      fml(fixed), data = dd, family = fam, control = lme4::glmerControl(optimizer = "bobyqa")))
    fixed <- c(".group", cv)
    fit <- fit_on(fixed, d)
    ll  <- as.numeric(stats::logLik(fit))
    b   <- lme4::fixef(fit)
    V   <- as.matrix(stats::vcov(fit))
    z   <- stats::qnorm(0.975)

    # overall group test
    gi <- grep("^\\.group", names(b))
    fit0 <- fit_on(if (length(cv)) cv else "1", d)
    lrt  <- max(0, 2 * (ll - as.numeric(stats::logLik(fit0))))
    wald <- drop(b[gi] %*% solve(V[gi, gi], b[gi]))
    tests <- data.frame(Outcome = yname, df = length(gi),
                        `LRT chi-square` = lrt, `LRT p-value` = stats::pchisq(lrt, length(gi), lower.tail = FALSE),
                        `Wald chi-square` = wald, `Wald p-value` = stats::pchisq(wald, length(gi), lower.tail = FALSE),
                        check.names = FALSE)

    # group estimates and pairwise comparisons
    L   <- .design_rows(rhs, d, data.frame(.group = factor(lv, levels = lv)))
    eta <- drop(L %*% b)
    se  <- sqrt(rowSums((L %*% V) * L))
    inv <- if (family == "binomial") function(e) 100 * stats::plogis(e) else exp
    est <- data.frame(Outcome = yname, Group = lv, Estimate = inv(eta),
                      `95% CI lower` = inv(eta - z * se), `95% CI upper` = inv(eta + z * se),
                      check.names = FALSE)
    if (family == "binomial") names(est)[3L] <- "Estimate (%)"
    cmp <- do.call(rbind, lapply(pairs, function(pr) {
      l  <- L[match(pr[1L], lv), ] - L[match(pr[2L], lv), ]
      e  <- sum(l * b)
      s  <- sqrt(drop(l %*% V %*% l))
      d2 <- d
      d2$.group <- factor(ifelse(d$.group == pr[2L], pr[1L], as.character(d$.group)),
                          levels = setdiff(lv, pr[2L]))
      lr <- max(0, 2 * (ll - as.numeric(stats::logLik(fit_on(fixed, d2)))))
      data.frame(Outcome = yname, Comparison = paste(pr[1L], "vs", pr[2L]), `Group 1` = pr[1L],
                 `Group 2` = pr[2L], Estimate = e, `Std. error` = s, Ratio = exp(e),
                 `95% CI lower` = exp(e - z * s), `95% CI upper` = exp(e + z * s),
                 `Wald p-value` = 2 * stats::pnorm(-abs(e / s)),
                 `LRT p-value` = stats::pchisq(lr, 1, lower.tail = FALSE), check.names = FALSE)
    }))
    names(cmp)[names(cmp) == "Ratio"] <- if (family == "binomial") "Odds ratio" else "Rate ratio"

    # observed summaries, the unit as replicate
    v <- if (family == "binomial") 100 * d$.y / d$.n else d$.y
    desc <- .unit_summary(v, data.frame(Group = d$.group), reduction, pct = family == "binomial")
    if (family == "binomial") {
      desc <- cbind(desc[1:2], Events = as.vector(rowsum(d$.y, d$.group)),
                    Trials = as.vector(rowsum(d$.n, d$.group)), desc[-(1:2)])
    }
    desc <- cbind(Outcome = yname, desc)

    # separation: a group with no events (or only events) in every unit
    tot  <- tapply(d$.y, d$.group, sum)
    full <- if (family == "binomial") tapply(d$.y == d$.n, d$.group, all) else FALSE
    sep  <- lv[tot == 0 | full]
    vc <- as.data.frame(lme4::VarCorr(fit))
    sds <- stats::setNames(as.list(vc$sdcor), paste0("SD (", c(random, if (olre) "unit")[match(vc$grp, re)], ")"))
    list(tests = tests, comparisons = cmp, estimates = est, descriptives = desc, units = nrow(d),
         sds = sds, singular = lme4::isSingular(fit),
         note = if (length(sep)) sprintf("no %s in every unit of %s: %s not finite; use the LRT",
                                         if (all(tot[sep] == 0)) "events" else "non-events",
                                         paste(sep, collapse = ", "),
                                         if (family == "binomial") "odds ratios" else "rate ratios"))
  }

  res <- warns <- vector("list", length(y))
  for (i in seq_along(y)) {
    if (verbose) message(sprintf("run_glmm: fitting %s (%d/%d)", y[i], i, length(y)))
    w <- character(0)
    res[[i]] <- withCallingHandlers(
      tryCatch(fit_one(y[i]), error = function(e) e),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      })
    warns[[i]] <- unique(c(w, if (!inherits(res[[i]], "error")) res[[i]]$note))
  }
  ok <- !vapply(res, inherits, logical(1), what = "error")
  if (!any(ok)) stop(conditionMessage(res[[1L]]), call. = FALSE)

  models <- data.frame(
    Outcome = y,
    Status  = ifelse(ok, "success", paste("failed:", vapply(res, function(r)
      if (inherits(r, "error")) conditionMessage(r) else "", character(1)))),
    Units   = vapply(res, function(r) if (inherits(r, "error")) NA_real_ else r$units, numeric(1)),
    check.names = FALSE
  )
  sd_names <- unique(unlist(lapply(res[ok], function(r) names(r$sds))))
  for (s in sd_names)
    models[[s]] <- vapply(res, function(r) if (inherits(r, "error") || is.null(r$sds[[s]])) NA_real_
                          else r$sds[[s]], numeric(1))
  models$Singular <- vapply(res, function(r) !inherits(r, "error") && isTRUE(r$singular), logical(1))
  models$Warning  <- vapply(warns, paste, character(1), collapse = "; ")
  if (any(nzchar(models$Warning)))
    warning(sprintf("%d of %d outcome(s) gave warnings, e.g. %s: %s. See $models$Warning.",
                    sum(nzchar(models$Warning)), length(y), models$Outcome[nzchar(models$Warning)][1L],
                    models$Warning[nzchar(models$Warning)][1L]), call. = FALSE)
  if (any(!ok))
    warning(sprintf("%d of %d outcome(s) could not be fitted; see $models$Status.", sum(!ok), length(y)),
            call. = FALSE)

  # ---- combine, adjust, interpret ------------------------------------------------
  stack <- function(part) {
    d <- do.call(rbind, lapply(res[ok], `[[`, part))
    rownames(d) <- NULL
    d
  }
  tests <- stack("tests")
  pcol  <- if (test == "lrt") "LRT p-value" else "Wald p-value"
  tests$Significance   <- .sig_stars(tests[[pcol]])
  tests$Interpretation <- ifelse(tests[[pcol]] < sig,
                                 sprintf("%s differs significantly among %s groups", tests$Outcome, group),
                                 sprintf("No significant difference in %s among %s groups", tests$Outcome, group))
  cmp <- stack("comparisons")
  cmp[["Adjusted p-value"]] <- stats::ave(cmp[[pcol]], cmp$Outcome,
                                          FUN = function(p) stats::p.adjust(p, method = p_adjust_method))
  cmp$Significance   <- .sig_stars(cmp[["Adjusted p-value"]])
  cmp$Interpretation <- .pair_interpret(cmp[["Group 1"]], cmp[["Group 2"]], cmp$Estimate,
                                        cmp[["Adjusted p-value"]], sig, family, cmp$Outcome)

  d_out <- x[c(group, random, covariates, y, if (trials_col) trials)]
  d_out$.group <- md$.group
  structure(list(
    tests        = tests,
    comparisons  = cmp,
    estimates    = stack("estimates"),
    descriptives = stack("descriptives"),
    models       = models,
    data         = d_out,
    parameters   = list(y = y, group = group, groups = lv, ref = ref, trials = trials,
                        random = random, covariates = covariates, family = family,
                        overdispersion = overdispersion, reduction = reduction, test = test,
                        p_adjust_method = p_adjust_method, sig = sig)
  ), class = "run_glmm")
}


#' @export
print.run_glmm <- function(x, digits = 3L, ...) {
  pa <- x$parameters
  m  <- x$models
  ok <- m$Status == "success"
  fmt <- function(d, drop = character(0), ratio_ci = FALSE)
    .fmt_table(d[setdiff(names(d), c("Interpretation", drop))], digits, ratio_ci)
  cat("=== run_glmm: Generalized Linear Mixed Model ===\n")
  cat(sprintf("  Outcome(s)   : %s (%s)\n", paste(pa$y, collapse = ", "),
              if (pa$family == "binomial") "binomial, logit link" else "Poisson, log link"))
  cat(sprintf("  Groups       : %s = %s (reference %s)\n", pa$group, paste(pa$groups, collapse = ", "), pa$ref))
  cat(sprintf("  Random       : %s\n", paste(c(if (length(pa$random)) sprintf("(1 | %s)", pa$random),
                                               if (pa$overdispersion) "(1 | unit) for overdispersion"),
                                             collapse = " + ")))
  cat(sprintf("  Significance : %s tests; pairwise p-values %s-adjusted within each outcome\n",
              if (pa$test == "lrt") "likelihood-ratio" else "Wald", pa$p_adjust_method))
  for (o in m$Outcome[ok]) {
    cat(sprintf("\n-- %s --\n", o))
    t <- x$tests[x$tests$Outcome == o, ]
    cat(sprintf("Overall %s effect (df = %d): %s, %s\n  * %s\n", pa$group, t$df,
                .p_eq(t[["LRT p-value"]], "LRT p"), .p_eq(t[["Wald p-value"]], "Wald p"), t$Interpretation))
    cat("\nObserved (unit = replicate):\n")
    print(fmt(x$descriptives[x$descriptives$Outcome == o, ], "Outcome"), row.names = FALSE)
    cat("\nPairwise comparisons:\n")
    c1 <- x$comparisons[x$comparisons$Outcome == o, ]
    print(fmt(c1, c("Outcome", "Group 1", "Group 2", "Estimate", "Std. error"), ratio_ci = TRUE),
          row.names = FALSE)
    hit <- c1[c1[["Adjusted p-value"]] < pa$sig, , drop = FALSE]
    if (nrow(hit)) cat("\n", paste0("  * ", hit$Interpretation, "\n"), sep = "")
    else cat("\n  * No pairwise difference is significant after adjustment.\n")
  }
  w <- nzchar(m$Warning)
  if (any(w)) cat("\nWarnings:", paste0("\n  ", m$Outcome[w], ": ", m$Warning[w]), "\n")
  if (any(!ok)) cat(sprintf("\n%d outcome(s) could not be fitted: %s\n", sum(!ok),
                            paste(m$Outcome[!ok], collapse = ", ")))
  invisible(x)
}
