#' @title Actor-Partner Interdependence Model for Dyadic Data (GEE)
#'
#' @description
#' Fits the actor-partner interdependence model (APIM; Kenny, Kashy and Cook,
#' 2006) with generalized estimating equations (GEE; Liang and Zeger, 1986),
#' following Loeys and Molenberghs (2013) and Loeys et al. (2014). Each
#' person's outcome is modelled from their own predictor score (the actor
#' effect) and their partner's score (the partner effect). The outcome can be
#' binary (logistic regression), a count (Poisson or negative binomial
#' regression) or continuous. The dependence between the two members of a
#' dyad is handled by an unstructured working correlation and robust
#' (sandwich) standard errors, and every effect is tested with both the robust
#' Wald test and the generalized score test.
#'
#' Several outcomes can be analysed in one call, such as the metabolites of a
#' metabolomics data set or the taxa of a gut microbiome (metagenomics) data
#' set. Supply the features as \code{x} and the sample information as
#' \code{metadata}: the APIM is fitted to each feature, and the p-values are
#' adjusted across features.
#'
#' @param x A data frame, tibble, or matrix with one row per person. Without
#'   \code{metadata}, it holds all the variables. With \code{metadata}, it
#'   holds only the outcome features (one column per feature, such as
#'   metabolite abundances or taxon counts). A
#'   \code{dimsprepr::run_DIpreprocess()} result is also accepted: its
#'   preprocessed data are the features and its QC samples are dropped. Its
#'   metadata keeps only standard columns, so supply \code{metadata} (one row
#'   per original sample, QC included) holding the dyad, role, and predictor
#'   columns.
#' @param metadata Optional data frame or tibble with one row per person, in
#'   the same order as \code{x}, holding the \code{indep}, \code{dyad},
#'   \code{role}, and \code{offset} columns. Supply it when \code{x} holds only
#'   features. Default: \code{NULL}.
#' @param y A character vector of outcome columns in \code{x}; each is
#'   analysed separately. Required without \code{metadata}; with
#'   \code{metadata}, defaults to every column of \code{x}. For
#'   \code{family = "binomial"} each outcome must have exactly two values
#'   (0/1, logical, character, or factor); for \code{"poisson"} and
#'   \code{"negbin"}, non-negative whole numbers; for \code{"gaussian"}, any
#'   numeric values.
#' @param indep A character vector naming numeric predictor columns (in
#'   \code{metadata} when supplied). Each predictor gets an actor and a partner
#'   effect; the partner's score is taken from the other member of the dyad,
#'   which gives the pairwise data structure of Kenny et al. (2006). Code a
#'   categorical predictor as a 0/1 indicator. A dyad-level variable (the same
#'   value for both members) cannot be used, because its actor and partner
#'   scores are identical.
#' @param dyad A single string naming the column that identifies the dyad (in
#'   \code{metadata} when supplied). Each dyad may have at most two rows.
#' @param role Optional single string naming the distinguishing variable, such
#'   as gender, patient versus caregiver, or mother versus child. It must have
#'   exactly two values, and the two members of a dyad must differ on it. The
#'   roles are ordered by factor level, or alphabetically for other types. When
#'   supplied, the two-intercept model gives separate intercepts, actor
#'   effects, and partner effects for each role, and the interaction model
#'   tests whether they differ between roles. When \code{NULL} (default), dyads
#'   are treated as indistinguishable, with one intercept and one actor and one
#'   partner effect per predictor.
#' @param family The outcome distribution: \code{"binomial"} (logistic
#'   regression, default), \code{"poisson"} (Poisson regression, log link),
#'   \code{"negbin"} (negative binomial regression, log link), or
#'   \code{"gaussian"} (linear regression).
#' @param ref For \code{family = "binomial"}, the outcome value treated as the
#'   reference (non-event); the probability of the other value is modelled.
#'   Defaults to the first value: 0, \code{FALSE}, or the first factor level
#'   (alphabetical for character columns). The same coding applies to every
#'   outcome. Ignored for other families.
#' @param offset Optional single string naming a numeric column added to the
#'   linear predictor with its coefficient fixed at 1. For sequencing counts
#'   (metagenomics or 16S data) with \code{family = "poisson"} or
#'   \code{"negbin"}, use the log library size (total reads per sample), so
#'   that the effects describe relative abundance rather than sequencing depth.
#'   Default: \code{NULL} (no offset).
#' @param center Logical. If \code{TRUE} (default), each predictor is centred
#'   at its grand mean, the mean over all individuals ignoring role (Kenny et
#'   al., 2006, p. 94). The intercepts then describe a person, and partner,
#'   with average scores.
#' @param test The test behind \code{Significance}, \code{Interpretation}, and
#'   the adjusted p-values: \code{"auto"} (default) uses the generalized score
#'   test when there are fewer than 50 dyads and the robust Wald test otherwise
#'   (Loeys and Molenberghs, 2013); \code{"score"} or \code{"wald"} uses that
#'   test for every outcome. Both p-values are always reported.
#' @param p_adjust_method A character string giving the method passed to
#'   \code{\link[stats]{p.adjust}} to adjust p-values across outcomes,
#'   separately for each effect (for example, the partner effect on mothers).
#'   One of \code{"holm"}, \code{"hochberg"}, \code{"hommel"},
#'   \code{"bonferroni"}, \code{"BH"}, \code{"BY"}, \code{"fdr"}, or
#'   \code{"none"}. Used only when more than one outcome is analysed. Default:
#'   \code{"BH"}.
#' @param sig The significance level used by the \code{Interpretation} column.
#'   Default: \code{0.05}.
#' @param verbose Logical. If \code{TRUE}, reports progress for each outcome.
#'   Default: \code{FALSE}.
#'
#' @details
#' \strong{Data.} Supply one row per person. Rows with a missing outcome are
#' dropped for that outcome. A person whose partner has a missing outcome
#' still contributes, and their dyad then has a single row. A person whose
#' partner has no predictor score is dropped, because the partner effect needs
#' that score. GEE assumes that missing outcomes are missing completely at
#' random, or that missingness depends only on the predictors (Loeys and
#' Molenberghs, 2013).
#'
#' \strong{Several outcomes.} Each outcome (feature) is fitted separately with
#' the same predictors, and an outcome that cannot be fitted is reported in
#' \code{models} instead of stopping the analysis. P-values are adjusted
#' across outcomes within each effect, using the test chosen by \code{test}.
#' For sequencing counts, either model the raw counts with
#' \code{family = "negbin"} and the log library size as \code{offset}, or
#' model transformed abundances (for example centred log-ratios) with
#' \code{family = "gaussian"}. For presence or absence, use
#' \code{family = "binomial"}.
#'
#' \strong{Models.} For indistinguishable dyads the model is
#' \deqn{g(\mu) = \beta_0 + a X_A + p X_P,}
#' where \eqn{X_A} is the person's own score, \eqn{X_P} the partner's score,
#' and \eqn{g} the logit, log, or identity link. For distinguishable dyads
#' with roles 1 and 2 and role indicators \eqn{R_1, R_2}, the two-intercept
#' model (Kenny et al., 2006, Ch. 7) is
#' \deqn{g(\mu) = \beta_{01} R_1 + \beta_{02} R_2 + a_1 R_1 X_A + a_2 R_2 X_A
#'   + p_1 R_1 X_P + p_2 R_2 X_P.}
#' The partner effect in the row for role 1 is the effect of the role-2
#' partner's score on the role-1 person's outcome. The interaction model fits
#' the same means with an intercept, role effect-coded as +1 (first role) and
#' -1 (second role), actor and partner main effects (the averages over the two
#' roles), and their interactions with role (half the difference between the
#' roles). A significant \code{"Role x Actor"} term means the actor effects
#' differ between the roles. The \code{distinguishability} table tests all
#' role terms jointly, a GEE analogue of the omnibus test of
#' distinguishability (Kenny et al., 2006, p. 129). A non-significant result
#' suggests the dyads can be analysed as indistinguishable. This test covers
#' the means only: for the gaussian and negative binomial families it does not
#' compare variances.
#'
#' \strong{Estimation.} For pairs the unstructured working correlation has a
#' single parameter, the residual intraclass correlation (ICC). It is the
#' moment estimate from the Pearson residuals of complete dyads,
#' \eqn{\sum 2 e_1 e_2 / \sum (e_1^2 + e_2^2)}, which always lies in
#' \eqn{[-1, 1]} and may be negative. Liang and Zeger (1986), SAS, and SPSS
#' subtract the number of parameters in this estimate, so their ICC, and
#' therefore their estimates, can differ in the third decimal; the estimates
#' have the same large-sample distribution under either choice (Liang and
#' Zeger, 1986). The ICC is a nuisance parameter and has no standard error.
#' For \code{family = "negbin"}, the dispersion \eqn{\theta} (variance
#' \eqn{\mu + \mu^2/\theta}) is estimated by maximum likelihood with
#' \code{\link[MASS]{glm.nb}} under independence and then held fixed, as in
#' SPSS. Standard errors are always robust; model-based (naive) standard
#' errors are not used (Loeys et al., 2014).
#'
#' \strong{Tests.} The robust Wald test divides an estimate by its robust
#' standard error. The generalized score test (Rotnitzky and Jewell, 1990;
#' Boos, 1992) refits the model without the term and evaluates the full
#' model's estimating equations there, as SAS PROC GENMOD (TYPE3) and SPSS
#' GENLIN do for GEE; unlike the Wald test, it does not depend on how the
#' model is parameterized. It is not computed for the intercepts (\code{NA}),
#' whose tests are rarely of interest and which cannot be dropped from a
#' model with an offset. With fewer than 50 dyads the Wald test can be too
#' liberal, so \code{test = "auto"} then uses the score test (Loeys and
#' Molenberghs, 2013). Confidence intervals are 95% Wald intervals with robust
#' standard errors. \code{Significance} uses the adjusted p-value when there
#' are several outcomes, and otherwise the p-value of the chosen test:
#' \code{***} \eqn{p < .001}, \code{**} \eqn{p < .01}, \code{*}
#' \eqn{p < .05}. \code{Interpretation} states the direction of each effect
#' that is significant at \code{sig}, using the same p-value.
#'
#' \strong{Counts.} Dichotomizing a count or continuous outcome to use
#' \code{family = "binomial"} discards information (MacCallum et al., 2002).
#' Use \code{\link{plot_apim}(type = "counts")} to choose between
#' \code{"poisson"} and \code{"negbin"}. If even the negative binomial model
#' underpredicts the zeros, the counts may be zero-inflated (Atkins and
#' Gallop, 2007; Loeys et al., 2012), which this function does not model.
#'
#' @return A list of class \code{"run_apim"}:
#' \describe{
#'   \item{\code{effects}}{A data frame with the intercepts and the actor and
#'     partner effects, one block per outcome. For distinguishable dyads it
#'     comes from the two-intercept model. Columns: \code{Outcome},
#'     \code{Effect}, \code{Predictor}, \code{Role} (distinguishable dyads only;
#'     the person whose outcome is modelled), \code{Estimate} (log odds, log
#'     rate, or raw scale), \code{Std. error} (robust), \code{Odds ratio} or
#'     \code{Rate ratio} (\code{exp(Estimate)}; not for the gaussian family),
#'     \code{95\% CI lower} and \code{95\% CI upper} (on the ratio scale when
#'     there is one), \code{Wald p-value}, \code{Score p-value},
#'     \code{Adjusted p-value} (several outcomes only), \code{Significance},
#'     and \code{Interpretation}.}
#'   \item{\code{interaction}}{The same columns for the interaction model
#'     (distinguishable dyads only, otherwise \code{NULL}).}
#'   \item{\code{distinguishability}}{One row per outcome testing all role
#'     terms jointly: \code{Outcome}, \code{df}, \code{Wald chi-square},
#'     \code{Wald p-value}, \code{Score chi-square}, \code{Score p-value},
#'     \code{Adjusted p-value} (several outcomes only), and
#'     \code{Interpretation} (distinguishable dyads only, otherwise
#'     \code{NULL}).}
#'   \item{\code{models}}{One row per outcome: \code{Outcome}, \code{Status}
#'     (\code{"success"} or the reason it failed), \code{Dyads},
#'     \code{Individuals}, \code{ICC}, \code{Test} (the test used),
#'     \code{Theta} (negative binomial only), \code{Event} (binomial only; the
#'     modelled value), and \code{Warning}.}
#'   \item{\code{data}}{The pairwise data analysed: the dyad, role, and offset
#'     columns, the outcomes, and \code{<predictor>_A} (own score) and
#'     \code{<predictor>_P} (partner's score), centred when
#'     \code{center = TRUE}.}
#'   \item{\code{fits}}{For each fitted outcome, the coefficients and robust
#'     covariance matrix of the main model, used by \code{\link{plot_apim}}.}
#'   \item{\code{parameters}}{The inputs and the derived settings.}
#' }
#'
#' @note
#' The data each design and outcome needs. Data are in individual format, one
#' row per person; the partner's scores are taken from the other row of the
#' dyad.
#'
#' | **Design** | **Arguments** | **Data needed** |
#' |---|---|---|
#' | Indistinguishable dyads | `dyad` | At most 2 rows per dyad |
#' | Distinguishable dyads | `dyad`, `role` | `role` has 2 values that differ within each dyad |
#' | Several outcomes | `metadata` | Features in `x`; `indep`, `dyad`, `role` in `metadata` |
#'
#' | **Outcome** | **`family`** | **`y`** |
#' |---|---|---|
#' | Binary | `"binomial"` | Exactly 2 values; `ref` is the non-event |
#' | Count | `"poisson"`, `"negbin"` | Non-negative whole numbers |
#' | Continuous | `"gaussian"` | Numbers |
#'
#' \code{indep} columns are numeric scores of each person (code a category as
#' 0/1); a score both members share (a dyad-level variable) cannot be used.
#'
#' @references
#' Atkins DC, Gallop RJ (2007). Rethinking how family researchers model
#'   infrequent outcomes: a tutorial on count regression and zero-inflated
#'   models. \emph{Journal of Family Psychology}, 21(4), 726-735.
#'   \doi{10.1037/0893-3200.21.4.726}
#'
#' Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
#'   practical and powerful approach to multiple testing. \emph{Journal of the
#'   Royal Statistical Society: Series B}, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}
#'
#' Boos DD (1992). On generalized score tests. \emph{The American
#'   Statistician}, 46(4), 327-333. \doi{10.1080/00031305.1992.10475921}
#'
#' Kenny DA, Kashy DA, Cook WL (2006). \emph{Dyadic Data Analysis}. Guilford
#'   Press.
#'
#' Liang KY, Zeger SL (1986). Longitudinal data analysis using generalized
#'   linear models. \emph{Biometrika}, 73(1), 13-22.
#'   \doi{10.1093/biomet/73.1.13}
#'
#' Loeys T, Cook W, De Smet O, Wietzker A, Buysse A (2014). The
#'   actor-partner interdependence model for categorical dyadic data: a
#'   user-friendly guide to GEE. \emph{Personal Relationships}, 21(2),
#'   225-241. \doi{10.1111/pere.12028}
#'
#' Loeys T, Moerkerke B, De Smet O, Buysse A (2012). The analysis of
#'   zero-inflated count data: beyond zero-inflated Poisson regression.
#'   \emph{British Journal of Mathematical and Statistical Psychology}, 65(1),
#'   163-180. \doi{10.1111/j.2044-8317.2011.02031.x}
#'
#' Loeys T, Molenberghs G (2013). Modeling actor and partner effects in
#'   dyadic data when outcomes are categorical. \emph{Psychological Methods},
#'   18(2), 220-236. \doi{10.1037/a0030640}
#'
#' MacCallum RC, Zhang S, Preacher KJ, Rucker DD (2002). On the practice of
#'   dichotomization of quantitative variables. \emph{Psychological Methods},
#'   7(1), 19-40. \doi{10.1037/1082-989X.7.1.19}
#'
#' Nelder JA, Wedderburn RWM (1972). Generalized linear models.
#'   \emph{Journal of the Royal Statistical Society: Series A}, 135(3),
#'   370-384. \doi{10.2307/2344614}
#'
#' Rotnitzky A, Jewell NP (1990). Hypothesis testing of regression parameters
#'   in semiparametric generalized linear models for cluster correlated data.
#'   \emph{Biometrika}, 77(3), 485-497. \doi{10.1093/biomet/77.3.485}
#'
#' Venables WN, Ripley BD (2002). \emph{Modern Applied Statistics with S},
#'   4th ed. Springer. \doi{10.1007/978-0-387-21706-2}
#'
#' @seealso \code{\link{plot_apim}}, \code{\link[stats]{p.adjust}},
#'   \code{\link{run_logreg}}, \code{\link{run_mixedmodel}}
#'
#' @examples
#' set.seed(1)
#' n <- 40
#' couples <- data.frame(
#'   couple       = rep(seq_len(n), each = 2),
#'   gender       = rep(c("Woman", "Man"), n),
#'   satisfaction = round(rnorm(2 * n, 5, 1.5), 1)
#' )
#' partner <- ave(couples$satisfaction, couples$couple, FUN = rev)
#' couples$pursuit  <- rbinom(2 * n, 1, plogis(-0.5 + 0.4 * (couples$satisfaction - 5) -
#'                                               0.3 * (partner - 5)))
#' couples$pursuits <- rnbinom(2 * n, size = 1.2, mu = exp(0.3 + 0.2 * (partner - 5)))
#'
#' fit <- run_apim(couples, y = "pursuit", indep = "satisfaction",
#'                 dyad = "couple", role = "gender")
#' fit
#' fit$effects[, c("Effect", "Role", "Odds ratio", "Score p-value", "Interpretation")]
#'
#' run_apim(couples, y = "pursuits", indep = "satisfaction",
#'          dyad = "couple", family = "negbin")
#'
#' set.seed(2)
#' n <- 30
#' meta <- data.frame(
#'   pair   = rep(seq_len(n), each = 2),
#'   role   = rep(c("Patient", "Caregiver"), n),
#'   stress = round(rnorm(2 * n, 20, 5))
#' )
#' partner_stress <- ave(meta$stress, meta$pair, FUN = rev)
#' metab <- data.frame(
#'   Cortisol   = 2 + 0.04 * meta$stress + 0.02 * partner_stress + rnorm(2 * n, 0, 0.3),
#'   Kynurenine = 1 + 0.03 * partner_stress + rnorm(2 * n, 0, 0.3),
#'   Lactate    = 3 + rnorm(2 * n, 0, 0.3)
#' )
#' res <- run_apim(metab, metadata = meta, indep = "stress", dyad = "pair",
#'                 role = "role", family = "gaussian", p_adjust_method = "BH")
#' res
#' res$models
#'
#' set.seed(2)
#' n <- 40
#' families <- data.frame(
#'   household = rep(seq_len(n), each = 2),
#'   member    = rep(c("Child", "Mother"), n),
#'   dengue    = rep(c(1, 0), n),
#'   fiber     = round(rnorm(2 * n, 15, 4), 1),
#'   reads     = round(runif(2 * n, 2e4, 6e4))
#' )
#' families$log_reads <- log(families$reads)
#' partner_fiber <- ave(families$fiber, families$household, FUN = rev)
#' abundance <- function(own, other) {
#'   families$reads * exp(-6 + own * (families$fiber - 15) + other * (partner_fiber - 15))
#' }
#' taxa <- data.frame(
#'   Bifidobacterium = rnbinom(2 * n, size = 2, mu = abundance(0.10, 0.06)),
#'   Bacteroides     = rnbinom(2 * n, size = 2, mu = abundance(0, 0)),
#'   Prevotella      = rnbinom(2 * n, size = 2, mu = abundance(0.08, 0))
#' )
#' gut <- run_apim(taxa, metadata = families, indep = "fiber", dyad = "household",
#'                 role = "member", family = "negbin", offset = "log_reads")
#' gut
#' gut$effects[gut$effects$Effect == "Partner",
#'             c("Outcome", "Role", "Rate ratio", "Adjusted p-value", "Interpretation")]
#' @author John Lennon L. Calorio
#'
#' @export
run_apim <- function(x, metadata = NULL, y = NULL, indep, dyad, role = NULL,
                     family = c("binomial", "poisson", "negbin", "gaussian"),
                     ref = NULL, offset = NULL, center = TRUE,
                     test = c("auto", "score", "wald"), p_adjust_method = "BH",
                     sig = 0.05, verbose = FALSE) {

  # --- Integration with run_DIpreprocess ---
  if (.is_di(x)) {
    di <- .di_unpack(x)
    if (is.null(metadata)) metadata <- di$metadata
    # QC samples are not study samples: drop them from both x and metadata
    keep <- !(as.character(di$metadata[[di$group]]) %in% di$qc)
    if (is.data.frame(metadata) && nrow(metadata) == length(keep))
      metadata <- metadata[keep, , drop = FALSE]
    x <- di$data[keep, , drop = FALSE]
  }

  # ---- input validation ------------------------------------------------------
  if (is.matrix(x)) x <- as.data.frame(x)
  if (!is.data.frame(x)) stop("'x' must be a data frame, tibble, or matrix.", call. = FALSE)
  x <- as.data.frame(x)
  family <- match.arg(family)
  test   <- match.arg(test)
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)
  if (!is.numeric(sig) || length(sig) != 1L || is.na(sig) || sig <= 0 || sig >= 1)
    stop("'sig' must be a single number between 0 and 1.", call. = FALSE)
  if (!isTRUE(center) && !isFALSE(center))
    stop("'center' must be TRUE or FALSE.", call. = FALSE)
  if (!isTRUE(verbose) && !isFALSE(verbose))
    stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  if (is.null(metadata)) {
    if (is.null(y)) stop("'y' is required when 'metadata' is not supplied.", call. = FALSE)
    meta <- x
  } else {
    if (!is.data.frame(metadata)) stop("'metadata' must be a data frame or tibble.", call. = FALSE)
    meta <- as.data.frame(metadata)
    if (nrow(meta) != nrow(x))
      stop(sprintf("'metadata' must have the same number of rows as 'x' (%d), but has %d.",
                   nrow(x), nrow(meta)), call. = FALSE)
    if (is.null(y)) y <- names(x)
  }
  is_name <- function(v) is.character(v) && length(v) == 1L && !is.na(v)
  if (!is.character(y) || !length(y) || anyNA(y))
    stop("'y' must be a character vector of outcome column names.", call. = FALSE)
  if (!is_name(dyad) || (!is.null(role) && !is_name(role)) || (!is.null(offset) && !is_name(offset)))
    stop("'dyad', 'role' and 'offset' must each be a single column name.", call. = FALSE)
  if (!is.character(indep) || !length(indep) || anyNA(indep))
    stop("'indep' must be a character vector of predictor column names.", call. = FALSE)
  missing_y <- setdiff(y, names(x))
  if (length(missing_y))
    stop("Outcome column(s) not found in 'x': ", paste(missing_y, collapse = ", "), ".", call. = FALSE)
  meta_cols <- c(indep, dyad, role, offset)
  missing_m <- setdiff(meta_cols, names(meta))
  if (length(missing_m))
    stop("Column(s) not found in '", if (is.null(metadata)) "x" else "metadata", "': ",
         paste(missing_m, collapse = ", "), ".", call. = FALSE)
  if (anyDuplicated(c(y, meta_cols)) || any(y %in% paste0(indep, rep(c("_A", "_P"), each = length(indep)))))
    stop("'y', 'indep', 'dyad', 'role' and 'offset' must all name different columns ",
         "(rename any clashing outcome).", call. = FALSE)
  is_num <- vapply(meta[indep], function(v) is.numeric(v) || is.logical(v), logical(1))
  if (!all(is_num))
    stop("'indep' must name numeric columns (code categories as 0/1). Not numeric: ",
         paste(indep[!is_num], collapse = ", "), ".", call. = FALSE)
  if (!is.null(offset) && !is.numeric(meta[[offset]]))
    stop("'offset' must name a numeric column, such as the log library size.", call. = FALSE)

  # ---- pairwise structure: each row gets its partner's predictor scores ------
  has_dyad <- !is.na(meta[[dyad]])
  meta <- meta[has_dyad, , drop = FALSE]
  outs <- x[has_dyad, y, drop = FALSE]
  key  <- as.character(meta[[dyad]])
  big  <- names(which(table(key) > 2L))
  if (length(big))
    stop("Each dyad must have at most two rows (one per member). Dyads with more: ",
         paste(head(big, 5L), collapse = ", "), ".", call. = FALSE)
  pr <- .apim_pair(key)

  A <- do.call(cbind, lapply(meta[indep], as.numeric))
  means <- colMeans(A, na.rm = TRUE)
  if (center) A <- sweep(A, 2L, means)
  P <- A[pr, , drop = FALSE]

  g <- roles <- NULL
  if (!is.null(role)) {
    rv <- meta[[role]]
    roles <- if (is.factor(rv)) levels(droplevels(rv)) else sort(unique(as.character(rv[!is.na(rv)])))
    if (length(roles) != 2L)
      stop("'role' must have exactly two values, one per dyad member; found ",
           length(roles), ".", call. = FALSE)
    g <- ifelse(as.character(rv) == roles[1L], 1, -1)
    same <- which(g == g[pr])
    if (length(same))
      stop("Both members of a dyad have the same role in dyad(s): ",
           paste(head(unique(key[same]), 5L), collapse = ", "), ".", call. = FALSE)
  }
  off <- if (is.null(offset)) numeric(nrow(meta)) else meta[[offset]]

  # rows usable for every outcome: own and partner scores, role and offset known
  ok_row <- stats::complete.cases(A, P) & !is.na(off)
  if (!is.null(g)) ok_row <- ok_row & !is.na(g)
  base <- list(key = key[ok_row], A = A[ok_row, , drop = FALSE], P = P[ok_row, , drop = FALSE],
               g = if (!is.null(g)) g[ok_row], off = off[ok_row], roles = roles, indep = indep)
  outs <- outs[ok_row, , drop = FALSE]

  # ---- fit each outcome --------------------------------------------------------
  res <- warns <- vector("list", length(y))
  for (i in seq_along(y)) {
    if (verbose) message(sprintf("run_apim: fitting %s (%d/%d)", y[i], i, length(y)))
    w <- character(0)
    res[[i]] <- withCallingHandlers(
      tryCatch(.apim_one(outs[[y[i]]], y[i], base, family, ref, test), error = function(e) e),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }
    )
    warns[[i]] <- unique(w)
  }
  ok <- !vapply(res, inherits, logical(1), what = "error")
  if (!any(ok)) stop(conditionMessage(res[[1L]]), call. = FALSE)

  info <- function(field) unlist(lapply(res, function(r) if (inherits(r, "error")) NA else r$info[[field]]))
  models <- data.frame(
    Outcome     = y,
    Status      = ifelse(ok, "success",
                         paste("failed:", vapply(res, function(r) if (inherits(r, "error"))
                           conditionMessage(r) else "", character(1)))),
    Dyads       = info("Dyads"),
    Individuals = info("Individuals"),
    ICC         = info("ICC"),
    Test        = info("Test"),
    check.names = FALSE
  )
  if (family == "negbin")   models$Theta <- info("Theta")
  if (family == "binomial") models$Event <- info("Event")
  models$Warning <- vapply(warns, paste, character(1), collapse = "; ")
  if (any(nzchar(models$Warning)))
    warning(sprintf("%d of %d outcome(s) gave warnings, e.g. %s: %s. See $models$Warning.",
                    sum(nzchar(models$Warning)), length(y), models$Outcome[nzchar(models$Warning)][1L],
                    models$Warning[nzchar(models$Warning)][1L]), call. = FALSE)
  if (any(!ok))
    warning(sprintf("%d of %d outcome(s) could not be fitted; see $models$Status.",
                    sum(!ok), length(y)), call. = FALSE)

  # ---- combine, adjust, interpret ----------------------------------------------
  multi <- length(y) > 1L
  stack <- function(part) {
    d <- do.call(rbind, lapply(res[ok], `[[`, part))
    if (is.null(d)) return(NULL)
    rownames(d) <- NULL
    tst <- models$Test[match(d$Outcome, models$Outcome)]
    p <- ifelse(tst == "score", d[["Score p-value"]], d[["Wald p-value"]])
    if (multi) {
      by  <- intersect(c("Effect", "Predictor", "Role"), names(d))
      grp <- if (length(by)) do.call(paste, c(d[by], sep = "\r")) else rep("all", nrow(d))
      p <- stats::ave(p, grp, FUN = function(v) stats::p.adjust(v, method = p_adjust_method))
      d[["Adjusted p-value"]] <- p
    }
    if (part == "distinguishability") {
      d$Interpretation <- ifelse(p < sig, "Roles differ: keep the dyads distinguishable",
                                 "No significant role differences: the dyads may be treated as indistinguishable")
      return(d)
    }
    d$Significance <- ifelse(is.na(p), "",
                             ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))
    events <- if (family == "binomial") models$Event[match(d$Outcome, models$Outcome)] else rep(NA, nrow(d))
    d$Interpretation <- .apim_interpret(d, p, sig, family, events, roles,
                                        if (part == "interaction") "interaction" else "main")
    d
  }

  # ---- pairwise data analysed ---------------------------------------------------
  dat <- meta[ok_row, c(dyad, role, offset), drop = FALSE]
  dat[y] <- outs
  dat[paste0(indep, "_A")] <- as.data.frame(base$A)
  dat[paste0(indep, "_P")] <- as.data.frame(base$P)
  rownames(dat) <- NULL

  if (verbose)
    message(sprintf("run_apim complete: %d/%d outcomes fitted.", sum(ok), length(y)))

  structure(list(
    effects            = stack("effects"),
    interaction        = stack("interaction"),
    distinguishability = stack("distinguishability"),
    models             = models,
    data               = dat,
    fits               = stats::setNames(lapply(res[ok], `[[`, "fit"), y[ok]),
    parameters         = list(y = y, indep = indep, dyad = dyad, role = role, roles = roles,
                              family = family, ref = ref, offset = offset, center = center,
                              means = means, test = test, p_adjust_method = p_adjust_method,
                              sig = sig)
  ), class = "run_apim")
}


# ---- S3 methods ---------------------------------------------------------------

#' @export
print.run_apim <- function(x, digits = 3L, n = 10L, ...) {
  pa <- x$parameters
  m  <- x$models
  ok <- m$Status == "success"
  multi <- nrow(m) > 1L
  fmt <- function(d) {
    d$Interpretation <- NULL
    if (!multi) d$Outcome <- NULL
    pc  <- grepl("p-value", names(d), fixed = TRUE)
    num <- vapply(d, is.numeric, logical(1)) & !pc
    d[num] <- lapply(d[num], round, digits = digits)
    d[pc]  <- lapply(d[pc], function(p) vapply(p, .fmt_pval, character(1)))
    d
  }
  span <- function(v, f) if (length(unique(v)) == 1L) sprintf(f, v[1L]) else
    paste(sprintf(f, min(v)), "to", sprintf(f, max(v)))
  dist <- switch(pa$family,
    binomial = "binary, logit link",
    poisson  = "count, Poisson, log link",
    negbin   = "count, negative binomial, log link",
    gaussian = "continuous, identity link"
  )
  cat("=== run_apim: Actor-Partner Interdependence Model (GEE) ===\n")
  if (multi) {
    cat(sprintf("  Outcomes     : %d (%s); %d fitted, %d failed\n", nrow(m), dist, sum(ok), sum(!ok)))
  } else {
    extra <- switch(pa$family,
      binomial = sprintf("; models P(%s = %s)", m$Outcome, m$Event),
      negbin   = sprintf("; theta = %.3f", m$Theta),
      "")
    cat(sprintf("  Outcome      : %s (%s%s)\n", m$Outcome, dist, extra))
  }
  mk <- m[ok, , drop = FALSE]
  cat(sprintf("  Dyads        : %s (%s individuals), %s\n", span(mk$Dyads, "%d"),
              span(mk$Individuals, "%d"),
              if (is.null(pa$role)) "indistinguishable"
              else sprintf("distinguished by %s: %s", pa$role, paste(pa$roles, collapse = ", "))))
  cat(sprintf("  ICC          : %s (within-dyad residual correlation)\n",
              if (multi) sprintf("median %.3f, range %s", stats::median(mk$ICC), span(mk$ICC, "%.3f"))
              else sprintf("%.3f", mk$ICC)))
  tests <- unique(mk$Test)
  why <- if (pa$test != "auto") "chosen"
         else if (identical(tests, "score")) "fewer than 50 dyads"
         else if (identical(tests, "wald")) "at least 50 dyads"
         else "score below 50 dyads, Wald otherwise"
  cat(sprintf("  Significance : robust %s test (%s)%s; Interpretation at p < %s\n",
              paste(tests, collapse = "/"), why,
              if (multi) sprintf(", %s-adjusted across outcomes", pa$p_adjust_method) else "",
              format(pa$sig)))

  if (!multi) {
    bullets <- function(d) {
      d <- d[d$Effect != "Intercept", , drop = FALSE]
      cat("\n", paste0("  * ", d$Interpretation, "\n"), sep = "")
    }
    cat("\n-- Actor and partner effects --\n")
    print(fmt(x$effects), row.names = FALSE)
    bullets(x$effects)
    if (!is.null(x$interaction)) {
      cat(sprintf("\n-- Role differences (interaction model; Role = 1 for %s, -1 for %s) --\n",
                  pa$roles[1L], pa$roles[2L]))
      print(fmt(x$interaction), row.names = FALSE)
      bullets(x$interaction)
      d <- x$distinguishability
      cat(sprintf("\nDistinguishability (all role terms = 0, df = %d): Wald p = %s, score p = %s\n  * %s\n",
                  d$df, .fmt_pval(d[["Wald p-value"]]), .fmt_pval(d[["Score p-value"]]),
                  d$Interpretation))
    }
  } else {
    e <- x$effects
    ap <- e[e$Effect %in% c("Actor", "Partner"), , drop = FALSE]
    hits <- ap[ap[["Adjusted p-value"]] < pa$sig, , drop = FALSE]
    hits <- hits[order(hits[["Adjusted p-value"]]), , drop = FALSE]
    cat(sprintf("\n-- Significant actor and partner effects: %d of %d --\n", nrow(hits), nrow(ap)))
    if (nrow(hits)) {
      top <- utils::head(hits, n)
      print(fmt(top[, intersect(c("Outcome", "Effect", "Predictor", "Role", "Estimate",
                                  "Adjusted p-value", "Significance"), names(top))]),
            row.names = FALSE)
      cat("\n", paste0("  * ", top$Outcome, ": ", top$Interpretation, "\n"), sep = "")
      if (nrow(hits) > n) cat(sprintf("  ... and %d more\n", nrow(hits) - n))
    }
    cat("\nFull results: $effects, $interaction, $distinguishability, $models\n")
  }
  if (any(!ok))
    cat(sprintf("\n%d outcome(s) could not be fitted: %s\n", sum(!ok),
                paste(utils::head(m$Outcome[!ok], 5L), collapse = ", ")))
  invisible(x)
}


# ---- internal helpers ---------------------------------------------------------

# Row index of each person's partner (NA when the dyad has one row).
.apim_pair <- function(key) {
  n <- length(key)
  i <- seq_len(n)
  first <- match(key, key)
  last  <- n + 1L - match(key, rev(key))
  p <- ifelse(i == first, last, first)
  p[p == i] <- NA_integer_
  p
}

# Design matrix. g = +1/-1 role code, or NULL for indistinguishable dyads.
# Two-intercept columns: intercept for role 1 and 2, then per predictor the
# actor effect for role 1 and 2, then the same for the partner effects.
.apim_design <- function(A, P, g = NULL, interaction = FALSE) {
  if (is.null(g)) return(cbind(1, A, P))
  if (interaction) return(cbind(1, g, A, P, g * A, g * P))
  i1 <- as.numeric(g == 1)
  by_role <- function(M)
    cbind(i1 * M, (1 - i1) * M)[, rep(seq_len(ncol(M)), each = 2L) + c(0L, ncol(M)), drop = FALSE]
  cbind(i1, 1 - i1, by_role(A), by_role(P))
}

# Fits one outcome: the main model, its tables, and for distinguishable dyads
# the interaction model and the test of distinguishability.
.apim_one <- function(yv, yname, base, family, ref, test) {
  event <- NULL
  if (family == "binomial") {
    vals <- if (is.factor(yv)) levels(droplevels(yv)) else as.character(sort(unique(yv[!is.na(yv)])))
    if (length(vals) != 2L)
      stop("For family = \"binomial\", the outcome must have exactly two values; found ",
           length(vals), ". Use family = \"poisson\", \"negbin\" or \"gaussian\" for ",
           "counts or continuous outcomes.", call. = FALSE)
    ref <- if (is.null(ref)) vals[1L] else as.character(ref)
    if (length(ref) != 1L || !ref %in% vals)
      stop("'ref' must be one of the outcome values: ", paste(vals, collapse = ", "), ".",
           call. = FALSE)
    event <- setdiff(vals, ref)
    yy <- as.numeric(as.character(yv) == event)
  } else {
    if (!is.numeric(yv))
      stop("The outcome must be numeric for family = \"", family, "\".", call. = FALSE)
    if (family != "gaussian" && any(yv < 0 | yv != round(yv), na.rm = TRUE))
      stop("For family = \"", family, "\", the outcome must hold non-negative whole numbers.",
           call. = FALSE)
    yy <- as.numeric(yv)
  }

  keep <- !is.na(yy)
  key  <- base$key[keep]
  A <- base$A[keep, , drop = FALSE]
  P <- base$P[keep, , drop = FALSE]
  g <- if (!is.null(base$g)) base$g[keep]
  d <- list(y = yy[keep], pr = .apim_pair(key), cl = key, off = base$off[keep])
  if (length(unique(d$y)) < 2L)
    stop("The outcome has the same value for everyone, so there is nothing to model.",
         call. = FALSE)
  n_dyads <- length(unique(key))
  if (!any(!is.na(d$pr)))
    stop("No dyad has complete data for both members, so the within-dyad ",
         "correlation cannot be estimated.", call. = FALSE)

  X <- .apim_design(A, P, g)
  if (qr(X)$rank < ncol(X))
    stop("The model cannot be estimated: a predictor or the outcome is constant within a role, ",
         "or a predictor has the same value for both members of every dyad (a dyad-level ",
         "variable cannot have separate actor and partner effects).", call. = FALSE)
  if (n_dyads <= ncol(X))
    stop(sprintf("Too few dyads (%d) for the %d model parameters.", n_dyads, ncol(X)),
         call. = FALSE)

  theta <- NULL
  if (family == "negbin") {
    nb_y <- d$y
    nb_off <- d$off
    theta <- MASS::glm.nb(nb_y ~ X - 1 + offset(nb_off))$theta
  }
  fam <- switch(family,
    binomial = stats::binomial(),
    poisson  = stats::poisson(),
    negbin   = MASS::negative.binomial(theta),
    gaussian = stats::gaussian()
  )
  if (test == "auto") test <- if (n_dyads < 50L) "score" else "wald"

  K <- length(base$indep)
  indep <- base$indep
  fit <- .apim_gee(X, d, fam)
  lab <- if (is.null(g)) {
    data.frame(Effect = rep(c("Intercept", "Actor", "Partner"), c(1L, K, K)),
               Predictor = c("", indep, indep))
  } else {
    data.frame(Effect = rep(c("Intercept", "Actor", "Partner"), c(2L, 2L * K, 2L * K)),
               Predictor = c("", "", rep(rep(indep, each = 2L), 2L)),
               Role = rep(base$roles, 1L + 2L * K))
  }
  out <- list(effects = .apim_table(lab, X, d, fam, fit, family, yname))

  if (!is.null(g)) {
    Xi <- .apim_design(A, P, g, interaction = TRUE)
    fit_i <- .apim_gee(Xi, d, fam)
    lab_i <- data.frame(
      Effect = c("Intercept", "Role",
                 rep(c("Actor", "Partner", "Role x Actor", "Role x Partner"), each = K)),
      Predictor = c("", "", rep(indep, 4L))
    )
    out$interaction <- .apim_table(lab_i, Xi, d, fam, fit_i, family, yname)
    J <- c(2L, 2L + 2L * K + seq_len(2L * K))     # role and its interactions
    wald  <- drop(fit_i$beta[J] %*% solve(fit_i$vcov[J, J], fit_i$beta[J]))
    score <- .apim_score(Xi, d, fam, J)
    out$distinguishability <- data.frame(
      Outcome = yname,
      df = length(J),
      `Wald chi-square`  = wald,
      `Wald p-value`     = stats::pchisq(wald, length(J), lower.tail = FALSE),
      `Score chi-square` = score,
      `Score p-value`    = stats::pchisq(score, length(J), lower.tail = FALSE),
      check.names = FALSE
    )
  }
  out$info <- list(Dyads = n_dyads, Individuals = length(d$y), ICC = fit$rho, Test = test,
                   Theta = if (is.null(theta)) NA_real_ else theta,
                   Event = if (is.null(event)) NA_character_ else event)
  out$fit <- list(coefficients = unname(fit$beta), vcov = unname(fit$vcov))
  out
}

# GEE pieces at `beta` (Liang & Zeger, 1986), free of the scale parameter,
# which cancels from the estimates, the sandwich, and the score test.
# d: outcome y, partner row pr, dyad cl, offset off. u: estimating equations;
# B: model-based information; M: their empirical variance (sum of squared
# dyad contributions); rho: the moment estimate of the working correlation
# unless supplied.
# simplified: dyads have at most two members, so the unstructured working
# correlation is one parameter and each 2 x 2 block is inverted in closed form.
# Larger clusters (families, groups) need a general GEE solver such as geepack.
.apim_ee <- function(X, d, fam, beta, rho = NULL) {
  eta <- drop(X %*% beta) + d$off
  mu  <- fam$linkinv(eta)
  sdv <- sqrt(fam$variance(mu))
  e   <- (d$y - mu) / sdv                   # Pearson residuals
  Z   <- X * (fam$mu.eta(eta) / sdv)        # A^(-1/2) D
  pd  <- !is.na(d$pr)
  if (is.null(rho)) {
    ss  <- sum(e[pd]^2)
    rho <- if (ss > 0) sum(e[pd] * e[d$pr[pd]]) / ss else 0
  }
  if (abs(rho) > 1 - 1e-8)
    stop("The outcomes are perfectly correlated within dyads, so the model cannot be fitted.",
         call. = FALSE)
  # R^-1 of a pair is [1, -rho; -rho, 1] / (1 - rho^2); a lone member keeps 1
  s  <- ifelse(pd, 1 / (1 - rho^2), 1)
  t  <- ifelse(pd, -rho / (1 - rho^2), 0)
  pp <- ifelse(pd, d$pr, seq_along(d$pr))
  G  <- rowsum(Z * (s * e + t * e[pp]), d$cl)
  list(u = colSums(G), B = crossprod(Z, s * Z + t * Z[pp, , drop = FALSE]),
       M = crossprod(G), rho = rho)
}

# Fisher scoring, re-estimating the working correlation at each step.
# simplified: no step-halving, so a diverging fit (e.g. complete separation of
# a binary outcome) only raises the non-convergence warning; add step-halving
# or a penalized start if that becomes common.
.apim_gee <- function(X, d, fam) {
  beta <- suppressWarnings(stats::glm.fit(X, d$y, family = fam, offset = d$off))$coefficients
  for (it in seq_len(100L)) {
    ee   <- .apim_ee(X, d, fam, beta)
    step <- solve(ee$B, ee$u)
    beta <- beta + step
    if (max(abs(step) / (abs(beta) + 1)) < 1e-8) break
  }
  if (max(abs(step) / (abs(beta) + 1)) >= 1e-8)
    warning("The GEE did not converge; estimates may be unreliable (check for ",
            "separation or very sparse outcomes).", call. = FALSE)
  ee <- .apim_ee(X, d, fam, beta)
  Bi <- solve(ee$B)
  list(beta = beta, vcov = Bi %*% ee$M %*% Bi, rho = ee$rho)
}

# Generalized score statistic for H0: beta[drop] = 0 (Rotnitzky & Jewell, 1990;
# Boos, 1992; as in SAS PROC GENMOD): fit under H0, then evaluate the full
# model's estimating equations there with the model-based and robust variances.
.apim_score <- function(X, d, fam, drop) {
  fit0 <- .apim_gee(X[, -drop, drop = FALSE], d, fam)
  b <- numeric(ncol(X))
  b[-drop] <- fit0$beta
  ee <- .apim_ee(X, d, fam, b, fit0$rho)
  Bi <- solve(ee$B)
  v <- drop(Bi %*% ee$u)[drop]
  V <- (Bi %*% ee$M %*% Bi)[drop, drop, drop = FALSE]
  drop(v %*% solve(V, v))
}

# Report table: estimates, robust SEs, ratios, Wald CIs, Wald and score tests.
.apim_table <- function(lab, X, d, fam, fit, family, yname) {
  est <- unname(fit$beta)
  se  <- sqrt(diag(fit$vcov))
  ci  <- cbind(est, est) + outer(se, c(-1, 1) * stats::qnorm(0.975))
  out <- data.frame(Outcome = yname, lab, Estimate = est, `Std. error` = se, check.names = FALSE)
  if (family != "gaussian") {
    out[[if (family == "binomial") "Odds ratio" else "Rate ratio"]] <- exp(est)
    ci <- exp(ci)
  }
  out[["95% CI lower"]] <- ci[, 1]
  out[["95% CI upper"]] <- ci[, 2]
  out[["Wald p-value"]] <- 2 * stats::pnorm(-abs(est / se))
  # no score test for intercepts: a model without one is rarely meaningful,
  # and with an offset it cannot be fitted
  skip <- lab$Effect == "Intercept"
  out[["Score p-value"]] <- vapply(seq_along(est), function(j) if (skip[j]) NA_real_ else
    stats::pchisq(.apim_score(X, d, fam, j), 1, lower.tail = FALSE), numeric(1))
  out
}

# One-line reading of each row, given the p-value behind Significance.
.apim_interpret <- function(d, p, sig, family, events, roles, model) {
  lab <- ifelse(is.na(events) | events %in% c("1", "TRUE"), d$Outcome,
                paste0(d$Outcome, " = ", events))
  vapply(seq_len(nrow(d)), function(i) {
    s  <- !is.na(p[i]) && p[i] < sig
    up <- d$Estimate[i] > 0
    yd <- paste(if (up) "higher" else "lower",
                switch(family, binomial = paste("odds of", lab[i]), gaussian = lab[i],
                       paste("expected", lab[i])))
    x <- d$Predictor[i]
    r <- if (!is.null(d$Role)) d$Role[i]
    o <- if (!is.null(r)) setdiff(roles, r)
    big <- if (up) roles[1L] else roles[2L]
    small <- if (up) roles[2L] else roles[1L]
    switch(d$Effect[i],
      Intercept = if (model == "interaction") "Baseline averaged over roles"
                  else if (is.null(r)) "Baseline at average scores"
                  else sprintf("Baseline for %s at average scores", r),
      Actor = if (model == "interaction") {
        if (s) sprintf("Significant average actor effect: higher %s goes with %s (averaged over roles)", x, yd)
        else sprintf("No significant average actor effect of %s on %s", x, lab[i])
      } else if (is.null(r)) {
        if (s) sprintf("Significant actor effect: higher %s goes with %s in the same person", x, yd)
        else sprintf("No significant actor effect of %s on %s", x, lab[i])
      } else {
        if (s) sprintf("Significant actor effect: higher %s in %s goes with %s in %s", x, r, yd, r)
        else sprintf("No significant actor effect of %s on %s in %s", x, lab[i], r)
      },
      Partner = if (model == "interaction") {
        if (s) sprintf("Significant average partner effect: a partner's higher %s goes with %s (averaged over roles)", x, yd)
        else sprintf("No significant average partner effect of %s on %s", x, lab[i])
      } else if (is.null(r)) {
        if (s) sprintf("Significant partner effect: higher %s in one member goes with %s in the other", x, yd)
        else sprintf("No significant partner effect of %s on %s", x, lab[i])
      } else {
        if (s) sprintf("Significant partner effect: higher %s in %s goes with %s in %s", x, o, yd, r)
        else sprintf("No significant partner effect of %s in %s on %s in %s", x, o, lab[i], r)
      },
      Role = if (s) sprintf("Significant role difference: %s in %s than in %s at average scores",
                            yd, roles[1L], roles[2L])
             else sprintf("No significant difference in %s between %s and %s at average scores",
                          lab[i], roles[1L], roles[2L]),
      `Role x Actor` = if (s) sprintf("Significant role difference in the actor effect of %s: more positive for %s than for %s", x, big, small)
                       else sprintf("No significant role difference in the actor effect of %s", x),
      `Role x Partner` = if (s) sprintf("Significant role difference in the partner effect of %s: more positive for %s than for %s", x, big, small)
                         else sprintf("No significant role difference in the partner effect of %s", x)
    )
  }, character(1))
}
