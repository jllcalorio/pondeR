#' Perform LEfSe (Linear Discriminant Analysis Effect Size) analysis
#'
#' This function performs LEfSe analysis to identify differentially abundant features
#' between classes (e.g., biomarkers) with effect size estimation.
#'
#' @param x A data frame or matrix of features (samples x features). Should be
#'   relative abundances, each sample scaled to the same total (see Note).
#' @param metadata A data frame containing sample metadata. Must include the
#'   column specified by \code{class} and optionally \code{subclass}.
#' @param class A single character string specifying the column name in \code{metadata}
#'   that defines the main classes for comparison (e.g., disease status).
#' @param subclass Optional. A single character string specifying the column name
#'   in \code{metadata} that defines subclasses (e.g., age groups, gender)
#'   nested within the classes. A feature must then differ consistently
#'   between every subclass of one class and every subclass of another.
#' @param alpha Numeric value between 0 and 1 specifying the significance level
#'   for the Kruskal-Wallis test (default: 0.05).
#' @param wilcox_alpha Numeric value between 0 and 1 specifying the one-sided
#'   significance level of the pairwise Wilcoxon tests (default: 0.05).
#' @param lda_threshold Numeric value specifying the threshold on the absolute
#'   logarithmic LDA score for discriminative features (default: 2.0).
#' @param verbose Logical indicating whether to print progress messages (default: FALSE).
#' @return A list of class \code{\link{run_lefse}} containing:
#'   \item{lda}{A data frame of the features that pass both tests, with
#'     \code{Feature}, \code{Enriched in} (the class with the highest mean),
#'     one \code{Mean (<class>)} column per class, and \code{LDA score}.}
#'   \item{summary_table}{A report-ready data frame of the discriminative
#'     features: the columns of \code{lda} plus the Kruskal-Wallis
#'     \code{p-value}, ordered by LDA score. Plot it with
#'     \code{\link{plot_lefse}}.}
#'   \item{parameters}{A list of the parameters used in the analysis.}
#'   \item{call}{The matched call.}
#' @details
#' The LEfSe algorithm consists of three steps (Segata et al., 2011), here
#' following the defaults of the LEfSe software:
#' \enumerate{
#'   \item Kruskal-Wallis test of each feature between the classes
#'     (\code{alpha}).
#'   \item Pairwise Wilcoxon tests for consistency: for each pair of classes,
#'     every subclass of one class is compared with every subclass of the
#'     other (without \code{subclass}, each class is its own subclass). When
#'     both subclasses have at least 10 samples, the two-sided Wilcoxon
#'     p-value must be below \code{2 * wilcox_alpha} (the direction is
#'     checked separately, so this is a one-sided test at
#'     \code{wilcox_alpha}); smaller subclasses are compared by their medians
#'     only. All comparisons must agree in direction. A feature passes when
#'     one class differs in this way from every other class (LEfSe's
#'     "one-against-all" rule; with two classes, the two must differ).
#'   \item Linear discriminant analysis to estimate the effect size of each
#'     feature that passes both tests.
#' }
#' The LDA score of each feature is
#' \eqn{\log_{10}\{1 + \max_{a,b}(|\bar{x}_a - \bar{x}_b| + |w| \, |\bar{L}_a - \bar{L}_b|)/2\}},
#' the maximum over pairs of classes \eqn{a, b}, where \eqn{\bar{x}} are the
#' class means of the feature, \eqn{w} its coefficient in the unit-length
#' first linear discriminant (\code{\link[MASS]{lda}}) and \eqn{\bar{L}} the
#' class means along that discriminant. Unlike the LEfSe software, the LDA is
#' fitted once (no bootstrap), and features that are constant within every
#' class get a zero coefficient (LEfSe adds random noise to them).
#'
#' Scores depend on the scale of \code{x}. Original LEfSe scales each
#' sample's relative abundances to sum to \eqn{10^6}; do the same (e.g.
#' \code{x / rowSums(x) * 1e6}) for the default \code{lda_threshold = 2} to
#' be meaningful. Higher values are assumed to indicate higher abundance.
#' @note
#' The data each design needs:
#'
#' | **Design** | **Arguments** | **Data needed** |
#' |---|---|---|
#' | Classes | `class` | 2 or more classes in `metadata` |
#' | Classes with subclasses | `class`, `subclass` | Subclasses, e.g. sex, within each class |
#'
#' \code{x} holds non-negative relative abundances, samples in rows and
#' features in columns; scale each sample to sum to 1e6
#' (\code{x / rowSums(x) * 1e6}) for the default \code{lda_threshold = 2}.
#' \code{metadata} has one row per sample in the same order. The Wilcoxon
#' tests need 10 or more samples per subclass; smaller subclasses are
#' compared by their medians only.
#'
#' @references
#' Segata N, Izard J, Waldron L, et al. (2011). Metagenomic biomarker
#'   discovery and explanation. \emph{Genome Biology}, 12(6), R60.
#'   \doi{10.1186/gb-2011-12-6-r60}
#'
#' Kruskal WH, Wallis WA (1952). Use of ranks in one-criterion variance
#'   analysis. \emph{Journal of the American Statistical Association},
#'   47(260), 583-621. \doi{10.1080/01621459.1952.10483441}
#'
#' Mann HB, Whitney DR (1947). On a test of whether one of two random
#'   variables is stochastically larger than the other. \emph{The Annals of
#'   Mathematical Statistics}, 18(1), 50-60. \doi{10.1214/aoms/1177730491}
#'
#' @examples
#' set.seed(1)
#' x <- as.data.frame(matrix(rpois(40 * 6, 20), 40,
#'                           dimnames = list(NULL, paste0("taxon", 1:6))))
#' meta <- data.frame(Group = rep(c("Control", "Case"), each = 20))
#' x$taxon1[meta$Group == "Case"] <- x$taxon1[meta$Group == "Case"] + 30
#'
#' rel <- x / rowSums(x) * 1e6
#' res <- run_lefse(rel, meta, class = "Group")
#' res$summary_table
#' plot_lefse(res)
#' @encoding UTF-8
#' @export
run_lefse <- function(x,
                      metadata,
                      class = "Group",
                      subclass = NULL,
                      alpha = 0.05,
                      wilcox_alpha = 0.05,
                      lda_threshold = 2.0,
                      verbose = FALSE) {
  
  # Define internal message function
  msg <- function(...) if (verbose) message(...)
  
  # Input validation
  if (!is.data.frame(x) && !is.matrix(x)) {
    stop("'x' must be a data frame or matrix", call. = FALSE)
  }
  
  if (is.matrix(x)) {
    if (is.null(colnames(x))) {
      stop("'x' is a matrix but has no column names", call. = FALSE)
    }
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  } else {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  }
  
  if (nrow(x) == 0) {
    stop("'x' has zero rows", call. = FALSE)
  }
  
  if (!is.data.frame(metadata)) {
    stop("'metadata' must be a data frame", call. = FALSE)
  }
  
  if (nrow(x) != nrow(metadata)) {
    stop("Number of rows in 'x' must equal number of rows in 'metadata'", call. = FALSE)
  }
  
  if (!is.character(class) || length(class) != 1) {
    stop("'class' must be a single character string specifying a column name in metadata", call. = FALSE)
  }
  
  if (!class %in% colnames(metadata)) {
    stop(sprintf("Column '%s' not found in metadata", class), call. = FALSE)
  }
  
  if (!is.null(subclass)) {
    if (!is.character(subclass) || length(subclass) != 1) {
      stop("'subclass' must be NULL or a single character string specifying a column name in metadata", call. = FALSE)
    }
    if (!subclass %in% colnames(metadata)) {
      stop(sprintf("Column '%s' not found in metadata", subclass), call. = FALSE)
    }
  }
  
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha <= 0 || alpha > 1) {
    stop("'alpha' must be a single numeric value in (0, 1]", call. = FALSE)
  }
  
  if (!is.numeric(wilcox_alpha) || length(wilcox_alpha) != 1 || is.na(wilcox_alpha) || wilcox_alpha <= 0 || wilcox_alpha > 1) {
    stop("'wilcox_alpha' must be a single numeric value in (0, 1]", call. = FALSE)
  }
  
  if (!is.numeric(lda_threshold) || length(lda_threshold) != 1 || is.na(lda_threshold) || lda_threshold <= 0) {
    stop("'lda_threshold' must be a single positive numeric value", call. = FALSE)
  }
  
  # Check for missing values
  if (any(is.na(x))) {
    warning("Input data contains missing values, so the LDA scores use the class-mean differences only. ",
            "Consider imputation before running LEfSe.", call. = FALSE)
  }
  
  # Check for negative values (relative abundances should be non-negative)
  if (any(x < 0, na.rm = TRUE)) {
    warning("Input data contains negative values. LEfSe assumes non-negative abundances.", call. = FALSE)
  }
  
  msg("Starting LEfSe analysis...")
  msg("Features: ", ncol(x), ", Samples: ", nrow(x))
  
  # Prepare data
  class_vec <- metadata[[class]]
  if (!is.null(subclass)) {
    subclass_vec <- metadata[[subclass]]
  } else {
    subclass_vec <- rep("NA", nrow(metadata))
  }
  
  # Step 1: Kruskal-Wallis test for main class effect
  msg("Step 1: Kruskal-Wallis test for class effects...")
  kw_pvals <- apply(x, 2, function(feature) {
    # Remove NA values for the test
    complete_cases <- !is.na(feature)
    if (sum(complete_cases) < 3) return(NA)  # Need at least 3 observations
    
    # Group by class
    groups <- split(feature[complete_cases], class_vec[complete_cases])
    # Remove empty groups
    groups <- groups[sapply(groups, length) > 0]
    
    if (length(groups) < 2) return(NA)  # Need at least 2 groups
    
    # Perform Kruskal-Wallis test
    kruskal.test(feature[complete_cases] ~ class_vec[complete_cases])$p.value
  })
  
  # Features passing KW test
  kw_sig <- !is.na(kw_pvals) & (kw_pvals < alpha)
  msg("  Features passing Kruskal-Wallis test (p < ", alpha, "): ", sum(kw_sig, na.rm = TRUE))
  
  if (sum(kw_sig, na.rm = TRUE) == 0) {
    warning("No features passed the Kruskal-Wallis test. Consider adjusting alpha.", call. = FALSE)
    return(structure(list(
      lda = data.frame(),
      summary_table = data.frame(),
      parameters = list(class = class, subclass = subclass, alpha = alpha,
                        wilcox_alpha = wilcox_alpha, lda_threshold = lda_threshold),
      call = match.call()
    ), class = "run_lefse"))
  }
  
  # Step 2, as in the LEfSe software (Segata et al., 2011): for each pair of
  # classes, every subclass of one class is compared with every subclass of
  # the other (each class is its own subclass when `subclass` is NULL). When
  # both subclasses have at least 10 samples, the Wilcoxon test must give
  # p < 2 * wilcox_alpha (the direction is checked separately, so this is a
  # one-sided test at wilcox_alpha); smaller subclasses are compared by their
  # medians only. All comparisons must agree in direction, and after the
  # first one the medians must differ. A feature passes when one class
  # differs from every other class (LEfSe's default one-against-all rule).
  msg("Step 2: pairwise Wilcoxon tests between the subclasses of different classes...")
  wilcox_pass <- rep(FALSE, ncol(x))
  cls     <- levels(factor(class_vec))
  sub_key <- paste(class_vec, if (is.null(subclass)) "" else subclass_vec, sep = "\r")
  subs    <- lapply(stats::setNames(cls, cls), function(cl)
    unique(sub_key[!is.na(class_vec) & class_vec == cl]))
  pair_differs <- function(v, c1, c2) {
    dir <- NA
    for (s1 in subs[[c1]]) for (s2 in subs[[c2]]) {
      a <- stats::na.omit(v[sub_key == s1])
      b <- stats::na.omit(v[sub_key == s2])
      if (!length(a) || !length(b)) next
      if (length(unique(c(a, b))) == 1L) return(FALSE)
      sig <- min(length(a), length(b)) < 10L ||
        isTRUE(suppressWarnings(stats::wilcox.test(a, b)$p.value) < 2 * wilcox_alpha)
      if (!sig) return(FALSE)
      lower <- stats::median(a) < stats::median(b)
      if (is.na(dir)) dir <- lower
      else if (lower != dir || stats::median(a) == stats::median(b)) return(FALSE)
    }
    !is.na(dir)
  }
  cl_pairs <- utils::combn(cls, 2L, simplify = FALSE)
  for (j in which(kw_sig)) {
    d <- vapply(cl_pairs, function(p) pair_differs(x[[j]], p[1L], p[2L]), logical(1))
    wilcox_pass[j] <- any(vapply(cls, function(k)
      all(d[vapply(cl_pairs, function(p) k %in% p, logical(1))]), logical(1)))
  }
  msg("  Features passing the Wilcoxon step: ", sum(wilcox_pass))
  
  # Features passing both tests
  final_sig <- kw_sig & wilcox_pass
  msg("  Final significant features: ", sum(final_sig, na.rm = TRUE))
  
  if (sum(final_sig, na.rm = TRUE) == 0) {
    warning("No features passed both statistical tests. Consider adjusting parameters.", call. = FALSE)
    return(structure(list(
      lda = data.frame(),
      summary_table = data.frame(),
      parameters = list(class = class, subclass = subclass, alpha = alpha,
                        wilcox_alpha = wilcox_alpha, lda_threshold = lda_threshold),
      call = match.call()
    ), class = "run_lefse"))
  }
  
  # Step 3: Linear Discriminant Analysis
  msg("Step 3: Linear Discriminant Analysis for effect size...")
  
  # Prepare data for LDA (use features passing tests)
  lda_features <- x[, final_sig, drop = FALSE]
  lda_class <- class_vec
  
  # Remove samples with missing class
  complete_mask <- !is.na(lda_class)
  if (sum(complete_mask) < 2) {
    warning("Insufficient samples with class information for LDA.", call. = FALSE)
    return(structure(list(
      lda = data.frame(),
      summary_table = data.frame(),
      parameters = list(class = class, subclass = subclass, alpha = alpha,
                        wilcox_alpha = wilcox_alpha, lda_threshold = lda_threshold),
      call = match.call()
    ), class = "run_lefse"))
  }
  
  lda_features <- lda_features[complete_mask, , drop = FALSE]
  lda_class <- lda_class[complete_mask]
  
  # Check if we have enough classes
  unique_classes <- unique(lda_class)
  if (length(unique_classes) < 2) {
    warning("Need at least 2 classes for LDA.", call. = FALSE)
    return(structure(list(
      lda = data.frame(),
      summary_table = data.frame(),
      parameters = list(class = class, subclass = subclass, alpha = alpha,
                        wilcox_alpha = wilcox_alpha, lda_threshold = lda_threshold),
      call = match.call()
    ), class = "run_lefse"))
  }
  
  # LEfSe effect size (Segata et al., 2011): for each pair of classes, the
  # mean of the class-mean difference and of the unit first linear
  # discriminant coefficient times the separation of the two classes along
  # it; the score is log10(1 + the largest of these over the pairs).
  # simplified: one LDA fit, without LEfSe's 30 bootstrap rounds (upgrade
  # path: average the pair scores over bootstrap subsamples). Features that
  # are constant within every class, which MASS::lda() cannot use (LEfSe
  # jitters them), get a zero coefficient, as do all features if the LDA fails.
  xm    <- as.matrix(lda_features)
  grp   <- factor(lda_class)
  means <- do.call(rbind, lapply(levels(grp), function(cl)
    colMeans(xm[grp == cl, , drop = FALSE], na.rm = TRUE)))
  rownames(means) <- levels(grp)
  w_unit <- numeric(ncol(xm))
  usable <- !anyNA(xm) &
    apply(xm - apply(xm, 2, function(v) stats::ave(v, grp)), 2, stats::sd) >= 1e-4
  if (any(usable)) {
    tryCatch({
      # as in LEfSe, collinearity warnings (more features than samples) are muted
      w <- suppressWarnings(MASS::lda(x = xm[, usable, drop = FALSE], grouping = grp))$scaling[, 1]
      w_unit[usable] <- w / sqrt(sum(w^2))
    }, error = function(e)
      warning("LDA failed (", conditionMessage(e), "); LDA scores use the class-mean ",
              "differences only.", call. = FALSE))
  }
  ld_mean <- tapply(as.vector(xm %*% w_unit), grp, mean)
  pair_score <- vapply(utils::combn(levels(grp), 2L, simplify = FALSE), function(p)
    (abs(means[p[1L], ] - means[p[2L], ]) + abs(w_unit) * abs(ld_mean[[p[1L]]] - ld_mean[[p[2L]]])) / 2,
    numeric(ncol(xm)))
  lda_results <- data.frame(feature = colnames(xm),
                            enriched = levels(grp)[apply(means, 2, which.max)],
                            stringsAsFactors = FALSE)
  for (cl in levels(grp)) lda_results[[paste0("mean_", cl)]] <- means[cl, ]
  lda_results$lda_score <- log10(1 + apply(matrix(pair_score, nrow = ncol(xm)), 1, max))
  
  # Filter by LDA threshold
  lda_significant <- lda_results$lda_score >= lda_threshold
  msg("  Features with LDA score >= ", lda_threshold, ": ", sum(lda_significant))
  
  # Prepare summary table
  summary_table <- lda_results[lda_significant, , drop = FALSE]
  
  # Add p-value from KW test
  summary_table$pvalue <- kw_pvals[final_sig][lda_significant]

  # Order results by LDA score (largest first)
  summary_table <- summary_table[order(-summary_table$lda_score), , drop = FALSE]
  rownames(summary_table) <- NULL

  # Report-ready column names
  .report_names <- function(d) {
    nm <- names(d)
    nm[nm == "feature"]   <- "Feature"
    nm[nm == "enriched"]  <- "Enriched in"
    nm[nm == "lda_score"] <- "LDA score"
    nm[nm == "pvalue"]    <- "p-value"
    is_mean <- startsWith(nm, "mean_")
    nm[is_mean] <- paste0("Mean (", substring(nm[is_mean], 6L), ")")
    names(d) <- nm
    d
  }
  lda_results   <- .report_names(lda_results)
  summary_table <- .report_names(summary_table)
  
  # Create final structure
  result <- list(
    lda = lda_results,
    summary_table = summary_table,
    parameters = list(
      class = class,
      subclass = subclass,
      alpha = alpha,
      wilcox_alpha = wilcox_alpha,
      lda_threshold = lda_threshold,
      classes = levels(grp)
    ),
    call = match.call()
  )
  class(result) <- "run_lefse"
  return(result)
}

#' @export
print.run_lefse <- function(x, ...) {
  cat(sprintf("LEfSe: %d discriminative feature(s) (class: %s, LDA >= %g)\n",
              nrow(x$summary_table), x$parameters$class, x$parameters$lda_threshold))
  if (nrow(x$summary_table) > 0L) {
    tbl <- x$summary_table
    num <- vapply(tbl, is.numeric, logical(1L))
    tbl[num] <- lapply(tbl[num], signif, 3)
    print(tbl, row.names = FALSE)
  }
  invisible(x)
}
