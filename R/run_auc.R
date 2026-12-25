#' @title Comprehensive Area Under the ROC Curve (AUROC) Analysis
#'
#' @description
#' Performs a comprehensive Receiver Operating Characteristic (ROC) analysis
#' for one or more continuous predictors against a binary response variable.
#' Wraps \code{pROC::roc()} to compute AUC and confidence intervals, and
#' optionally produces publication-ready ROC plots via \pkg{ggplot2}.
#'
#' @param x A \code{data.frame}, \code{tibble}, named \code{matrix}, \code{run_DIpreprocess} object, 
#'   or a \code{list} of objects from the \code{run_*} ecosystem. If a list is provided, it MUST contain 
#'   a \code{run_DIpreprocess} object. Optional inclusion of \code{\link{run_pls}}, \code{\link{run_foldchange}}, 
#'   and/or \code{\link{run_diff}} objects will trigger automatic feature filtering based on \code{min_vip}, 
#'   \code{up}, \code{down}, and \code{p_value} thresholds.
#' @param y A single character string naming the column in \code{x} that
#'   contains the binary grouping variable (cases vs. controls). The column
#'   may be categorical (\code{character} / \code{factor}) with exactly two
#'   levels after optional removal via \code{remove}, or numeric containing only
#'   \code{0} (control) and \code{1} (case) after optional removal. If \code{x}
#'   is a \code{run_DIpreprocess} object or a list containing one, \code{y}
#'   defaults to its standardized \code{Group} column.
#' @param remove Optional. A vector of values to remove from \code{y} before
#'   analysis, used to reduce a multi-level variable down to exactly two groups.
#'   May be a character vector (for categorical \code{y}), a numeric vector (for
#'   numeric \code{y}), or a mixed list. If \code{x} is a
#'   \code{run_DIpreprocess} object or a list containing one, defaults to its
#'   QC labels. Default \code{NULL}.
#' @param metadata An optional data frame of sample annotations with one row
#'   per row of \code{x}. \code{y} may be one of its columns, and its columns
#'   are never treated as predictors. Default \code{NULL}.
#' @param set_control A single string specifying which level of a categorical
#'   \code{y} represents the control group. Ignored when \code{y} is numeric.
#'   Default \code{NULL} (the first level alphabetically or by factor order).
#' @param include_cols A character vector of column names, or an integer
#'   vector of column positions, selecting the predictor columns of \code{x}
#'   to be analysed. Default \code{NULL} includes all non-\code{y} columns.
#' @param include_rows A character vector of row names, or an integer vector
#'   of row positions, selecting the rows of \code{x} to be analysed. Row
#'   names are only considered when \code{rownames(x)} are not the default
#'   integer sequence. Default \code{NULL} includes all rows.
#' @param direction A single string controlling the direction of comparison
#'   passed to \code{pROC::roc()}. Choices: \code{"auto"} (default),
#'   \code{">"} (controls > cases), or \code{"<"} (controls < cases). See
#'   \code{?pROC::roc} for details.
#' @param compute_ci Logical. Whether to compute bootstrap or DeLong
#'   confidence intervals for the AUC. Default \code{TRUE}.
#' @param ci_level A numeric scalar in \eqn{(0, 1)} specifying the confidence
#'   level. Default \code{0.95}.
#' @param compute_performance_metrics Logical. Whether to compute additional
#'   performance metrics (sensitivity, specificity, NPV, PPV, accuracy, Youden
#'   index, J-stat) at the optimal threshold determined by Youden's index.
#'   Default \code{TRUE}.
#' @param plot Controls ROC plot generation. Accepted values:
#'   \describe{
#'     \item{\code{"none"}}{No plots are produced.}
#'     \item{\code{"all"}}{All selected predictors are overlaid on one plot.}
#'     \item{\code{"separate"}}{One plot per predictor, returned as a named
#'       list.}
#'     \item{Integer \eqn{\ge 1}}{Plot the top \emph{n} predictors (by AUC)
#'       on one combined chart.}
#'     \item{Numeric in \eqn{[0, 1)}}{Plot only predictors with
#'       \eqn{AUC \ge} this threshold.}
#'     \item{\code{c("all", n)} or \code{c("separate", n)}}{Combine a string
#'       mode with an integer or numeric filter as described above.}
#'   }
#'   Default \code{"none"}.
#' @param theme A single string specifying the \pkg{ggplot2} theme for plots.
#'   Supported values: \code{"nature"} (default), \code{"minimal"},
#'   \code{"bw"}, \code{"classic"}, \code{"plos"}, \code{"gray"},
#'   \code{"light"}, \code{"dark"}. Colour-blind-friendly palettes are applied
#'   automatically.
#' @param ncol Integer. Number of legend columns when \code{plot = "all"} or
#'   \code{plot = c("all", ...)}. Default \code{NULL} (auto).
#' @param nrow Integer. Number of legend rows when \code{plot = "all"} or
#'   \code{plot = c("all", ...)}. Default \code{NULL} (auto).
#' @param plot_title A character vector of plot titles. \code{NULL} (default)
#'   uses \code{"ROC Curve"} for combined plots and
#'   \code{"ROC Curve for <predictor>"} for separate plots. When
#'   \code{plot = "separate"}, the vector must match the number of predictors
#'   being plotted.
#' @param plot_subtitle A single string used as the plot subtitle. Default
#'   \code{NULL} (no subtitle).
#' @param plot_legend A single string for the legend title. Default
#'   \code{NULL} shows \code{"AUC"} with the confidence level in use, for
#'   example \code{"AUC (95\% CI)"}.
#' @param xlab A single string for the x-axis label. Default \code{NULL}
#'   renders \code{"1 - Specificity (False Positive Rate)"}.
#' @param ylab A single string for the y-axis label. Default \code{NULL}
#'   renders \code{"Sensitivity (True Positive Rate)"}.
#' @param linewidth A positive numeric value controlling the ROC curve line
#'   width. Default \code{0.8}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param title_size,subtitle_size,xlab_size,ylab_size,legend_size Font sizes in
#'   points for the title, subtitle, x-axis label, y-axis label and legend.
#'   Default \code{NULL} derives each from \code{base_size}.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default: `0` (both axes show numbers).
#' @param min_vip A single numeric value specifying the minimum VIP score for features to be considered. 
#'   Only applied if a \code{\link{run_pls}} object is provided in the \code{x} list. Default \code{1.0}.
#' @param up A single numeric value specifying the minimum fold change for up-regulated features. 
#'   Only applied if a \code{\link{run_foldchange}} object is provided in the \code{x} list.
#'   Default is in its `params$up`. When `x` is \code{data.frame}, \code{tibble}, named \code{matrix},
#'   the default is \code{1.5}.
#' @param down A single numeric value specifying the maximum fold change for down-regulated features.
#'   Only applied if a \code{\link{run_foldchange}} object is provided in the \code{x} list.
#'   Default is in its `params$down`. When `x` is \code{data.frame}, \code{tibble}, named \code{matrix},
#'   the default is \code{0.6}.
#' @param p_value A single numeric value specifying the maximum acceptable p-value for features. 
#'   Only applied if a \code{\link{run_diff}} object is provided in the \code{x} list. Default \code{0.05}.
#' @param compare Logical. If \code{TRUE}, compares the AUCs of every pair of
#'   predictors with the paired DeLong test (DeLong et al., 1988), on the rows
#'   complete for both. The number of pairs grows quickly (45 for 10
#'   predictors), so choose the predictors with \code{include_cols}. Default
#'   \code{FALSE}.
#' @param p_adjust_method Method passed to \code{\link[stats]{p.adjust}} to
#'   adjust the p-values of the comparisons. Default \code{"holm"}.
#' @param ... Additional arguments forwarded to \code{pROC::roc()},
#'   \code{pROC::auc()}, or \code{pROC::ci()}.
#'
#' @details
#' \strong{Workflow overview}\cr
#' \enumerate{
#'   \item \code{x} is coerced to a \code{data.frame}; columns and rows are
#'     subset according to \code{include_cols} / \code{include_rows}.
#'   \item \code{y} values listed in \code{remove} are dropped, leaving
#'     exactly two groups.
#'   \item When \code{y} is categorical, the two remaining levels are mapped to
#'     \code{0} (control, as specified by \code{set_control}) and \code{1}
#'     (case). If \code{y} already encodes \code{0}/\code{1} as a character or
#'     factor, it is silently converted to numeric.
#'   \item \code{pROC::roc()} is called for each predictor column; AUC and,
#'     optionally, DeLong confidence intervals (\code{pROC::ci()}) are
#'     extracted.
#'   \item Plots are assembled with \pkg{ggplot2} using a colour-blind-friendly
#'     palette (Okabe-Ito). AUC labels are rounded to two decimal places;
#'     values that round to \code{1.00} are progressively displayed to more
#'     decimal places (up to five), after which scientific notation with two
#'     significant figures is used.
#' }
#'
#' \strong{AUC interpretation}\cr
#' The \code{Interpretation} column of \code{auc_table} labels each AUC
#' using the conventional thresholds below (Hosmer et al., 2013). These are
#' only a convention (a
#' rule of thumb), not a rule; acceptable discrimination depends on the
#' clinical or scientific context, and the confidence interval should be
#' considered alongside the point estimate.
#' \tabular{ll}{
#'   \strong{AUC} \tab \strong{Conventional threshold} \cr
#'   0.5 \tab No discrimination \cr
#'   0.5 to < 0.7 \tab Poor \cr
#'   0.7 to < 0.8 \tab Acceptable \cr
#'   0.8 to < 0.9 \tab Excellent \cr
#'   0.9 or above \tab Outstanding \cr
#' }
#' AUC values below 0.5 (possible when \code{direction} is forced) are labelled
#' \code{"Worse than chance"}.
#'
#' \strong{Predictive values}\cr
#' PPV, NPV and accuracy use the proportion of cases among the predictor's
#' complete rows, so they hold only where the condition has that prevalence.
#'
#' \strong{Reference line}\cr
#' A grey dashed diagonal line representing an AUC of 0.5 (random classifier)
#' is always drawn.
#'
#' \strong{Legend placement}\cr
#' For combined plots (\code{plot = "all"}) the legend is positioned at the
#' bottom-right inside the plot area by default.
#'
#' @return A named list with the following elements:
#' \describe{
#'   \item{\code{roc_list}}{Named list of \code{pROC::roc} objects, one per
#'     analysed predictor.}
#'   \item{\code{auc_table}}{A report-ready \code{data.frame} with columns
#'     \code{Predictor}, \code{AUC}, the confidence limits (e.g.
#'     \code{95\% CI lower}, \code{95\% CI upper}), \code{Interpretation}
#'     (conventional label; see Details), \code{Direction}, and \code{Cases}
#'     and \code{Controls} (the rows used for that predictor). When a
#'     \code{\link{run_diff}} object with effect sizes is supplied in the
#'     \code{x} list, \code{ES (95\% CI)} and \code{Magnitude} are added. When
#'     \code{compute_performance_metrics = TRUE}, \code{Sensitivity},
#'     \code{Specificity}, \code{PPV}, \code{NPV}, \code{Accuracy},
#'     \code{Youden index} and \code{Optimal cutoff} are included (all at the
#'     threshold that maximizes Youden's index: sensitivity + specificity - 1).}
#'   \item{\code{comparisons}}{When \code{compare = TRUE}, one row per pair
#'     of predictors: \code{Comparison}, \code{N} (rows complete for both),
#'     \code{AUC 1}, \code{AUC 2}, \code{Difference} with its confidence
#'     limits, \code{z}, \code{p-value}, \code{Adjusted p-value} and
#'     \code{Significance}; otherwise \code{NULL}.}
#'   \item{\code{plots}}{A named list of \code{ggplot} objects (or
#'     \code{NULL} when \code{plot = "none"}). The element \code{"combined"}
#'     is present for combined-mode plots; individual predictor names are used
#'     as keys for separate-mode plots.}
#'   \item{\code{params}}{A list echoing the validated call parameters for
#'     reproducibility.}
#' }
#'
#' @note
#' The data each input needs. \code{y} is binary: two categories after
#' \code{remove} (the control is \code{set_control}), or 0 (control) and 1
#' (case). Predictors are numeric; other columns are skipped.
#'
#' | **Input** | **Arguments** | **Data needed** |
#' |---|---|---|
#' | One data frame | `y` | `y` and the predictor columns |
#' | Features and metadata | `metadata`, `y` | `y` in `metadata`; rows in the same order |
#' | dimsprepr result | none | `y` defaults to its group; QC samples removed |
#' | List of results | `x` | A dimsprepr result plus filtering results |
#' | AUC comparisons | `compare = TRUE` | Two or more predictors |
#'
#' A dimsprepr result is the output of \code{dimsprepr::run_DIpreprocess()}.
#' In a list, [run_pls()], [run_foldchange()] and [run_diff()] results keep
#' the features passing \code{min_vip}, \code{up}/\code{down} and
#' \code{p_value}.
#'
#' @references
#' Robin X, Turck N, Hainard A, et al. (2011). pROC: an open-source package
#'   for R and S+ to analyze and compare ROC curves. \emph{BMC
#'   Bioinformatics}, 12, 77. \doi{10.1186/1471-2105-12-77}
#'
#' DeLong ER, DeLong DM, Clarke-Pearson DL (1988). Comparing the areas under
#'   two or more correlated receiver operating characteristic curves: a
#'   nonparametric approach. \emph{Biometrics}, 44(3), 837-845.
#'   \doi{10.2307/2531595}
#'
#' Hosmer DW, Lemeshow S, Sturdivant RX (2013). \emph{Applied Logistic
#'   Regression} (3rd ed.). Wiley. \doi{10.1002/9781118548387}
#'
#' Youden WJ (1950). Index for rating diagnostic tests. \emph{Cancer}, 3(1),
#'   32-35.
#'
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @examples
#' set.seed(42)
#' n  <- 120
#' df <- data.frame(group = rep(0:1, each = n / 2))
#' df$marker_A <- rnorm(n, mean = df$group)
#' df$marker_B <- rnorm(n, mean = 0.5 * df$group)
#' df$marker_C <- runif(n)
#'
#' res <- run_auc(df, y = "group")
#' res$auc_table
#'
#' run_auc(df, y = "group", include_cols = c("marker_A", "marker_B"),
#'         compare = TRUE)$comparisons
#'
#' df2 <- data.frame(status  = sample(c("control", "case", "unknown"), n, replace = TRUE),
#'                   score_1 = rnorm(n),
#'                   score_2 = rnorm(n))
#' run_auc(df2, y = "status", remove = "unknown", set_control = "control",
#'         compute_ci = FALSE)$auc_table
#'
#' df4 <- data.frame(`my group`  = df$group,
#'                   `feature 1` = rnorm(n, mean = df$group),
#'                   check.names = FALSE)
#' run_auc(df4, y = "my group", plot = "all")$plots$combined
#' @author John Lennon L. Calorio
#'
#'
#' @seealso \code{\link[dimsprepr]{run_DIpreprocess}}, \code{\link{run_pls}}, \code{\link{run_foldchange}}, \code{\link{run_diff}}
#' 
#' @export
run_auc <- function(
    x,
    y                  = NULL,
    remove             = NULL,
    metadata           = NULL,
    set_control        = NULL,
    include_cols       = NULL,
    include_rows       = NULL,
    direction          = "auto",
    compute_ci         = TRUE,
    ci_level           = 0.95,
    compute_performance_metrics = TRUE,
    plot               = "none",
    theme              = "nature",
    ncol               = NULL,
    nrow               = NULL,
    plot_title         = NULL,
    plot_subtitle      = NULL,
    plot_legend        = NULL,
    xlab               = NULL,
    ylab               = NULL,
    linewidth          = 0.8,
    base_size          = 11,
    title_size         = NULL,
    subtitle_size      = NULL,
    xlab_size          = NULL,
    ylab_size          = NULL,
    legend_size        = NULL,
    font_family        = "",
    x_angle            = 0,
    y_angle            = 0,
    min_vip            = 1.0,
    up                 = 1.5,
    down               = 0.6,
    p_value            = 0.05,
    compare            = FALSE,
    p_adjust_method    = "holm",
    ...
) {

  mc <- match.call(expand.dots = FALSE) # Capture call here to check for explicitly passed arguments
  diff_obj <- NULL

  # ---------------------------------------------------------------------------
  # --- Integration with run_* Ecosystem & Feature Filtering ---
  # ---------------------------------------------------------------------------
  
  # Check if x is a list of ensemble objects (must contain at least a DIpreprocess object)
  is_ensemble <- !.is_di(x) && is.list(x) && !is.data.frame(x) &&
    any(vapply(x, .is_di, logical(1L)))

  if (is_ensemble) {
    # Extract components from the list
    di <- .di_unpack(Filter(.is_di, x)[[1]])
    if (is.null(y)) y <- di$group
    if (!("remove" %in% names(mc))) remove <- di$qc

    pls_obj  <- Filter(function(obj) inherits(obj, "run_pls"), x)
    pls_obj  <- if (length(pls_obj) > 0) pls_obj[[1]] else NULL
    
    fc_obj   <- Filter(function(obj) inherits(obj, "run_foldchange"), x)
    fc_obj   <- if (length(fc_obj) > 0) fc_obj[[1]] else NULL
    
    # run_diff could be a single object, or a list of run_diff objects (multi-outcome)
    diff_obj <- Filter(function(obj) {
      inherits(obj, "run_diff") || 
      (is.list(obj) && "summary_table" %in% names(obj) && 
       !inherits(obj, "run_foldchange") && !inherits(obj, "run_pls"))
    }, x)
    diff_obj <- if (length(diff_obj) > 0) diff_obj[[1]] else NULL

    # Extract base data
    target_meta <- di$metadata
    target_data <- di$data
    if (!is.null(metadata)) target_meta <- cbind(metadata, target_meta)

    # Auto-set 'up' and 'down' from run_foldchange if not explicitly provided
    if (!is.null(fc_obj)) {
      if (!("up" %in% names(mc))) {
        if (!is.null(fc_obj$params$up)) {
          up <- fc_obj$params$up
        }
      }
      if (!("down" %in% names(mc))) {
        if (!is.null(fc_obj$params$down)) {
          down <- fc_obj$params$down
        }
      }
    }

    valid_features <- colnames(target_data)

    # 1. VIP Filtering (from run_pls)
    if (!is.null(pls_obj) && !is.null(min_vip)) {
      if (!is.null(pls_obj$vip_scores)) {
        vips <- pls_obj$vip_scores
        pass_vip <- names(vips)[!is.na(vips) & vips >= min_vip]
        if (length(intersect(valid_features, pass_vip)) == 0L) {
          warning(
            "No features passed the VIP threshold (min_vip = ", min_vip, ") from run_pls. ",
            "VIP filtering will be skipped; run_auc will use features passing ",
            "run_foldchange and/or run_diff thresholds only.",
            call. = FALSE
          )
        } else {
          valid_features <- intersect(valid_features, pass_vip)
        }
      } else {
        warning("run_pls object provided but no VIP scores found. Skipping VIP filtering.", call. = FALSE)
      }
    }

    # 2. Fold Change Filtering (from run_foldchange)
    if (!is.null(fc_obj) && (!is.null(up) || !is.null(down))) {
      if (!is.null(fc_obj$feature_stats)) {
        st <- fc_obj$feature_stats
        pass_fc <- st$feature[!is.na(st$fold_change) &
                              (st$fold_change >= up | st$fold_change <= down)]
        valid_features <- intersect(valid_features, unique(pass_fc))
      }
    }

    # 3. p-value Filtering (from run_diff)
    if (!is.null(diff_obj) && !is.null(p_value)) {
      pass_diff <- character(0)
      
      if (!is.null(diff_obj$summary_table)) {
        # Handles run_diff multi-outcome with summary_table = TRUE
        st <- diff_obj$summary_table
        col_nm <- "Variable"
        # ponytail: prefer the adjusted p-value when present (multi-outcome)
        p_col <- if ("Adjusted p-value" %in% names(st)) "Adjusted p-value" else "p-value"
        # simplified tables hold formatted strings (e.g. ".047a", "<.001")
        pv <- .p_to_num(st[[p_col]])
        pass_diff <- st[[col_nm]][!is.na(pv) & pv < p_value]
        
      } else if (inherits(diff_obj, "run_diff")) {
        # Handles a single run_diff object
        pval <- diff_obj$test_result$p.value
        if (!is.null(pval) && !is.na(pval) && pval < p_value) {
          pass_diff <- diff_obj$outcome
        }
        
      } else if (is.list(diff_obj)) {
        # Handles named list of run_diff objects without summary_table
        for (nm in names(diff_obj)) {
          if (inherits(diff_obj[[nm]], "run_diff")) {
            pval <- diff_obj[[nm]]$test_result$p.value
            if (!is.null(pval) && !is.na(pval) && pval < p_value) {
              pass_diff <- c(pass_diff, nm)
            }
          }
        }
      }
      valid_features <- intersect(valid_features, unique(pass_diff))
    }

    if (length(valid_features) == 0) {
      active <- character(0)
      if (!is.null(pls_obj))  active <- c(active, "VIP")
      if (!is.null(fc_obj))   active <- c(active, "Fold Change")
      if (!is.null(diff_obj)) active <- c(active, "p-value")

      warning("No features passed the combined filtering criteria (", 
              paste(active, collapse = ", "), "). Returning empty results.", call. = FALSE)
    }

    # Reconstruct data explicitly keeping only valid features
    metadata <- target_meta
    x <- cbind(metadata, target_data[, valid_features, drop = FALSE])
    
    # Safely restrict include_cols parameter so AUROC operates strictly on the passed features
    if (is.null(include_cols)) {
      include_cols <- valid_features
    } else {
      include_cols <- intersect(include_cols, valid_features)
    }
    
  } else if (.is_di(x)) {
    di <- .di_unpack(x)
    target_meta <- di$metadata
    target_data <- di$data
    if (!is.null(metadata)) target_meta <- cbind(metadata, target_meta)
    if (is.null(y)) y <- di$group
    if (!("remove" %in% names(mc))) remove <- di$qc

    metadata <- target_meta
    x <- cbind(metadata, target_data)
  } else if (is.data.frame(x) || is.matrix(x)) {
    # For plain data.frame or matrix: separate metadata automatically
    if (is.matrix(x)) x <- as.data.frame(x)
    
    # Identify numeric vs non-numeric columns
    is_num <- vapply(x, is.numeric, logical(1L))
    non_num_cols <- names(x)[!is_num]

    if (length(non_num_cols) > 0) {
      message("Moving non-numeric columns to metadata (predictors must be numeric): ",
              paste(non_num_cols, collapse = ", "))
    }
    
    # Move non-numeric columns to metadata
    target_meta <- x[, !is_num, drop = FALSE]
    target_data <- x[, is_num, drop = FALSE]
    
    # Merge with existing metadata if provided
    if (!is.null(metadata)) target_meta <- cbind(metadata, target_meta)
    
    # Update metadata and x (re-bind so y is accessible)
    metadata <- target_meta
    x        <- cbind(metadata, target_data)
  }

  # ---------------------------------------------------------------------------
  # 0.  Namespace helpers (avoid hard importing every symbol)
  # ---------------------------------------------------------------------------
  .roc <- pROC::roc
  .auc <- pROC::auc
  .ci  <- pROC::ci

  # ---------------------------------------------------------------------------
  # 1.  Validate x
  # ---------------------------------------------------------------------------
  if (!is.data.frame(x) && !is.matrix(x)) {
    stop(
      "`x` must be a data.frame, tibble, or named matrix. ",
      "Received an object of class: ", paste(class(x), collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (is.matrix(x)) {
    if (is.null(colnames(x))) {
      stop(
        "`x` is a matrix but has no column names. ",
        "Please set column names with `colnames(x) <- ...` before calling run_auc().",
        call. = FALSE
      )
    }
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  } else {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  }

  if (nrow(x) == 0L) stop("`x` has zero rows.", call. = FALSE)
  if (ncol(x) == 0L) stop("`x` has zero columns.", call. = FALSE)

  # ---------------------------------------------------------------------------
  # 2.  Validate y
  # ---------------------------------------------------------------------------
  if (is.null(y)) {
    stop("`y` is required. Provide the column name in `x` that contains the grouping variable.",
         call. = FALSE)
  }
  if (!is.character(y) || length(y) != 1L) {
    stop("`y` must be a single character string (a column name of `x`).", call. = FALSE)
  }
  if (!y %in% colnames(x)) {
    stop(
      "`y` = \"", y, "\" is not a column name in `x`. ",
      "Available columns: ", paste(colnames(x), collapse = ", "), ".",
      call. = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # 3.  Validate direction
  # ---------------------------------------------------------------------------
  direction <- match.arg(direction, choices = c("auto", ">", "<"))

  # ---------------------------------------------------------------------------
  # 4.  Validate scalar logical / numeric arguments
  # ---------------------------------------------------------------------------
  .check_bool <- function(val, name) {
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      stop("`", name, "` must be a single non-NA logical value (TRUE or FALSE).", call. = FALSE)
    }
  }
  .check_bool(compute_ci,  "compute_ci")
  .check_bool(compute_performance_metrics, "compute_performance_metrics")
  .check_bool(compare, "compare")
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)

  if (!is.numeric(ci_level) || length(ci_level) != 1L ||
      is.na(ci_level) || ci_level <= 0 || ci_level >= 1) {
    stop("`ci_level` must be a single numeric value strictly between 0 and 1 (e.g., 0.95).",
         call. = FALSE)
  }

  .check_pos_num <- function(val, name, allow_null = TRUE) {
    if (allow_null && is.null(val)) return(invisible(NULL))
    if (!is.numeric(val) || length(val) != 1L || is.na(val) || val <= 0) {
      stop("`", name, "` must be a single positive numeric value.", call. = FALSE)
    }
  }
  .check_pos_num(linewidth,          "linewidth",          allow_null = FALSE)
  sizes <- .text_sizes(base_size, title_size, subtitle_size, xlab_size, ylab_size,
                       legend = legend_size)

  # ---------------------------------------------------------------------------
  # 6.  Subset rows
  # ---------------------------------------------------------------------------
  rn <- rownames(x)
  has_named_rows <- !is.null(rn) && !identical(rn, as.character(seq_len(nrow(x))))

  if (!is.null(include_rows)) {
    if (is.character(include_rows)) {
      if (!has_named_rows) {
        stop(
          "`include_rows` was supplied as a character vector but `x` has no named rows. ",
          "Use integer positions instead.", call. = FALSE
        )
      }
      bad <- setdiff(include_rows, rn)
      if (length(bad) > 0L) {
        stop(
          "The following values in `include_rows` are not row names of `x`: ",
          paste(bad, collapse = ", "), ".", call. = FALSE
        )
      }
      x <- x[include_rows, , drop = FALSE]
    } else if (is.numeric(include_rows)) {
      include_rows <- as.integer(include_rows)
      bad <- include_rows[include_rows < 1L | include_rows > nrow(x)]
      if (length(bad) > 0L) {
        stop(
          "The following `include_rows` positions are out of range [1, ", nrow(x), "]: ",
          paste(bad, collapse = ", "), ".", call. = FALSE
        )
      }
      x <- x[include_rows, , drop = FALSE]
    } else {
      stop("`include_rows` must be a character or integer vector.", call. = FALSE)
    }
    if (nrow(x) == 0L) stop("`include_rows` selection resulted in zero rows.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # 7.  Subset columns - keep y always, only subset predictors
  # ---------------------------------------------------------------------------
  all_cols <- colnames(x)

  if (!is.null(include_cols)) {
    if (is.character(include_cols)) {
      bad <- setdiff(include_cols, all_cols)
      if (length(bad) > 0L) {
        stop(
          "The following `include_cols` names are not columns in `x`: ",
          paste(bad, collapse = ", "), ".", call. = FALSE
        )
      }
      pred_cols <- setdiff(include_cols, y)
    } else if (is.numeric(include_cols)) {
      include_cols <- as.integer(include_cols)
      bad <- include_cols[include_cols < 1L | include_cols > length(all_cols)]
      if (length(bad) > 0L) {
        stop(
          "The following `include_cols` positions are out of range [1, ",
          length(all_cols), "]: ", paste(bad, collapse = ", "), ".", call. = FALSE
        )
      }
      pred_cols <- setdiff(all_cols[include_cols], y)
    } else {
      stop("`include_cols` must be a character or integer vector.", call. = FALSE)
    }
  } else {
    pred_cols <- setdiff(all_cols, c(y, colnames(metadata)))
  }

  if (length(pred_cols) == 0L) {
    warning("No predictor columns remain for analysis.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # 8.  Extract and process the response column
  # ---------------------------------------------------------------------------
  response_raw <- x[[y]]

  ## -- 8a. Apply `remove` ----------------------------------------------------
  if (!is.null(remove)) {
    if (!is.vector(remove) && !is.list(remove)) {
      stop("`remove` must be a vector or list of values to exclude from `y`.", call. = FALSE)
    }
    remove_vals <- unlist(remove)
    keep_idx    <- !(response_raw %in% remove_vals)
    if (sum(keep_idx) == 0L) {
      stop(
        "After applying `remove`, no rows remain. ",
        "Check that the values in `remove` are a proper subset of those in `y`.",
        call. = FALSE
      )
    }
    x            <- x[keep_idx, , drop = FALSE]
    response_raw <- x[[y]]
  }

  ## -- 8b. Determine unique levels / values -----------------------------------
  is_numeric_y <- is.numeric(response_raw)

  if (is_numeric_y) {
    uniq_vals <- sort(unique(response_raw[!is.na(response_raw)]))
    ## Detect 0/1 coding
    if (!all(uniq_vals %in% c(0, 1))) {
      stop(
        "When `y` is numeric it must contain only 0 (control) and 1 (case) after removal. ",
        "Found values: ", paste(uniq_vals, collapse = ", "), ". ",
        "Use `remove` to exclude unwanted levels, or re-code your variable.", call. = FALSE
      )
    }
    if (length(uniq_vals) < 2L) {
      stop(
        "After applying `remove`, `y` (numeric) contains only one distinct value (",
        uniq_vals, "). Two values (0 and 1) are required.", call. = FALSE
      )
    }
    response <- response_raw
    ctrl_label <- "0"
    case_label <- "1"

  } else {
    ## Categorical path
    response_char <- as.character(response_raw)
    uniq_levels   <- sort(unique(response_char[!is.na(response_char)]))

    ## Silent conversion if the two levels are literally "0" and "1"
    if (setequal(uniq_levels, c("0", "1"))) {
      warning(
        "`y` appears to encode 0/1 as a character/factor. Converting to numeric. ",
        "0 = control, 1 = case.", call. = FALSE
      )
      response   <- as.numeric(response_char)
      ctrl_label <- "0"
      case_label <- "1"
      is_numeric_y <- TRUE
    } else {
      if (length(uniq_levels) != 2L) {
        stop(
          "After applying `remove`, `y` has ", length(uniq_levels),
          " level(s): ", paste(uniq_levels, collapse = ", "), ". ",
          "Exactly 2 levels are required. Use `remove` to eliminate unwanted categories.",
          call. = FALSE
        )
      }
      ## Assign control / case
      if (!is.null(set_control)) {
        if (!is.character(set_control) || length(set_control) != 1L) {
          stop("`set_control` must be a single character string.", call. = FALSE)
        }
        if (!set_control %in% uniq_levels) {
          stop(
            "`set_control` = \"", set_control,
            "\" is not one of the two remaining levels in `y`: ",
            paste(uniq_levels, collapse = ", "), ".", call. = FALSE
          )
        }
        ctrl_label <- set_control
        case_label <- setdiff(uniq_levels, set_control)
      } else {
        ctrl_label <- uniq_levels[1L]
        case_label <- uniq_levels[2L]
        message(
          "No `set_control` specified. Treating \"", ctrl_label,
          "\" as control and \"", case_label, "\" as case."
        )
      }
      response <- ifelse(response_char == case_label, 1L, 0L)
    }
  }

  ## -- 8c. Final NA check on response ----------------------------------------
  na_resp <- sum(is.na(response))
  if (na_resp > 0L) {
    warning(
      na_resp, " NA value(s) found in `y` after processing. ",
      "Rows with NA in `y` will be excluded from each ROC analysis.", call. = FALSE
    )
  }

  n_cases    <- sum(response == 1L, na.rm = TRUE)
  n_controls <- sum(response == 0L, na.rm = TRUE)

  if (n_cases == 0L)    stop("No cases (value = 1) remain in `y`. Check `remove` and `y`.", call. = FALSE)
  if (n_controls == 0L) stop("No controls (value = 0) remain in `y`. Check `remove` and `y`.", call. = FALSE)

  # ---------------------------------------------------------------------------
  # 9.  Validate `plot` argument
  # ---------------------------------------------------------------------------
  .parse_plot_arg <- function(plot_arg) {
    ## Returns a list: list(mode = "none"|"all"|"separate",
    ##                      filter_type = "none"|"top_n"|"auc_thresh",
    ##                      filter_val  = NA_real_)
    valid_modes <- c("none", "all", "separate")

    if (is.character(plot_arg) && length(plot_arg) == 1L) {
      plot_arg <- match.arg(plot_arg, choices = valid_modes)
      return(list(mode = plot_arg, filter_type = "none", filter_val = NA_real_))
    }

    if (is.numeric(plot_arg) && length(plot_arg) == 1L) {
      if (plot_arg >= 1) {
        n <- as.integer(plot_arg)
        if (n < 1L) stop("`plot` integer value must be >= 1.", call. = FALSE)
        return(list(mode = "all", filter_type = "top_n", filter_val = n))
      } else if (plot_arg >= 0 && plot_arg < 1) {
        return(list(mode = "all", filter_type = "auc_thresh", filter_val = plot_arg))
      } else {
        stop("`plot` numeric must be >= 0.", call. = FALSE)
      }
    }

    ## vector case: c("all"|"separate", numeric)
    if ((is.character(plot_arg) || is.list(plot_arg)) || length(plot_arg) == 2L) {
      pv <- unlist(plot_arg)
      str_part <- pv[!suppressWarnings(is.na(as.numeric(pv)))]
      num_part <- suppressWarnings(as.numeric(pv[!pv %in% valid_modes]))
      str_part <- pv[pv %in% valid_modes]

      if (length(str_part) != 1L || length(num_part) != 1L) {
        stop(
          "`plot` as a vector must be of the form c(\"all\", n) or c(\"separate\", n) ",
          "where n is an integer >= 1 or a numeric in [0, 1).", call. = FALSE
        )
      }
      mode <- match.arg(str_part, choices = c("all", "separate"))
      nval <- num_part
      if (nval >= 1) {
        return(list(mode = mode, filter_type = "top_n",     filter_val = as.integer(nval)))
      } else if (nval >= 0 && nval < 1) {
        return(list(mode = mode, filter_type = "auc_thresh", filter_val = nval))
      } else {
        stop("Numeric element in `plot` must be >= 0.", call. = FALSE)
      }
    }

    stop(
      "Unrecognised `plot` argument. See ?run_auc for valid options.",
      call. = FALSE
    )
  }

  plot_spec <- tryCatch(
    .parse_plot_arg(plot),
    error = function(e) stop(conditionMessage(e), call. = FALSE)
  )

  # ---------------------------------------------------------------------------
  # 10.  Validate theme
  # ---------------------------------------------------------------------------
  valid_themes <- c("nature", "minimal", "bw", "classic", "plos", "gray", "light", "dark")
  if (!is.character(theme) || length(theme) != 1L || !theme %in% valid_themes) {
    stop(
      "`theme` must be one of: ", paste(valid_themes, collapse = ", "), ".",
      call. = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # 11.  Validate ncol / nrow
  # ---------------------------------------------------------------------------
  .check_int_null <- function(val, name) {
    if (is.null(val)) return(invisible(NULL))
    if (!is.numeric(val) || length(val) != 1L || is.na(val) || val < 1L) {
      stop("`", name, "` must be a single positive integer or NULL.", call. = FALSE)
    }
  }
  .check_int_null(ncol, "ncol")
  .check_int_null(nrow, "nrow")

  # ---------------------------------------------------------------------------
  # 12.  Core ROC computation loop
  # ---------------------------------------------------------------------------
  extra_args <- list(...)

  ## Helper: build a safe pROC::roc call, suppressing its internal messages.
  ## We filter extra_args against the formals of the exported pROC::roc
  ## generic - NOT pROC::roc.default, which is not exported and cannot be
  ## introspected reliably across pROC versions.
  .roc_formal_names <- tryCatch(
    names(formals(pROC::roc)),
    error = function(e) character(0L)
  )

  .safe_roc <- function(resp, pred, dir) {
    roc_args <- c(
      list(response  = resp,
           predictor = pred,
           direction = dir,
           levels    = c(0, 1),
           quiet     = TRUE),
      extra_args[names(extra_args) %in% .roc_formal_names]
    )
    suppressMessages(do.call(pROC::roc, roc_args))
  }

  roc_list   <- vector("list", length(pred_cols))
  names(roc_list) <- pred_cols

  auc_vec    <- numeric(length(pred_cols))
  ci_lower   <- rep(NA_real_, length(pred_cols))
  ci_upper   <- rep(NA_real_, length(pred_cols))
  dir_used   <- character(length(pred_cols))
  ncase_vec  <- nctrl_vec <- rep(NA_integer_, length(pred_cols))
  
  # Performance metrics matrices (computed if compute_performance_metrics = TRUE)
  if (compute_performance_metrics) {
    sens_vec   <- rep(NA_real_, length(pred_cols))
    spec_vec   <- rep(NA_real_, length(pred_cols))
    ppv_vec    <- rep(NA_real_, length(pred_cols))
    npv_vec    <- rep(NA_real_, length(pred_cols))
    acc_vec    <- rep(NA_real_, length(pred_cols))
    youden_vec <- rep(NA_real_, length(pred_cols))
    threshold_vec <- rep(NA_real_, length(pred_cols))
  }

  for (i in seq_along(pred_cols)) {
    col_nm  <- pred_cols[i]
    pred_i  <- x[[col_nm]]

    if (!is.numeric(pred_i)) {
      warning(
        "Column \"", col_nm, "\" is not numeric and will be skipped.",
        call. = FALSE
      )
      auc_vec[i]  <- NA_real_
      dir_used[i] <- NA_character_
      next
    }

    valid_idx <- !is.na(response) & !is.na(pred_i)
    if (sum(valid_idx) < 2L) {
      warning(
        "Column \"", col_nm,
        "\" has fewer than 2 complete observations and will be skipped.",
        call. = FALSE
      )
      auc_vec[i]  <- NA_real_
      dir_used[i] <- NA_character_
      next
    }

    roc_i <- tryCatch(
      .safe_roc(response[valid_idx], pred_i[valid_idx], direction),
      error = function(e) {
        warning("pROC::roc() failed for \"", col_nm, "\": ", conditionMessage(e),
                call. = FALSE)
        NULL
      }
    )

    if (is.null(roc_i)) {
      auc_vec[i]  <- NA_real_
      dir_used[i] <- NA_character_
      next
    }

    roc_list[[i]] <- roc_i
    dir_used[i]   <- as.character(roc_i$direction)
    ncase_vec[i]  <- length(roc_i$cases)
    nctrl_vec[i]  <- length(roc_i$controls)

    auc_vec[i] <- as.numeric(.auc(roc_i))

    if (compute_ci) {
      ci_args <- c(
        list(roc_i, conf.level = ci_level),
        extra_args[names(extra_args) %in% names(formals(pROC::ci.auc))]
      )
      ci_i <- tryCatch(
        suppressMessages(do.call(.ci, ci_args)),
        error = function(e) {
          warning("pROC::ci() failed for \"", col_nm, "\": ", conditionMessage(e),
                  call. = FALSE)
          NULL
        }
      )
      if (!is.null(ci_i)) {
        ci_lower[i] <- as.numeric(ci_i)[1L]
        ci_upper[i] <- as.numeric(ci_i)[3L]
      }
    }
    
    # Compute performance metrics at optimal threshold (Youden's index)
    if (compute_performance_metrics && !is.null(roc_i)) {
      # Youden's index: J = sensitivity + specificity - 1
      youden_idx <- roc_i$sensitivities + roc_i$specificities - 1
      optimal_pos <- which.max(youden_idx)
      
      if (length(optimal_pos) > 0L) {
        sens_vec[i] <- roc_i$sensitivities[optimal_pos]
        spec_vec[i] <- roc_i$specificities[optimal_pos]
        youden_vec[i] <- youden_idx[optimal_pos]
        
        # Get the threshold at optimal point
        threshold_vec[i] <- roc_i$thresholds[optimal_pos]
        
        # PPV and NPV at the proportion of cases among this predictor's complete rows
        # PPV = TP / (TP + FP) = sensitivity * prevalence / (sensitivity * prevalence + (1 - specificity) * (1 - prevalence))
        # NPV = TN / (TN + FN) = specificity * (1 - prevalence) / (specificity * (1 - prevalence) + (1 - sensitivity) * prevalence)
        prevalence <- ncase_vec[i] / (ncase_vec[i] + nctrl_vec[i])
        
        sens <- sens_vec[i]
        spec <- spec_vec[i]
        
        ppv_vec[i] <- (sens * prevalence) / (sens * prevalence + (1 - spec) * (1 - prevalence))
        npv_vec[i] <- (spec * (1 - prevalence)) / (spec * (1 - prevalence) + (1 - sens) * prevalence)
        
        # Accuracy = (TP + TN) / (TP + TN + FP + FN) = sensitivity * prevalence + specificity * (1 - prevalence)
        acc_vec[i] <- sens * prevalence + spec * (1 - prevalence)
      }
    }
  }

  # ---------------------------------------------------------------------------
  # 13.  Build AUC summary table
  # ---------------------------------------------------------------------------
  if (length(pred_cols) == 0L) {
    # If no predictors, return an empty data frame with the correct structure
    auc_table <- data.frame(
      predictor  = character(0),
      auc        = numeric(0),
      ci_lower   = numeric(0),
      ci_upper   = numeric(0),
      ci_level   = numeric(0),
      direction  = character(0),
      n_cases    = numeric(0),
      n_controls = numeric(0),
      stringsAsFactors = FALSE
    )
    auc_table <- .add_auc_interpretation(auc_table)
  } else {
    auc_table <- data.frame(
      predictor  = pred_cols,
      auc        = auc_vec,
      ci_lower   = ci_lower,
      ci_upper   = ci_upper,
      ci_level   = ci_level,
      direction  = dir_used,
      n_cases    = ncase_vec,
      n_controls = nctrl_vec,
      stringsAsFactors = FALSE
    )
    auc_table <- .add_auc_interpretation(auc_table)

    # Effect size (95% CI) + magnitude from run_diff, if supplied
    es <- .get_diff_es(diff_obj)
    if (!is.null(es)) {
      idx <- match(auc_table$predictor, es$feature)
      auc_table[["ES (95% CI)"]]  <- es[["ES (95% CI)"]][idx]
      auc_table[["ES_magnitude"]] <- es[["ES_magnitude"]][idx]
    }

    # Add performance metrics if computed
    if (compute_performance_metrics) {
      auc_table$sensitivity <- sens_vec
      auc_table$specificity <- spec_vec
      auc_table$ppv <- ppv_vec
      auc_table$npv <- npv_vec
      auc_table$accuracy <- acc_vec
      auc_table$youden_index <- youden_vec
      auc_table$optimal_threshold <- threshold_vec
    }
  }

  # ---------------------------------------------------------------------------
  # 13b. Paired DeLong tests between the predictors' AUCs
  # ---------------------------------------------------------------------------
  # simplified: every pair, k(k - 1)/2 tests for k predictors; with many,
  # choose a few with include_cols
  comparisons <- NULL
  ok <- pred_cols[!vapply(roc_list, is.null, logical(1L))]
  if (compare && length(ok) >= 2L) {
    comparisons <- do.call(rbind, lapply(utils::combn(ok, 2L, simplify = FALSE), function(pr) {
      v  <- !is.na(response) & stats::complete.cases(x[pr])
      # Same rows and the same direction as each predictor's own curve
      r  <- lapply(pr, function(p) .safe_roc(response[v], x[[p]][v], roc_list[[p]]$direction))
      tt <- tryCatch(pROC::roc.test(r[[1L]], r[[2L]], method = "delong", paired = TRUE,
                                    conf.level = ci_level),
                     error = function(e) NULL)
      a  <- vapply(r, function(o) as.numeric(o$auc), numeric(1L))
      ci <- if (is.null(tt$conf.int)) c(NA_real_, NA_real_) else as.numeric(tt$conf.int)
      data.frame(Comparison = paste(pr, collapse = " vs "), N = sum(v),
                 `AUC 1` = a[1L], `AUC 2` = a[2L], Difference = a[1L] - a[2L],
                 lower = ci[1L], upper = ci[2L],
                 z = if (is.null(tt)) NA_real_ else unname(tt$statistic),
                 `p-value` = if (is.null(tt)) NA_real_ else tt$p.value, check.names = FALSE)
    }))
    names(comparisons)[6:7] <- paste(sprintf("%g%%", ci_level * 100), c("CI lower", "CI upper"))
    comparisons[["Adjusted p-value"]] <- stats::p.adjust(comparisons[["p-value"]], method = p_adjust_method)
    comparisons$Significance <- .sig_stars(comparisons[["Adjusted p-value"]])
    rownames(comparisons) <- NULL
  }

  # ---------------------------------------------------------------------------
  # 14.  AUC label formatter (smart decimal / sci-notation)
  # ---------------------------------------------------------------------------
  .fmt_auc_val <- function(val) {
    if (is.na(val)) return(NA_character_)
    if (val == 1)   return("1.00")          # exact 1 -> always "1.00"
    for (dp in 2L:5L) {
      fmt_val <- formatC(val, digits = dp, format = "f")
      if (as.numeric(fmt_val) < 1) return(fmt_val)
    }
    formatC(val, digits = 2L, format = "e")
  }

  .fmt_auc_label <- function(auc_v, lo_v, hi_v) {
    paste0(.fmt_auc_val(auc_v), " (", .fmt_auc_val(lo_v), "-", .fmt_auc_val(hi_v), ")")
  }

  # ---------------------------------------------------------------------------
  # 15.  Colour-blind-friendly palette (Okabe-Ito, 8 colours)
  # ---------------------------------------------------------------------------
  okabe_ito <- c(
    "#E69F00", "#56B4E9", "#009E73", "#0072B2",
    "#D55E00", "#CC79A7", "#000000", "#F0E442"
  )

  .get_palette <- function(n) {
    if (n <= length(okabe_ito)) return(okabe_ito[seq_len(n)])
    ## Recycle with a warning
    warning(
      "More predictors than palette colours (", length(okabe_ito),
      "). Colours will be recycled.", call. = FALSE
    )
    rep_len(okabe_ito, n)
  }

  # ---------------------------------------------------------------------------
  # 16.  ggplot2 theme builder
  # ---------------------------------------------------------------------------
  plot_theme <- .ponder_theme(theme, sizes, font_family, x_angle, y_angle) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(hjust = 0),
      plot.subtitle = ggplot2::element_text(hjust = 0)
    )

  # ---------------------------------------------------------------------------
  # 17.  Determine which predictors to plot
  # ---------------------------------------------------------------------------
  plots_out <- NULL

  if (plot_spec$mode != "none") {

    ## Complete-case AUC table for plotting decisions
    valid_auc <- auc_table[!is.na(auc_table$auc), ]

    ## Sort descending by raw AUC
    valid_auc <- valid_auc[order(valid_auc$auc, decreasing = TRUE), ]

    ## Apply filters (operate on the already-sorted table)
    plot_pred_cols <- if (plot_spec$filter_type == "top_n") {
      utils::head(valid_auc$predictor, plot_spec$filter_val)
    } else if (plot_spec$filter_type == "auc_thresh") {
      valid_auc$predictor[valid_auc$auc >= plot_spec$filter_val]
    } else {
      valid_auc$predictor        # already sorted descending
    }

    if (length(plot_pred_cols) == 0L) {
      warning("No predictors satisfy the plot filter criteria. No plots will be produced.",
              call. = FALSE)
      plot_spec$mode <- "none"
    }
  }

  # ---------------------------------------------------------------------------
  # 18.  Build ROC data frames for ggplot
  # ---------------------------------------------------------------------------
  if (plot_spec$mode != "none") {
    x_lbl <- if (!is.null(xlab)) xlab else "1 - Specificity (False Positive Rate)"
    y_lbl <- if (!is.null(ylab)) ylab else "Sensitivity (True Positive Rate)"

    ## Gather per-predictor curve data in the sorted order established above.
    curve_data_list <- lapply(plot_pred_cols, function(col_nm) {
      roc_obj <- roc_list[[col_nm]]
      if (is.null(roc_obj)) return(NULL)
      data.frame(
        fpr = 1 - roc_obj$specificities,
        tpr = roc_obj$sensitivities,
        stringsAsFactors = FALSE
      )
    })
    names(curve_data_list) <- plot_pred_cols
    curve_data_list        <- Filter(Negate(is.null), curve_data_list)
    # Re-apply sorted order after NULL removal (Filter does not guarantee order)
    curve_data_list <- curve_data_list[
      intersect(plot_pred_cols, names(curve_data_list))
    ]

    ## Validate plot_title length for separate mode
    if (plot_spec$mode == "separate" && !is.null(plot_title)) {
      if (length(plot_title) != length(plot_pred_cols)) {
        stop(
          "When `plot = \"separate\"`, `plot_title` must have the same length as the number ",
          "of predictors being plotted (", length(plot_pred_cols), "). ",
          "Supplied: ", length(plot_title), " title(s).", call. = FALSE
        )
      }
    }

    pal <- .get_palette(length(curve_data_list))

    ## Helper: build AUC label for legend
    .auc_lbl <- function(col_nm) {
      row <- auc_table[auc_table$predictor == col_nm, ]
      if (compute_ci && !is.na(row$ci_lower)) {
        .fmt_auc_label(row$auc, row$ci_lower, row$ci_upper)
      } else {
        .fmt_auc_val(row$auc)
      }
    }

    ## Helper: single ROC ggplot (combined or single-predictor)
    .make_roc_plot <- function(df_list, colours, title_str, subtitle_str,
                               legend_title_str, in_legend = TRUE) {
      ## Build name -> AUC label mapping (predictor name is always unique;
      ## two predictors can share the same rounded label string, which would
      ## cause duplicated factor levels if used directly as the colour key).
      lbl_map <- sapply(names(df_list), function(nm) {
        paste0(nm, ": ", .auc_lbl(nm))
      })

      ## Stack curve data; sort each curve by FPR then TPR so geom_line
      ## draws a smooth, non-jagged path (mirrors the perform_AUROC approach).
      all_curves <- do.call(rbind, lapply(names(df_list), function(nm) {
        df <- df_list[[nm]]
        df <- df[order(df$fpr, df$tpr), ]
        df$predictor <- nm          # keep original predictor name as colour key
        df
      }))

      ## Predictor column as an ordered factor so legend order matches AUC rank
      all_curves$predictor <- factor(all_curves$predictor,
                                     levels = names(df_list))

      p <- ggplot2::ggplot(
        all_curves,
        ggplot2::aes(x = fpr, y = tpr,
                     colour = predictor,
                     group  = predictor)
      ) +
        ## Reference line
        ggplot2::geom_abline(
          slope = 1, intercept = 0,
          linetype = "dashed", colour = "grey60", linewidth = linewidth * 0.7
        ) +
        ## ROC curves
        ggplot2::geom_line(linewidth = linewidth) +
        ## Map predictor names -> colours, but show AUC labels in the legend
        ggplot2::scale_colour_manual(
          name   = legend_title_str,
          values = setNames(colours, names(df_list)),
          labels = lbl_map           # display AUC label, key on predictor name
        ) +
        ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::coord_equal() +
        ggplot2::labs(
          title    = title_str,
          subtitle = subtitle_str,
          x        = x_lbl,
          y        = y_lbl
        ) +
        plot_theme

      if (in_legend) {
        ## Bottom-right legend inside plot
        p <- p + ggplot2::theme(
          legend.position        = "inside",
          legend.position.inside = c(0.98, 0.02),
          legend.justification   = c(1, 0),
          legend.background      = ggplot2::element_rect(fill = "white",
                                                          colour = "grey80",
                                                          linewidth = 0.4),
          legend.key             = ggplot2::element_blank(),
          legend.margin          = ggplot2::margin(4, 6, 4, 6)
        )
        if (!is.null(ncol) || !is.null(nrow)) {
          guide_args <- list(ncol = ncol, nrow = nrow)
          guide_args <- Filter(Negate(is.null), guide_args)
          p <- p + ggplot2::guides(
            colour = do.call(ggplot2::guide_legend, guide_args)
          )
        }
      } else {
        p <- p + ggplot2::theme(legend.position = "none")
      }

      p
    }

    # -------------------------------------------------------------------------
    # 19.  Produce plots according to mode
    # -------------------------------------------------------------------------
    plots_out <- list()
    legend_title_str <- plot_legend %||%
      if (compute_ci) sprintf("AUC (%g%% CI)", ci_level * 100) else "AUC"

    if (plot_spec$mode == "all") {
      title_str <- if (!is.null(plot_title)) plot_title[1L] else "ROC Curve"
      p_all <- .make_roc_plot(
        df_list          = curve_data_list,
        colours          = pal,
        title_str        = title_str,
        subtitle_str     = plot_subtitle,
        legend_title_str = legend_title_str,
        in_legend        = TRUE
      )
      plots_out[["combined"]] <- p_all

    } else if (plot_spec$mode == "separate") {
      for (j in seq_along(curve_data_list)) {
        col_nm   <- names(curve_data_list)[j]
        t_str    <- if (!is.null(plot_title)) {
          plot_title[j]
        } else {
          paste0("ROC Curve for ", col_nm)
        }
        p_sep <- .make_roc_plot(
          df_list          = curve_data_list[j],
          colours          = pal[j],
          title_str        = t_str,
          subtitle_str     = plot_subtitle,
          legend_title_str = legend_title_str,
          in_legend        = FALSE
        )

        ## Build the in-plot AUC annotation label for this predictor
        row_i     <- auc_table[auc_table$predictor == col_nm, ]
        auc_label <- if (compute_ci && !is.na(row_i$ci_lower)) {
          .fmt_auc_label(row_i$auc, row_i$ci_lower, row_i$ci_upper)
        } else if (!is.na(row_i$auc)) {
          .fmt_auc_val(row_i$auc)
        } else {
          NULL
        }

        if (!is.null(auc_label)) {
          ## legend_title_str (e.g. "AUC (95% CI)") as a bold header,
          ## then the value on the next line - placed at bottom-right
          ## using annotation_custom + a ggplot2 text grob so that the
          ## position is in data coordinates (0-1 on both axes).
          ann_label <- paste0(legend_title_str, "\n", auc_label)
          p_sep <- p_sep +
            ggplot2::annotate(
              geom     = "label",
              x        = 0.98,
              y        = 0.04,
              label    = ann_label,
              hjust    = 1,
              vjust    = 0,
              size     = .pt_to_mm(sizes$legend),
              fill     = "white",
              colour   = "grey20"
            )
        }

        plots_out[[col_nm]] <- p_sep
      }
    }
  }

  # ---------------------------------------------------------------------------
  # 20.  Assemble return value
  # ---------------------------------------------------------------------------
  # Report-ready headers
  ci_pct <- sprintf("%g%%", ci_level * 100)
  auc_table$ci_level <- NULL
  header <- c(predictor = "Predictor", auc = "AUC",
              ci_lower = paste(ci_pct, "CI lower"), ci_upper = paste(ci_pct, "CI upper"),
              auc_interpretation = "Interpretation", direction = "Direction",
              n_cases = "Cases", n_controls = "Controls",
              ES_magnitude = "Magnitude", sensitivity = "Sensitivity",
              specificity = "Specificity", ppv = "PPV", npv = "NPV",
              accuracy = "Accuracy", youden_index = "Youden index",
              optimal_threshold = "Optimal cutoff")
  hit <- names(auc_table) %in% names(header)
  names(auc_table)[hit] <- header[names(auc_table)[hit]]

  result <- list(
    roc_list  = roc_list,
    auc_table = auc_table,
    comparisons = comparisons,
    plots     = plots_out,
    n_cases    = n_cases,
    n_controls = n_controls,
    params    = list(
      y                  = y,
      remove             = remove,
      metadata           = metadata,
      set_control        = if (!is_numeric_y) ctrl_label else NULL,
      include_cols       = include_cols,
      include_rows       = include_rows,
      direction          = direction,
      compute_ci         = compute_ci,
      ci_level           = ci_level,
      compute_performance_metrics = compute_performance_metrics,
      plot               = plot,
      theme              = theme,
      min_vip            = min_vip,
      up                 = up,
      down               = down,
      p_value            = p_value,
      compare            = compare,
      p_adjust_method    = p_adjust_method,
      call               = match.call()
    )
  )

  class(result) <- c("run_auc", "list")

  result
}


# Conventional AUC labels (a convention, not a rule); inserted after `ci_upper`
.add_auc_interpretation <- function(tbl) {
  a <- tbl$auc
  lab <- ifelse(is.na(a), NA_character_,
         ifelse(a < 0.5, "Worse than chance",
         ifelse(a == 0.5, "No discrimination",
         ifelse(a < 0.7, "Poor",
         ifelse(a < 0.8, "Acceptable",
         ifelse(a < 0.9, "Excellent", "Outstanding"))))))
  tbl$auc_interpretation <- lab
  rest <- setdiff(names(tbl), "auc_interpretation")
  tbl[, append(rest, "auc_interpretation", after = match("ci_upper", rest)), drop = FALSE]
}


# =============================================================================
#  S3 print method
# =============================================================================

#' @title Print Method for \code{run_auc} Objects
#'
#' @description Compact summary of a \code{\link{run_auc}} result.
#'
#' @param x An object from \code{"run_auc"}.
#' @param ... Ignored.
#'
#' @return Invisibly returns \code{x}.
#'
#' @author John Lennon L. Calorio
#' @export
print.run_auc <- function(x, ...) {
  cat("-- run_auc results -----------------------------------------\n")

  # Get counts from the result object
  n_cases    <- if (!is.null(x$n_cases)) x$n_cases else 0
  n_controls <- if (!is.null(x$n_controls)) x$n_controls else 0

  cat(sprintf(
    "  Response : %s  |  Cases: %d  |  Controls: %d\n",
    x$params$y, n_cases, n_controls
  ))
  
  if (!is.null(x$params$set_control)) {
    cat(sprintf("  Control  : \"%s\"\n", x$params$set_control))
  }
  
  cat(sprintf(
    "  CI level : %.0f%%   |  Direction: %s\n",
    x$params$ci_level * 100, x$params$direction
  ))

  tbl <- x$auc_table
  if (nrow(tbl) > 0) {
    cat("\n  AUC Table:\n")
    num <- vapply(tbl, is.numeric, logical(1L))
    tbl[num] <- lapply(tbl[num], round, 4)
    print(tbl, row.names = FALSE)
  } else {
    cat("\n  Status: No features passed the filtering criteria.\n")
  }

  if (!is.null(x$comparisons)) {
    cat(sprintf("\n  Paired DeLong comparisons (%s-adjusted):\n", x$params$p_adjust_method))
    cmp <- x$comparisons
    num <- vapply(cmp, is.numeric, logical(1L))
    cmp[num] <- lapply(cmp[num], round, 4)
    print(cmp, row.names = FALSE)
  }

  if (!is.null(x$plots) && length(x$plots) > 0L) {
    cat(sprintf("\n  Plots stored: %s\n", paste(names(x$plots), collapse = ", ")))
  }
  invisible(x)
}
