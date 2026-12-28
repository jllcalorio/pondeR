#' Performs Descriptive Statistics on a Dataframe
#'
#' @description
#' Generates a comprehensive descriptive statistics table from a given
#' dataframe, optionally stratified by a categorical variable. Provides
#' customisable summaries for both continuous and categorical variables,
#' including control over rounding, missing data reporting, labelling,
#' formatting, and table aesthetics. The output is a publication-ready
#' \code{gtsummary} / \code{gt} table.
#'
#' When \code{add_inferential_pvalues = TRUE}, p-values are computed
#' \emph{outside} \code{gtsummary} using \code{\link{run_diff}} (for
#' continuous variables) and \code{\link{run_assoc}} (for categorical
#' variables), then injected into the table. Each p-value cell carries a
#' letter superscript identifying the exact test used; a legend is appended
#' as table footnotes. Variables for which a p-value could not be computed
#' are shown as a dash marked with a dagger and a corresponding footnote.
#'
#' @param x Dataframe. The input dataframe.
#' @param summarize_what Character vector. Column names to include in the
#'   analysis. When \code{NULL} (default), all columns except those named in
#'   \code{split_by} and \code{strata_by} are included.
#' @param split_by String. A column name in \code{x} (must be categorical with
#'   at least 2 unique levels) by which to stratify the table. Required when
#'   \code{add_inferential_pvalues = TRUE}. Default is \code{NULL}.
#' @param filter Optional character vector of levels in \code{split_by} to 
#'   exclude from the analysis. If \code{x} is a \code{run_DIpreprocess} 
#'   object, defaults to the identified QC types.
#' @param split_by_header String. Display header for the \code{split_by}
#'   variable. Defaults to the value of \code{split_by}.
#' @param strata_by String. A column name in \code{x} (must be categorical
#'   with at least 2 unique levels) by which to stratify \emph{before}
#'   \code{split_by}. Cannot be combined with
#'   \code{add_inferential_pvalues = TRUE}. Default is \code{NULL}.
#' @param subgroup String or \code{NULL}. A column name in \code{x} (must be
#'   categorical) for subgroup analysis. When provided, the function computes
#'   separate summary tables for each unique value in the column and returns
#'   a list of tables. Cannot be the same column as \code{split_by} or
#'   \code{strata_by}. Default is \code{NULL}.
#' @param rename_variables List. Formulas of the form
#'   \code{list("original" ~ "new", ...)} used to relabel variables in the
#'   table.
#' @param combine_categories Named list of named lists. Used to combine levels 
#'   of categorical variables. The top-level names correspond to column names in 
#'   \code{x}. Each column's value is a named list where the names are the new 
#'   category labels and the values are character vectors of original levels to 
#'   combine. If a column is not categorical by default, it must be listed in 
#'   \code{force_categorical} first. Defaults to \code{NULL}. See examples for usage.
#' @param continuous_statistics String. Summary statistic(s) for continuous
#'   variables. One of: \code{"meanSD"}, \code{"meanSD2"},
#'   \code{"medianIQR"}, \code{"mean"}, \code{"sd"}, \code{"median"},
#'   \code{"p0"}, \code{"p25"}, \code{"p50"}, \code{"p75"}, \code{"p100"},
#'   \code{"IQR"}. Default is \code{"meanSD"}.
#' @param categorical_statistics String. Summary statistic(s) for categorical
#'   variables. One of: \code{"n_percent"}, \code{"n"}, \code{"percent"}.
#'   Default is \code{"n_percent"}.
#' @param force_continuous Character vector. Column names to treat as
#'   continuous regardless of their storage type. The same coercion is applied
#'   before passing data to \code{\link{run_diff}}.
#' @param force_categorical Character vector. Column names to treat as
#'   categorical regardless of their storage type. The same coercion is
#'   applied before passing data to \code{\link{run_assoc}}.
#' @param n_digits_continuous Numeric vector \code{c(d1, d2)} or
#'   \code{"dynamic"}. Number of decimal places for the first and subsequent
#'   numeric tokens in continuous summary cells (e.g., mean and SD). Default
#'   is \code{c(2, 2)}.
#' @param n_digits_categorical Numeric vector \code{c(d1, d2)} or
#'   \code{"dynamic"}. Decimal places for count and percentage in categorical
#'   summary cells. Default is \code{c(0, 2)}.
#' @param zero_as_exp Logical. When \code{TRUE} (default), continuous summary
#'   tokens that round to \code{0} at the requested precision but are
#'   genuinely non-zero are displayed in scientific notation (e.g.,
#'   \code{1.00e-3}).
#' @param display_missing String. How to report missing values:
#'   \code{"ifany"} (default), \code{"no"}, or \code{"always"}.
#' @param missing_text String. Label for missing-value rows. Default is
#'   \code{"No data/missing"}.
#' @param missing_stat String. Format for missing-value counts: one of
#'   \code{"n_percent"} (default), \code{"n"}, \code{"percent"}.
#' @param include_missing_in_splits Logical. If \code{TRUE},
#'   missing values in \code{split_by} / \code{strata_by} columns are kept as
#'   an explicit level. Defaults to \code{FALSE}.
#' @param sort_categorical_variables_by String. Level ordering for categorical
#'   variables: \code{"alphanumeric"} (default) or \code{"frequency"}.
#' @param calc_percent_by String. Percentage base for categorical variables:
#'   \code{"column"} (default), \code{"row"}, \code{"cell"}, or \code{"total"}.
#'   \code{"total"} calculates percentages based on the total number of samples, study participants, or simply number of rows in `x`.
#' @param calc_col_percent_using String. Denominator when
#'   \code{calc_percent_by = "column"}: \code{"n_valid_in_column"} (default)
#'   or \code{"n_in_column"}.
#' @param include_missing_in_denom Logical. Only applies when
#'   \code{calc_percent_by = "column"}. Controls whether missing observations
#'   are included in the percentage denominator for categorical levels.
#'   When \code{FALSE} (default), non-missing level percentages are calculated
#'   using only the valid (non-missing) observations as the denominator, while
#'   the "No data/missing" row uses the total group N. When \code{TRUE}, all
#'   level percentages - including the missing row - are calculated using the
#'   total group N (i.e., missing observations count toward the denominator).
#'   For example, with 2 Normocardia, 2 Tachycardia, and 41 missing (N = 45):
#'   \code{FALSE} gives 50%, 50%, 91.11%; \code{TRUE} gives 4.44%, 4.44%,
#'   91.11%. Defaults to \code{FALSE}.
#' @param add_inferential_pvalues Logical. If \code{TRUE}, p-values are
#'   computed via \code{\link{run_diff}} (continuous variables) and
#'   \code{\link{run_assoc}} (categorical variables) and injected into the
#'   table. Requires \code{split_by} to be non-\code{NULL} and
#'   \code{strata_by} to be \code{NULL}. Default is \code{FALSE}.
#' @param test_type_continuous String. Test strategy forwarded to
#'   \code{\link{run_diff}} when \code{add_inferential_pvalues = TRUE}. One
#'   of \code{"auto"} (default), \code{"parametric"}, or
#'   \code{"nonparametric"}. See \code{\link{run_diff}} for details.
#' @param test_type_categorical String. Test strategy forwarded to
#'   \code{\link{run_assoc}} when \code{add_inferential_pvalues = TRUE}. One
#'   of \code{"auto"} (default), \code{"chisq"}, or \code{"fisher"}. See
#'   \code{\link{run_assoc}} for details.
#' @param paired Logical. If \code{TRUE}, paired tests are used when computing
#'   p-values: the paired t or Wilcoxon signed-rank test (\code{\link{run_diff}})
#'   and McNemar's test (\code{\link{run_assoc}}). \code{split_by} must then
#'   have two levels, with one row per subject in each, in the same subject
#'   order: the k-th row of one level is paired with the k-th row of the
#'   other, and a pair with a missing value is dropped. Note that the
#'   descriptive statistics shown in the table body are always unpaired
#'   summaries. Default is \code{FALSE}.
#' @param n_digits_pvalues Numeric or \code{NULL}. Decimal places for
#'   displayed p-values. Default is \code{3}. Set to \code{NULL} for
#'   automatic formatting (up to 3 d.p. when \eqn{p < 0.10}, otherwise 1
#'   d.p.).
#' @param bold_significant_pvalues Logical. If \code{TRUE} (default), p-values
#'   below \code{bold_significant_pvalues_at} are bolded.
#' @param bold_significant_pvalues_at Numeric. Significance threshold for
#'   bolding. Default is \code{0.05}.
#' @param mark_posthoc_significance Logical. Only takes effect when
#'   \code{add_inferential_pvalues = TRUE}. When \code{TRUE}, performs
#'   post-hoc testing for variables whose omnibus p-value is below
#'   \code{bold_significant_pvalues_at} and marks the significant summary
#'   cells with numeric superscripts (numbering starts at 2 for each
#'   variable, as 1 is the summary-statistic footnote). For continuous variables with \eqn{>2} groups (ANOVA /
#'   Welch's ANOVA / Kruskal-Wallis), pairwise post-hoc comparisons
#'   (Tukey HSD / Games-Howell / Dunn's test, as already computed by
#'   \code{\link{run_diff}}) mark the two group columns involved in each
#'   significant pair. Not applicable to two-group comparisons (t-test /
#'   Mann-Whitney), which have no post-hoc step. For categorical variables
#'   (Chi-square / Fisher's exact / McNemar's), adjusted standardized
#'   residuals (Z-tests for proportions) are computed per cell of the
#'   level-by-group table; cells with an adjusted p-value below
#'   \code{bold_significant_pvalues_at} are individually marked. This
#'   includes binary variables that \code{gtsummary} collapses to a single
#'   dichotomous row (e.g. Yes/No): the displayed level is identified from
#'   its printed count, and only the ambiguous case of tied counts across
#'   levels is left unmarked. A footnote block lists each numbered
#'   comparison/cell per variable. For two-group categorical variables
#'   (2 x 2 tables) cell-level post-hoc is skipped, since the cells mirror
#'   the omnibus test; a one-line direction note (which level is more common
#'   in the second group, with column percentages) is added to the footnote
#'   instead. For other tables with a two-level \code{split_by}, the cell
#'   p-values are adjusted over one column only (the two columns mirror each
#'   other, so there are only as many independent tests as levels). When the
#'   omnibus test is significant but no pair/cell is significant after
#'   adjustment, a footnote says so. Has no effect when
#'   \code{add_inferential_pvalues = FALSE}. Default is \code{TRUE}.
#' @param p_adjust_method String. P-value adjustment method used for
#'   post-hoc comparisons when \code{mark_posthoc_significance = TRUE}.
#'   Forwarded to \code{\link{run_diff}} and \code{\link{run_assoc}} (affects
#'   Dunn's test pairwise p-values for Kruskal-Wallis follow-up), and used
#'   directly to adjust the per-cell adjusted-standardized-residual p-values
#'   for categorical variables. One of \code{stats::p.adjust.methods}
#'   (\code{"holm"}, \code{"hochberg"}, \code{"hommel"}, \code{"bonferroni"}
#'   (default), \code{"BH"}, \code{"BY"}, \code{"fdr"}, \code{"none"}).
#' @param header String. Header for the variable-label column. Default is
#'   \code{"Variable"}.
#' @param show_n_header Logical. When \code{TRUE} (default), appends the total
#'   sample size to the \code{header} (e.g., "Variable (N = 100)").
#' @param bold_labels Logical. If \code{TRUE} (default), variable labels are
#'   bolded.
#' @param italicize_levels Logical. If \code{TRUE} (default), categorical
#'   level labels are italicised.
#' @param clean_table Logical. If \code{TRUE} (default), cells containing a
#'   zero count (e.g., \code{0 (0.00\%)}) are replaced with empty strings.
#' @param test_letters Named character vector or \code{NULL}. Fixed letter
#'   for each test name, e.g. \code{c("One-way ANOVA" = "a", "Welch's ANOVA" =
#'   "b", "Kruskal-Wallis test" = "c")}, so that letters mean the same test
#'   across several tables. Every entry is listed in the footnote whether or
#'   not the test was used; tests not in the key get the next unused letters.
#'   \code{NULL} (default) assigns letters in order of first appearance.
#' @param table_name String or \code{NULL}. Table title. \code{"auto"}
#'   (default) generates a title automatically. \code{NULL} suppresses the
#'   title.
#'
#' @return A \code{gt_tbl} object (via \code{gtsummary::as_gt()}) representing
#'   the descriptive (and optionally inferential) statistics table.
#'
#' @seealso
#' \code{\link{run_diff}} for the continuous-variable test engine.
#' \code{\link{run_assoc}} for the categorical-variable test engine.
#'
#'
#' @author John Lennon L. Calorio
#'
#' @note
#' The data each table needs. Every table takes one row per subject;
#' \code{split_by}, \code{strata_by} and \code{subgroup} are factor or
#' character columns.
#'
#' | **Table** | **Arguments** | **Data needed** |
#' |---|---|---|
#' | Whole sample | none | Any columns |
#' | By group | `split_by` | 2 or more groups |
#' | By group and stratum | `split_by`, `strata_by` | 2 or more groups and strata |
#' | With p-values | `add_inferential_pvalues = TRUE` | `split_by`; no `strata_by` |
#' | Paired p-values | plus `paired = TRUE` | 2 groups, same subject order |
#' | Tables by subgroup | `subgroup` | Not `split_by` or `strata_by` |
#'
#' Numeric columns are summarised as continuous and factor, character and
#' logical columns as categorical, except that numeric columns with fewer
#' than 10 distinct values are summarised as categorical (the rule of
#' \pkg{gtsummary}); \code{force_continuous} and \code{force_categorical}
#' override it. P-values come from [run_diff()] (continuous) and
#' [run_assoc()] (categorical).
#'
#' @references
#' Sjoberg DD, Whiting K, Curry M, Lavery JA, Larmarange J (2021).
#'   Reproducible summary tables with the gtsummary package. \emph{The R
#'   Journal}, 13(1), 570-580. \doi{10.32614/RJ-2021-053}
#'
#' Welch BL (1947). The generalization of 'Student's' problem when several
#'   different population variances are involved. \emph{Biometrika}, 34(1-2),
#'   28-35. \doi{10.1093/biomet/34.1-2.28}
#'
#' Mann HB, Whitney DR (1947). On a test of whether one of two random
#'   variables is stochastically larger than the other. \emph{The Annals of
#'   Mathematical Statistics}, 18(1), 50-60. \doi{10.1214/aoms/1177730491}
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
#' Pearson K (1900). On the criterion that a given system of deviations from
#'   the probable in the case of a correlated system of variables is such that
#'   it can be reasonably supposed to have arisen from random sampling.
#'   \emph{Philosophical Magazine}, 50(302), 157-175.
#'   \doi{10.1080/14786440009463897}
#'
#' Fisher RA (1922). On the interpretation of chi-squared from contingency
#'   tables, and the calculation of P. \emph{Journal of the Royal Statistical
#'   Society}, 85(1), 87-94. \doi{10.2307/2340521}
#'
#' McNemar Q (1947). Note on the sampling error of the difference between
#'   correlated proportions or percentages. \emph{Psychometrika}, 12(2),
#'   153-157. \doi{10.1007/BF02295996}
#'
#' Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
#'   practical and powerful approach to multiple testing. \emph{Journal of the
#'   Royal Statistical Society: Series B}, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}
#'
#' @examples
#' run_summarytable(iris, split_by = "Species")
#' \donttest{
#' set.seed(123)
#' sample_df <- data.frame(
#'   Age       = sample(c(18:65, NA), 100, replace = TRUE,
#'                      prob = c(rep(1, 48), 5)),
#'   Gender    = sample(c("Male", "Female", NA), 100, replace = TRUE,
#'                      prob = c(0.48, 0.48, 0.04)),
#'   Education = sample(c("Elementary", "High School",
#'                         "Bachelors", "Masters", NA), 100,
#'                      replace = TRUE,
#'                      prob = c(0.40, 0.30, 0.15, 0.10, 0.05)),
#'   Smoker    = sample(c(1, 0, NA), 100, replace = TRUE,
#'                      prob = c(0.25, 0.65, 0.10))
#' )
#'
#' sample_df |>
#'   run_summarytable(
#'     split_by        = "Gender",
#'     split_by_header = "Participant Gender",
#'     rename_variables = list(Age    ~ "Age (Years)",
#'                             Smoker ~ "Smoking Status")
#'   )
#'
#' sample_df |>
#'   run_summarytable(
#'     continuous_statistics  = "medianIQR",
#'     categorical_statistics = "n",
#'     n_digits_continuous    = c(0, 0),
#'     n_digits_categorical   = c(0, 0)
#'   )
#'
#' sample_df |>
#'   run_summarytable(
#'     split_by                = "Gender",
#'     add_inferential_pvalues = TRUE
#'   )
#'
#' sample_df |>
#'   run_summarytable(
#'     combine_categories = list(
#'       Education = list(
#'         "Higher Ed" = c("Bachelors", "Masters"),
#'         "Schooling" = c("Elementary", "High School")
#'       )
#'     )
#'   )
#'
#' sample_df[c("Age", "Gender", "Education")] |>
#'   run_summarytable(
#'     subgroup = "Education",
#'     split_by = "Gender"
#'   )
#' }
#' @export
run_summarytable <- function(
    x,
    summarize_what                = NULL,
    split_by                      = NULL,
    filter                        = NULL,
    split_by_header               = NULL,
    strata_by                     = NULL,
    subgroup                      = NULL,
    rename_variables              = NULL,
    combine_categories            = NULL,
    continuous_statistics         = "meanSD",
    categorical_statistics        = "n_percent",
    force_continuous              = NULL,
    force_categorical             = NULL,
    n_digits_continuous           = c(2, 2),
    n_digits_categorical          = c(0, 2),
    zero_as_exp                   = TRUE,
    display_missing               = "ifany",
    missing_text                  = "No data/missing",
    missing_stat                  = "n_percent",
    include_missing_in_splits     = FALSE,
    sort_categorical_variables_by = "alphanumeric",
    calc_percent_by               = "column",
    calc_col_percent_using        = "n_valid_in_column",
    include_missing_in_denom      = FALSE,
    add_inferential_pvalues       = FALSE,
    test_type_continuous          = c("auto", "parametric", "nonparametric"),
    test_type_categorical         = c("auto", "chisq", "fisher"),
    paired                        = FALSE,
    n_digits_pvalues              = 3,
    bold_significant_pvalues      = TRUE,
    bold_significant_pvalues_at   = 0.05,
    mark_posthoc_significance     = TRUE,
    p_adjust_method               = "bonferroni",
    header                        = "Variable",
    show_n_header                 = TRUE,
    bold_labels                   = TRUE,
    italicize_levels              = TRUE,
    clean_table                   = TRUE,
    table_name                    = "auto",
    test_letters                  = NULL
) {

  # ---------------------------------------------------------------------------
  # 0.5 Coerce input to data frame
  # ---------------------------------------------------------------------------
  # Set on subgroup tables by the recursive call below
  sg_label    <- attr(x, ".ponder_subgroup", exact = TRUE)
  in_subgroup <- !is.null(sg_label)
  if (in_subgroup) attr(x, ".ponder_subgroup") <- NULL

  if (.is_di(x)) {
    di <- .di_unpack(x)
    if (is.null(filter)) filter <- di$qc
    if (is.null(split_by)) split_by <- di$group
    # Summarise the features, not sample IDs and injection metadata
    if (is.null(summarize_what)) summarize_what <- colnames(di$data)
    x <- cbind(di$metadata, di$data)
  }

  x <- as.data.frame(x)

  # ---------------------------------------------------------------------------
  # 0.5 Convert empty or whitespace-only strings to NA
  # ---------------------------------------------------------------------------
  for (col_name in names(x)) {
    if (is.character(x[[col_name]])) {
      # Replace empty or space-only strings with NA
      x[[col_name]][trimws(x[[col_name]]) == ""] <- NA
      
    } else if (is.factor(x[[col_name]])) {
      # Convert to character, replace with NA
      col_char <- as.character(x[[col_name]])
      col_char[trimws(col_char) == ""] <- NA
      
      # Rebuild the factor, preserving the original level order but dropping the empty levels
      orig_levels <- levels(x[[col_name]])
      valid_levels <- orig_levels[trimws(orig_levels) != ""]
      x[[col_name]] <- factor(col_char, levels = valid_levels)
    }
  }

  if (!is.null(split_by) && !is.null(filter)) {
    if (!split_by %in% names(x)) stop(paste0("Split variable '", split_by, "' not found."))
    keep_rows <- !as.character(x[[split_by]]) %in% filter
    x <- x[keep_rows, , drop = FALSE]
  }

  # ---------------------------------------------------------------------------
  # 0.75 Subgroup processing (do this early, before all other processing)
  # ---------------------------------------------------------------------------
  # ponytail: Handle subgroup at entry point, before any validation. This avoids
  # the issue where recursive calls on subsetted data fail validation because the
  # subgroup column now has only 1 level. We extract and validate once, then recurse.
  if (!is.null(subgroup)) {
    # Validate subgroup once on the full dataset
    if (!is.character(subgroup) || length(subgroup) != 1)
      stop("'subgroup' must be a single string representing a column name.")
    
    # Prevent using the same column for both subgroup and split_by/strata_by
    if (!is.null(split_by) && identical(subgroup, split_by))
      stop("'subgroup' and 'split_by' cannot be the same column. ",
           "Use subgroup to create separate tables, and split_by to compare within tables.")
    if (!is.null(strata_by) && identical(subgroup, strata_by))
      stop("'subgroup' and 'strata_by' cannot be the same column.")
    if (!(subgroup %in% names(x)))
      stop(paste0("'subgroup' column '", subgroup, "' not found in data."))
    
    col_data <- x[[subgroup]]
    if (!is.factor(col_data) && !is.character(col_data))
      stop(paste0("Column '", subgroup,
                  "' must be categorical (factor or character)."))
    if (length(unique(stats::na.omit(col_data))) < 2)
      stop(paste0("Column '", subgroup,
                  "' must have at least 2 unique non-missing levels."))
    
    # Get unique subgroup levels, excluding NAs
    subgroup_levels <- unique(stats::na.omit(x[[subgroup]]))
    if (is.factor(subgroup_levels)) {
      subgroup_levels <- levels(subgroup_levels)[levels(subgroup_levels) %in% subgroup_levels]
    } else {
      subgroup_levels <- sort(subgroup_levels)
    }

    # Create a named list of tables, one per subgroup
    result_tables <- stats::setNames(vector("list", length(subgroup_levels)), 
                                     as.character(subgroup_levels))
    
    for (sg_level in subgroup_levels) {
      # Subset data for this subgroup (preserve all other params)
      # ponytail: We don't drop the subgroup column from the data—it's not part of
      # summarize_what anyway (excluded at line ~630). Passing it through does no harm.
      x_sg <- x[which(x[[subgroup]] == sg_level), , drop = FALSE]
      attr(x_sg, ".ponder_subgroup") <- as.character(sg_level)

      # Recurse with subgroup = NULL; the attribute above tells the call it is a
      # subgroup, so split_by with too few levels degrades gracefully.
      result_tables[[as.character(sg_level)]] <- run_summarytable(
        x                             = x_sg,
        summarize_what                = summarize_what,
        split_by                      = split_by,
        filter                        = filter,
        split_by_header               = split_by_header,
        strata_by                     = strata_by,
        subgroup                      = NULL,  # Must be NULL to prevent recursion
        rename_variables              = rename_variables,
        combine_categories            = combine_categories,
        continuous_statistics         = continuous_statistics,
        categorical_statistics        = categorical_statistics,
        force_continuous              = force_continuous,
        force_categorical             = force_categorical,
        n_digits_continuous           = n_digits_continuous,
        n_digits_categorical          = n_digits_categorical,
        zero_as_exp                   = zero_as_exp,
        display_missing               = display_missing,
        missing_text                  = missing_text,
        missing_stat                  = missing_stat,
        include_missing_in_splits     = include_missing_in_splits,
        sort_categorical_variables_by = sort_categorical_variables_by,
        calc_percent_by               = calc_percent_by,
        calc_col_percent_using        = calc_col_percent_using,
        include_missing_in_denom      = include_missing_in_denom,
        add_inferential_pvalues       = add_inferential_pvalues,
        test_type_continuous          = test_type_continuous,
        test_type_categorical         = test_type_categorical,
        paired                        = paired,
        n_digits_pvalues              = n_digits_pvalues,
        bold_significant_pvalues      = bold_significant_pvalues,
        bold_significant_pvalues_at   = bold_significant_pvalues_at,
        mark_posthoc_significance     = mark_posthoc_significance,
        p_adjust_method               = p_adjust_method,
        header                        = header,
        show_n_header                 = show_n_header,
        bold_labels                   = bold_labels,
        italicize_levels              = italicize_levels,
        clean_table                   = clean_table,
        table_name                    = if (is.null(table_name) || identical(table_name, "auto"))
                                          table_name
                                        else
                                          paste0(table_name, " - ", sg_level),
        test_letters                  = test_letters
      )
    }
    
    return(result_tables)
  }

  # Filter by NAs in split/strata if they are not to be included in the analysis.
  # This ensures the total N (header and denominators) is consistent throughout.
  if (!include_missing_in_splits) {
    if (!is.null(split_by))  x <- x[!is.na(x[[split_by]]), , drop = FALSE]
    if (!is.null(strata_by)) x <- x[!is.na(x[[strata_by]]), , drop = FALSE]
  }

  # Add N to header if requested
  if (isTRUE(show_n_header)) {
    header <- sprintf("%s (N = %d)", header, dim(x)[1])
  }

  # Match engine test-type arguments early so bad values error immediately
  test_type_continuous  <- match.arg(test_type_continuous)
  test_type_categorical <- match.arg(test_type_categorical)

  # ---------------------------------------------------------------------------
  # 1. Piping guard
  # ---------------------------------------------------------------------------
  if (is.data.frame(summarize_what)) {
    stop(paste(
      "Argument 'summarize_what' cannot be a data frame.",
      "This error often happens when piping data and also passing",
      "the data frame as an argument.",
      "Incorrect: my_data |> run_summarytable(my_data, ...)",
      "Correct:   my_data |> run_summarytable(...)",
      sep = "\n"
    ))
  }

  # ---------------------------------------------------------------------------
  # 2. gtsummary version check
  # ---------------------------------------------------------------------------
  if (add_inferential_pvalues) {
    if (utils::packageVersion("gtsummary") < "1.7.0") {
      warning(
        "gtsummary >= 1.7.0 is recommended. ",
        "Currently installed: ", utils::packageVersion("gtsummary"), ". ",
        "Please update with: install.packages('gtsummary')"
      )
    }
  }

  # ---------------------------------------------------------------------------
  # 3. Apply force_categorical to the data frame first (affects split_by check)
  # ---------------------------------------------------------------------------
  if (!is.null(force_categorical)) {
    if (!is.character(force_categorical) || !all(force_categorical %in% names(x)))
      stop("'force_categorical' must be a character vector of valid column names.")
    for (col_name in force_categorical) {
      x[[col_name]] <- as.factor(x[[col_name]])
    }
  }

  # ---------------------------------------------------------------------------
  # 3b. Combine categories of categorical variables
  # ---------------------------------------------------------------------------
  if (!is.null(combine_categories)) {
    if (!is.list(combine_categories)) {
      stop("'combine_categories' must be a named list.")
    }
    if (is.null(names(combine_categories)) || any(names(combine_categories) == "")) {
      stop("All elements in 'combine_categories' must be named with valid column names.")
    }
    
    # Edge Case: Prevent columns from being forced continuous and collapsed at the same time
    if (!is.null(force_continuous)) {
      overlap_cont <- intersect(names(combine_categories), force_continuous)
      if (length(overlap_cont) > 0) {
        stop(paste0("Variables cannot be in both 'combine_categories' and 'force_continuous': ",
                    paste(overlap_cont, collapse = ", "), "."))
      }
    }
    
    for (col_name in names(combine_categories)) {
      if (!(col_name %in% names(x))) {
        stop(sprintf("Column '%s' specified in 'combine_categories' not found in data.", col_name))
      }
      
      # Core Requirement: Check if column is categorical, otherwise prompt user to use force_categorical
      if (!is.factor(x[[col_name]]) && !is.character(x[[col_name]])) {
        stop(sprintf("Column '%s' is not categorical. It can be specified first in the 'force_categorical' parameter.", col_name))
      }
      
      col_schemes <- combine_categories[[col_name]]
      if (!is.list(col_schemes)) {
        stop(sprintf("The recoding scheme for column '%s' must be a list.", col_name))
      }
      if (is.null(names(col_schemes)) || any(names(col_schemes) == "")) {
        stop(sprintf("The recoding scheme for column '%s' must be a named list where names are the new categories.", col_name))
      }
      
      # Coerce to factor to ensure safe execution with forcats
      x[[col_name]] <- as.factor(x[[col_name]])
      
      # Collect all specified source categories for validation
      specified_cats <- unlist(col_schemes)
      
      # Edge Case: Check for ambiguous duplicate mappings within the same column scheme
      if (any(duplicated(specified_cats))) {
        dup_cats <- unique(specified_cats[duplicated(specified_cats)])
        stop(sprintf("In column '%s', the following source categories are duplicated across groups: %s", 
                     col_name, paste(dup_cats, collapse = ", ")))
      }
      
      # Edge Case: Constructive warning if user requests to combine levels that don't exist in data
      existing_levels <- levels(x[[col_name]])
      missing_cats <- setdiff(specified_cats, existing_levels)
      if (length(missing_cats) > 0) {
        warning(sprintf("In column '%s', the following categories to combine were not found in the data: %s", 
                        col_name, paste(missing_cats, collapse = ", ")))
      }
      
      # Dynamically unpack the user's list into args for forcats::fct_collapse
      x[[col_name]] <- tryCatch({
        do.call(forcats::fct_collapse, c(list(.f = x[[col_name]]), col_schemes))
      }, error = function(e) {
        stop(sprintf("Failed to combine categories for column '%s': %s", col_name, conditionMessage(e)))
      })
    }
  }

  # ---------------------------------------------------------------------------
  # 4. split_by validation
  # ---------------------------------------------------------------------------
  if (!is.null(split_by)) {
    if (!is.character(split_by) || length(split_by) != 1)
      stop("'split_by' must be a single string representing a column name.")
    if (!(split_by %in% names(x)))
      stop(paste0("'split_by' column '", split_by, "' not found in data."))

    col_data <- x[[split_by]]
    if (!is.factor(col_data) && !is.character(col_data))
      stop(paste0("Column '", split_by,
                  "' must be categorical (factor or character) for splitting."))
    
    n_split_levels <- length(unique(stats::na.omit(col_data)))
    if (n_split_levels < 2) {
      # ponytail: In a subgroup recursion, gracefully disable split_by if a subgroup
      # happens to have insufficient levels. Issue a message and proceed without splits.
      if (in_subgroup) {
        message(sprintf(
          "Subgroup has insufficient levels for 'split_by' ('%s': %d level only). Proceeding without splits.",
          split_by, n_split_levels
        ))
        split_by <- NULL
        split_by_header <- NULL
      } else {
        stop(paste0("Column '", split_by,
                    "' must have at least 2 unique non-missing levels."))
      }
    } else {
      if (is.null(split_by_header))
        split_by_header <- split_by
    }
  }

  # ---------------------------------------------------------------------------
  # 5. strata_by validation
  # ---------------------------------------------------------------------------
  if (!is.null(strata_by)) {
    if (!is.character(strata_by) || length(strata_by) != 1)
      stop("'strata_by' must be a single string representing a column name.")
    if (!(strata_by %in% names(x)))
      stop(paste0("'strata_by' column '", strata_by, "' not found in data."))

    col_data <- x[[strata_by]]
    if (!is.factor(col_data) && !is.character(col_data))
      stop(paste0("Column '", strata_by,
                  "' must be categorical (factor or character)."))
    if (length(unique(stats::na.omit(col_data))) < 2)
      stop(paste0("Column '", strata_by,
                  "' must have at least 2 unique non-missing levels."))
  }

  # ---------------------------------------------------------------------------
  # 6. Inferential p-value pre-conditions
  # ---------------------------------------------------------------------------
  if (add_inferential_pvalues) {
    if (is.null(split_by)) {
      # ponytail: If split_by was disabled due to insufficient subgroup levels,
      # gracefully disable p-values as well.
      if (in_subgroup) {
        message("'add_inferential_pvalues' requires 'split_by'; disabling for this subgroup.")
        add_inferential_pvalues <- FALSE
      } else {
        stop("'add_inferential_pvalues = TRUE' requires 'split_by' to be non-NULL.")
      }
    }
    if (!is.null(strata_by))
      stop("'add_inferential_pvalues' cannot be TRUE when 'strata_by' is present.")
  }

  # ---------------------------------------------------------------------------
  # 7. Resolve summarize_what
  # ---------------------------------------------------------------------------
  if (is.null(summarize_what)) {
    summarize_what <- setdiff(names(x), c(split_by, strata_by, subgroup))
  } else {
    if (!is.character(summarize_what))
      stop("'summarize_what' must be a character vector of column names or NULL.")
    missing_cols <- setdiff(summarize_what, names(x))
    if (length(missing_cols) > 0L)
      stop(paste0("Columns in 'summarize_what' not found in data: ",
                  paste(missing_cols, collapse = ", "), "."))
    
    # FIX: Ensure split, strata, and subgroup variables are removed from summarize_what
    # because gtsummary strips them out from the underlying subsets.
    summarize_what <- setdiff(summarize_what, c(split_by, strata_by, subgroup))
  }
  
  if (length(summarize_what) == 0L)
    stop("No columns remain to summarise.")

  # ---------------------------------------------------------------------------
  # 8. Remaining parameter validation
  # ---------------------------------------------------------------------------
  if (!is.logical(include_missing_in_splits))
    stop("'include_missing_in_splits' must be TRUE or FALSE.")

  valid_calc_col <- c("n_in_column", "n_valid_in_column")
  if (!calc_col_percent_using %in% valid_calc_col)
    stop(paste0("'calc_col_percent_using' must be one of: ",
                paste(valid_calc_col, collapse = ", "), "."))

  if (!is.logical(include_missing_in_denom) || length(include_missing_in_denom) != 1)
    stop("'include_missing_in_denom' must be TRUE or FALSE.")
  if (isTRUE(include_missing_in_denom) && !calc_percent_by %in% c("column", "total"))
    warning("'include_missing_in_denom = TRUE' has no effect when 'calc_percent_by' is not \"column\".")


  valid_cont_stats <- c("meanSD", "meanSD2", "medianIQR", "mean", "sd",
                        "median", "p0", "p25", "p50", "p75", "p100", "IQR")
  if (!all(continuous_statistics %in% valid_cont_stats))
    stop(paste0("'continuous_statistics' must be one of: ",
                paste(valid_cont_stats, collapse = ", "), "."))

  valid_cat_stats <- c("n_percent", "n", "percent")
  if (!categorical_statistics %in% valid_cat_stats)
    stop(paste0("'categorical_statistics' must be one of: ",
                paste(valid_cat_stats, collapse = ", "), "."))

  if (!is.null(force_continuous)) {
    if (!is.character(force_continuous) ||
        !all(force_continuous %in% names(x)))
      stop("'force_continuous' must be a character vector of valid column names.")
  }
  if (!is.null(force_categorical)) {
    if (!is.character(force_categorical) ||
        !all(force_categorical %in% names(x)))
      stop("'force_categorical' must be a character vector of valid column names.")
  }
  if (!is.null(force_continuous) && !is.null(force_categorical)) {
    overlap <- intersect(force_continuous, force_categorical)
    if (length(overlap) > 0)
      stop(paste0("Variables in both 'force_continuous' and 'force_categorical': ",
                  paste(overlap, collapse = ", "), "."))
  }

  # Validate n_digits_continuous
  if (!(
    (is.numeric(n_digits_continuous) && length(n_digits_continuous) == 2 &&
     all(n_digits_continuous >= 0)) ||
    (is.character(n_digits_continuous) && length(n_digits_continuous) == 1 &&
     n_digits_continuous == "dynamic")
  ))
    stop("'n_digits_continuous' must be c(d1, d2) or \"dynamic\".")

  # Validate n_digits_categorical
  if (!(
    (is.numeric(n_digits_categorical) && length(n_digits_categorical) == 2 &&
     all(n_digits_categorical >= 0)) ||
    (is.character(n_digits_categorical) && length(n_digits_categorical) == 1 &&
     n_digits_categorical == "dynamic")
  ))
    stop("'n_digits_categorical' must be c(d1, d2) or \"dynamic\".")

  if (!is.logical(zero_as_exp) || length(zero_as_exp) != 1)
    stop("'zero_as_exp' must be TRUE or FALSE.")

  valid_display <- c("ifany", "no", "always")
  if (!display_missing %in% valid_display)
    stop(paste0("'display_missing' must be one of: ",
                paste(valid_display, collapse = ", "), "."))

  valid_missing_stat <- c("n_percent", "n", "percent")
  if (!missing_stat %in% valid_missing_stat)
    stop(paste0("'missing_stat' must be one of: ",
                paste(valid_missing_stat, collapse = ", "), "."))

  valid_sort <- c("alphanumeric", "frequency")
  if (!sort_categorical_variables_by %in% valid_sort)
    stop(paste0("'sort_categorical_variables_by' must be one of: ",
                paste(valid_sort, collapse = ", "), "."))

  valid_pct <- c("column", "row", "cell", "total")
  if (!calc_percent_by %in% valid_pct)
    stop(paste0("'calc_percent_by' must be one of: ",
                paste(valid_pct, collapse = ", "), "."))

  if (!is.logical(add_inferential_pvalues))
    stop("'add_inferential_pvalues' must be TRUE or FALSE.")

  if (!is.null(test_letters) && (!is.character(test_letters) || is.null(names(test_letters)) ||
                                 anyDuplicated(test_letters) || !all(test_letters %in% letters)))
    stop("'test_letters' must be a named character vector of distinct lower-case letters.")

  if (!is.logical(paired) || length(paired) != 1)
    stop("'paired' must be a single logical value (TRUE or FALSE).")

  if (!is.null(n_digits_pvalues) &&
      (!is.numeric(n_digits_pvalues) || n_digits_pvalues <= 0))
    stop("'n_digits_pvalues' must be a positive numeric value or NULL.")

  if (!is.logical(bold_significant_pvalues))
    stop("'bold_significant_pvalues' must be TRUE or FALSE.")
  if (!is.numeric(bold_significant_pvalues_at))
    stop("'bold_significant_pvalues_at' must be numeric.")
  if (!is.logical(mark_posthoc_significance) || length(mark_posthoc_significance) != 1)
    stop("'mark_posthoc_significance' must be TRUE or FALSE.")
  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L ||
      !p_adjust_method %in% stats::p.adjust.methods)
    stop(paste0("'p_adjust_method' must be one of: ",
                paste(stats::p.adjust.methods, collapse = ", "), "."))
  # Default TRUE is a no-op without inferential p-values (documented)
  if (!add_inferential_pvalues) mark_posthoc_significance <- FALSE
  if (!is.logical(show_n_header) || length(show_n_header) != 1)
    stop("'show_n_header' must be TRUE or FALSE.")
  if (!is.logical(bold_labels) || length(bold_labels) != 1)
    stop("'bold_labels' must be TRUE or FALSE.")
  if (!is.logical(italicize_levels) || length(italicize_levels) != 1)
    stop("'italicize_levels' must be TRUE or FALSE.")
  if (!is.logical(clean_table) || length(clean_table) != 1)
    stop("'clean_table' must be TRUE or FALSE.")
  if (!is.character(table_name) && !is.null(table_name))
    stop("'table_name' must be a string or NULL.")

  if (!is.null(rename_variables)) {
    if (!is.list(rename_variables) ||
        any(!sapply(rename_variables, inherits, "formula")))
      stop("'rename_variables' must be a list of formulas.")
    orig_vars <- sapply(rename_variables, function(f) as.character(f)[[2]])
    missing_rv <- orig_vars[!orig_vars %in% names(x)]
    if (length(missing_rv) > 0)
      stop(paste0("Variables in 'rename_variables' not in data: ",
                  paste(missing_rv, collapse = ", "), "."))
  }

  # ---------------------------------------------------------------------------
  # 9. Coerce force_continuous columns to numeric
  # ---------------------------------------------------------------------------
  if (!is.null(force_continuous)) {
    for (col_name in force_continuous) {
      if (!is.numeric(x[[col_name]])) {
        converted <- suppressWarnings(as.numeric(x[[col_name]]))
        if (any(is.na(converted) & !is.na(x[[col_name]])))
          warning(paste0("Column '", col_name,
                         "' contains non-numeric values coerced to NA."))
        x[[col_name]] <- converted
      }
    }
  }

  # Keep a clean copy of the data for inferential tests (run_diff/run_assoc)
  # so that missing values transformed into levels for % calculation aren't
  # treated as real categories in statistical tests.
  x_clean <- x

  # ---------------------------------------------------------------------------
  # 10. Missing-value handling for total/column denominators
  # ---------------------------------------------------------------------------
  use_total_denom <- (calc_percent_by == "total") || 
                     (calc_percent_by == "column" && calc_col_percent_using == "n_in_column")
  
  # Handle warning for inferential p-values with total column denominators
  if (use_total_denom && add_inferential_pvalues && calc_percent_by == "column") {
    warning("`calc_col_percent_using = 'n_in_column'` is ignored when `add_inferential_pvalues = TRUE`.")
    calc_col_percent_using <- "n_valid_in_column"
    use_total_denom <- (calc_percent_by == "total") # Recalculate flag
  }

  if (use_total_denom) {
    # Identify categorical columns to convert NAs to levels.
    # This ensures gtsummary includes them in the denominator (total N).
    is_cat_check <- function(v_name) {
      col <- x[[v_name]]
      if (v_name %in% force_continuous) return(FALSE)
      if (v_name %in% force_categorical) return(TRUE)
      if (is.character(col) || is.factor(col)) return(TRUE)
      # Heuristic for numeric columns gtsummary would treat as categorical
      if (is.numeric(col) && length(unique(stats::na.omit(col))) < 10) return(TRUE)
      FALSE
    }
    
    to_convert <- summarize_what[vapply(summarize_what, is_cat_check, logical(1))]
    
    # Also include grouping variables if missing values should be explicit columns
    if (include_missing_in_splits) {
      to_convert <- unique(c(to_convert, split_by, strata_by))
    }
    
    if (length(to_convert) > 0) {
      x <- x |>
        dplyr::mutate(dplyr::across(
          dplyr::all_of(to_convert),
          ~ forcats::fct_na_value_to_level(factor(.), level = missing_text)
        ))
    }
  } else if (include_missing_in_splits) {
    # Only grouping variables need conversion if they aren't using total denom
    to_convert <- unique(c(split_by, strata_by))
    if (length(to_convert) > 0) {
      x <- x |>
        dplyr::mutate(dplyr::across(
          dplyr::all_of(to_convert),
          ~ forcats::fct_na_value_to_level(factor(.), level = missing_text)
        ))
    }
  }

  # ---------------------------------------------------------------------------
  # 11. gtsummary stat strings
  # ---------------------------------------------------------------------------
  stat_exprs <- c(
    meanSD    = "{mean} \u00b1 {sd}",
    meanSD2   = "{mean} ({sd})",
    medianIQR = "{median} ({p25}, {p75})",
    mean      = "{mean}",
    sd        = "{sd}",
    median    = "{median}",
    p0        = "{p0}",
    p25       = "{p25}",
    p50       = "{p50}",
    p75       = "{p75}",
    p100      = "{p100}",
    IQR       = "{p25}, {p75}"
  )
  gts_continuous_stat  <- paste(stat_exprs[continuous_statistics],
                                collapse = ", ")
  gts_categorical_stat <- switch(categorical_statistics,
    n_percent = "{n} ({p}%)",
    n         = "{n}",
    percent   = "{p}%"
  )
  gts_missing_stat <- switch(missing_stat,
    n_percent = "{N_miss} ({p_miss}%)",
    n         = "{N_miss}",
    percent   = "{p_miss}%"
  )

  # ---------------------------------------------------------------------------
  # 12. type_list for gtsummary
  # ---------------------------------------------------------------------------
  type_list <- if (!is.null(force_continuous)) {
    lapply(force_continuous, function(col_name)
      stats::as.formula(paste0("`", col_name, "` ~ 'continuous'")))
  } else list()

  if (!is.null(force_categorical)) {
    type_list <- c(type_list, lapply(force_categorical, function(col_name)
      stats::as.formula(paste0("`", col_name, "` ~ 'categorical'"))))
  }

  # ---------------------------------------------------------------------------
  # 13. zero_as_exp helpers
  # ---------------------------------------------------------------------------
  .maybe_exp <- function(token, dig) {
    val <- suppressWarnings(as.numeric(token))
    if (is.na(val) || val == 0) return(token)
    rounded_val <- as.numeric(formatC(round(val, dig), digits = dig, format = "f"))
    if (rounded_val == 0) {
      sci <- formatC(val, digits = dig, format = "e")
      sci <- gsub("e\\+0*(\\d+)", "e\\1", sci)
      sci <- gsub("e-0*(\\d+)",  "e-\\1", sci)
      return(sci)
    }
    token
  }

  .apply_exp_to_cell <- function(cell_str, dig1, dig2) {
    if (is.na(cell_str) || !nzchar(cell_str)) return(cell_str)
    tokens <- strsplit(
      cell_str,
      "(?<=\\d)(?=[^0-9eE.\\-+])|(?<=[^0-9eE.\\-+])(?=[0-9\\-])",
      perl = TRUE
    )[[1]]
    numeric_idx <- which(!is.na(suppressWarnings(as.numeric(tokens))))
    for (i in seq_along(numeric_idx)) {
      dig <- if (i == 1L) dig1 else dig2
      tokens[numeric_idx[i]] <- .maybe_exp(tokens[numeric_idx[i]], dig)
    }
    paste(tokens, collapse = "")
  }

  # ---------------------------------------------------------------------------
  # 14. Continuous digits argument for gtsummary
  # ---------------------------------------------------------------------------
  n_stats_required <- switch(continuous_statistics,
    meanSD = 2, meanSD2 = 2, medianIQR = 3,
    mean = 1, sd = 1, median = 1,
    p0 = 1, p25 = 1, p50 = 1, p75 = 1, p100 = 1,
    IQR = 2, 1
  )

  if (identical(n_digits_continuous, "dynamic")) {
    continuous_digits_arg <- NULL
  } else {
    actual_digits <- rep(n_digits_continuous, length.out = n_stats_required)
    if (zero_as_exp) {
      make_exp_formatter <- function(dig) {
        function(x_val) {
          vapply(x_val, function(v) {
            if (is.na(v))   return(NA_character_)
            if (v == 0)     return(formatC(0, format = "f", digits = dig))
            rv <- round(v, dig)
            if (rv == 0 && v != 0) {
              sci <- formatC(v, digits = dig, format = "e")
              sci <- sub("e\\+0*", "e",  sci)
              sci <- sub("e-0*",   "e-", sci)
              return(sci)
            }
            formatC(v, format = "f", digits = dig)
          }, character(1L), USE.NAMES = FALSE)
        }
      }
      continuous_digits_arg <- lapply(actual_digits, make_exp_formatter)
      if (length(continuous_digits_arg) == 1)
        continuous_digits_arg <- continuous_digits_arg[[1]]
    } else {
      continuous_digits_arg <- actual_digits
    }
  }

  if (identical(n_digits_categorical, "dynamic"))
    n_digits_categorical <- NULL

  # ---------------------------------------------------------------------------
  # 15. Internal summary-table builder
  # ---------------------------------------------------------------------------
  create_summary <- function(data) {
    gtsummary::tbl_summary(
      data         = data,
      include      = dplyr::all_of(summarize_what),
      by           = dplyr::any_of(split_by),
      label        = rename_variables,
      type         = type_list,
      statistic    = list(
        gtsummary::all_continuous()  ~ gts_continuous_stat,
        gtsummary::all_categorical() ~ gts_categorical_stat
      ),
      # gtsummary gives digits to the statistics in order: a lone {p} takes d2
      digits       = list(
        gtsummary::all_categorical() ~
          if (categorical_statistics == "percent") n_digits_categorical[2] else n_digits_categorical,
        gtsummary::all_continuous()  ~ continuous_digits_arg
      ),
      missing      = display_missing,
      missing_text = missing_text,
      missing_stat = gts_missing_stat,
      sort         = list(gtsummary::all_categorical() ~
                            sort_categorical_variables_by),
      percent      = ifelse(calc_percent_by == "total", "cell", calc_percent_by)
    ) |>
      gtsummary::modify_header(label = paste0("**", header, "**"))
  }

  # ---------------------------------------------------------------------------
  # 16. Build base gtsummary table
  # ---------------------------------------------------------------------------
  result_table <- if (!is.null(strata_by)) {
    x |>
      dplyr::filter(!is.na(.data[[strata_by]])) |>
      gtsummary::tbl_strata(
        strata    = dplyr::all_of(strata_by),
        .tbl_fun  = \(.x) create_summary(.x)
      )
  } else {
    create_summary(x)
  }

  # Spanning header for split_by
  if (is.null(strata_by) && !is.null(split_by) && !is.null(split_by_header)) {
    result_table <- result_table |>
      gtsummary::modify_spanning_header(
        gtsummary::all_stat_cols() ~
          paste0("**", split_by_header, "**")
      )
  }

  # ---------------------------------------------------------------------------
  # 18.5 Re-calculate missing row percentages
  # ---------------------------------------------------------------------------
  # Ensure the 'No data/missing' row respects calc_percent_by and 
  # calc_col_percent_using. This is primarily for continuous variables or 
  # categorical variables where NAs were not converted to levels.
  if (display_missing != "no" && is.null(strata_by)) {
    total_n <- dim(x)[1]
    
    # Identify groups and their sizes
    if (!is.null(split_by)) {
      # gtsummary orders the split_by columns by level; `sort` reorders only
      # the levels of the summarised variables
      grp_factor <- factor(x[[split_by]])
      grp_lvls <- levels(grp_factor)
      grp_ns   <- as.numeric(table(grp_factor)[grp_lvls])
    } else {
      grp_lvls <- NULL
      grp_ns   <- total_n
    }

    # Pre-calculate missing counts per variable per group
    vars_with_missing <- unique(result_table$table_body$variable[result_table$table_body$row_type == "missing"])
    
    miss_counts_map <- list()
    for (v in vars_with_missing) {
      if (is.null(split_by)) {
        miss_counts_map[[v]] <- sum(is.na(x[[v]]))
      } else {
        counts <- tapply(is.na(x[[v]]), grp_factor, sum)
        # Handle potential NA groups or missing levels
        counts[is.na(counts)] <- 0
        miss_counts_map[[v]] <- counts[grp_lvls]
      }
    }

    result_table <- result_table |>
      gtsummary::modify_table_body(function(tb) {
        stat_cols <- names(tb)[grep("^stat_", names(tb))]
        
        for (col_nm in stat_cols) {
          # Map stat_X to group index
          idx <- if (is.null(split_by)) 1 else as.numeric(sub("stat_", "", col_nm))
          if (is.na(idx) || idx > length(grp_ns)) next
          
          denom_group <- grp_ns[idx]
          
          tb[[col_nm]] <- as.character(mapply(function(cell, i) {
            if (is.na(cell) || !nzchar(cell)) return(cell)

            row_t  <- tb$row_type[i]
            dig    <- if (!is.null(n_digits_categorical)) n_digits_categorical[2] else 2

            # ---- missing row ------------------------------------------------
            # Bug fix: always use denom_group (total group N) as denominator,
            # never denom_group - n_miss (which produced > 100% when most
            # observations were missing).
            if (row_t == "missing") {
              var_nm <- tb$variable[i]
              n_miss <- if (is.null(split_by)) miss_counts_map[[var_nm]] else miss_counts_map[[var_nm]][idx]
              if (is.na(n_miss)) n_miss <- 0

              final_denom <- if (calc_percent_by == "total") total_n else denom_group
              if (is.na(final_denom) || final_denom <= 0) return(cell)

              p_val <- (n_miss / final_denom) * 100
              p_str <- formatC(p_val, digits = dig, format = "f")

              if (grepl("\\(", cell)) return(sprintf("%d (%s%%)", n_miss, p_str))
              if (grepl("%", cell))   return(sprintf("%s%%", p_str))
              return(as.character(n_miss))
            }

            # ---- level rows when include_missing_in_denom = TRUE ------------
            # Recalculate non-missing category percentages using total group N
            # so that all percentages share the same denominator (valid + missing).
            if (row_t == "level" && isTRUE(include_missing_in_denom) && calc_percent_by == "column") {
              n_match <- regmatches(cell, regexpr("^\\d+", cell))
              if (!length(n_match)) return(cell)
              n_val <- as.integer(n_match)

              p_val <- (n_val / denom_group) * 100
              p_str <- formatC(p_val, digits = dig, format = "f")

              if (grepl("\\(", cell)) return(sprintf("%d (%s%%)", n_val, p_str))
              if (grepl("%", cell))   return(sprintf("%s%%", p_str))
              return(as.character(n_val))
            }

            cell
          }, tb[[col_nm]], seq_along(tb[[col_nm]]), USE.NAMES = FALSE))
        }
        tb
      })
  }

  # bold_labels / italicize_levels
  if (bold_labels)      result_table <- result_table |> gtsummary::bold_labels()
  if (italicize_levels) result_table <- result_table |> gtsummary::italicize_levels()

  # ---------------------------------------------------------------------------
  # 17. clean_table
  # ---------------------------------------------------------------------------
  if (clean_table) {
    zero_pct_fmt <- paste0(
      "0",
      if (!is.null(n_digits_categorical) && n_digits_categorical[2] > 0)
        paste0(".", strrep("0", n_digits_categorical[2]))
      else "",
      "%"
    )
    zero_strings <- switch(categorical_statistics,
      n_percent = paste0("0 (", zero_pct_fmt, ")"),
      n         = "0",
      percent   = zero_pct_fmt
    )
    if (missing_stat == "n_percent")
      zero_strings <- c(zero_strings, "0 (0.0%)", "0 (0%)", "0 (NA%)",
                        "NA \u00b1 NA")
    zero_strings <- unique(zero_strings)

    result_table <- result_table |>
      gtsummary::modify_table_body(
        ~ .x |>
          dplyr::mutate(dplyr::across(
            dplyr::starts_with("stat_"),
            ~ {
              # 1. First clear out cells containing zero counts
              res <- dplyr::case_when(.x %in% zero_strings ~ "", TRUE ~ .x)
              
              # 2. Clean up integer percentages (supports any custom digit length)
              # Inside parentheses: "2 (10.00%)" -> "2 (10%)"
              res <- gsub("(?<=\\d)\\.0+%(?=\\))", "%", res, perl = TRUE)
              
              # Standalone cells: "10.00%" -> "10%"
              res <- gsub("(?<=\\d)\\.0+%$", "%", res, perl = TRUE)
              
              res
            }
          ))
      )
  }

  # ---------------------------------------------------------------------------
  # 18. zero_as_exp post-processing
  # ---------------------------------------------------------------------------
  if (zero_as_exp && !is.null(n_digits_continuous)) {
    dig1 <- n_digits_continuous[1]
    dig2 <- n_digits_continuous[2]
    forced_cont_vars <- if (!is.null(force_continuous)) force_continuous else character(0)

    result_table <- result_table |>
      gtsummary::modify_table_body(function(tb) {
        if (!all(c("var_type", "variable", "row_type") %in% names(tb)))
          return(tb)
        tb |>
          dplyr::mutate(dplyr::across(
            dplyr::starts_with("stat_"),
            ~ as.character(mapply(function(cell, i) {
              if (is.na(cell) || !nzchar(trimws(cell))) return(cell)
              is_cont <- isTRUE(tb$var_type[i] == "continuous") ||
                         isTRUE(tb$variable[i] %in% forced_cont_vars)
              if (is_cont && isTRUE(tb$row_type[i] == "label"))
                .apply_exp_to_cell(cell, dig1, dig2)
              else
                cell
            }, .x, seq_along(.x), USE.NAMES = FALSE))
          ))
      })
  }

  # ---------------------------------------------------------------------------
  # 19. Inferential p-values via run_diff / run_assoc
  # ---------------------------------------------------------------------------
  if (add_inferential_pvalues) {

    # -- 19a. Determine variable type for each summarised variable ------------
    # Pull the table body to inspect var_type assigned by gtsummary
    tb_body <- result_table$table_body

    # Helper: is a variable treated as continuous?
    .is_continuous <- function(var_nm) {
      if (!is.null(force_continuous) && var_nm %in% force_continuous) return(TRUE)
      if (!is.null(force_categorical) && var_nm %in% force_categorical) return(FALSE)
      rows <- tb_body[tb_body$variable == var_nm, ]
      if (dim(rows)[1] == 0) return(FALSE)
      isTRUE(rows$var_type[1] == "continuous")
    }

    # Only label rows carry the p-value; collect unique variable names
    label_vars <- unique(tb_body$variable[tb_body$row_type == "label"])
    label_vars <- intersect(label_vars, summarize_what)

    # -- 19b. Format p-value string ------------------------------------------
    .fmt_p <- function(p) .format_pvalue_simplify(p, n_digits_pvalues)

    # -- 19c. Run engines and collect results ---------------------------------
    # We build two lookup tables keyed by variable name:
    #   p_map      : variable -> formatted p-value string (or NA)
    #   test_map   : variable -> test name string (or NA)
    #   error_map  : variable -> TRUE if engine failed

    p_map         <- stats::setNames(rep(NA_character_, length(label_vars)),
                                     label_vars)
    p_numeric_map <- stats::setNames(rep(NA_real_,       length(label_vars)),
                                     label_vars)
    test_map      <- stats::setNames(rep(NA_character_, length(label_vars)),
                                     label_vars)
    error_map     <- stats::setNames(rep(FALSE,          length(label_vars)),
                                     label_vars)
    # engine_map / cat_level_map retain raw engine output for post-hoc marking
    # (section 19d.5); harmless to populate even when mark_posthoc_significance
    # is FALSE since we merely keep references already computed above.
    engine_map    <- stats::setNames(vector("list", length(label_vars)),
                                     label_vars)
    cat_level_map <- stats::setNames(vector("list", length(label_vars)),
                                     label_vars)

    for (var_nm in label_vars) {

      if (.is_continuous(var_nm)) {
        # ---- run_diff -------------------------------------------------------
        engine_result <- tryCatch({
          .run_diff_single(
            x                     = x_clean[, var_nm, drop = FALSE],
            metadata              = x_clean,
            outcome               = var_nm,
            group                 = split_by,
            paired                = paired,
            test_type             = test_type_continuous,
            test_alpha            = bold_significant_pvalues_at,
            perform_posthoc       = TRUE,
            p_adjust_method       = p_adjust_method,
            verbose               = FALSE
          )
        }, error = function(e) {
          message(sprintf(
            "[run_summarytable] run_diff failed for '%s': %s",
            var_nm, conditionMessage(e)
          ))
          NULL
        })

        engine_map[[var_nm]] <- engine_result

        if (!is.null(engine_result) &&
            !is.null(engine_result$test_result) &&
            !is.na(engine_result$test_result$p.value)) {
          p_map[var_nm]         <- .fmt_p(engine_result$test_result$p.value)
          p_numeric_map[var_nm] <- engine_result$test_result$p.value
          test_map[var_nm]      <- engine_result$test_used
        } else {
          error_map[var_nm] <- TRUE
        }

      } else {
        # ---- run_assoc -------------------------------------------------------
        # Ensure the variable is factor/character before calling run_assoc
        x_assoc <- x_clean
        if (!is.factor(x_assoc[[var_nm]]) &&
            !is.character(x_assoc[[var_nm]])) {
          x_assoc[[var_nm]] <- as.factor(x_assoc[[var_nm]])
        }
        cat_level_map[[var_nm]] <- x_assoc[[var_nm]]

        engine_result <- tryCatch({
          # McNemar's test needs the table of pairs (value at the first level
          # of split_by against the value at the second), not variable x group;
          # pairs are matched by row order within each level, as in run_diff()
          if (paired) {
            g <- droplevels(as.factor(x_assoc[[split_by]]))
            if (nlevels(g) != 2L) stop("paired = TRUE needs exactly 2 levels in 'split_by'.")
            v1 <- x_assoc[[var_nm]][which(g == levels(g)[1L])]
            v2 <- x_assoc[[var_nm]][which(g == levels(g)[2L])]
            if (length(v1) != length(v2))
              stop("paired = TRUE needs the same number of rows in both levels of 'split_by'.")
            x_assoc <- data.frame(first = v1, second = v2)
          }
          run_assoc(
            x                 = x_assoc,
            var1              = if (paired) "first" else var_nm,
            var2              = if (paired) "second" else split_by,
            paired            = paired,
            test_type         = test_type_categorical,
            test_alpha        = bold_significant_pvalues_at,
            perform_posthoc   = TRUE,
            p_adjust_method   = p_adjust_method,
            verbose           = FALSE
          )
        }, error = function(e) {
          message(sprintf(
            "[run_summarytable] run_assoc failed for '%s': %s",
            var_nm, conditionMessage(e)
          ))
          NULL
        })

        engine_map[[var_nm]] <- engine_result

        if (!is.null(engine_result) &&
            !is.null(engine_result$test_result) &&
            !is.na(engine_result$test_result$p.value)) {
          p_map[var_nm]         <- .fmt_p(engine_result$test_result$p.value)
          p_numeric_map[var_nm] <- engine_result$test_result$p.value
          test_map[var_nm]      <- engine_result$test_used
        } else {
          error_map[var_nm] <- TRUE
        }
      }
    }

    # -- 19d. Build superscript legend ----------------------------------------
    # Assign a letter (a, b, c, …) to each unique test name, in order of
    # first appearance across label_vars.
    # A user-supplied 'test_letters' key fixes the letters (and is listed in
    # full in the footnote, used or not); other tests get the next free letters.
    distinct_tests  <- unique(test_map[!is.na(test_map)])
    extra_tests     <- setdiff(distinct_tests, names(test_letters))
    tl_map          <- c(test_letters, stats::setNames(
      setdiff(letters, test_letters)[seq_along(extra_tests)],
      extra_tests
    ))
    # Map variable -> letter (NA for failed)
    var_letter <- stats::setNames(
      vapply(label_vars, function(v) {
        tn <- test_map[v]
        if (is.na(tn)) NA_character_ else tl_map[[tn]]
      }, character(1)),
      label_vars
    )

    any_failed <- any(error_map)

    # -- 19d.5. Post-hoc significance marking ---------------------------------
    # Only runs when requested; gated separately from the p-value/test-letter
    # machinery above since it needs the raw engine objects (posthoc_result /
    # contingency tables), not just the summarised p-value and test name.
    #
    # posthoc_marks : variable -> list(row_type = "label"|"level",
    #                                   cells    = list(stat_col -> numbers)      [continuous]
    #                                   by_level = list(level -> list(stat_col -> numbers)) [categorical]
    # posthoc_notes : variable -> character vector of footnote lines (numbered 1..k, restarting per variable)
    posthoc_marks <- list()
    posthoc_notes <- list()
    omnibus_notes <- list()
    .no_posthoc_note <- paste(
      "omnibus test significant, but no pairwise comparison/cell remained",
      "significant after post-hoc adjustment")

    if (mark_posthoc_significance) {
      # Maps split_by level -> stat_<index> column, following the same factor
      # level order gtsummary assigns to stat_1..stat_k (verified empirically:
      # tbl_summary orders `by` groups via `levels(factor(by_column))`).
      split_levels <- levels(factor(x_clean[[split_by]]))

      for (var_nm in label_vars) {
        if (error_map[var_nm]) next
        omnibus_p <- p_numeric_map[[var_nm]]
        if (is.na(omnibus_p) || omnibus_p >= bold_significant_pvalues_at) next
        engine_result <- engine_map[[var_nm]]
        if (is.null(engine_result)) next

        if (.is_continuous(var_nm)) {
          # ---- continuous: pairwise post-hoc already computed by run_diff ----
          ph <- engine_result$posthoc_result
          if (is.null(ph) || !is.data.frame(ph) || nrow(ph) == 0) next
          sig_ph <- ph[!is.na(ph$significant) & ph$significant, , drop = FALSE]
          if (nrow(sig_ph) == 0) {
            omnibus_notes[[var_nm]] <- .no_posthoc_note
            next
          }

          lines    <- character(0)
          cell_tbl <- list()
          for (k in seq_len(nrow(sig_ph))) {
            g1 <- sig_ph$group1[k]; g2 <- sig_ph$group2[k]
            idx1 <- match(g1, split_levels); idx2 <- match(g2, split_levels)
            lines <- c(lines, sprintf(
              "<sup>%d</sup> %s vs %s, p_adj = %s",
              k + 1L, g1, g2, .fmt_p(sig_ph$p.adj[k])
            ))
            for (idx in c(idx1, idx2)) {
              if (is.na(idx)) next
              key <- as.character(idx)
              cell_tbl[[key]] <- c(cell_tbl[[key]], k + 1L)
            }
          }
          if (length(lines) > 0) {
            posthoc_notes[[var_nm]] <- lines
            posthoc_marks[[var_nm]] <- list(row_type = "label", cells = cell_tbl)
          }

        } else {
          # ---- categorical: adjusted standardized residuals (Z-tests) --------
          # Computed independently of which omnibus test was used (chi-square,
          # Fisher's exact, or McNemar's): the residual is a property of the
          # observed/expected cell counts, not of the omnibus test itself.
          lvl_vec <- cat_level_map[[var_nm]]
          grp_vec <- x_clean[[split_by]]
          ct <- tryCatch(table(lvl_vec, grp_vec), error = function(e) NULL)
          if (is.null(ct) || any(dim(ct) < 2)) next

          chi <- tryCatch(suppressWarnings(stats::chisq.test(ct, correct = FALSE)),
                          error = function(e) NULL)
          if (is.null(chi) || is.null(chi$stdres)) next

          resid_m <- chi$stdres
          p_cells <- 2 * stats::pnorm(-abs(resid_m))
          # With two columns the cell residuals mirror each other, so only
          # nrow(p_cells) independent tests exist: adjust over one column.
          if (ncol(p_cells) == 2) {
            p_adj_m <- p_cells
            p_adj_m[] <- stats::p.adjust(p_cells[, 1], method = p_adjust_method)
          } else {
            p_adj_v <- stats::p.adjust(as.vector(p_cells), method = p_adjust_method)
            p_adj_m <- matrix(p_adj_v, nrow = nrow(p_cells), dimnames = dimnames(p_cells))
          }

          # 2x2: cell-level post hoc just repeats the omnibus test, so give a
          # one-line direction note for the omnibus footnote instead.
          if (all(dim(ct) == 2)) {
            pct  <- prop.table(ct, 2) * 100
            ri   <- which.max(resid_m[, 2])
            omnibus_notes[[var_nm]] <- sprintf(
              "%s more common in %s (%.1f%% vs %.1f%% in %s)",
              rownames(ct)[ri], colnames(ct)[2], pct[ri, 2], pct[ri, 1], colnames(ct)[1]
            )
            next
          }

          lines            <- character(0)
          cell_tbl_by_level <- list()
          num   <- 0L
          row_lvls <- rownames(resid_m)
          col_lvls <- colnames(resid_m)
          for (ri in seq_along(row_lvls)) {
            for (ci in seq_along(col_lvls)) {
              if (is.na(p_adj_m[ri, ci]) || p_adj_m[ri, ci] >= bold_significant_pvalues_at) next
              num <- num + 1L  # footnote label = num + 1 (1 is gtsummary statistic footnote)
              lvl_i <- row_lvls[ri]; grp_i <- col_lvls[ci]
              z_val <- resid_m[ri, ci]
              direction <- if (z_val > 0) "over-represented" else "under-represented"
              lines <- c(lines, sprintf(
                "<sup>%d</sup> %s \u00d7 %s: z = %.2f, p_adj = %s (%s: observed n = %d vs %.1f expected if independent)",
                num + 1L, lvl_i, grp_i, z_val, .fmt_p(p_adj_m[ri, ci]), direction,
                as.integer(ct[ri, ci]), chi$expected[ri, ci]
              ))
              idx <- match(grp_i, split_levels)
              if (is.na(idx)) next
              if (is.null(cell_tbl_by_level[[lvl_i]])) cell_tbl_by_level[[lvl_i]] <- list()
              key <- as.character(idx)
              cell_tbl_by_level[[lvl_i]][[key]] <- c(cell_tbl_by_level[[lvl_i]][[key]], num + 1L)
            }
          }
          if (length(lines) > 0) {
            posthoc_notes[[var_nm]] <- lines
            # level_counts (level -> stat_col_index -> observed n) lets the
            # injection step below identify the level shown on a gtsummary
            # "dichotomous" row (e.g. a Yes/No variable collapsed to a single
            # label row rather than two level rows) by matching its displayed
            # count, since such a row carries no level label to key on.
            level_counts <- list()
            for (ri in seq_along(row_lvls)) {
              cv <- list()
              for (ci in seq_along(col_lvls)) {
                idx <- match(col_lvls[ci], split_levels)
                if (is.na(idx)) next
                cv[[as.character(idx)]] <- as.numeric(ct[ri, ci])
              }
              level_counts[[row_lvls[ri]]] <- cv
            }
            posthoc_marks[[var_nm]] <- list(row_type = "level", by_level = cell_tbl_by_level,
                                            level_counts = level_counts)
          } else {
            omnibus_notes[[var_nm]] <- .no_posthoc_note
          }
        }
      }
    }

    # -- 19e. Inject p.value column into table body ---------------------------
    result_table <- result_table |>
      gtsummary::modify_table_body(function(tb) {
        # Add p.value column if absent (Option B - we never called add_p())
        if (!"p.value" %in% names(tb))
          tb$p.value <- NA_character_

        for (i in seq_len(dim(tb)[1])) {
          var_nm   <- tb$variable[i]
          row_type <- tb$row_type[i]
          if (row_type != "label") next
          if (!var_nm %in% label_vars) next

          if (error_map[var_nm]) {
            # em-dash + dagger superscript
            tb$p.value[i] <- "\u2014\u2020"
          } else {
            pv  <- p_map[var_nm]
            ltr <- var_letter[var_nm]
            # Bold wrapper (we apply bold later via modify_table_body;
            # store raw value + superscript here)
            tb$p.value[i] <- if (!is.na(ltr))
              paste0(pv, " (", ltr, ")")
            else
              pv
          }
        }
        tb
      })

    # -- 19e.5. Inject post-hoc superscript sentinels into stat_ cells --------
    # Append a " #n[,n...]#" sentinel to the relevant stat_<i> cell(s); this is
    # converted to a real <sup> after as_gt() (section 19g.5), mirroring the
    # p.value letter-superscript approach above.
    if (mark_posthoc_significance && length(posthoc_marks) > 0) {
      result_table <- result_table |>
        gtsummary::modify_table_body(function(tb) {
          stat_cols_all <- names(tb)[grepl("^stat_", names(tb))]

          .append_mark <- function(col_nm, i, nums) {
            if (!col_nm %in% stat_cols_all) return(invisible())
            cell <- tb[[col_nm]][i]
            if (is.na(cell) || !nzchar(cell)) return(invisible())
            tb[[col_nm]][i] <<- paste0(cell, " #", paste(sort(unique(nums)), collapse = ","), "#")
          }

          for (i in seq_len(dim(tb)[1])) {
            var_nm <- tb$variable[i]
            if (is.null(var_nm) || is.na(var_nm) || !var_nm %in% names(posthoc_marks)) next
            mk <- posthoc_marks[[var_nm]]

            if (mk$row_type == "label" && tb$row_type[i] == "label") {
              for (key in names(mk$cells)) {
                .append_mark(paste0("stat_", key), i, mk$cells[[key]])
              }
            } else if (mk$row_type == "level" && tb$row_type[i] == "level") {
              lvl_label <- tb$label[i]
              if (!is.null(lvl_label) && lvl_label %in% names(mk$by_level)) {
                cell_map <- mk$by_level[[lvl_label]]
                for (key in names(cell_map)) {
                  .append_mark(paste0("stat_", key), i, cell_map[[key]])
                }
              }
            } else if (mk$row_type == "level" && tb$row_type[i] == "label" &&
                       !is.null(mk$level_counts)) {
              # gtsummary "dichotomous" display: a binary variable (e.g.
              # Yes/No) collapsed to a single label row showing counts for
              # just one level, with no level label to key on. Identify the
              # shown level per group column by matching its displayed count
              # against each candidate level's known count; skip ambiguous
              # (tied) or unparseable cells rather than guess.
              for (col_nm in stat_cols_all) {
                cell <- tb[[col_nm]][i]
                if (is.na(cell) || !nzchar(cell)) next
                n_match <- regmatches(cell, regexpr("^[0-9]+", cell))
                if (!length(n_match)) next
                n_val <- as.numeric(n_match)
                key   <- sub("^stat_", "", col_nm)
                matching_levels <- names(mk$level_counts)[vapply(
                  mk$level_counts,
                  function(lc) !is.null(lc[[key]]) && isTRUE(lc[[key]] == n_val),
                  logical(1)
                )]
                if (length(matching_levels) != 1L) next
                nums <- mk$by_level[[matching_levels]][[key]]
                if (!is.null(nums)) .append_mark(col_nm, i, nums)
              }
            }
          }
          tb
        })
    }

    # -- 19f. Modify p.value column header ------------------------------------
    result_table <- result_table |>
      gtsummary::modify_header(p.value = "**p-value**")

    # -- 19g. Convert to gt --------------------------------------------------
    result_table <- result_table |> gtsummary::as_gt()

    # -- 19g.5. Convert post-hoc sentinels to real superscripts ---------------
    if (mark_posthoc_significance && length(posthoc_marks) > 0) {
      result_table <- result_table |>
        gt::text_transform(
          locations = gt::cells_body(columns = dplyr::starts_with("stat_")),
          fn = function(x_cell) {
            gsub(" #([0-9]+(?:,[0-9]+)*)#$", "<sup>\\1</sup>", x_cell, perl = TRUE)
          }
        )
    }

    # Reformat p-value cells: "0.043 (a)" -> "0.043<sup>a</sup>"
    result_table <- result_table |>
      gt::text_transform(
        locations = gt::cells_body(columns = "p.value"),
        fn = function(x_cell) {
          gsub(
            "([^\\s]+) \\(([a-z])\\)",
            "\\1<sup>\\2</sup>",
            x_cell,
            perl = TRUE
          )
        }
      )

    # Bold significant p-values if requested
    if (bold_significant_pvalues) {
      # Use unrounded p-values so e.g. 0.0496 (displayed "0.050") is still bolded
      num_p_map <- p_numeric_map

      tb_body2 <- result_table[["_data"]]
      if (!is.null(tb_body2)) {
        sig_rows <- which(vapply(seq_len(dim(tb_body2)[1]), function(i) {
          var_nm <- tb_body2$variable[i]
          if (is.null(var_nm) || !var_nm %in% label_vars) return(FALSE)
          pv <- num_p_map[var_nm]
          if (is.na(pv)) return(FALSE)
          pv < bold_significant_pvalues_at
        }, logical(1)))

        if (length(sig_rows) > 0) {
          result_table <- result_table |>
            gt::tab_style(
              style     = gt::cell_text(weight = "bold"),
              locations = gt::cells_body(
                columns = "p.value",
                rows    = sig_rows
              )
            )
        }
      }
    }

    # -- 19h. Add footnotes ---------------------------------------------------
    # Unicode superscript letters a-z for use in footnote labels.
    # This avoids gt adding its own numeric counter alongside our letters.
    superscript_map <- c(
      a = "\u1d43", b = "\u1d47", c = "\u1d9c", d = "\u1d48",
      e = "\u1d49", f = "\u1da0", g = "\u1d4d", h = "\u02b0",
      i = "\u2071",  j = "\u02b2", k = "\u1d4f", l = "\u02e1",
      m = "\u1d50", n = "\u207f", o = "\u1d52", p = "\u1d56",
      r = "\u02b3", s = "\u02e2", t = "\u1d57", u = "\u1d58",
      v = "\u1d5b", w = "\u02b7", x = "\u02e3", y = "\u02b8",
      z = "\u1dbb"
    )

    # Remove gt's automatic footnote numbering from the p.value column label
    # by suppressing source notes added via tab_footnote on column labels.
    # We instead append a single clean footnote block as a source note so
    # gt does not inject superscript numbers into the column header.
    footnote_lines <- character(0)
    for (test_nm in names(tl_map)) {
      ltr     <- tl_map[[test_nm]]
      sup_chr <- superscript_map[ltr]
      if (is.na(sup_chr)) sup_chr <- paste0("(", ltr, ")")
      footnote_lines <- c(footnote_lines, paste0(sup_chr, " ", test_nm))
    }
    if (any_failed) {
      footnote_lines <- c(footnote_lines,
        "\u2020 p-value could not be computed for this variable.")
    }

    # Direction of significant 2x2 associations
    if (length(omnibus_notes) > 0) {
      footnote_lines <- c(footnote_lines, "")
      for (var_nm in names(omnibus_notes)) {
        var_lbl <- unique(tb_body$var_label[tb_body$variable == var_nm])[1]
        if (is.null(var_lbl) || is.na(var_lbl)) var_lbl <- var_nm
        footnote_lines <- c(footnote_lines, sprintf("<b>%s</b>: %s", var_lbl, omnibus_notes[[var_nm]]))
      }
    }

    # Post-hoc footnote block: numbering restarts at 1 for each variable, so
    # the variable label must be included to disambiguate across variables.
    if (mark_posthoc_significance && length(posthoc_notes) > 0) {
      footnote_lines <- c(footnote_lines, "")
      footnote_lines <- c(footnote_lines, sprintf(
        "Post-hoc significance (p-value adjustment: %s):", p_adjust_method
      ))
      for (var_nm in label_vars) {
        if (!var_nm %in% names(posthoc_notes)) next
        var_lbl <- unique(tb_body$var_label[tb_body$variable == var_nm])[1]
        if (is.null(var_lbl) || is.na(var_lbl)) var_lbl <- var_nm
        footnote_lines <- c(footnote_lines, sprintf(
          "<b>%s</b>: %s", var_lbl, paste(posthoc_notes[[var_nm]], collapse = "; ")
        ))
      }
    }

    # Append all footnote lines as a single source note so gt renders them
    # cleanly without adding numeric superscripts to the column header.
    result_table <- result_table |>
      gt::tab_source_note(
        source_note = gt::html(paste(footnote_lines, collapse = "<br>"))
      )

  } else {
    # No inferential p-values: just convert to gt for title addition below
    result_table <- result_table |> gtsummary::as_gt()
  }

  # ---------------------------------------------------------------------------
  # 20. Table title
  # ---------------------------------------------------------------------------
  if (!is.null(table_name)) {
    title_text <- if (identical(table_name, "auto")) {
      prefix <- if (add_inferential_pvalues)
        "Inferential Statistics" else "Descriptive Statistics"
      if (!is.null(strata_by) && !is.null(split_by_header)) {
        paste0(prefix, " Stratified by ", strata_by,
               " and ", split_by_header, " Columns")
      } else if (is.null(strata_by) && !is.null(split_by_header)) {
        paste0(prefix, " Stratified by ", split_by_header, " Column")
      } else {
        prefix
      }
    } else {
      table_name
    }
    if (identical(table_name, "auto") && in_subgroup)
      title_text <- paste0(title_text, " (", sg_label, ")")

    result_table <- result_table |>
      gt::tab_header(title = gt::md(paste0("**", title_text, "**")))
  }

  # ---------------------------------------------------------------------------
  # 21. Return
  # ---------------------------------------------------------------------------

  result_table
}
