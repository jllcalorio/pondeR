#' Run Single-Variable Association Tests
#'
#' This function performs univariate statistical tests on categorical variables 
#' to assess the distribution of levels. It automatically applies \code{\link{binom.test}} 
#' for binomial variables (exactly 2 levels) and \code{\link{chisq.test}} for multinomial 
#' variables (> 2 levels).
#'
#' @param x A data frame containing the variables to be analyzed.
#' @param y A character vector of column names in \code{x} to analyze. 
#'   Defaults to all categorical (factor or character) variables.
#' @param subgroup A character vector of column names in \code{x} to use for 
#'   stratified analysis. If provided, tests are run within each level of each subgroup.
#' @param force_categorical A character vector of column names that should be 
#'   treated as categorical even if they are stored as other types (e.g., integers).
#' @param ... Additional arguments for \code{\link{binom.test}} (e.g.
#'   \code{conf.level}, \code{alternative}) or \code{\link{chisq.test}} (e.g.
#'   \code{simulate.p.value}); each test receives the arguments it accepts.
#'   The null proportion \code{p} goes to the binomial test when it is a
#'   single number, and to the goodness-of-fit test of a variable with as many
#'   levels as \code{p} has values.
#'
#' @return A list with the following components:
#' \itemize{
#'   \item \code{summary_table}: A data frame summarizing the test results.
#'     Columns are \code{Variable}, \code{Test}, \code{Proportion} (estimated
#'     proportion for binomial tests), \code{95\% CI lower}, \code{95\% CI upper}
#'     (binomial tests), \code{Statistic} (e.g. chi-squared value),
#'     \code{p-value}, \code{ES measure}, \code{ES}, \code{Magnitude},
#'     \code{Note} and \code{Interpretation}, preceded by
#'     \code{Subgroup} and \code{Level} when \code{subgroup} is used.
#'     For tests where a specific metric is not applicable, its column will contain \code{NA}.
#'   \item \code{raw_results}: A named list containing the full test objects
#'     returned by the underlying R functions.
#' }
#'
#' @details
#' \strong{Effect sizes.} The binomial test reports Cohen's h, the distance
#' between the observed proportion \eqn{p} and the null proportion
#' \eqn{p_0} (\code{p} in \code{...}, default 0.5) on the arcsine scale,
#' \eqn{h = 2\arcsin\sqrt{p} - 2\arcsin\sqrt{p_0}}. The goodness-of-fit test
#' reports Cohen's w, \eqn{w = \sqrt{\chi^2 / n}}. \code{Magnitude} uses the
#' benchmarks of Cohen (1988), as in the \pkg{sampsizer} package: h 0.2
#' small, 0.5 medium, 0.8 large; w 0.1, 0.3, 0.5. A value within 1% of a
#' benchmark takes its name, a value between two is labelled with both (e.g.
#' \code{"small-to-medium"}), and a value below the first is
#' \code{"below small"}.
#'
#'
#' @author John Lennon L. Calorio
#' 
#' @export
#' @note
#' The test each variable gets. Variables are factor, character or logical
#' columns with one row per subject (list numeric codes in
#' \code{force_categorical}); missing values are ignored.
#'
#' | **Levels** | **Test** | **Null hypothesis** |
#' |---|---|---|
#' | 2 | Exact binomial test | The first level has proportion `p` (default 0.5) |
#' | 3 or more | Chi-square goodness of fit | The levels have proportions `p` (default equal) |
#'
#' The first level is the first factor level, or the first alphabetically for
#' character columns. With \code{subgroup}, each variable is tested within
#' every level of each subgroup column.
#'
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Pearson K (1900). On the criterion that a given system of deviations from
#'   the probable in the case of a correlated system of variables is such that
#'   it can be reasonably supposed to have arisen from random sampling.
#'   \emph{Philosophical Magazine}, 50(302), 157-175.
#'   \doi{10.1080/14786440009463897}
#'
#' @examples
#' run_single_assoc(mtcars, y = "am", force_categorical = "am")
#'
#' run_single_assoc(iris, y = "Species")
#'
#' run_single_assoc(mtcars, y = "am", subgroup = "vs", force_categorical = c("am", "vs"))
run_single_assoc <- function(x, 
                             y = NULL, 
                             subgroup = NULL,
                             force_categorical = NULL, 
                             ...) {
  
  # 1. Input Validation
  if (!is.data.frame(x)) {
    stop("Input 'x' must be a data frame.")
  }

  # Copy to local df to avoid side effects
  df_proc <- x
  miss <- setdiff(c(y, subgroup), names(df_proc))
  if (length(miss)) stop("Column(s) not found in 'x': ", paste(miss, collapse = ", "))

  # Each test gets the arguments it accepts; `p` goes to the test it fits
  dots <- list(...)
  run_test <- function(f, counts) {
    a <- dots[intersect(names(dots), names(formals(f)))]
    if (!is.null(a$p) && length(a$p) != (if (length(counts) == 2L) 1L else length(counts)))
      a$p <- NULL
    do.call(f, c(list(counts), a))
  }

  # 2. Handle force_categorical
  if (!is.null(force_categorical)) {
    for (col in force_categorical) {
      if (col %in% names(df_proc)) {
        df_proc[[col]] <- as.factor(df_proc[[col]])
      } else {
        warning(paste("Variable", col, "not found in data frame. Skipping conversion."))
      }
    }
  }

  # 3. Identify target variables (y)
  if (is.null(y)) {
    # Detect factors, characters, and logicals
    y <- names(df_proc)[vapply(df_proc, function(v) is.factor(v) || is.character(v) || is.logical(v), logical(1))]
  } else {
    # Filter provided variables to keep only categorical ones (factors, characters, logicals)
    is_cat <- vapply(y, function(nm) {
      val <- df_proc[[nm]]
      is.factor(val) || is.character(val) || is.logical(val)
    }, logical(1))
    if (any(!is_cat)) {
      warning(paste("Skipping non-categorical variables:", paste(y[!is_cat], collapse = ", ")))
      y <- y[is_cat]
    }
  }

  if (length(y) == 0) {
    message("No categorical variables identified for analysis.")
    return(NULL)
  }

  # 4. Iterative Testing
  res_list <- list()
  table_rows <- list()

  # Helper to determine stratification
  strat_list <- if (is.null(subgroup)) {
    list(list(name = "Global", level = "All", data = df_proc))
  } else {
    unlist(lapply(subgroup, function(sub) {
      lvls <- if (is.factor(df_proc[[sub]])) {
        levels(droplevels(df_proc[[sub]]))
      } else {
        sort(unique(stats::na.omit(df_proc[[sub]])))
      }
      lapply(lvls, function(l) {
        list(name = sub, level = as.character(l), data = df_proc[which(df_proc[[sub]] == l), , drop = FALSE])
      })
    }), recursive = FALSE)
  }

  for (strat in strat_list) {
    current_df <- strat$data
    strat_name <- strat$name
    strat_lvl  <- strat$level

    for (var_name in y) {
      # Skip the variable if it is currently being used for stratification
      if (var_name == strat_name) next

      res_key <- if (strat_name == "Global") var_name else paste(strat_name, strat_lvl, var_name, sep = "_")
      vec <- current_df[[var_name]]
      counts <- table(vec, useNA = "no")
      n_levels <- length(counts)

      if (n_levels < 2) {
        table_rows[[res_key]] <- data.frame(
          subgroup = strat_name,
          group_level = strat_lvl,
          feature = var_name,
          method = "None",
          estimate = NA_real_,
          lower_95_ci = NA_real_,
          upper_95_ci = NA_real_,
          test_statistic = NA_real_,
          p_value = NA_real_,
          es_metric = NA_character_,
          es = NA_real_,
          magnitude = NA_character_,
          note = "Insufficient levels (<2)",
          interpretation = "Not applicable (insufficient levels)",
          stringsAsFactors = FALSE
        )
        next
      }

      if (n_levels == 2) {
        test_res <- run_test(stats::binom.test, counts)
        res_list[[res_key]] <- test_res

        lower_95_ci <- test_res$conf.int[1]
        upper_95_ci <- test_res$conf.int[2]

        interpretation_text <- ifelse(test_res$p.value < 0.05,
                                      "Significantly different",
                                      "Not significantly different")
        # Cohen's h: arcsine distance between the observed and null proportions
        h <- 2 * asin(sqrt(test_res$estimate[[1]])) - 2 * asin(sqrt(test_res$null.value[[1]]))

        table_rows[[res_key]] <- data.frame(
          subgroup = strat_name,
          group_level = strat_lvl,
          feature = var_name,
          method = test_res$method,
          estimate = test_res$estimate[[1]],
          lower_95_ci = lower_95_ci,
          upper_95_ci = upper_95_ci,
          test_statistic = NA_real_,
          p_value = test_res$p.value,
          es_metric = "Cohen's h",
          es = h,
          magnitude = .es_label(h, "h"),
          note = paste0("Prop: ", names(test_res$estimate)[1]),
          interpretation = interpretation_text,
          stringsAsFactors = FALSE
        )
      } else {
        test_res <- run_test(stats::chisq.test, counts)
        res_list[[res_key]] <- test_res

        interpretation_text <- ifelse(test_res$p.value < 0.05,
                                      "Significantly different distribution",
                                      "Not significantly different distribution")
        w <- sqrt(unname(test_res$statistic) / sum(counts))   # Cohen's w

        table_rows[[res_key]] <- data.frame(
          subgroup = strat_name,
          group_level = strat_lvl,
          feature = var_name,
          method = test_res$method,
          estimate = NA_real_,
          lower_95_ci = NA_real_,
          upper_95_ci = NA_real_,
          test_statistic = unname(test_res$statistic),
          p_value = test_res$p.value,
          es_metric = "Cohen's w",
          es = w,
          magnitude = .es_label(w, "w"),
          note = "Goodness of fit",
          interpretation = interpretation_text,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  summary_table <- do.call(rbind, table_rows)
  rownames(summary_table) <- NULL
  ci <- sprintf("%g%% CI", 100 * (dots$conf.level %||% 0.95))
  names(summary_table) <- c("Subgroup", "Level", "Variable", "Test", "Proportion",
                            paste(ci, "lower"), paste(ci, "upper"), "Statistic", "p-value",
                            "ES measure", "ES", "Magnitude", "Note", "Interpretation")
  if (is.null(subgroup)) summary_table[c("Subgroup", "Level")] <- NULL

  return(list(summary_table = summary_table, raw_results = res_list))
}
