# Analyses offered by the app. Each spec says which inputs to show, how to
# build the pondeR calls from them (`build`) and what to display from the
# results (`show`). To add an analysis, add a spec() to SPECS at the bottom.
#
# build(v, ctx) gets the input values `v` (NULL when empty or hidden; v$src is
# "data" or "di") and `ctx` (list(data, di, qc)). It returns a named list of
# calls; each result is stored under its name ("role"), which the app renames
# to unique object names (res -> diff_3, plt -> diff_3_plt). Unnamed calls
# run for their side effect. The same calls are written to the R script.
#
# show(R, v) gets the results by role and returns list(tables = named list of
# data frames, plots = named list of plots, gt = optional gt table).

# ---- Inputs ----------------------------------------------------------------------
# when: named list of conditions on other inputs, all of which must hold, e.g.
#   list(src = "data") or list(design = c("paired", "rm"), plots = TRUE)
inp <- function(type, id, label, tip = NULL, when = NULL, adv = FALSE, ...)
  list(type = type, id = id, label = label, tip = tip, when = when, adv = adv, ...)

# Column picker. kind: "num", "cat" or "any". from: "meta" lists the data
# columns, or the sample information of a dimsprepr result; "feat" lists the
# data columns, or the features of a dimsprepr result.
pick <- function(id, label, kind = "any", multiple = FALSE, from = "meta", default = NULL,
                 required = FALSE, placeholder = NULL, ...)
  inp("col", id, label, kind = kind, multiple = multiple, from = from, default = default,
      required = required, placeholder = placeholder, ...)
# Values of the column chosen in input `of`; first = TRUE pre-selects the first value
lvls <- function(id, label, of, multiple = TRUE, default = NULL, first = FALSE, ...)
  inp("lvl", id, label, of = of, multiple = multiple, default = default, first = first, ...)
num <- function(id, label, value, min = NA, max = NA, step = NA, ...)
  inp("num", id, label, value = value, min = min, max = max, step = step, ...)
sel <- function(id, label, choices, selected = NULL, multiple = FALSE, ...)
  inp("sel", id, label, choices = choices, selected = selected %||% (if (!multiple) choices[[1]]),
      multiple = multiple, ...)
chk <- function(id, label, value = FALSE, ...) inp("chk", id, label, value = value, ...)
txt <- function(id, label, value = "", placeholder = NULL, ...)
  inp("txt", id, label, value = value, placeholder = placeholder, ...)

# excl: column pickers that cannot share a column (a column chosen in one is
# greyed out in the others); swap: c(from = "to") puts a button on the chosen
# columns of picker `from` that moves them to picker `to`
spec <- function(id, group, title, desc, funs, template, inputs, build, show,
                 di = FALSE, seed = FALSE, needs = NULL, data_note = NULL, icon = "chart-simple",
                 excl = NULL, swap = NULL)
  list(id = id, group = group, title = title, desc = desc, funs = funs, template = template,
       inputs = inputs, build = build, show = show, di = di, seed = seed, needs = needs,
       data_note = data_note, icon = icon, excl = excl, swap = swap)

# ---- Shared choices ------------------------------------------------------------------
P_ADJ <- c("Benjamini-Hochberg (FDR)" = "BH", "Bonferroni" = "bonferroni", "Holm" = "holm",
           "Hochberg" = "hochberg", "Hommel" = "hommel", "Benjamini-Yekutieli" = "BY", "None" = "none")
TEST_TYPE <- c("Automatic (checks normality and variances)" = "auto",
               "Parametric (t test / ANOVA)" = "parametric",
               "Non-parametric (Wilcoxon / Kruskal-Wallis)" = "nonparametric")
THEMES <- c("Nature" = "nature", "Classic" = "classic", "PLOS" = "plos", "Minimal" = "minimal",
            "Black & white" = "bw", "Light" = "light", "Dark" = "dark", "Gray" = "gray")
SCALE <- c("Auto (unit variance)" = "auto", "Pareto" = "pareto", "Mean-centre only" = "mean",
           "None (data already scaled)" = "none")
TRANSFORM <- c("None" = "none", "log2" = "log2", "log10" = "log10", "Square root" = "sqrt",
               "Cube root" = "cbrt")

# ---- Small helpers for build() and show() ------------------------------------------------
src_obj <- function(v) if (identical(v$src, "di")) quote(di) else quote(data)
# x argument: the dimsprepr result, or the chosen (or all numeric) data columns
feat_x <- function(v, ctx, cols = v$feat) {
  if (identical(v$src, "di")) return(quote(di))
  cols_of(quote(data), cols %||% all_numeric(ctx$data, v$.used))
}
# "All numeric columns": leaves out columns picked for other roles and usual
# sample-information columns (batch, injection order, IDs)
META_NAMES <- c("batch", "injectionsequence", "injection", "injectionorder", "runorder", "order",
                "sample", "sampleid", "subjectid", "id")
all_numeric <- function(df, used = NULL) {
  nm <- names(df)[vapply(df, is.numeric, TRUE)]
  nm[!nm %in% used & !tolower(nm) %in% META_NAMES]
}
# The chosen data columns, or every numeric column not picked for another input
feat_cols <- function(v, ctx) v$feat %||% all_numeric(ctx$data, v$.used)
meta_arg <- function(v) if (identical(v$src, "di")) NULL else quote(data)
# With a dimsprepr result the QC labels must stay excluded when other groups are
qc_plus <- function(v, ctx, x) if (identical(v$src, "di") && length(x)) union(ctx$qc, x) else x
none_null <- function(x) if (is.null(x) || identical(x, "none") || identical(x, "")) NULL else x
need <- function(ok, msg) if (!length(ok) || !isTRUE(as.logical(ok[[1]]))) stop(msg, call. = FALSE)
num_list <- function(s) {
  x <- suppressWarnings(as.numeric(strsplit(trimws(s %||% ""), "[,; ]+")[[1]]))
  x[!is.na(x)]
}
bt <- function(x) ifelse(make.names(x) == x, x, paste0("`", x, "`"))

# Moves p-value columns next to the test statistic, so they are seen first
p_first <- function(df, after = c("Variable", "Outcome", "Feature", "Statistic", "df")) {
  if (is.null(df)) return(NULL)
  p <- intersect(c("p-value", "Adjusted p-value", "Significant"), names(df))
  lead <- intersect(after, names(df))
  out <- df[c(lead, p, setdiff(names(df), c(lead, p)))]
  attr(out, "notes") <- attr(df, "notes")
  out
}

tables <- function(...) {
  x <- list(...)
  x[!vapply(x, function(d) is.null(d) || (is.data.frame(d) && !ncol(d)), TRUE)]
}
rbind_fill <- function(lst) {
  lst <- Filter(function(d) is.data.frame(d) && nrow(d), lst)
  if (!length(lst)) return(NULL)
  cols <- unique(unlist(lapply(lst, names)))
  out <- do.call(rbind, lapply(lst, function(d) {
    for (cc in setdiff(cols, names(d))) d[[cc]] <- NA
    d[cols]
  }))
  rownames(out) <- NULL
  out
}
plots_of <- function(x, n = 30) {
  if (is.null(x)) return(list())
  if (is_drawable(x)) return(list(x))
  x <- Filter(is_drawable, x)
  if (length(x) > n) x <- x[seq_len(n)]
  x
}

# One row summarising a single-outcome run_diff result
diff_row <- function(r) {
  es <- r$effect_size
  data.frame(Outcome = r$outcome, Test = r$test_used,
             Statistic = unname(r$test_result$statistic[1] %||% NA),
             df = paste(signif(unname(r$test_result$parameter), 4), collapse = ", "),
             `p-value` = r$test_result$p.value %||% NA,
             `Effect size` = if (is.list(es)) es$metric %||% NA else NA,
             Estimate = if (is.list(es)) es$estimate %||% NA else NA,
             `95% CI` = if (is.list(es) && !is.null(es$ci_low)) sprintf("%.3f to %.3f", es$ci_low, es$ci_high) else NA,
             Magnitude = if (is.list(es)) es$magnitude %||% NA else NA,
             check.names = FALSE, stringsAsFactors = FALSE)
}

ANTHRO <- c(wfa = "Weight-for-age", hfa = "Length/height-for-age", wfh = "Weight-for-length/height",
            bmifa = "BMI-for-age", hcfa = "Head circumference-for-age", acfa = "Arm circumference-for-age")

# ============================================================================================
SPECS <- list(

  # ---- Describe & compare ------------------------------------------------------------------
  spec("summary", "Describe & compare", "Summary table (Table 1)",
    "Descriptive statistics of many variables at once, optionally split by group with p-values (tests chosen automatically, with post hoc letters).",
    "run_summarytable", "clinical", di = TRUE, icon = "table-list",
    data_note = "One row per participant. Any mix of numeric and categorical columns; a categorical column to split by.",
    excl = c("feat", "split_by", "strata"),
    inputs = list(
      pick("feat", "Variables to summarise", "any", multiple = TRUE, from = "feat",
           placeholder = "All columns (all features)", tip = "Leave empty to summarise every column except the split column."),
      pick("split_by", "Split by (table columns)", "cat", default = c("Group", "group", "Treatment", "Arm"),
           tip = "A categorical column; one table column per level."),
      lvls("filter", "Leave out these groups", of = "split_by"),
      chk("pvals", "Add p-values", tip = "Tests are chosen per variable: t test/ANOVA or non-parametric tests for numeric variables, chi-square or Fisher's test for categorical ones."),
      sel("cont", "Numeric variables as", c("Mean ± SD" = "meanSD", "Mean (SD)" = "meanSD2", "Median (IQR)" = "medianIQR",
                                             "Mean" = "mean", "Median" = "median")),
      sel("catstat", "Categorical variables as", c("n (%)" = "n_percent", "n" = "n", "%" = "percent")),
      sel("ttc", "Test for numeric variables", TEST_TYPE, when = list(pvals = TRUE), adv = TRUE),
      sel("ttk", "Test for categorical variables", c("Automatic" = "auto", "Chi-square" = "chisq", "Fisher's exact" = "fisher"),
          when = list(pvals = TRUE), adv = TRUE),
      chk("paired", "Paired data", when = list(pvals = TRUE), adv = TRUE),
      chk("posthoc", "Mark post hoc differences with letters", TRUE, when = list(pvals = TRUE), adv = TRUE),
      sel("padj", "Post hoc p-value adjustment", P_ADJ, "bonferroni", when = list(pvals = TRUE), adv = TRUE),
      num("digits_p", "Decimals for p-values", 3, 1, 6, 1, when = list(pvals = TRUE), adv = TRUE),
      pick("strata", "Stratify first by", "cat", adv = TRUE, tip = "A second categorical column (cannot be combined with p-values)."),
      sel("missing", "Show missing values", c("If any" = "ifany", "No" = "no", "Always" = "always"), adv = TRUE),
      pick("fcat", "Treat as categorical", "any", multiple = TRUE, adv = TRUE, tip = "Numeric codes (e.g. 0/1) to summarise as categories."),
      pick("fcont", "Treat as numeric", "any", multiple = TRUE, adv = TRUE),
      txt("title", "Table title", "auto", adv = TRUE, tip = "'auto' writes a title; leave empty for none.")),
    build = function(v, ctx) {
      need(is.null(v$strata) || !isTRUE(v$pvals), "Stratification cannot be combined with p-values.")
      feat <- v$feat
      if (is.null(feat) && !identical(v$src, "di") && length(ids <- id_cols(ctx$data)))
        feat <- setdiff(names(ctx$data), c(ids, v$split_by, v$strata))  # identifiers left out
      res <- mk("run_summarytable", src_obj(v), summarize_what = feat, split_by = v$split_by,
                    filter = v$filter, strata_by = v$strata, continuous_statistics = v$cont,
                    categorical_statistics = v$catstat, display_missing = v$missing,
                    force_categorical = v$fcat, force_continuous = v$fcont,
                    add_inferential_pvalues = v$pvals, test_type_continuous = v$ttc,
                    test_type_categorical = v$ttk, paired = v$paired,
                    mark_posthoc_significance = v$posthoc, p_adjust_method = v$padj,
                    n_digits_pvalues = v$digits_p, table_name = v$title)
      if (is.null(v$title)) res["table_name"] <- list(NULL)  # empty title: no title
      list(res = res)
    },
    show = function(R, v) list(gt = R$res, tables = list("Summary table" = gt_df(R$res)))),

  spec("diff", "Describe & compare", "Compare groups (numeric outcomes)",
    "Group differences in one or more numeric outcomes: t test, ANOVA, Welch, Mann-Whitney, Kruskal-Wallis, paired and repeated-measures tests, chosen from normality and variance checks, with effect sizes and post hoc tests.",
    c("run_diff", "plot_diff"), "clinical", di = TRUE, icon = "chart-column",
    data_note = "One row per observation: numeric outcome columns and a group column. Paired or repeated data in long format with a subject ID (see the repeated-measures template).",
    excl = c("feat", "group", "subject", "within"),
    inputs = list(
      pick("feat", "Outcome(s)", "num", multiple = TRUE, from = "feat", placeholder = "All numeric columns"),
      pick("group", "Group", "cat", default = c("Group", "group", "Treatment", "Time"),
           tip = "The groups to compare. For paired data: the two time points or conditions."),
      lvls("filter", "Leave out these groups", of = "group"),
      sel("design", "Design", c("Independent groups" = "indep", "Paired (two related measurements)" = "paired",
                                "Repeated measures (within-subject factor)" = "rm"), when = list(src = "data")),
      pick("subject", "Subject ID", "any", default = c("SubjectID", "ID", "Subject"),
           when = list(src = "data", design = c("paired", "rm"))),
      pick("within", "Within-subject factor", "cat", default = c("Time"), when = list(src = "data", design = "rm"),
           tip = "E.g. time point. 'Group' above then becomes the between-subject factor (optional)."),
      sel("test", "Test", TEST_TYPE),
      sel("padj", "P-value adjustment (post hoc and across outcomes)", P_ADJ),
      sel("plots", "Plots", c("All outcomes" = "all", "Significant outcomes only" = "sig", "None" = "none")),
      sel("ptype", "Plot type", c("Box plot" = "boxplot", "Violin plot" = "violin"), when = list(plots = c("all", "sig"))),
      chk("hide_ns", "Hide non-significant comparisons", TRUE, when = list(plots = c("all", "sig")), adv = TRUE),
      chk("p_num", "Show p-values instead of stars", when = list(plots = c("all", "sig")), adv = TRUE),
      chk("global_p", "Show the overall p-value", when = list(plots = c("all", "sig")), adv = TRUE),
      lvls("order", "Group order", of = "group", adv = TRUE, tip = "Order of the groups in tables and plots."),
      num("alpha", "Significance level", 0.05, 0.001, 0.2, 0.01, adv = TRUE)),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      design <- if (di) "indep" else v$design %||% "indep"
      feat <- if (di) v$feat else feat_cols(v, ctx)
      need(di || length(feat), "There are no numeric columns to compare: choose the outcome(s).")
      need(design == "rm" || length(v$group), "Choose the group column.")
      need(design != "rm" || (length(v$within) && length(v$subject)), "Repeated measures need the within-subject factor and the subject ID.")
      multi <- di || length(feat) > 1
      steps <- list(res = mk("run_diff", src_obj(v), outcome = feat, group = v$group,
                             filter = qc_plus(v, ctx, v$filter),
                             within = if (design == "rm") v$within, subject_id = if (design != "indep") v$subject,
                             paired = design == "paired", test_type = v$test, p_adjust_method = v$padj,
                             group_order = v$order, test_alpha = v$alpha, summary_table = if (multi) TRUE))
      if (!identical(v$plots, "none") && design != "rm")
        steps$plt <- if (multi) mk("plot_diff", quote(res), plot_type = v$ptype, hide_ns = v$hide_ns,
                                   show_p_numeric = v$p_num, show_global_p = v$global_p, test_alpha = v$alpha)
          else mk("plot_diff", quote(data), outcome = feat, group = v$group, test_type = v$test,
                  p_adjust_method = v$padj, paired = design == "paired", group_order = v$order, plot_type = v$ptype,
                  hide_ns = v$hide_ns, show_p_numeric = v$p_num, show_global_p = v$global_p, test_alpha = v$alpha)
      steps
    },
    show = function(R, v) {
      r <- R$res
      plt <- if (!is.null(R$plt)) plots_of(if (identical(v$plots, "sig")) R$plt$significant_plots else R$plt$plots)
      if (!is.null(r$summary_table)) {
        outs <- names(r)[vapply(r, function(o) inherits(o, "run_diff"), TRUE)]
        each <- function(el) rbind_fill(lapply(outs, function(o)
          if (is.data.frame(r[[o]][[el]]) && nrow(r[[o]][[el]])) cbind(Outcome = o, as_df(r[[o]][[el]]))))
        list(tables = tables(Results = p_first(as_df(r$summary_table)), `Post hoc comparisons` = each("posthoc_result"),
                             `Descriptive statistics` = each("data_summary"), `Assumption checks` = each("assumptions")),
             plots = plt)
      } else {
        list(tables = tables(Result = diff_row(r), `Descriptive statistics` = as_df(r$data_summary),
                             `Post hoc comparisons` = as_df(r$posthoc_result), `ANOVA table` = as_df(r$anova_table),
                             `Assumption checks` = as_df(r$assumptions)),
             plots = plt)
      }
    }),

  spec("assoc", "Describe & compare", "Association of categorical variables",
    "Chi-square, Fisher's exact or McNemar test between categorical variables, with Cramer's V / phi / odds ratio and post hoc comparisons.",
    c("run_assoc", "plot_bar"), "clinical", icon = "table-cells",
    data_note = "One row per participant with categorical columns (numeric codes such as 0/1 work too).",
    inputs = list(
      pick("var1", "Variable(s)", "cat", multiple = TRUE, required = TRUE, default = c("Sex", "Smoker")),
      pick("var2", "Compared with", "cat", required = TRUE, default = c("Group", "group"),
           tip = "Usually the group or outcome column; each variable above is tested against it."),
      sel("test", "Test", c("Automatic (Fisher if expected counts < 5)" = "auto", "Chi-square" = "chisq", "Fisher's exact" = "fisher")),
      chk("force", "Treat numeric codes as categories", TRUE),
      chk("paired", "Paired data (McNemar test)", adv = TRUE),
      sel("padj", "Post hoc p-value adjustment", P_ADJ, adv = TRUE),
      chk("simulate", "Monte Carlo p-value for Fisher's test (large tables)", adv = TRUE),
      chk("plots", "Bar charts", TRUE),
      sel("ptype", "Bar type", c("Filled (100%)" = "filled", "Side by side" = "dodged", "Stacked" = "stacked"), when = list(plots = TRUE))),
    build = function(v, ctx) {
      few_levels(ctx$data, c(v$var1, v$var2))
      steps <- list(res = mk("run_assoc", quote(data), var1 = v$var1, var2 = v$var2, force_categorical = v$force,
                             test_type = v$test, paired = v$paired, p_adjust_method = v$padj, fisher_simulate = v$simulate))
      if (isTRUE(v$plots)) for (i in seq_along(v$var1))
        steps[[paste0("bar", i)]] <- mk("plot_bar", quote(data), x_axis = v$var2, by = v$var1[i], plot_type = v$ptype,
                                        show_y_as = if (identical(v$ptype, "filled")) NULL else "p", show_values = TRUE)
      steps
    },
    show = function(R, v) {
      one <- if (inherits(R$res, "run_assoc")) list(R$res) else unclass(R$res)
      one <- Filter(function(a) inherits(a, "run_assoc"), one)
      summ <- rbind_fill(lapply(one, function(a) {
        h <- htest_df(a$test_result)
        as1 <- if (is.data.frame(a$association) && nrow(a$association)) as_df(a$association)[1, , drop = FALSE]
        cbind(data.frame(Variable = a$var1, `Compared with` = a$var2, check.names = FALSE), Test = a$test_used,
              h[, -1, drop = FALSE], if (!is.null(as1)) as1)
      }))
      tabs <- list(Tests = summ)
      for (a in one) {
        tabs[[paste0("Counts: ", a$var1, " by ", a$var2)]] <- as_df(a$contingency_table, rn = a$var1)
        if (is.data.frame(a$posthoc_result) && nrow(a$posthoc_result))
          tabs[[paste0("Post hoc: ", a$var1)]] <- as_df(a$posthoc_result)
      }
      list(tables = do.call(tables, tabs), plots = plots_of(R[grepl("^bar", names(R))]))
    }),

  spec("single_assoc", "Describe & compare", "One-sample proportions",
    "Tests whether the categories of a variable are equally frequent (or a proportion differs from 0.5): exact binomial test for two categories, chi-square goodness of fit for more.",
    c("run_single_assoc", "plot_bar"), "clinical", icon = "chart-pie",
    data_note = "One row per participant with one or more categorical columns.",
    inputs = list(
      pick("y", "Variable(s)", "cat", multiple = TRUE, required = TRUE, default = c("Sex", "Smoker")),
      pick("subgroup", "Separately within", "cat", tip = "Optional: run the tests within each level of this column."),
      chk("force", "Treat numeric codes as categories", TRUE),
      chk("plots", "Bar charts", TRUE)),
    build = function(v, ctx) {
      few_levels(ctx$data, c(v$y, v$subgroup))
      steps <- list(res = mk("run_single_assoc", quote(data), y = v$y, subgroup = v$subgroup,
                             force_categorical = if (isTRUE(v$force)) v$y))
      if (isTRUE(v$plots)) for (i in seq_along(v$y))
        steps[[paste0("bar", i)]] <- mk("plot_bar", quote(data), x_axis = v$y[i], show_y_as = "p", show_values = TRUE)
      steps
    },
    show = function(R, v) list(tables = tables(Results = as_df(R$res$summary_table)),
                               plots = plots_of(R[grepl("^bar", names(R))]))),

  spec("bar", "Describe & compare", "Bar chart",
    "Counts or percentages of a variable, optionally split by a second variable.",
    "plot_bar", "clinical", icon = "chart-bar",
    data_note = "One row per participant.",
    inputs = list(
      pick("x", "Variable on the x-axis", "any", required = TRUE),
      pick("by", "Split bars by", "cat"),
      sel("type", "Bars", c("Stacked" = "stacked", "Side by side" = "dodged", "Filled (100%)" = "filled"), when = NULL),
      sel("showy", "Show", c("Counts" = "n", "Percentages" = "p")),
      chk("values", "Show the values on the bars"),
      chk("flip", "Horizontal bars"),
      sel("theme", "Theme", THEMES, adv = TRUE),
      txt("title", "Title", adv = TRUE)),
    build = function(v, ctx) list(
      plt = mk("plot_bar", quote(data), x_axis = v$x, by = v$by, plot_type = v$type, show_y_as = v$showy,
               show_values = v$values, flip = v$flip, theme = v$theme, title = v$title),
      counts = call("as.data.frame", call("table", cols_of(quote(data), c(v$x, v$by)), useNA = "ifany"))),
    show = function(R, v) list(tables = tables(Counts = as_df(R$counts)), plots = list(`Bar chart` = R$plt))),

  # ---- Correlation & clustering ------------------------------------------------------------
  spec("correl", "Correlation & clustering", "Correlation matrix and heatmap",
    "Pairwise correlations with the method chosen from normality checks (Pearson, Spearman or Kendall), confidence intervals and adjusted p-values, plus a heatmap.",
    c("run_correl", "plot_heatmap"), "clinical", icon = "border-all",
    data_note = "One row per observation; numeric columns.",
    inputs = list(
      pick("feat", "Variables", "num", multiple = TRUE, from = "feat", placeholder = "All numeric columns"),
      pick("y", "Only correlations with", "num", multiple = TRUE,
           tip = "Optional: correlate these variables with all the others instead of every pair."),
      sel("method", "Method", c("Automatic" = "auto", "Pearson" = "pearson", "Spearman" = "spearman", "Kendall" = "kendall")),
      sel("padj", "P-value adjustment", P_ADJ),
      num("alpha", "Significance level", 0.05, 0.001, 0.2, 0.01),
      chk("heat", "Heatmap", TRUE),
      chk("coef", "Show coefficients in the cells", TRUE, when = list(heat = TRUE)),
      sel("tri", "Cells", c("All" = "all", "Lower triangle" = "lower", "Upper triangle" = "upper"), when = list(heat = TRUE)),
      chk("masked", "Blank out non-significant cells", when = list(heat = TRUE), adv = TRUE),
      chk("dend", "Cluster with dendrograms", when = list(heat = TRUE), adv = TRUE)),
    build = function(v, ctx) {
      x <- feat_x(v, ctx)
      need(length(x[[4]]) >= 2, "Choose at least two numeric variables.")
      steps <- list(res = mk("run_correl", x, y = v$y, method = v$method, p_adjust_method = v$padj,
                             sig_threshold = v$alpha, summary_table_only = TRUE))
      if (isTRUE(v$heat))
        steps$plt <- mk("plot_heatmap", x, method = v$method, out = if (isTRUE(v$masked)) "masked",
                        sig_threshold = v$alpha, show_coef = v$coef, show_triangle = v$tri, show_dend = v$dend)
      steps
    },
    show = function(R, v) {
      p <- R$plt
      if (!is.null(p)) attr(p, "size") <- c(7.5, 6.5)
      list(tables = tables(Correlations = as_df(R$res)), plots = if (!is.null(p)) list(Heatmap = p))
    }),

  spec("correldiff", "Correlation & clustering", "Compare correlations between two groups",
    "Tests whether a correlation differs between two groups (Fisher's z), with Cohen's q and its confidence interval, for one pair or many pairs of variables.",
    c("run_correldiff", "plot_correldiff"), "clinical", icon = "code-compare",
    data_note = "One row per observation: numeric variables and a column with two groups (or more, leaving out the others).",
    inputs = list(
      pick("feat", "Variables", "num", multiple = TRUE, placeholder = "All numeric columns"),
      pick("z", "Only correlations with", "num", tip = "Optional: correlate each variable with this one instead of every pair."),
      pick("group", "Group (two groups)", "cat", required = TRUE, default = c("Sex", "Group")),
      lvls("exclude", "Leave out these groups", of = "group", tip = "To keep exactly two groups."),
      sel("method", "Method", c("Pearson" = "pearson", "Spearman" = "spearman")),
      sel("padj", "P-value adjustment (several pairs)", P_ADJ),
      num("alpha", "Significance level", 0.05, 0.001, 0.2, 0.01),
      sel("plot", "Plot", c("Correlations with 95% CI (forest)" = "forest", "Scatter plots" = "scatter", "None" = "none"))),
    build = function(v, ctx) {
      cols <- setdiff(v$feat %||% all_numeric(ctx$data, v$.used), v$z)
      need(length(cols) + length(v$z) >= 2, "Choose at least two numeric variables.")
      lv <- setdiff(unique(as.character(stats::na.omit(ctx$data[[v$group]]))), v$exclude)
      need(length(lv) == 2, sprintf("'%s' has %d groups (%s): leave out all but two.", v$group, length(lv),
                                    paste(utils::head(lv, 5), collapse = ", ")))
      steps <- list(res = mk("run_correldiff", cols_of(quote(data), c(cols, v$z)), y = if (!is.null(v$z)) cols, z = v$z,
                             group = v$group, metadata = quote(data),
                             remove = if (length(v$exclude)) call("list", call("~", v$group, v$exclude)),
                             method = v$method, p_adjust_method = v$padj, sig_threshold = v$alpha))
      if (!identical(v$plot, "none")) steps$plt <- mk("plot_correldiff", quote(res), type = v$plot)
      steps
    },
    show = function(R, v) {
      p <- R$plt
      n <- NROW(R$res$comparisons)
      if (!is.null(p)) attr(p, "size") <- if (identical(v$plot, "scatter")) c(9, min(16, 3 * ceiling(n / 3))) else c(7, min(14, 2 + 0.3 * n))
      list(tables = tables(Comparisons = as_df(R$res$comparisons), `Correlations per group` = as_df(R$res$correlations)),
           plots = if (!is.null(p)) list(Correlations = p))
    }),

  spec("dend", "Correlation & clustering", "Hierarchical clustering (dendrogram)",
    "Clusters observations (rows) or variables (columns) by their distances and draws the dendrogram.",
    "plot_dend", "clinical", icon = "sitemap",
    data_note = "One row per observation; numeric columns.",
    inputs = list(
      pick("feat", "Variables", "num", multiple = TRUE, placeholder = "All numeric columns"),
      sel("orient", "Cluster", c("Observations (rows)" = "rows", "Variables (columns)" = "cols", "Both" = "both")),
      pick("labels", "Label observations with", "any", when = list(orient = "rows")),
      chk("scale", "Standardise variables first (z-scores)", TRUE),
      sel("dist", "Distance", c("Euclidean" = "euclidean", "Manhattan" = "manhattan", "Maximum" = "maximum",
                                "Canberra" = "canberra", "Minkowski" = "minkowski")),
      sel("method", "Linkage", c("Ward (ward.D)" = "ward.D", "Ward (ward.D2)" = "ward.D2", "Complete" = "complete",
                                 "Average" = "average", "Single" = "single", "McQuitty" = "mcquitty")),
      txt("title", "Title", adv = TRUE)),
    build = function(v, ctx) {
      x <- feat_x(v, ctx)
      if (isTRUE(v$scale)) x <- call("scale", x)
      list(plt = mk("plot_dend", x, orientation = v$orient, clustering_distance_rows = v$dist,
                    clustering_distance_cols = v$dist, agglomeration_method = v$method,
                    leaf_labels = if (!is.null(v$labels)) call("as.character", col_of(quote(data), v$labels)),
                    title = v$title))
    },
    show = function(R, v) {
      p <- R$plt
      list(plots = if (is_drawable(p)) list(Dendrogram = p) else stats::setNames(p, c("Rows", "Columns")))
    }),

  spec("meanmap", "Correlation & clustering", "Group-mean heatmap",
    "Heatmap of the mean of each variable per group, with variables clustered (optionally cut into clusters).",
    "plot_meanmap", "omics", di = TRUE, icon = "fire",
    data_note = "One row per sample: a group column and numeric variables (features).",
    inputs = list(
      pick("feat", "Variables", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns"),
      pick("group", "Group", "cat", default = c("Group", "group"), required = TRUE),
      lvls("exclude", "Leave out these groups", of = "group", default = c("QC", "SQC", "EQC", "Blank")),
      sel("scale", "Scale each variable", c("Z-score" = "zscore", "Min-max (0 to 1)" = "minmax", "None" = "none")),
      num("k", "Cut into clusters (optional)", NA, 2, 20, 1),
      chk("values", "Show the means in the cells")),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      if (di) {
        keep <- call("!", call("%in%", call("[[", quote(di$metadata), v$group), v$exclude %||% character()))
        return(list(keep = keep,
                    plt = mk("plot_meanmap", quote(di$data_nonpls[keep, , drop = FALSE]),
                             metadata = quote(di$metadata[keep, , drop = FALSE]), group = v$group,
                             scale_vars = v$scale, n_clusters = v$k, show_values = v$values)))
      }
      cols <- v$feat %||% all_numeric(ctx$data, v$.used)
      sub <- if (length(v$exclude)) call("[", quote(data), call("!", call("%in%", col_of(quote(data), v$group), v$exclude)),
                                          quote(expr = ), drop = FALSE) else quote(data)
      list(sub = sub, plt = mk("plot_meanmap", cols_of(quote(sub), cols), metadata = quote(sub), group = v$group,
                               scale_vars = v$scale, n_clusters = v$k, show_values = v$values))
    },
    show = function(R, v) {
      p <- R$plt
      m <- attr(p, "mean_matrix")
      attr(p, "size") <- c(7, min(14, max(5, 0.16 * NROW(m) + 2)))
      cl <- attr(p, "cluster_membership")
      list(tables = tables(`Group means` = as_df(m, rn = "Variable"),
                           Clusters = if (length(cl)) data.frame(Variable = names(cl), Cluster = unname(cl))),
           plots = list(`Group-mean heatmap` = p))
    }),

  # ---- Regression & prediction --------------------------------------------------------------
  spec("linreg", "Regression & prediction", "Linear regression",
    "Linear regression for a numeric outcome: coefficients with standardized betas and partial f², VIF, model fit, and checks of normality, constant variance and influential observations; robust (HC3) errors on request.",
    c("run_linreg", "plot_linreg"), "clinical", icon = "chart-line",
    data_note = "One row per participant: a numeric outcome and predictor columns (numeric or categorical).",
    excl = c("y", "feat", "conf"), swap = c(feat = "conf", conf = "feat"),
    inputs = list(
      pick("y", "Outcome (numeric)", "num", required = TRUE, default = c("SBP", "Outcome", "Score")),
      pick("feat", "Predictors", "any", multiple = TRUE, required = TRUE, default = c("Age", "BMI", "Sex")),
      pick("conf", "Adjust for", "any", multiple = TRUE, tip = "Confounders kept in every model."),
      sel("mode", "Models", c("One model with all predictors" = "joint",
                              "Crude: one unadjusted model per predictor" = "crude",
                              "Every combination of the predictors" = "iterate")),
      chk("robust", "Robust (HC3) standard errors", adv = TRUE),
      chk("vif", "Variance inflation factors", TRUE, adv = TRUE),
      chk("stepwise", "Remove high-VIF predictors stepwise", adv = TRUE, when = list(mode = "joint")),
      chk("plot", "Plots: diagnostics and coefficients", TRUE)),
    build = function(v, ctx) {
      need(!identical(v$mode, "crude") || is.null(v$conf), "Crude models cannot be adjusted: clear 'Adjust for' or choose another model type.")
      need(!v$y %in% c(v$feat, v$conf), "The outcome cannot also be a predictor.")
      steps <- list(res = mk("run_linreg", quote(data), y = v$y, confounders = v$conf, indep = v$feat,
                             iterate = identical(v$mode, "iterate"), crude = identical(v$mode, "crude"),
                             add_vif = v$vif, robust = v$robust, stepwise = v$stepwise))
      if (isTRUE(v$plot)) {
        steps$plt <- mk("plot_linreg", quote(res))
        steps$coef <- mk("plot_linreg", quote(res), type = "coefficients")
      }
      steps
    },
    show = function(R, v) {
      p <- R$plt
      if (!is.null(p)) attr(p, "size") <- c(9, 7)
      list(tables = tables(Coefficients = as_df(R$res$coefficients), `Model fit` = as_df(R$res$fit),
                           `Assumption checks` = as_df(R$res$assumptions),
                           `Removed for high VIF` = as_df(R$res$stepwise_removed)),
           plots = if (!is.null(p)) list(`Diagnostics (first model)` = p, Coefficients = R$coef))
    }),

  spec("logreg", "Regression & prediction", "Logistic regression",
    "Binary logistic regression with odds ratios, 95% CIs, VIF and model fit; Firth's correction when there is separation; crude or adjusted models.",
    c("run_logreg", "plot_oddsratio"), "clinical", di = TRUE, icon = "chart-line",
    data_note = "One row per participant: a categorical outcome (e.g. Yes/No) and predictor columns.",
    excl = c("y", "feat", "conf"), swap = c(feat = "conf", conf = "feat"),
    inputs = list(
      pick("y", "Outcome", "cat", required = TRUE, default = c("Diabetes", "Outcome", "Group")),
      lvls("ref", "Reference (no event) category", of = "y", multiple = FALSE, required = TRUE, first = TRUE),
      pick("feat", "Predictors", "any", multiple = TRUE, from = "feat", placeholder = "All numeric columns"),
      pick("conf", "Adjust for", "any", multiple = TRUE, when = list(src = "data"),
           tip = "Confounders kept in every model."),
      sel("mode", "Models", c("One model with all predictors" = "joint",
                              "Crude: one unadjusted model per predictor" = "crude",
                              "One adjusted model per predictor" = "iterate")),
      lvls("exclude", "Leave out these outcome categories", of = "y", adv = TRUE),
      chk("firth", "Firth's correction when needed (separation)", TRUE, adv = TRUE),
      chk("vif", "Variance inflation factors", TRUE, adv = TRUE),
      chk("stepwise", "Remove high-VIF predictors stepwise", adv = TRUE, when = list(mode = "joint")),
      chk("plot", "Odds ratio (forest) plot", TRUE, when = list(mode = c("joint", "crude")))),
    build = function(v, ctx) {
      need(length(v$ref), "Choose the reference category of the outcome.")
      need(!identical(v$mode, "crude") || is.null(v$conf), "Crude models cannot be adjusted: clear 'Adjust for' or choose another model type.")
      feat <- if (identical(v$src, "di")) v$feat %||% colnames(ctx$di$data_nonpls) else feat_cols(v, ctx)
      need(length(feat), "There are no numeric predictors: choose the predictors.")
      steps <- list(res = mk("run_logreg", src_obj(v), y = v$y, ref = v$ref, indep = feat, confounders = v$conf,
                             exclude = v$exclude, crude = identical(v$mode, "crude"),
                             iterate = identical(v$mode, "iterate"), apply_firth = v$firth, add_vif = v$vif,
                             stepwise = v$stepwise))
      if (isTRUE(v$plot) && !identical(v$mode, "iterate"))
        steps$plt <- mk("plot_oddsratio", quote(subset(res, Predictor != "(Intercept)" & !is.na(OR))),
                        or = "OR", low = "95% CI lower", high = "95% CI upper", feature_col = "Predictor")
      steps
    },
    show = function(R, v) {
      r <- R$res
      if (is.data.frame(r))
        list(tables = tables(Model = as_df(r), `Model fit` = as_df(attr(r, "model_metrics"))),
             plots = if (!is.null(R$plt)) list(`Odds ratios` = R$plt))
      else list(tables = c(tables(`Model comparison` = as_df(r$Metrics)), lapply(r$Tables, as_df)))
    }),

  spec("regreg", "Regression & prediction", "Penalized regression (elastic net)",
    "Ridge, LASSO or elastic-net regression with cross-validation and a train/test split: selected predictors, coefficients and test-set performance.",
    "run_regreg", "clinical", di = TRUE, seed = FALSE, needs = c("glmnet", "caret"), icon = "filter",
    data_note = "One row per participant: an outcome (categorical or numeric) and many numeric predictors.",
    excl = c("pred", "feat"),
    inputs = list(
      pick("pred", "Outcome", "any", required = TRUE, default = c("Diabetes", "Outcome", "Group")),
      lvls("ref", "Reference category (categorical outcome)", of = "pred", multiple = FALSE, first = TRUE,
           tip = "The category the others are compared with; ignored for a numeric outcome."),
      pick("feat", "Predictors (numeric)", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns"),
      txt("alpha", "Alpha (0 = ridge, 1 = LASSO; several allowed)", "0, 0.5, 1",
          tip = "Separate values with commas; the best alpha is kept."),
      sel("lambda", "Lambda", c("1-SE rule (simpler model)" = "1se", "Minimum CV error" = "min")),
      num("train", "Training proportion", 0.8, 0.5, 1, 0.05,
          tip = "1 = no test set: performance comes from cross-validation (for small data sets)."),
      num("folds", "Cross-validation folds", 10, 3, 20, 1),
      chk("std", "Standardise predictors", TRUE, tip = "Turn off when the data are already scaled (e.g. dimsprepr results)."),
      pick("notpen", "Always keep (not penalised)", "any", multiple = TRUE, adv = TRUE),
      num("seed", "Random seed", 123, 1, NA, 1)),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      feat <- if (!di) v$feat %||% all_numeric(ctx$data, setdiff(v$.used, v$notpen))  # unpenalised ones stay predictors
      need(di || length(feat) >= 2, "Choose at least two predictors.")
      alpha <- num_list(v$alpha)
      need(length(alpha) && all(alpha >= 0 & alpha <= 1), "Alpha must be between 0 and 1.")
      meta <- if (di) ctx$di$metadata else ctx$data
      cat_y <- !is.numeric(meta[[v$pred]])
      need(!cat_y || length(v$ref), "Choose the reference category of the outcome.")
      list(res = mk("run_regreg", if (di) quote(di) else cols_of(quote(data), feat), metadata = meta_arg(v),
                    pred = v$pred, ref = if (cat_y) v$ref, not_penalized = v$notpen, alpha = alpha, lambda = v$lambda,
                    train_percent = v$train, cv_folds = as.integer(v$folds), standardize = v$std, seed = v$seed))
    },
    show = function(R, v) {
      b <- R$res$BestModel
      cm <- b$ConfusionMatrix
      on <- if (identical(b$Validation, "cross-validation")) "cross-validation" else "test set"
      tb <- list(as_df(R$res$modelsummary), as_df(R$res$sampledistribution), as_df(b$Performance),
                 if (on == "test set") as_df(b$CVPerformance), as_df(b$Coefficients),
                 if (!is.null(cm$table)) as_df(cm$table, rn = "Prediction"),
                 if (!is.null(cm$overall)) as_df(c(cm$overall, if (is.null(dim(cm$byClass))) cm$byClass)),
                 as_df(b$Predictions))
      names(tb) <- c("Models compared", "Training and test samples", sprintf("Best model: performance (%s)", on),
                     "Best model: cross-validated performance (training samples)", "Best model: coefficients",
                     sprintf("Confusion matrix (%s)", on), "Classification metrics", sprintf("Predictions (%s)", on))
      list(tables = do.call(tables, tb))
    }),

  spec("mixed", "Regression & prediction", "Linear mixed-effects models",
    "One linear mixed model per outcome (e.g. per biomarker) with a random intercept per subject; fixed effects with adjusted p-values and a volcano plot.",
    c("run_mixedmodel", "plot_mixedmodel"), "longitudinal", di = TRUE, needs = c("lme4", "lmerTest"), icon = "layer-group",
    data_note = "Long format: one row per subject and time point, a subject ID, time and group columns, numeric outcomes.",
    excl = c("feat", "fixed", "subject"),
    inputs = list(
      pick("feat", "Outcome(s)", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns",
           default = c("Score", "Biomarker_A", "Biomarker_B", "Biomarker_C")),
      pick("fixed", "Fixed effects", "any", multiple = TRUE, default = c("Time", "Group")),
      chk("inter", "Interaction between the first two fixed effects"),
      pick("subject", "Subject (random intercept)", "any", default = c("SubjectID", "Subject", "ID")),
      sel("padj", "P-value adjustment across outcomes", P_ADJ),
      txt("formula", "Custom formula (overrides the above)", placeholder = ".feature ~ Time * Group + (1 | SubjectID)", adv = TRUE,
          tip = "Write the outcome as .feature; it is replaced by each outcome in turn."),
      chk("plot", "Volcano plot of the fixed effects", TRUE)),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      feat <- if (!di) feat_cols(v, ctx)
      need(di || length(feat), "There are no numeric outcomes: choose the outcome(s).")
      f <- v$formula %||% {
        need(length(v$fixed) && length(v$subject), "Choose the fixed effects and the subject column (or write a formula).")
        fx <- bt(v$fixed)
        rhs <- if (isTRUE(v$inter) && length(fx) >= 2) c(paste(fx[1:2], collapse = " * "), fx[-(1:2)]) else fx
        paste0(".feature ~ ", paste(rhs, collapse = " + "), " + (1 | ", bt(v$subject), ")")
      }
      subj <- if (!is.null(v$subject)) (if (di) ctx$di$metadata else ctx$data)[[v$subject]]
      need(is.null(subj) || anyDuplicated(stats::na.omit(subj)) > 0,
           paste0("Each subject must appear on more than one row (repeated measures); '", v$subject, "' has no repeated values."))
      steps <- list(res = mk("run_mixedmodel", if (di) quote(di) else cols_of(quote(data), feat),
                             metadata = meta_arg(v), formula = f, subject_col = v$subject, p_adjust_method = v$padj))
      if (isTRUE(v$plot)) steps$plt <- mk("plot_mixedmodel", quote(res))
      steps
    },
    show = function(R, v) list(
      tables = tables(`Fixed effects` = as_df(R$res$combined_fixed_effects),
                      `Omnibus F-tests (Type III)` = as_df(R$res$combined_anova),
                      `Models fitted` = as_df(R$res$processing_summary)),
      plots = if (!is.null(R$plt)) list(`Fixed effects (volcano)` = R$plt))),

  spec("gee", "Regression & prediction", "Repeated counts over time (GEE)",
    "Generalized estimating equations for counts, proportions or measurements taken repeatedly on the same units: group differences over time with robust, small-sample corrected tests.",
    c("run_gee", "plot_gee"), "experiment_time", icon = "chart-column",
    data_note = "Long format: one row per unit and time, with a unit ID, a group (treatment) column, a numeric time and the outcome (a count, 0/1, or a measurement).",
    excl = c("y", "trials", "group", "time", "unit", "cov"),
    inputs = list(
      pick("y", "Outcome", "num", required = TRUE, default = c("Inside", "Count", "Events", "Score")),
      sel("family", "Outcome type", c("Count out of a known number, or 0/1 (binomial)" = "binomial",
                                      "Count (Poisson)" = "poisson", "Measurement (Gaussian)" = "gaussian")),
      pick("trials", "Number of trials (column)", "num", default = c("Released", "Trials", "Total"),
           when = list(family = "binomial"), tip = "The number per unit that the count is out of. Leave empty for a 0/1 outcome."),
      pick("group", "Group", "cat", required = TRUE, default = c("Condition", "Group", "Treatment")),
      lvls("ref", "Reference group", of = "group", multiple = FALSE, first = TRUE),
      pick("time", "Time (numeric)", "num", required = TRUE, default = c("Minutes", "Time", "Week", "Day", "Hour")),
      pick("unit", "Unit ID (measured repeatedly)", "any", required = TRUE, default = c("Arena", "Unit", "SubjectID", "Subject", "ID")),
      pick("cov", "Adjust for", "any", multiple = TRUE, default = c("Colony", "Block")),
      sel("time_effect", "Time as", c("One mean per time point" = "factor", "log(time): one slope per group" = "log",
                                      "Linear: one slope per group" = "linear"),
          tip = "Slopes need fewer parameters: use them when there are few units."),
      chk("inter", "Groups may change differently over time (interaction)", TRUE),
      sel("comp", "Compare groups", c("Each with the reference" = "reference", "All pairs" = "all")),
      sel("corstr", "Working correlation", c("Exchangeable" = "exchangeable", "AR(1)" = "ar1", "Independence" = "independence"), adv = TRUE),
      chk("small", "Small-sample correction (Mancl-DeRouen)", TRUE, adv = TRUE),
      lvls("reduction", "Also report the % reduction relative to", of = "group", multiple = FALSE, adv = TRUE),
      sel("padj", "P-value adjustment", P_ADJ, selected = "bonferroni", adv = TRUE),
      num("sig", "Significance level", 0.05, 0.001, 0.2, 0.01, adv = TRUE),
      chk("plot", "Plots: trajectories and group comparisons", TRUE)),
    build = function(v, ctx) {
      steps <- list(res = mk("run_gee", quote(data), y = v$y, group = v$group, time = v$time, id = v$unit,
                             trials = v$trials, covariates = v$cov, family = v$family, corstr = v$corstr,
                             time_effect = v$time_effect, interaction = v$inter, ref = v$ref, comparisons = v$comp,
                             small_sample = v$small, reduction = v$reduction, p_adjust_method = v$padj, sig = v$sig))
      if (isTRUE(v$plot)) {
        steps$plt <- mk("plot_gee", quote(res))
        steps$cmp <- mk("plot_gee", quote(res), type = "contrasts")
      }
      steps
    },
    show = function(R, v) list(
      tables = tables(Tests = as_df(R$res$tests), `Group comparisons` = as_df(R$res$contrasts),
                      `Model estimates` = as_df(R$res$estimates), `Observed data` = as_df(R$res$descriptives),
                      Coefficients = as_df(R$res$coefficients), Model = as_df(R$res$model)),
      plots = if (!is.null(R$plt)) list(Trajectories = R$plt, `Group comparisons` = R$cmp))),

  spec("glmm", "Regression & prediction", "Blocked experiment: counts (GLMM)",
    "Generalized linear mixed model per outcome for counts or proportions from a blocked experiment: overall group test, pairwise odds or rate ratios, with random effects for blocks and for overdispersion.",
    c("run_glmm", "plot_glmm"), "experiment", needs = "lme4", icon = "cubes",
    data_note = "One row per experimental unit: a treatment column, block column(s) and count outcomes (with the number of trials for proportions).",
    excl = c("y", "trials", "group", "random", "cov"), swap = c(random = "cov", cov = "random"),
    inputs = list(
      pick("y", "Outcome(s)", "num", multiple = TRUE, required = TRUE, default = c("Inside", "Immobile", "Count")),
      sel("family", "Outcome type", c("Count out of a known number, or 0/1 (binomial)" = "binomial", "Count (Poisson)" = "poisson")),
      pick("trials", "Number of trials (column)", "num", default = c("Released", "Trials", "Total"),
           when = list(family = "binomial"), tip = "The number per unit that the count is out of. Leave empty for a 0/1 outcome."),
      pick("group", "Group", "cat", required = TRUE, default = c("Condition", "Group", "Treatment")),
      lvls("ref", "Reference group", of = "group", multiple = FALSE, first = TRUE),
      pick("random", "Blocks (random effects)", "cat", multiple = TRUE, default = c("Colony", "Block")),
      pick("cov", "Adjust for", "any", multiple = TRUE, adv = TRUE),
      sel("comp", "Compare groups", c("All pairs" = "all", "Each with the reference" = "reference")),
      chk("overdisp", "Allow for overdispersion (a random effect per unit)", TRUE, adv = TRUE),
      sel("test", "P-values of the comparisons from", c("Likelihood ratio test" = "lrt", "Wald test" = "wald"), adv = TRUE),
      lvls("reduction", "Also report the % reduction relative to", of = "group", multiple = FALSE, adv = TRUE),
      sel("padj", "P-value adjustment", P_ADJ, selected = "bonferroni", adv = TRUE),
      num("sig", "Significance level", 0.05, 0.001, 0.2, 0.01, adv = TRUE),
      chk("plot", "Estimates plot (first outcome)", TRUE),
      chk("plot_cmp", "Comparisons (forest) plot (first outcome)", TRUE)),
    build = function(v, ctx) {
      steps <- list(res = mk("run_glmm", quote(data), y = v$y, group = v$group, trials = v$trials, random = v$random,
                             covariates = v$cov, family = v$family, ref = v$ref, comparisons = v$comp,
                             overdispersion = v$overdisp, reduction = v$reduction, test = v$test,
                             p_adjust_method = v$padj, sig = v$sig))
      if (isTRUE(v$plot)) steps$plt <- mk("plot_glmm", quote(res))
      if (isTRUE(v$plot_cmp)) steps$cmp <- mk("plot_glmm", quote(res), type = "comparisons")
      steps
    },
    show = function(R, v) list(
      tables = tables(Tests = as_df(R$res$tests), `Group comparisons` = as_df(R$res$comparisons),
                      `Model estimates` = as_df(R$res$estimates), `Observed data` = as_df(R$res$descriptives),
                      Models = as_df(R$res$models)),
      plots = Filter(Negate(is.null), list(Estimates = R$plt, `Group comparisons` = R$cmp)))),

  spec("apim", "Regression & prediction", "Dyadic data (APIM)",
    "Actor-partner interdependence model for dyads (couples, patient-caregiver pairs) fitted with generalized estimating equations: actor and partner effects for binary, count or continuous outcomes.",
    c("run_apim", "plot_apim"), "dyadic", icon = "people-arrows",
    data_note = "One row per person; both members of a dyad share the dyad ID. Optional role column (e.g. Woman / Man).",
    excl = c("y", "indep", "dyad", "role"),
    inputs = list(
      pick("y", "Outcome(s)", "num", multiple = TRUE, required = TRUE, default = c("Argued")),
      pick("indep", "Predictor(s) (numeric)", "num", multiple = TRUE, required = TRUE, default = c("Satisfaction")),
      pick("dyad", "Dyad ID", "any", required = TRUE, default = c("Couple", "Dyad", "DyadID", "Pair")),
      pick("role", "Role (makes the dyads distinguishable)", "cat", default = c("Partner", "Role", "Gender")),
      sel("family", "Outcome type", c("Binary (logistic)" = "binomial", "Count (Poisson)" = "poisson",
                                      "Count, overdispersed (negative binomial)" = "negbin", "Continuous (Gaussian)" = "gaussian")),
      chk("center", "Centre predictors at the grand mean", TRUE),
      sel("test", "Test", c("Automatic" = "auto", "Score test" = "score", "Wald test" = "wald"), adv = TRUE),
      sel("padj", "P-value adjustment across outcomes", P_ADJ, adv = TRUE),
      chk("plot", "Effects plot (first outcome)", TRUE)),
    build = function(v, ctx) {
      steps <- list(res = mk("run_apim", quote(data), y = v$y, indep = v$indep, dyad = v$dyad, role = v$role,
                             family = v$family, center = v$center, test = v$test, p_adjust_method = v$padj))
      if (isTRUE(v$plot)) steps$plt <- mk("plot_apim", quote(res))
      steps
    },
    show = function(R, v) list(
      tables = tables(Effects = as_df(R$res$effects), Interaction = as_df(R$res$interaction),
                      Distinguishability = as_df(R$res$distinguishability)),
      plots = if (!is.null(R$plt)) list(`Actor and partner effects` = R$plt))),

  spec("survival", "Regression & prediction", "Time to event (survival)",
    "Kaplan-Meier curves with median and restricted mean times, the log-rank test, and Cox hazard ratios between groups, optionally stratified by block.",
    c("run_survival", "plot_survival"), "experiment", needs = "survival", icon = "hourglass-half",
    data_note = "One row per unit or participant: the follow-up time, an event column (1 = event, 0 = censored) and a group column.",
    excl = c("time", "event", "group", "strata"),
    inputs = list(
      pick("time", "Time", "num", required = TRUE, default = c("Latency", "Time", "FollowUp", "Months", "Days")),
      pick("event", "Event (1 = event, 0 = censored)", "any", required = TRUE, default = c("Crossed", "Event", "Status", "Died")),
      pick("group", "Group", "cat", required = TRUE, default = c("Condition", "Group", "Treatment")),
      lvls("ref", "Reference group", of = "group", multiple = FALSE, first = TRUE),
      pick("strata", "Stratify by (block)", "cat", default = c("Colony", "Block", "Site", "Center")),
      sel("comp", "Compare groups", c("Each with the reference" = "reference", "All pairs" = "all")),
      num("tau", "Restricted mean up to time (empty = automatic)", NA, 0, NA, NA, adv = TRUE),
      sel("padj", "P-value adjustment", P_ADJ, selected = "bonferroni", adv = TRUE),
      num("sig", "Significance level", 0.05, 0.001, 0.2, 0.01, adv = TRUE),
      chk("plot", "Kaplan-Meier curves", TRUE),
      chk("forest", "Hazard ratio (forest) plot", TRUE)),
    build = function(v, ctx) {
      steps <- list(res = mk("run_survival", quote(data), time = v$time, event = v$event, group = v$group,
                             strata = v$strata, ref = v$ref, comparisons = v$comp, tau = v$tau,
                             p_adjust_method = v$padj, sig = v$sig))
      if (isTRUE(v$plot)) steps$plt <- mk("plot_survival", quote(res))
      if (isTRUE(v$forest)) steps$hr <- mk("plot_survival", quote(res), type = "forest")
      steps
    },
    show = function(R, v) list(
      tables = tables(`Kaplan-Meier` = as_df(R$res$km), `Log-rank test` = as_df(R$res$logrank),
                      `Hazard ratios` = as_df(R$res$hazard_ratios),
                      `RMST differences` = as_df(R$res$rmst), Model = as_df(R$res$model)),
      plots = Filter(Negate(is.null), list(`Kaplan-Meier curves` = R$plt, `Hazard ratios` = R$hr)))),

  spec("auc", "Regression & prediction", "ROC curves (AUC)",
    "Area under the ROC curve for each numeric predictor of a two-group outcome, with confidence intervals, the optimal cut-off (Youden), sensitivity, specificity, PPV and NPV.",
    "run_auc", "clinical", di = TRUE, seed = TRUE, icon = "chart-area",
    data_note = "One row per participant: a two-group outcome and numeric predictors.",
    excl = c("y", "feat"),
    inputs = list(
      pick("y", "Outcome (two groups)", "cat", required = TRUE, default = c("Diabetes", "Group", "Outcome")),
      lvls("control", "Control (negative) group", of = "y", multiple = FALSE),
      lvls("remove", "Leave out these groups", of = "y", tip = "To keep exactly two groups."),
      pick("feat", "Predictors (numeric)", "num", multiple = TRUE, from = "feat", placeholder = "All numeric columns"),
      sel("direction", "Direction", c("Automatic" = "auto", "Higher values in cases" = "<", "Lower values in cases" = ">")),
      chk("ci", "Confidence intervals", TRUE),
      num("level", "Confidence level", 0.95, 0.8, 0.99, 0.01, when = list(ci = TRUE)),
      chk("compare", "Compare the AUCs of the predictors (paired DeLong test)", FALSE,
          tip = "Every pair of predictors, Holm-adjusted; choose a few predictors."),
      sel("plot", "Plot", c("All curves together" = "all", "One plot per predictor" = "separate", "None" = "none")),
      chk("ensemble", "Pre-select features (PLS-DA VIP, fold change, p-value)", when = list(src = "di"),
          tip = "Runs PLS-DA, fold change and tests first and keeps the features that pass all thresholds."),
      num("min_vip", "Minimum VIP", 1, 0, 5, 0.1, when = list(src = "di", ensemble = TRUE)),
      num("up", "Fold change at least", 1.5, 1, 10, 0.1, when = list(src = "di", ensemble = TRUE)),
      num("down", "or at most", 0.667, 0.01, 1, 0.01, when = list(src = "di", ensemble = TRUE)),
      num("pval", "p-value below", 0.05, 0.001, 0.5, 0.01, when = list(src = "di", ensemble = TRUE))),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      rm <- qc_plus(v, ctx, v$remove)
      if (di && isTRUE(v$ensemble)) {
        return(list(pls = mk("run_pls", quote(di), method = "plsda", group = v$y, exclude = union(ctx$qc, v$remove)),
                    fc = mk("run_foldchange", quote(di), group = v$y, filter = rm),
                    dd = mk("run_diff", quote(di), group = v$y, filter = rm, summary_table = TRUE),
                    res = mk("run_auc", quote(list(di, pls, fc, dd)), remove = rm, set_control = v$control,
                             direction = v$direction, compute_ci = v$ci, ci_level = v$level, plot = v$plot,
                             compare = isTRUE(v$compare),
                             min_vip = v$min_vip, up = v$up, down = v$down, p_value = v$pval)))
      }
      list(res = mk("run_auc", src_obj(v), y = v$y, remove = rm,
                    set_control = v$control, include_cols = v$feat, direction = v$direction, compute_ci = v$ci,
                    ci_level = v$level, plot = v$plot, compare = isTRUE(v$compare)))
    },
    show = function(R, v) list(tables = tables(AUC = as_df(R$res$auc_table),
                                               `AUC comparisons (DeLong)` = as_df(R$res$comparisons)),
                               plots = plots_of(R$res$plots))),

  # ---- Omics & multivariate ------------------------------------------------------------------
  spec("pca", "Omics & multivariate", "Principal component analysis (PCA)",
    "Scores plot with group ellipses (and outliers), scree plot, variance explained and loadings.",
    c("run_pca", "plot_score", "plot_scree"), "clinical", di = TRUE, icon = "braille",
    data_note = "One row per sample: a group column and numeric variables (features).",
    inputs = list(
      pick("feat", "Variables", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns"),
      pick("group", "Group (colours)", "cat", required = TRUE, default = c("Group", "group")),
      lvls("exclude", "Leave out these groups", of = "group"),
      sel("scale", "Scaling", SCALE, when = list(src = "data")),
      sel("trans", "Transformation", TRANSFORM, when = list(src = "data")),
      num("pcx", "Component on the x-axis", 1, 1, 20, 1, adv = TRUE),
      num("pcy", "Component on the y-axis", 2, 1, 20, 1, adv = TRUE),
      chk("ellipse", "Confidence ellipses", TRUE),
      chk("outliers", "Label samples outside the ellipses"),
      pick("labels", "Sample labels from", "any", adv = TRUE, default = c("Sample", "SampleID", "ID"))),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      need(di || (is.null(none_null(v$scale)) && is.null(none_null(v$trans))) || requireNamespace("dimsprepr", quietly = TRUE),
           "Scaling and transformation need the dimsprepr package; choose 'None' or install dimsprepr.")
      list(res = mk("run_pca", feat_x(v, ctx), metadata = meta_arg(v), scale_method = none_null(v$scale),
                    transform_method = none_null(v$trans), group = v$group, exclude = v$exclude),
           plt = mk("plot_score", quote(res), pc = c(v$pcx %||% 1, v$pcy %||% 2), color_by = v$group,
                    ellipse = v$ellipse, show_outliers = v$outliers, points_from = v$labels),
           scree = mk("plot_scree", quote(res)))
    },
    show = function(R, v) {
      r <- R$res
      k <- seq_len(min(5, ncol(r$loadings)))
      list(tables = tables(`Variance explained` = as_df(summary(r)$variance_table),
                           Loadings = as_df(r$loadings[, k, drop = FALSE], rn = "Variable"),
                           Scores = as_df(r$scores[, k, drop = FALSE], rn = "Sample")),
           plots = list(`Scores plot` = R$plt, `Scree plot` = R$scree))
    }),

  spec("pls", "Omics & multivariate", "PLS-DA / OPLS-DA",
    "Supervised discrimination of groups: scores plot, model quality (R2, Q2, permutation p-values) and variable importance (VIP).",
    c("run_pls", "plot_score"), "clinical", di = TRUE, seed = TRUE, needs = c("ropls", "mixOmics"), icon = "object-group",
    data_note = "One row per sample: a group column and numeric variables (features).",
    inputs = list(
      sel("method", "Method", c("PLS-DA" = "plsda", "OPLS-DA (two groups)" = "oplsda", "sPLS-DA (sparse)" = "splsda")),
      pick("feat", "Variables", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns"),
      pick("group", "Group", "cat", required = TRUE, default = c("Group", "group")),
      lvls("exclude", "Leave out these groups", of = "group"),
      sel("scale", "Scaling", SCALE[c(2, 1, 3, 4)], when = list(src = "data")),
      sel("trans", "Transformation", TRANSFORM, when = list(src = "data")),
      num("ncomp", "Components", 2, 1, 10, 1, when = list(method = c("plsda", "splsda"))),
      num("ortho", "Orthogonal components (empty = automatic)", NA, 1, 10, 1, when = list(method = "oplsda"), adv = TRUE,
          tip = "Automatic builds no model when the first orthogonal component is not significant; set 1 to force one."),
      num("cv", "Cross-validation folds", 10, 2, 20, 1, adv = TRUE),
      num("perm", "Permutations", 20, 0, 1000, 10, adv = TRUE),
      pick("labels", "Sample labels from", "any", adv = TRUE, default = c("Sample", "SampleID", "ID"))),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      list(res = mk("run_pls", feat_x(v, ctx), metadata = meta_arg(v), method = v$method, group = v$group,
                    exclude = qc_plus(v, ctx, v$exclude), scale_method = none_null(v$scale),
                    transform_method = none_null(v$trans), ncomp = if (!identical(v$method, "oplsda")) v$ncomp,
                    orthoI = if (identical(v$method, "oplsda") && !is.null(v$ortho)) as.integer(v$ortho),
                    crossvalI = v$cv, permI = v$perm),
           plt = mk("plot_score", quote(res), color_by = v$group, points_from = v$labels))
    },
    show = function(R, v) {
      r <- R$res
      q <- tryCatch(as_df(methods::slot(r$pls_object, "summaryDF")), error = function(e) NULL)
      vip <- sort(r$vip_scores, decreasing = TRUE)
      empty <- !length(vip)
      list(tables = tables(`Model quality` = q, `Variance explained` = as_df(summary(r)$variance_table),
                           `VIP scores` = if (!empty) data.frame(Feature = names(vip), VIP = unname(vip), check.names = FALSE)),
           plots = list(`Scores plot` = R$plt),
           notes = if (empty && identical(v$method, "oplsda") && is.null(v$ortho))
             "No OPLS-DA model was built because the first orthogonal component was not significant. Set 'Orthogonal components' to 1 under More options, or choose PLS-DA.")
    }),

  spec("pcoa", "Omics & multivariate", "PCoA and PERMANOVA",
    "Principal coordinate analysis on a distance matrix (e.g. Bray-Curtis) with a PERMANOVA test of group differences.",
    c("run_pcoa", "plot_score"), "microbiome", di = TRUE, seed = TRUE, needs = c("vegan", "ape"), icon = "circle-nodes",
    data_note = "One row per sample: abundance columns (counts or relative abundances) and a group column.",
    inputs = list(
      pick("feat", "Variables (abundances)", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns"),
      sel("method", "Distance", c("Bray-Curtis" = "bray", "Jaccard" = "jaccard", "Euclidean" = "euclidean",
                                  "Manhattan" = "manhattan", "Canberra" = "canberra", "Gower" = "gower", "Kulczynski" = "kulczynski")),
      pick("rhs", "Test differences between (PERMANOVA)", "cat", default = c("Group", "group")),
      num("perms", "Permutations", 999, 99, 9999, 100),
      chk("disp", "Test homogeneity of dispersions", adv = TRUE),
      chk("pairwise", "Pairwise PERMANOVA (needs the OmicFlow package)", adv = TRUE),
      sel("corr", "Negative eigenvalue correction", c("None" = "none", "Lingoes" = "lingoes", "Cailliez" = "cailliez"), adv = TRUE)),
    build = function(v, ctx) {
      need(!isTRUE(v$pairwise) || requireNamespace("OmicFlow", quietly = TRUE), "Pairwise PERMANOVA needs the OmicFlow package.")
      list(res = mk("run_pcoa", feat_x(v, ctx), method = v$method, correction = v$corr, metadata = meta_arg(v),
                    rhs = v$rhs, perms = as.integer(v$perms), groups = if (isTRUE(v$pairwise)) v$rhs, dispersion = v$disp),
           plt = mk("plot_score", quote(res), color_by = v$rhs))
    },
    show = function(R, v) {
      r <- R$res
      ve <- r$variance_explained
      list(tables = tables(PERMANOVA = as_df(r$permanova$table, rn = "Term"),
                           `Pairwise PERMANOVA` = as_df(r$posthoc %||% r$pairwise),
                           Dispersion = as_df(r$dispersion$table %||% r$dispersion),
                           `Variance explained` = if (length(ve)) data.frame(Axis = names(ve)[seq_len(min(10, length(ve)))],
                                                                              `Variance explained (%)` = unname(ve)[seq_len(min(10, length(ve)))], check.names = FALSE)),
           plots = list(`PCoA scores` = R$plt))
    }),

  spec("foldchange", "Omics & multivariate", "Fold change and volcano plot",
    "Fold change between groups and a test per feature, combined in a volcano plot, with the list of up- and down-regulated features.",
    c("run_foldchange", "run_diff", "plot_volcano", "get_volcanodata", "plot_fcmetric"), "omics", di = TRUE, icon = "volcano",
    data_note = "One row per sample: a group column and positive numeric features (intensities or concentrations).",
    inputs = list(
      pick("feat", "Features", "num", multiple = TRUE, from = "feat", when = list(src = "data"), placeholder = "All numeric columns"),
      pick("group", "Group", "cat", required = TRUE, default = c("Group", "group")),
      lvls("filter", "Leave out these groups", of = "group"),
      lvls("order", "Comparison order (reference group first)", of = "group", adv = TRUE),
      sel("from", "Data used for fold changes", c("Normalized" = "normalized", "Drift-corrected" = "corrected",
                                                  "Transformed" = "transformed", "Scaled" = "scaled"), when = list(src = "di")),
      num("up", "Up if fold change ≥", 1.5, 1, 20, 0.1),
      num("down", "Down if fold change ≤", 0.667, 0.01, 1, 0.01),
      chk("test", "Test each feature (p-values for the volcano plot)", TRUE),
      sel("ttype", "Test", TEST_TYPE, when = list(test = TRUE)),
      sel("padj", "P-value adjustment", P_ADJ, when = list(test = TRUE)),
      num("pval", "Significant if p <", 0.05, 0.001, 0.5, 0.01, when = list(test = TRUE)),
      sel("metric", "Second plot: fold change against", c("None" = "none", "Mean abundance" = "abundance",
                                                          "Effect size" = "effect_size", "Variance" = "variance", "SD" = "sd"), adv = TRUE)),
    build = function(v, ctx) {
      di <- identical(v$src, "di")
      x <- feat_x(v, ctx)
      flt <- qc_plus(v, ctx, v$filter)
      steps <- list(fc = mk("run_foldchange", x, from = if (di) v$from, metadata = meta_arg(v), group = v$group,
                            filter = flt, arrange = v$order, up = v$up, down = v$down))
      if (isTRUE(v$test)) {
        steps$dd <- mk("run_diff", if (di) quote(di) else quote(data), outcome = if (!di) x[[4]], group = v$group,
                       filter = flt, test_type = v$ttype, p_adjust_method = v$padj, summary_table = TRUE)
        steps$vol <- mk("plot_volcano", quote(list(fc = fc, diff = dd)), up = v$up, down = v$down, pval = v$pval)
        steps$sig <- mk("get_volcanodata", quote(fc), quote(dd), up = v$up, down = v$down, pval = v$pval)
      } else {
        steps$vol <- mk("plot_volcano", quote(list(fc = fc)), up = v$up, down = v$down)
      }
      m <- none_null(v$metric)
      if (!is.null(m)) {
        need(m != "effect_size" || isTRUE(v$test), "The effect-size plot needs the tests.")
        steps$met <- mk("plot_fcmetric", if (isTRUE(v$test)) quote(list(fc = fc, diff = dd)) else quote(fc),
                        metric = m, up = v$up, down = v$down)
      }
      steps
    },
    show = function(R, v) list(
      tables = tables(`Significant features` = as_df(R$sig), `Fold changes` = as_df(R$fc$summary_table),
                      Tests = p_first(as_df(R$dd$summary_table))),
      plots = c(plots_of(R$vol$plots), plots_of(R$met$plots)))),

  spec("lefse", "Omics & multivariate", "LEfSe biomarker discovery",
    "Linear discriminant analysis effect size: features that differ between classes (Kruskal-Wallis, then pairwise Wilcoxon), ranked by LDA score.",
    "run_lefse", "microbiome", icon = "ranking-star",
    data_note = "One row per sample: abundance columns and a class (group) column.",
    inputs = list(
      pick("feat", "Features (abundances)", "num", multiple = TRUE, placeholder = "All numeric columns"),
      pick("class", "Class", "cat", required = TRUE, default = c("Group", "group")),
      pick("subclass", "Subclass (optional)", "cat"),
      chk("rel", "Convert to relative abundance first (per million)", TRUE),
      num("alpha", "Kruskal-Wallis significance level", 0.05, 0.001, 0.2, 0.01),
      num("walpha", "Wilcoxon significance level", 0.05, 0.001, 0.2, 0.01),
      num("lda", "LDA score threshold (log10)", 2, 0, 6, 0.1)),
    build = function(v, ctx) {
      x <- feat_x(v, ctx)
      steps <- if (isTRUE(v$rel)) list(rel = bquote(.(x) / rowSums(.(x)) * 1e6)) else list()
      c(steps, list(res = mk("run_lefse", if (isTRUE(v$rel)) quote(rel) else x, metadata = quote(data),
                             class = v$class, subclass = v$subclass, alpha = v$alpha, wilcox_alpha = v$walpha,
                             lda_threshold = v$lda)))
    },
    show = function(R, v) list(tables = tables(`Discriminative features` = as_df(R$res$summary_table),
                                               `LDA scores (all features)` = as_df(R$res$lda)))),

  spec("relabund", "Omics & multivariate", "Relative abundance plot",
    "Stacked bars of the most abundant features per sample or per group, the rest pooled as 'Others'.",
    "plot_relabund", "microbiome", icon = "chart-simple",
    data_note = "One row per sample: abundance columns, a sample ID column and a group column.",
    inputs = list(
      pick("feat", "Features (abundances)", "num", multiple = TRUE, placeholder = "All numeric columns"),
      pick("xvar", "One bar per", "any", required = TRUE, default = c("SampleID", "Sample", "Group"),
           tip = "A sample ID column (one bar per sample) or a group column with 'Average by group'."),
      chk("agg", "Average by group (one bar per group)"),
      num("limit", "Show the top features", 10, 1, 50, 1),
      sel("sort", "Order features", c("Default" = "none", "Most abundant first" = "high", "Least abundant first" = "low")),
      pick("bracket", "Group brackets under the bars", "cat", when = list(agg = FALSE), default = c("Group")),
      chk("panel", "Add a group-average panel", when = list(agg = FALSE), adv = TRUE),
      sel("theme", "Theme", THEMES, adv = TRUE)),
    build = function(v, ctx) {
      br <- if (!is.null(v$bracket)) {
        lv <- unique(as.character(stats::na.omit(ctx$data[[v$bracket]])))
        call("~", as.name(v$bracket), as.call(c(as.name("c"), as.list(lv))))
      }
      list(plt = mk("plot_relabund", feat_x(v, ctx), metadata = quote(data), limit = as.integer(v$limit),
                    sort = none_null(v$sort), show_x_as = v$xvar, group_aggregate = v$agg,
                    group_brackets = br, group_panel = if (!is.null(br)) v$panel, theme = v$theme))
    },
    show = function(R, v) {
      p <- R$plt
      attr(p, "size") <- c(9, 5.5)
      list(plots = list(`Relative abundance` = p))
    }),

  # ---- Measurement & validity --------------------------------------------------------------
  spec("cvi", "Measurement & validity", "Content validity index (CVI)",
    "Item-level CVI, modified kappa and Aiken's V with confidence intervals, scale-level S-CVI/Ave and S-CVI/UA, and Gwet's AC1/AC2 agreement.",
    "run_contentvalidity", "cvi", needs = c("contentValidity", "irrCAC"), icon = "clipboard-check",
    data_note = "Rows are experts, columns are items; each cell is a relevance rating (typically 1 to 4).",
    inputs = list(
      pick("feat", "Items", "num", multiple = TRUE, placeholder = "All numeric columns"),
      num("threshold", "Relevant if rating ≥", 3, 1, 10, 1),
      num("low", "Lowest possible rating", 1, 0, 10, 1),
      num("high", "Highest possible rating", 4, 1, 10, 1),
      chk("narm", "Ignore missing ratings"),
      num("conf", "Confidence level (Aiken's V)", 0.95, 0.8, 0.99, 0.01, adv = TRUE),
      chk("agree", "Agreement (Gwet's AC1/AC2)", TRUE, adv = TRUE)),
    build = function(v, ctx) list(res = mk("run_contentvalidity", feat_x(v, ctx), threshold = as.integer(v$threshold),
                                           low = as.integer(v$low), high = as.integer(v$high), na.rm = v$narm,
                                           conf_level = v$conf, agreement = v$agree)),
    show = function(R, v) list(tables = tables(Items = as_df(R$res$items), Scale = as_df(R$res$scale),
                                               Agreement = as_df(R$res$agreement)))),

  spec("cvr", "Measurement & validity", "Content validity ratio (CVR)",
    "Lawshe's content validity ratio per item with the critical value for the panel size.",
    "run_contentvaliditycvr", "cvr", needs = "contentValidity", icon = "list-check",
    data_note = "Rows are experts, columns are items; each cell is the judgement (e.g. 1 = essential).",
    inputs = list(
      pick("feat", "Items", "num", multiple = TRUE, placeholder = "All numeric columns"),
      txt("essential", "Value(s) meaning 'essential'", "1", tip = "Separate several values with commas."),
      num("alpha", "Significance level", 0.05, 0.01, 0.1, 0.01),
      chk("narm", "Ignore missing ratings")),
    build = function(v, ctx) {
      ess <- num_list(v$essential)
      need(length(ess), "Enter the value that means 'essential'.")
      list(res = mk("run_contentvaliditycvr", feat_x(v, ctx), essential = ess, alpha = v$alpha, na.rm = v$narm))
    },
    show = function(R, v) list(tables = tables(CVR = as_df(R$res, rn = "Item")))),

  spec("anthro", "Measurement & validity", "Child growth z-scores (WHO)",
    "WHO z-scores (weight-for-age, length/height-for-age, weight-for-length/height, BMI-for-age, head and arm circumference-for-age) with nutritional status.",
    c("run_anthroindex", "plot_bar"), "anthro", needs = c("anthro", "anthroplus"), icon = "child",
    data_note = "One row per child: sex, age, weight and length/height (optionally head and arm circumference, oedema).",
    inputs = list(
      pick("sex", "Sex", "cat", required = TRUE, default = c("Sex", "sex", "Gender")),
      txt("male", "Code for male (if not detected)", adv = TRUE),
      txt("female", "Code for female (if not detected)", adv = TRUE),
      pick("age", "Age", "num", required = TRUE, default = c("AgeMonths", "Age", "age")),
      sel("age_unit", "Age unit", c("Months" = "month", "Days" = "day", "Weeks" = "week", "Years" = "year")),
      pick("weight", "Weight", "num", default = c("Weight", "weight")),
      sel("wu", "Weight unit", c("kg" = "kg", "g" = "g", "lb" = "lb", "oz" = "oz")),
      pick("height", "Length / height", "num", default = c("Height", "height", "Length")),
      sel("hu", "Length / height unit", c("cm" = "cm", "m" = "m", "in" = "in", "ft" = "ft")),
      sel("measured", "Measured as", c("Automatic (by age)" = "none", "Recumbent length" = "L", "Standing height" = "H"), adv = TRUE),
      pick("hc", "Head circumference (cm)", "num", default = c("HeadCirc")),
      pick("muac", "Mid-upper arm circumference (cm)", "num", default = c("MUAC")),
      pick("oedema", "Oedema (y / n)", "cat", default = c("Oedema")),
      sel("ret", "Indices", c("Weight-for-age" = "wfa", "Length/height-for-age" = "hfa", "Weight-for-length/height" = "wfh",
                              "BMI-for-age" = "bmifa", "Head circumference-for-age" = "hcfa", "Arm circumference-for-age" = "acfa"),
          selected = c("wfa", "hfa", "wfh", "bmifa"), multiple = TRUE),
      chk("merge", "Merge severity categories (e.g. severely + moderately stunted)", adv = TRUE),
      chk("plots", "Bar chart of nutritional status per index", TRUE)),
    build = function(v, ctx) {
      ret <- v$ret %||% "wfa"
      ret <- ret[!(ret == "hcfa" & is.null(v$hc)) & !(ret == "acfa" & is.null(v$muac))]
      need(length(ret), "Choose at least one index (head and arm circumference need their columns).")
      steps <- list(res = mk("run_anthroindex", quote(data), sex_col = v$sex, male_code = v$male, female_code = v$female,
                             age_col = v$age, age_unit = v$age_unit, weight_col = v$weight, weight_unit = v$wu,
                             height_col = v$height, height_unit = v$hu, height_measured = none_null(v$measured),
                             headcircumference_col = v$hc, armcircumference_col = v$muac, oedema_col = v$oedema,
                             merge_categories = v$merge, return = ret))
      if (isTRUE(v$plots)) for (r in ret)
        steps[[paste0("bar_", r)]] <- mk("plot_bar", if (length(ret) > 1) call("[[", quote(res), r) else quote(res),
                                         x_axis = "Nutritional Status", show_y_as = "p", show_values = TRUE,
                                         title = ANTHRO[[r]])
      steps
    },
    show = function(R, v) {
      res <- if (is.data.frame(R$res)) stats::setNames(list(R$res), v$ret[1]) else R$res
      st <- rbind_fill(lapply(names(res), function(nm) {
        s <- res[[nm]][["Nutritional Status"]]
        if (is.null(s)) return(NULL)
        tb <- table(s, useNA = "ifany")
        data.frame(Index = nm, Status = names(tb), n = as.integer(tb), `%` = round(100 * as.integer(tb) / sum(tb), 1), check.names = FALSE)
      }))
      list(tables = c(tables(`Nutritional status` = st), lapply(res, as_df)),
           plots = plots_of(R[grepl("^bar_", names(R))]))
    })
)
names(SPECS) <- vapply(SPECS, `[[`, "", "id")

SPEC_GROUPS <- unique(vapply(SPECS, `[[`, "", "group"))

# ---- DIMS app: sample information, preprocessing and quality checks -----------------------
# The DIMS app (pondeR::run_dims_app()) asks for the sample information once, on its Data
# page (MAP_SPEC); ctx$map holds it for the preprocessing (DI_SPEC) and the checks (DIMS_SPECS).

MAP_SPEC <- spec("map", "DIMS", "Sample information", "The columns holding the sample information.",
  character(), "omics", icon = "tags",
  inputs = list(
    pick("sample", "Sample ID", "any", required = TRUE, default = c("Sample", "SampleID", "sample", "Sample_ID")),
    pick("group", "Group", "cat", required = TRUE, default = c("Group", "group", "Class", "SampleType")),
    lvls("qc", "QC labels", of = "group", default = c("QC", "SQC", "EQC"),
         tip = "Labels of the pooled quality-control injections in the group column."),
    lvls("blank", "Blank labels (optional)", of = "group", default = c("Blank", "blank", "BLANK"),
         tip = "Procedural blanks: contaminant features are removed, then the blanks are dropped."),
    pick("batch", "Batch", "any", default = c("Batch", "batch")),
    pick("inj", "Injection order", "num", default = c("InjectionSequence", "InjectionOrder", "Injection", "RunOrder", "Order")),
    pick("subject", "Subject ID", "any", default = c("SubjectID", "Subject", "subject"),
         tip = "Technical replicates of the same subject share it; QC rows can be empty."),
    pick("other", "Other sample information", "any", multiple = TRUE, placeholder = "None",
         tip = "Columns that are neither features nor one of the above (e.g. age, sex, a normalization factor). They are left out of the feature table.")),
  build = function(v, ctx) list(), show = function(R, v) list())

# The sample information from the Data page: get(id) returns a picker's value
map_values <- function(get) {
  ids <- vapply(MAP_SPEC$inputs, `[[`, "", "id")
  stats::setNames(lapply(ids, function(id) clean_val(get(id))), ids)
}
map_cols <- function(m) unique(c(m$sample, m$group, m$batch, m$inj, m$subject, m$other))
map_settings <- function(m) settings_table(MAP_SPEC, m)
c_call <- function(x) as.call(c(list(as.name("c")), as.list(x)))

# Every column that is not sample information must be a numeric feature
check_features <- function(d, meta) {
  feats <- setdiff(names(d), meta)
  bad <- feats[!vapply(d[feats], is.numeric, TRUE)]
  need(!length(bad), paste0("These columns are not numeric: ", paste(utils::head(bad, 5), collapse = ", "),
                            if (length(bad) > 5) ", ...", ". Add them to 'Other sample information' (Data > Sample information), ",
                            "or check the numbers on the Data page (decimal mark)."))
  need(length(feats) >= 2, "No feature columns are left: every column is sample information.")
}

QC_DRIFT <- c("QCRSC", "tGAM", "rGAM", "rLOESS")
DI_SPEC <- spec("dims", "Preprocessing", "DIMS preprocessing",
  "Removal of failed injections, missing-value filtering, drift and batch correction, QC-RSD filtering, normalization, imputation, transformation, variance filtering and scaling, in one call to dimsprepr::run_DIpreprocess().",
  "dimsprepr::run_DIpreprocess", "omics", needs = "dimsprepr", icon = "flask",
  data_note = "One row per injection: sample information (sample ID, group with QC labels, batch, injection order, subject ID) and one numeric column per feature with raw intensities.",
  inputs = list(
    num("miss", "Maximum proportion of missing values per feature", 0.2, 0, 1, 0.05),
    sel("drift", "Drift and batch correction", c("QC-RSC (QC-based smoothing spline)" = "QCRSC", "tGAM" = "tGAM", "rGAM" = "rGAM",
                                                 "rLOESS" = "rLOESS", "ComBat (batch only)" = "ComBat", "None" = "none")),
    num("rsd", "Remove features with QC RSD at or above", 0.3, 0, 1, 0.05),
    sel("norm", "Normalization (choose several to compare)", c("Median" = "median", "Sum (total signal)" = "sum",
                                                               "PQN, all samples" = "pqn_global", "PQN, pooled QC" = "pqn_group",
                                                               "PQN, one reference sample" = "pqn_reference", "None" = "none"),
        selected = "median", multiple = TRUE),
    sel("impute", "Imputation of missing values", c("1/5 of the feature minimum" = "0.2", "Half of the feature minimum" = "0.5",
                                                     "Quantile regression (QRILC)" = "quantileregression", "None" = "none")),
    sel("trans", "Transformation (choose several to compare)", c("log10" = "log10", "log2" = "log2", "Natural log" = "ln",
                                                                 "Generalized log (glog)" = "glog", "Square root" = "sqrt",
                                                                 "Cube root" = "cbrt", "Centred log-ratio (CLR)" = "clr",
                                                                 "Arcsine square root" = "arcsin_sqrt", "VSN" = "vsn", "None" = "none"),
        selected = "log10", multiple = TRUE),
    num("varp", "Remove the lowest-variance features (percentile)", 10, 0, 100, 5),
    # samples
    txt("outliers", "Remove these samples (outliers)", placeholder = "Sample IDs, separated by commas", adv = TRUE,
        tip = "Samples with a confirmed analytical problem, e.g. flagged by the QC PCA (Quality checks)."),
    num("cond_qc", "Conditioning QCs: remove the first n QC injections of each batch", NA, 1, 20, 1, adv = TRUE,
        tip = "QC injections run first to equilibrate the instrument; they take no part in drift correction or the QC filters. Empty = keep all."),
    num("miss_iqr", "Remove failed injections: IQR multiplier (empty = off)", 3, 0, 10, 0.5, adv = TRUE,
        tip = "Samples with far more missing values than the rest of their group are removed."),
    chk("merge", "Average technical replicates (same subject ID)", adv = TRUE),
    # missing values
    chk("miss_grp", "Judge missingness within each group", TRUE, adv = TRUE),
    chk("miss_any", "Keep a feature that passes in at least one group (80% rule)", TRUE, adv = TRUE, when = list(miss_grp = TRUE)),
    chk("miss_qc", "Count the QC samples when judging missingness", adv = TRUE),
    num("absent", "Truly absent: missing in more than this proportion of a group (empty = off)", NA, 0, 1, 0.05, adv = TRUE,
        tip = "Such features are kept as zeros in that group instead of being filtered. QComics uses 0.7."),
    # drift, batch and precision
    chk("combat", "Then align the batches of the study samples with ComBat", adv = TRUE, when = list(drift = QC_DRIFT),
        tip = "When the QCs are aligned but the batches of study samples stay apart. Assumes the groups are spread similarly over the batches."),
    chk("keep_unc", "Keep features drift correction could not correct (original values)", adv = TRUE, when = list(drift = QC_DRIFT)),
    txt("rsd_qc", "QC samples for the RSD filter", "QC", adv = TRUE, tip = "'QC' uses every QC label; or give one label, such as EQC."),
    # normalization and imputation
    pick("factor", "Normalization factor column (replaces the normalization)", "num", adv = TRUE, placeholder = "None",
         tip = "Sample-specific factors such as creatinine or osmolality; QC rows may be empty. Choosing it overrides the normalization above."),
    txt("ref_sample", "Reference sample (PQN, one reference sample)", adv = TRUE, placeholder = "Sample ID"),
    txt("ref_group", "Reference group (PQN, pooled QC)", "QC", adv = TRUE, tip = "'QC' uses every QC label; or a group such as the controls."),
    chk("pqn_int", "Scale each sample to a total of 100 before PQN", adv = TRUE),
    sel("qc_norm", "QC samples with sample factors", c("Left as they are" = "none", "Mean factor" = "mean", "Median factor" = "median"), adv = TRUE),
    chk("pos_only", "Imputation: feature minimum from positive values only", TRUE, adv = TRUE),
    sel("scale_np", "Scaling for PCA, tests and clustering", c("Auto (unit variance)" = "auto", "Pareto" = "pareto",
                                                               "Mean-centre" = "mean", "VAST" = "vast", "None" = "none"),
        selected = "auto", multiple = TRUE, adv = TRUE),
    sel("scale_p", "Scaling for PLS-DA / OPLS-DA", c("Pareto" = "pareto", "Auto (unit variance)" = "auto",
                                                     "Mean-centre" = "mean", "None" = "none"),
        selected = "pareto", multiple = TRUE, adv = TRUE),
    pick("track", "Track these features through the steps", "num", multiple = TRUE, from = "feat", adv = TRUE, placeholder = "None",
         tip = "The result lists the step at which each tracked feature was removed, if it was.")),
  build = function(v, ctx) {
    m <- ctx$map
    need(length(m$sample) && length(m$group), "Set the sample ID and group columns first (Data > Sample information).")
    meta <- unique(c(map_cols(m), v$factor))
    check_features(ctx$data, meta)
    need(identical(v$drift, "none") || length(m$batch), "Drift and batch correction need the batch column (or choose None).")
    need(!v$drift %in% QC_DRIFT || (length(m$inj) && length(m$qc)),
         "QC-based drift correction needs the injection order column and the QC labels (Data > Sample information).")
    need(length(v$norm) && length(v$trans), "Choose a normalization and a transformation (or None).")
    need(!"pqn_reference" %in% v$norm || length(v$ref_sample), "PQN with one reference sample needs the reference sample (More options).")
    newer <- isTRUE(v$combat) || length(v$cond_qc) || isTRUE(v$pqn_int) || !identical(v$ref_group %||% "QC", "QC")
    need(!newer || "batch_method" %in% names(formals(dimsprepr::run_DIpreprocess)),
         "ComBat batch alignment, conditioning QCs, the PQN reference group and scaling before PQN need dimsprepr 1.0.0.9000 or later.")
    imp <- if (v$impute %in% c("0.2", "0.5")) as.numeric(v$impute) else v$impute
    out <- if (length(v$outliers)) trimws(strsplit(v$outliers, ",")[[1]])
    res <- mk("dimsprepr::run_DIpreprocess", x = quote(data[, setdiff(names(data), meta_cols), drop = FALSE]),
              metadata = quote(data[, meta_cols, drop = FALSE]), sample_id_col = m$sample, group_col = m$group,
              qc_types = m$qc, batch_col = m$batch, injection_col = m$inj, subject_id_col = m$subject,
              blank_types = m$blank, outliers = if (length(out[nzchar(out)])) out[nzchar(out)],
              conditioning_qc = if (length(v$cond_qc)) as.integer(v$cond_qc),
              missing_threshold = v$miss, missing_by_group = v$miss_grp, missing_any_group = v$miss_any,
              missing_include_qc = v$miss_qc, missing_absent_threshold = v$absent, missing_sample_iqr = v$miss_iqr,
              drift_method = v$drift, batch_method = if (isTRUE(v$combat)) "ComBat",
              remove_uncorrected = if (isTRUE(v$keep_unc)) FALSE, rsd_threshold = v$rsd, rsd_qc_type = v$rsd_qc,
              normalize_method = v$norm, norm_factor_col = v$factor, normalize_ref_sample = v$ref_sample,
              normalize_ref_group = if (!identical(v$ref_group, "QC")) v$ref_group,
              normalize_pqn_integral = if (isTRUE(v$pqn_int)) TRUE, normalize_qc_method = v$qc_norm,
              impute_method = imp, positive_only = v$pos_only, transform_method = v$trans,
              variance_percentile = v$varp, scale_nonpls = v$scale_np, scale_pls = v$scale_p,
              merge_replicates = v$merge, track = v$track)
    if (is.null(v$miss_iqr)) res["missing_sample_iqr"] <- list(NULL)  # empty: check off
    list(meta_cols = c_call(meta), res = res)
  },
  show = function(R, v) list())

# x, metadata and column arguments of a quality check: the raw data split by the sample
# information, or one stage of the preprocessing result (whose sample information has
# dimsprepr's standard column names, the defaults of its plots)
STAGES <- c("Raw data" = "raw", "Drift-corrected" = "data_corrected", "Normalized and imputed" = "data_imputed",
            "Transformed" = "data_transformed", "Final (scaled)" = "data_nonpls")
qc_input <- function(v, ctx) {
  stage <- v$stage %||% "raw"
  if (stage == "raw") {
    m <- ctx$map
    need(length(m$group), "Set the group column first (Data > Sample information).")
    check_features(ctx$data, map_cols(m))
    return(list(steps = list(meta_cols = c_call(map_cols(m)),
                             feat = quote(data[, setdiff(names(data), meta_cols), drop = FALSE]),
                             meta = quote(data[, meta_cols, drop = FALSE])),
                x = quote(feat), meta = quote(meta), group = m$group, batch = m$batch, inj = m$inj,
                sample = m$sample, qc = m$qc))
  }
  need(!is.null(ctx$di), "Preprocess the data first (Preprocess page), or choose the raw data.")
  list(steps = list(), x = call("$", quote(di), as.name(stage)), meta = quote(di$metadata), qc = ctx$qc)
}
need_di <- function(ctx) need(!is.null(ctx$di), "Preprocess the data first (Preprocess page).")
stage_inp <- function(...) sel("stage", "Data", STAGES, ...)
sized <- function(p, w, h) { if (!is.null(p)) attr(p, "size") <- c(w, h); p }
qc_note <- "One row per injection: the sample information set on the Data page, and one numeric column per feature."

DIMS_SPECS <- list(
  spec("qc_missing", "Raw data", "Missing values",
    "Missing rate of every sample along the run (failed injections flagged), of the features per group with the filter threshold, and per batch.",
    "dimsprepr::plot_missing", "omics", needs = "dimsprepr", icon = "circle-half-stroke", data_note = qc_note,
    inputs = list(
      num("thr", "Maximum proportion of missing values per feature", 0.2, 0, 1, 0.05),
      num("iqr", "Flag failed injections: IQR multiplier", 3, 0, 10, 0.5),
      chk("incl_qc", "Count the QC samples")),
    build = function(v, ctx) {
      q <- qc_input(v, ctx)
      c(q$steps, list(res = mk("dimsprepr::plot_missing", x = q$x, metadata = q$meta, threshold = v$thr,
                               sample_iqr = v$iqr, include_qc = v$incl_qc, col_group = q$group, col_batch = q$batch,
                               col_injection = q$inj, col_sample = q$sample, col_qc_label = q$qc)))
    },
    show = function(R, v) {
      s <- R$res$sample_missing
      bad <- if (!is.null(s)) s[s$Flagged %in% TRUE, , drop = FALSE]
      list(plots = list(`Missing values` = sized(R$res$plot_combined, 11, 8)),
           notes = if (!NROW(bad)) "No sample was flagged as a failed injection.",
           tables = tables(`Samples flagged as failed injections` = if (NROW(bad)) bad,
                           `Missing rate per sample` = s, `Missing rate per feature` = as_df(R$res$feature_missing)))
    }),
  spec("qc_trend", "Raw data", "QC control charts",
    "Shewhart control charts of QC intensities along the injection order, with the 1, 2 and 3 SD limits; QC injections breaking the Westgard rules are flagged.",
    "dimsprepr::plot_qc_trend", "omics", needs = "dimsprepr", icon = "chart-line", data_note = qc_note,
    inputs = list(
      stage_inp(),
      pick("feat", "Features to chart", "num", multiple = TRUE, from = "feat", placeholder = "4 at random",
           tip = "Chemical descriptors: metabolites detected in every QC."),
      chk("log", "Chart log10 intensities"),
      sel("label", "Label points", c("Flagged" = "flagged", "All" = "all", "None" = "none"))),
    build = function(v, ctx) {
      q <- qc_input(v, ctx)
      c(q$steps, list(res = mk("dimsprepr::plot_qc_trend", x = q$x, metadata = q$meta, plot_what = v$feat,
                               log_transform = v$log, label = v$label, col_group = q$group, col_batch = q$batch,
                               col_injection = q$inj, col_sample = q$sample, col_qc_label = q$qc)))
    },
    show = function(R, v) list(plots = list(`QC control charts` = sized(R$res$plot_combined, 11, 8)),
                               tables = tables(`Westgard rule violations` = R$res$violations, `Control limits` = as_df(R$res$limits)))),
  spec("qc_markers", "Raw data", "Quality markers",
    "Box plots of chosen features per group with whiskers at 3 IQR: samples beyond them may have been collected, processed or stored improperly.",
    "dimsprepr::plot_qc_markers", "omics", needs = "dimsprepr", icon = "box", data_note = qc_note,
    inputs = list(
      stage_inp(),
      pick("feat", "Marker features", "num", multiple = TRUE, from = "feat", placeholder = "4 at random",
           tip = "Metabolites known to change with pre-analytical errors, e.g. hypoxanthine or lactate after delayed processing."),
      num("iqr", "Flag beyond this many IQR", 3, 0.5, 10, 0.5),
      chk("incl_qc", "Include the QC samples"),
      chk("log", "Plot log10 values")),
    build = function(v, ctx) {
      q <- qc_input(v, ctx)
      c(q$steps, list(res = mk("dimsprepr::plot_qc_markers", x = q$x, metadata = q$meta, plot_what = v$feat,
                               iqr_mult = v$iqr, include_qc = v$incl_qc, log_transform = v$log,
                               col_group = q$group, col_sample = q$sample, col_qc_label = q$qc)))
    },
    show = function(R, v) list(plots = list(`Quality markers` = sized(R$res$plot_combined, 10, 7)),
                               tables = tables(`Flagged values` = R$res$flagged))),
  spec("qc_pca", "Raw data", "QC PCA and outliers",
    "PCA score plot with the Hotelling T² ellipse, and T² and DModX charts: QCs should cluster in the centre; samples beyond the limits are potential outliers.",
    "dimsprepr::plot_qc_pca", "omics", needs = "dimsprepr", icon = "braille", data_note = qc_note,
    inputs = list(
      stage_inp(),
      chk("log", "log10 before the PCA", TRUE),
      sel("scaling", "Scaling", c("Auto (unit variance)" = "auto", "Pareto" = "pareto", "Mean-centre" = "mean", "None" = "none")),
      chk("qc_in", "Fit the PCA with the QCs (otherwise projected)", adv = TRUE),
      num("ncomp", "Components", 5, 2, 20, 1, adv = TRUE),
      sel("label", "Label points", c("Flagged" = "flagged", "All" = "all", "None" = "none"), adv = TRUE)),
    build = function(v, ctx) {
      q <- qc_input(v, ctx)
      c(q$steps, list(res = mk("dimsprepr::plot_qc_pca", x = q$x, metadata = q$meta, ncomp = v$ncomp,
                               log_transform = v$log, scaling = v$scaling, qc_in_model = v$qc_in, label = v$label,
                               col_group = q$group, col_batch = q$batch, col_injection = q$inj,
                               col_sample = q$sample, col_qc_label = q$qc)))
    },
    show = function(R, v) {
      r <- R$res
      out <- r$potential_outliers
      list(plots = list(`QC PCA` = sized(r$plot_combined, 11, 8)),
           notes = sprintf("Potential outliers: %s. Remove only samples with a known analytical problem (Preprocess > More options).",
                           if (length(out)) paste(out, collapse = ", ") else "none"),
           tables = tables(`Potential outliers` = if (length(out)) r$scores[r$scores$Sample %in% out, , drop = FALSE],
                           `Variance explained` = data.frame(Component = paste0("PC", seq_along(r$variance_explained)),
                                                             `Variance (%)` = as.numeric(r$variance_explained), check.names = FALSE),
                           Scores = r$scores))
    }),
  spec("ba_drift", "Before and after preprocessing", "Drift and batch correction",
    "Intensities of chosen features along the injection order, before and after drift and batch correction.",
    "dimsprepr::plot_beforeafter", "omics", needs = "dimsprepr", icon = "wave-square",
    inputs = list(
      pick("feat", "Features", "num", multiple = TRUE, from = "feat", placeholder = "4 at random"),
      chk("log", "log10 intensities")),
    build = function(v, ctx) {
      need_di(ctx)
      list(res = mk("dimsprepr::plot_beforeafter", quote(di), plot_what = v$feat, log_transform = v$log))
    },
    show = function(R, v) list(plots = list(`Drift and batch correction` = sized(R$res, 10, 7)))),
  spec("ba_rsd", "Before and after preprocessing", "QC precision (RSD, D-ratio)",
    "Cumulative QC-RSD before and after correction with the 20% and 30% limits, and the D-ratio against the QC-RSD.",
    "dimsprepr::plot_qc_rsd", "omics", needs = "dimsprepr", icon = "bullseye",
    inputs = list(
      txt("limits", "RSD limits", "0.2, 0.3"),
      num("dratio", "D-ratio limit", 0.5, 0, 2, 0.05)),
    build = function(v, ctx) {
      need_di(ctx)
      list(res = mk("dimsprepr::plot_qc_rsd", quote(di), rsd_limits = if (length(num_list(v$limits))) num_list(v$limits),
                    dratio_limit = v$dratio))
    },
    show = function(R, v) {
      pr <- R$res$precision
      lim <- num_list(v$limits)
      if (!length(lim)) lim <- c(0.2, 0.3)
      smry <- if (!is.null(pr)) data.frame(Limit = paste0("RSD < ", 100 * lim, "%"),
        Before = vapply(lim, function(l) sum(pr$RSD_before < l, na.rm = TRUE), 0),
        After = vapply(lim, function(l) sum(pr$RSD_after < l, na.rm = TRUE), 0), Features = nrow(pr))
      list(plots = list(`QC precision` = sized(R$res$plot_combined, 10, 5.5)),
           tables = tables(`Features within the limits` = smry, `Precision per feature` = pr))
    }),
  spec("ba_pca", "Before and after preprocessing", "PCA before and after correction",
    "PCA score plots before and after drift and batch correction, coloured by batch or injection order: the QCs should tighten and the batches overlap.",
    "dimsprepr::plot_pca_beforeafter", "omics", needs = "dimsprepr", icon = "object-group",
    inputs = list(
      sel("colour", "Colour by", c("Batch" = "batch", "Injection order" = "injection")),
      chk("log", "log10 before the PCA", TRUE)),
    build = function(v, ctx) {
      need_di(ctx)
      list(res = mk("dimsprepr::plot_pca_beforeafter", quote(di), colour_by = v$colour, log_transform = v$log))
    },
    show = function(R, v) list(plots = list(`PCA before and after` = sized(R$res$plot_combined, 11, 5.5)),
                               tables = tables(Summary = R$res$summary))),
  spec("ba_meansd", "Before and after preprocessing", "Mean-SD (variance stabilization)",
    "Standard deviation of each feature against the rank of its mean, before and after the transformation: a flat trend means the variance is stabilized.",
    "dimsprepr::plot_meansd_beforeafter", "omics", needs = "dimsprepr", icon = "chart-area",
    inputs = list(sel("samples", "Samples", c("Pooled QCs (technical SD)" = "qc", "Study samples" = "study", "All" = "all"))),
    build = function(v, ctx) {
      need_di(ctx)
      list(res = mk("dimsprepr::plot_meansd_beforeafter", quote(di), samples = v$samples))
    },
    show = function(R, v) {
      sp <- R$res$spearman
      list(plots = list(`Mean-SD` = sized(R$res$plot_combined, 10, 5)),
           tables = tables(`Mean-SD correlation (Spearman)` = if (length(sp)) data.frame(Data = names(sp), rho = as.numeric(sp))))
    }),
  spec("ba_dist", "Before and after preprocessing", "Distributions before and after",
    "Density and box plots of the samples and features before and after transformation and scaling.",
    "dimsprepr::plot_dist_beforeafter", "omics", needs = "dimsprepr", icon = "chart-simple",
    inputs = list(num("n", "Samples and features shown in the box plots (at random)", 10, 2, 100, 1)),
    build = function(v, ctx) {
      need_di(ctx)
      list(res = mk("dimsprepr::plot_dist_beforeafter", quote(di), n_random = v$n))
    },
    show = function(R, v) {
      r <- R$res
      list(plots = list(`Distributions: all` = sized(r$plot_combined, 11, 8),
                        `Density before` = r$plot_density_before, `Density after` = r$plot_density_after,
                        `Samples before` = r$plot_box_sample_before, `Samples after` = r$plot_box_sample_after,
                        `Features before` = r$plot_box_feature_before, `Features after` = r$plot_box_feature_after))
    })
)
names(DIMS_SPECS) <- vapply(DIMS_SPECS, `[[`, "", "id")
# Checks drawn by dimsprepr plots the installed version lacks (added after 1.0.1) are left out
DIMS_SPECS <- Filter(function(s) {
  f <- sub("^dimsprepr::", "", s$funs[startsWith(s$funs, "dimsprepr::")])
  !length(f) || !requireNamespace("dimsprepr", quietly = TRUE) || all(f %in% getNamespaceExports("dimsprepr"))
}, DIMS_SPECS)
