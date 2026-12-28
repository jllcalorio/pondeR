# One check per bug fixed during the package review

iv <- droplevels(iris[iris$Species != "setosa", ])

test_that("every text size follows base_size, and explicit sizes win", {
  s <- .text_sizes(10)
  expect_equal(c(s$title, s$xlab, s$axis_text, s$label), c(12, 10, 9, 8))
  expect_equal(.text_sizes(10, title = 20)$title, 20)
  expect_error(.text_sizes(-1), "base_size")
  expect_error(.ponder_theme("nope"), "theme")

  th <- plot_bar(mtcars, x_axis = "cyl", base_size = 20, title = "t")$theme
  expect_equal(th$plot.title$size, 24)
  expect_equal(th$axis.title.x$size, 20)
})

test_that("no plot function keeps the old size arguments", {
  plots <- c("plot_apim", "plot_bar", "plot_correldiff", "plot_dend", "plot_diff",
             "plot_fcmetric", "plot_gee", "plot_glmm", "plot_heatmap", "plot_linreg",
             "plot_meanmap", "plot_mixedmodel", "plot_multi_y", "plot_oddsratio",
             "plot_relabund", "plot_scree", "plot_survival", "plot_volcano", "run_auc")
  for (fn in plots) {
    a <- formals(get(fn))
    expect_false(any(c("global_font_size", "zoom") %in% names(a)), info = fn)
    expect_equal(a$base_size, 11, info = fn)
  }
  expect_equal(formals(plot_score.run_pca)$base_size, 11)
})

test_that("every plot function takes the same style arguments, and the angles turn the tick labels", {
  plots <- c("plot_apim", "plot_bar", "plot_correldiff", "plot_dend", "plot_diff",
             "plot_fcmetric", "plot_gee", "plot_glmm", "plot_heatmap", "plot_linreg",
             "plot_meanmap", "plot_mixedmodel", "plot_multi_y", "plot_oddsratio",
             "plot_relabund", "plot_score.run_pca", "plot_scree", "plot_survival",
             "plot_volcano", "run_auc")
  for (fn in plots) {
    a <- names(formals(get(fn)))
    expect_true(all(c("base_size", "font_family", "x_angle", "y_angle") %in% a), info = fn)
    if (fn != "plot_meanmap") expect_true("theme" %in% a, info = fn)
  }
  expect_equal(plot_bar(mtcars, x_axis = "cyl")$theme$axis.text.x$angle, 0)    # short names: level
  long <- data.frame(g = rep(c("a rather long category name", "another long category name"), 3))
  expect_equal(plot_bar(long, x_axis = "g")$theme$axis.text.x$angle, 45)        # long names: tilted
  expect_equal(plot_bar(mtcars, x_axis = "cyl", flip = TRUE)$theme$axis.text.x$angle, 0)
  th <- plot_bar(mtcars, x_axis = "cyl", x_angle = 90, y_angle = 30)$theme
  expect_equal(c(th$axis.text.x$angle, th$axis.text.x$hjust, th$axis.text.y$angle), c(90, 1, 30))
  expect_equal(plot_heatmap(mtcars[, 1:4], clab_angle = 30)$theme$axis.text.x$angle, 30)  # old name
  expect_error(.ponder_theme(x_angle = "a"), "x_angle")
})

test_that("run_diff without outcome takes the numeric columns; a confounder also in indep stays a predictor", {
  expect_named(run_diff(iv, group = "Species"), names(iv)[1:4])
  expect_warning(f <- run_linreg(mtcars, "mpg", confounders = c("wt", "hp"), indep = c("hp", "qsec")),
                 "left out of 'confounders': hp")
  expect_equal(f$parameters$confounders, "wt")
})

test_that("point labels are sized in points, not millimetres", {
  d <- data.frame(f = c("a", "b"), fc = c(4, 0.2), p = c(0.001, 0.001))
  v <- plot_volcano(d, y = "fc", z = "p", features = "f", annotate = "a", use_ggrepel = FALSE)
  lab <- ggplot2::ggplot_build(v$plots[[1]])$data[[5]]
  expect_equal(lab$size[1], 11 * 0.8 / ggplot2::.pt)
})

test_that("plot_diff reads formatted p-values as numbers", {
  r <- run_diff(iv[, 1:2], iv["Species"], names(iv)[1:2], "Species",
                summary_table = TRUE, verbose = FALSE)
  expect_type(r$summary_table[["p-value"]], "character")
  p <- plot_diff(r, outcome = "Sepal.Width")
  expect_named(p$plots, "Sepal.Width")
  sw <- t.test(Sepal.Width ~ Species, iv)$p.value
  expect_equal(length(p$significant_plots) == 1L, p.adjust(c(sw, sw), "BH")[1] < 0.05)
})

test_that("plot_meanmap rows line up with the dendrogram leaves", {
  skip_if_not_installed("ggdendro")
  p <- plot_meanmap(iris[, 1:4], data.frame(Species = iris$Species), group = "Species")
  hc <- attr(p, "hclust_obj")
  heat <- p[[2]]$data
  expect_equal(levels(heat$variable), hc$labels[hc$order])
})

test_that("printing and summarising a multi-outcome run_diff works", {
  r <- run_diff(iv[, 1:2], iv["Species"], names(iv)[1:2], "Species",
                summary_table = TRUE, verbose = FALSE)
  expect_output(print(r), "Adjusted p-value")
  expect_output(summary(r), "Variable")
  r2 <- run_diff(iv[, 1:2], iv["Species"], names(iv)[1:2], "Species", verbose = FALSE)
  expect_output(print(r2), "2 outcomes")
})

test_that("run_diff tables carry report headers and still feed plot_diff", {
  r <- run_diff(iris, outcome = c("Sepal.Length", "Sepal.Width"), group = "Species",
                summary_table = TRUE)
  one <- r$Sepal.Length
  expect_true(all(c("Group", "Mean", "SD") %in% names(one$data_summary)))
  expect_true(all(c("Group 1", "Group 2", "Adjusted p-value") %in% names(one$posthoc_result)))
  expect_false(any(c("p.format", "p.adj.format") %in% names(one$posthoc_result)))
  layers <- plot_diff(r, outcome = "Sepal.Length")$plots[[1]]$layers
  expect_true(any(vapply(layers, function(l) inherits(l$geom, "GeomBracket"), TRUE)))
})

test_that("run_diff honours calculate_effect_size = FALSE", {
  r <- run_diff(iris, outcome = "Sepal.Length", group = "Species",
                calculate_effect_size = FALSE)
  expect_null(r$effect_size)
  expect_output(summary(r), "Post-Hoc")
  m <- run_diff(iris, outcome = c("Sepal.Length", "Sepal.Width"), group = "Species",
                calculate_effect_size = FALSE, summary_table = TRUE)
  expect_false("ES (95% CI)" %in% names(m$summary_table))
})

test_that("run_pls fits without drawing to a graphics device", {
  skip_if_not_installed("ropls")
  grDevices::graphics.off()
  m <- data.frame(Sample = rownames(iv), Species = iv$Species)
  run_pls(scale(iv[1:4]), m, method = "plsda", group = "Species", permI = 0)
  expect_null(grDevices::dev.list())
})

test_that("auto correlation picks Pearson for normal variables on different scales", {
  set.seed(1)
  a <- rnorm(40)
  d <- data.frame(a = a, b = 100 * a + rnorm(40, sd = 50))
  r <- run_correl(d, summary_table_only = TRUE)
  expect_equal(r$Method, "Pearson")
})

test_that("rank-correlation CIs use the Fieller standard errors", {
  r <- run_correl(mtcars[c("mpg", "wt")], method = "spearman", summary_table_only = TRUE)
  rho <- cor(mtcars$mpg, mtcars$wt, method = "spearman")
  se <- sqrt(1.06 / (nrow(mtcars) - 3))
  expect_equal(r[["95% CI lower"]], tanh(atanh(rho) - qnorm(0.975) * se), tolerance = 1e-8)
})

test_that("default calls do not touch the random seed", {
  set.seed(1); before <- .Random.seed
  run_subset(iris, n = 10, random = FALSE)
  expect_identical(.Random.seed, before)
  expect_null(formals(run_regreg)$seed)
  expect_null(formals(run_randomize)$seed)
  expect_null(formals(run_subset)$seed)
  # drawing repelled labels and jittered points must not move the seed either
  fit <- run_linreg(transform(mtcars, am = factor(am)), y = "mpg", indep = c("wt", "am"))
  set.seed(1); before <- .Random.seed
  grDevices::pdf(NULL)
  print(plot_linreg(fit))
  print(plot_linreg(fit, type = "effects"))
  grDevices::dev.off()
  expect_identical(.Random.seed, before)
})

test_that("save functions refuse to write without a destination", {
  expect_error(save_excel(mtcars), "where to save")
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point()
  expect_error(save_plots(p), "where to save")
})

test_that("run_relabel recodes simultaneously and merges labels", {
  d <- data.frame(g = c("A", "B", "C"))
  expect_equal(as.character(run_relabel(d, "g", c(A = "B", B = "C"))$g), c("B", "C", "C"))
  expect_equal(levels(run_relabel(d, "g", c(A = "X", B = "X"))$g), c("X", "C"))
})

test_that("run_reduce results print with their own method", {
  a <- data.frame(x = 1, y = 2); b <- data.frame(y = 3, z = 4)
  r <- run_reduce(a, b)
  expect_s3_class(r, "run_reduce")
  expect_output(print(r), "run_reduce result")
})

test_that("run_lefse tolerates missing values and warns cleanly", {
  x <- data.frame(a = c(NA, 2:10, 31:40), b = c(5, 3, 8, 1, 9, 2, 7, 4, 6, 10, 3, 8, 1, 9, 2, 7, 4, 6, 10, 5))
  meta <- data.frame(Group = rep(c("A", "B"), each = 10))
  r <- suppressWarnings(run_lefse(x, meta))
  expect_true("a" %in% r$lda$Feature)
  w <- tryCatch(run_lefse(data.frame(a = c(1, 2, 1, 2), b = c(2, 1, 2, 1)),
                          data.frame(Group = c("A", "A", "B", "B"))),
                warning = conditionMessage)
  expect_false(grepl("FALSE", w))
})

test_that("get_groupsizes can return a summary table", {
  skip_if_not_installed("gt")
  meta <- data.frame(G = rep(c("a", "b"), 10), A = 1:20)
  r <- get_groupsizes(meta, pred = "G", show_summary_table = TRUE)
  expect_named(r, c("group_sizes", "summary_table"))
  expect_s3_class(r$summary_table, "gt_tbl")
})

test_that("plot_relabund honours ignore_normalization and does not print", {
  counts <- data.frame(t1 = c(1, 3), t2 = c(3, 1))
  meta <- data.frame(SampleID = c("s1", "s2"))
  p <- plot_relabund(counts, metadata = meta, ignore_normalization = TRUE)
  b <- ggplot2::ggplot_build(p)$data[[1]]
  expect_equal(max(b$ymax), 4)
  expect_true(withVisible(plot_relabund(counts, metadata = meta))$visible)
})

test_that("subgroup summary tables get a clean automatic title", {
  skip_if_not_installed("gt")
  d <- data.frame(s = rep(c("m", "f"), 10), g = rep(c("a", "b"), each = 10), v = rnorm(20))
  tb <- run_summarytable(d, split_by = "g", subgroup = "s")
  expect_false(grepl("auto", tb[[1]][["_heading"]]$title))
})

# dimsprepr ------------------------------------------------------------------

di_data <- function(...) {
  set.seed(3917)
  n <- 60; p <- 20
  grp <- rep("QC", n)
  grp[-seq(1, n, by = 5)] <- sample(rep(c("Control", "Case"), each = 24))
  meta <- data.frame(Sample = paste0("S", 1:n), Class = grp,
                     Batch = sort(rep(1:2, length.out = n)), InjectionSequence = 1:n,
                     SubjectID = paste0("B", ceiling(seq_len(n) / 2)))
  rownames(meta) <- meta$Sample
  x <- as.data.frame(matrix(rlnorm(n * p, log(1e5), 0.3), n, p,
                            dimnames = list(meta$Sample, paste0("m", 1:p))))
  suppressWarnings(suppressMessages(dimsprepr::run_DIpreprocess(
    x, meta, group_col = "Class", qc_types = "QC", verbose = FALSE, ...)))
}

test_that("dimsprepr results work when the group column is not named Group", {
  skip_if_not_installed("dimsprepr")
  di <- di_data()
  q <- function(e) suppressWarnings(suppressMessages(e))
  expect_s3_class(q(run_foldchange(di)), "run_foldchange")
  expect_s3_class(q(run_diff(di, outcome = colnames(di$data_nonpls)[1])), "run_diff")
  expect_s3_class(q(run_summarytable(di)), "gt_tbl")
  expect_s3_class(q(run_auc(di)), "run_auc")
})

test_that("run_foldchange pairs merged replicates with the right metadata", {
  skip_if_not_installed("dimsprepr")
  di <- di_data(merge_replicates = TRUE)
  skip_if(is.null(di$metadata_merged))
  expect_s3_class(run_foldchange(di, from = "normalized"), "run_foldchange")
  expect_s3_class(run_foldchange(di, from = "scaled"), "run_foldchange")
})

test_that("multi-method dimsprepr results give a clear error", {
  skip_if_not_installed("dimsprepr")
  di <- di_data(normalize_method = c("median", "sum"), drift_method = "none")
  expect_s3_class(di, "run_DIpreprocess_multi")
  expect_error(run_pca(di), "Pick one")
  expect_error(run_foldchange(di), "Pick one")
})

test_that("run_correl Spearman p-value is never exactly 0 (AS 89 underflow, n = 13)", {
  x <- 1:13; y <- x
  y[c(1, 5)] <- y[c(5, 1)]; y[c(6, 8)] <- y[c(8, 6)]; y[c(9, 10)] <- y[c(10, 9)]   # rho = 0.885
  r <- run_correl(data.frame(x = x, y = y), method = "spearman", summary_table_only = TRUE)
  p <- as.data.frame(r)[["p-value"]][1]
  expect_gt(p, 0)
  expect_equal(p, cor.test(x, y, method = "spearman", exact = FALSE)$p.value, tolerance = 1e-8)
})

test_that("run_logreg applies Firth when a continuous predictor separates the outcome", {
  set.seed(1)
  d <- data.frame(g = rep(c("a", "b"), each = 10), z = c(rnorm(10, -3, .3), rnorm(10, 3, .3)))
  r <- suppressWarnings(run_logreg(d, y = "g", indep = "z", ref = "a", crude = TRUE))
  expect_true(any(r$`Firth Corrected` %in% TRUE))
  expect_lt(r$OR[r$Predictor %in% "z"], 100)   # finite, shrunken estimate instead of a diverging one
})

# Statistics review -------------------------------------------------------------

test_that("repeated-measures post hoc tests pair by subject, not by row order", {
  set.seed(1)
  d <- data.frame(ID = factor(rep(1:12, each = 3)), Time = factor(rep(c("T1", "T2", "T3"), 12)),
                  y = rnorm(36, 70, 5) + rep(c(0, 3, 6), 12))
  p <- function(dd) run_diff(dd, outcome = "y", within = "Time", subject_id = "ID")$posthoc_result$`p-value`
  expect_equal(p(d), p(d[sample(nrow(d)), ]))
})

test_that("paired tests drop the subjects measured in one group only", {
  r <- run_diff(sleep[-1, ], outcome = "extra", group = "group", paired = TRUE, subject_id = "ID")
  expect_match(r$warnings, "not measured in both groups", all = FALSE)
  expect_equal(unname(r$test_result$parameter), 8)
})

test_that("run_correl takes factors: polyserial, Cramer's V and no coefficient for nominal vs numeric", {
  skip_if_not_installed("polycor")
  set.seed(1)
  d <- data.frame(a = rnorm(60), b = factor(sample(c("lo", "mid", "hi"), 60, TRUE)),
                  s = factor(sample(c("M", "F"), 60, TRUE)))
  d$o <- factor(cut(d$a + rnorm(60, sd = 0.5), 4, labels = FALSE), ordered = TRUE)
  r <- suppressWarnings(run_correl(d, summary_table_only = TRUE))
  key <- paste(r[["Variable 1"]], r[["Variable 2"]])
  expect_identical(r$Method[key == "a b"], "None")
  expect_identical(r$Method[key == "b s"], "Cramer's V")
  expect_equal(r$Correlation[key == "a o"], polycor::polyserial(d$a, d$o, std.err = TRUE)$rho,
               tolerance = 1e-6)
})

test_that("LEfSe keeps only features that differ consistently in every subclass", {
  set.seed(1)
  meta <- data.frame(Group = rep(c("A", "B", "C"), length.out = 60), Sex = rep(c("F", "M"), each = 30))
  x <- as.data.frame(matrix(rpois(60 * 5, 30), 60, dimnames = list(NULL, paste0("t", 1:5))))
  x$t1[meta$Group == "A"] <- x$t1[meta$Group == "A"] + 40
  x$t2[meta$Group == "A" & meta$Sex == "F"] <- x$t2[meta$Group == "A" & meta$Sex == "F"] + 60
  r <- run_lefse(x / rowSums(x) * 1e6, meta, class = "Group", subclass = "Sex")
  expect_true("t1" %in% r$summary_table$Feature)
  expect_false("t2" %in% r$summary_table$Feature)
  expect_s3_class(plot_lefse(r), "ggplot")
})

test_that("the VIF of a factor is GVIF^(1/df), on the scale of an ordinary VIF", {
  d <- transform(mtcars, cyl = factor(cyl))
  r <- run_linreg(d, y = "mpg", indep = c("wt", "cyl", "disp"))
  ref <- car::vif(stats::lm(mpg ~ wt + cyl + disp, d))["cyl", "GVIF^(1/(2*Df))"]^2
  expect_equal(unique(r$coefficients$VIF[startsWith(r$coefficients$Predictor, "cyl")]), ref)
})

test_that("mixed-model CIs agree with the Satterthwaite t-tests, and terms get omnibus F-tests", {
  skip_if_not_installed("lmerTest")
  set.seed(7)
  meta <- data.frame(id = factor(rep(1:6, each = 3)), time = factor(rep(c("t0", "t1", "t2"), 6)))
  x <- data.frame(a = rep(rnorm(6), each = 3) + rnorm(18) + (meta$time == "t2") * 1.5)
  m <- run_mixedmodel(x, meta, formula = ".feature ~ time + (1 | id)", subject_col = "id")
  fe <- m$combined_fixed_effects
  expect_equal(fe[["95% CI lower"]], fe$Estimate - stats::qt(0.975, fe$df) * fe[["Std. error"]])
  expect_equal(m$combined_anova$F, anova(m$a$model)[["F value"]])
})

test_that("run_survival compares restricted mean survival times", {
  skip_if_not_installed("survival")
  d <- survival::lung
  d$status <- d$status - 1
  r <- run_survival(d, "time", "status", "sex", tau = 500)
  km <- summary(survival::survfit(survival::Surv(time, status) ~ sex, data = d), rmean = 500)$table
  expect_equal(r$rmst[["RMST difference"]], unname(km[2, "rmean"] - km[1, "rmean"]))
})

test_that("run_auc uses each predictor's own rows for PPV and compares AUCs by DeLong", {
  set.seed(5)
  d <- data.frame(g = rep(0:1, c(70, 30)))
  d$a <- rnorm(100, d$g)
  d$b <- rnorm(100, 0.4 * d$g)
  d$b[d$g == 0][1:40] <- NA
  r <- run_auc(d, y = "g", compare = TRUE)
  rb <- r$roc_list$b
  pos <- rb$predictor >= r$auc_table[["Optimal cutoff"]][2]
  expect_equal(r$auc_table$PPV[2], sum(pos & rb$response == 1) / sum(pos))
  expect_equal(r$auc_table$Controls, c(70, 30))
  expect_equal(r$comparisons$N, 60)
})

test_that("run_assoc gives finite odds ratios with a zero cell and an exact paired CI", {
  tb <- data.frame(x = rep(c("a", "b"), c(20, 20)), y = rep(c("y", "n", "y", "n"), c(10, 10, 20, 0)))
  a <- run_assoc(tb, "x", "y")$association
  expect_equal(a$Estimate[a$Metric == "Odds ratio"], (10.5 * 20.5) / (10.5 * 0.5))
  pr <- data.frame(before = rep(c("y", "y", "n", "n"), c(10, 12, 3, 15)),
                   after  = rep(c("y", "n", "y", "n"), c(10, 12, 3, 15)))
  p  <- run_assoc(pr, "before", "after", paired = TRUE)$association
  ci <- stats::binom.test(3, 15)$conf.int
  expect_equal(unlist(p[p$Metric == "Odds ratio (paired)", c("Estimate", "95% CI lower", "95% CI upper")],
                      use.names = FALSE), c(3 / 12, ci / (1 - ci)))
})


test_that("run_summarytable keeps each missing count in its group's column and the % of whole percentages", {
  d <- data.frame(g = rep(c("A", "B"), c(10, 30)), v = c(rep(NA, 5), 1:5, rep(NA, 3), 1:27),
                  s = c(rep(c("x", "y"), c(4, 6)), rep(c("x", "y"), c(14, 16))))
  r <- run_summarytable(d, split_by = "g", sort_categorical_variables_by = "frequency")[["_data"]]
  expect_equal(unlist(r[r$label == "No data/missing", c("stat_1", "stat_2")], use.names = FALSE),
               c("5 (50%)", "3 (10%)"))
  p <- run_summarytable(d, split_by = "g", categorical_statistics = "percent")[["_data"]]
  expect_equal(unlist(p[p$label == "x", c("stat_1", "stat_2")], use.names = FALSE), c("40%", "46.67%"))
})

test_that("the report measures titles with Greek letters under R CMD check --as-cran", {
  withr::local_envvar(c("_R_CHECK_MBCS_CONVERSION_FAILURE_" = "TRUE"))
  p <- ggplot2::ggplot() + ggplot2::labs(title = paste("Batch explains \u03b7\u00b2 of PC1;", strrep("x", 80)))
  expect_s3_class(.wf_fit(p, 3), "ggplot")
})
