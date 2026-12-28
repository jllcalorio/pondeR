# Each plot must construct AND build (ggplot_build catches rendering errors)

expect_built <- function(p) {
  expect_true(ggplot2::is_ggplot(p))
  expect_no_error(ggplot2::ggplot_build(p))
}

iv <- droplevels(iris[iris$Species != "setosa", ])

test_that("basic plotting functions return buildable ggplots", {
  expect_built(plot_bar(mtcars, x_axis = "cyl"))
  expect_built(plot_bar(as.data.frame(Titanic), x_axis = "Class", by = "Sex",
                        plot_type = "dodged"))
  expect_built(plot_oddsratio(data.frame(OR = c(1.4, 0.8), row.names = c("a", "b")),
                              or = "OR"))
  expect_built(plot_multi_y(data.frame(w = 1:5, a = 1:5, b = 5:1), x_axis = "w",
                            main_as_area = "a", main_as_line = "b"))
  expect_built(plot_heatmap(mtcars[, 1:5]))
})

test_that("plot_dend returns one or two dendrograms", {
  skip_if_not_installed("ggdendro")
  expect_built(plot_dend(mtcars))
  both <- plot_dend(mtcars, orientation = "both")
  expect_named(both, c("rows", "cols"))
  expect_built(both$cols)
})

test_that("plot_meanmap returns a patchwork", {
  skip_if_not_installed("ggdendro")
  p <- plot_meanmap(iris[, 1:4], data.frame(Species = iris$Species), group = "Species")
  expect_s3_class(p, "patchwork")
})

test_that("plot_linreg draws the checks, effects and coefficients", {
  d <- mtcars
  d$am <- factor(d$am, labels = c("auto", "manual"))
  fit <- run_linreg(d, y = "mpg", indep = c("wt", "am"))
  diag <- plot_linreg(fit)
  expect_s3_class(diag, "patchwork")
  expect_length(diag$patches$plots, 3L)                     # four panels in one figure
  expect_s3_class(plot_linreg(fit, type = "effects"), "patchwork")
  expect_built(plot_linreg(fit, type = "coefficients"))
  crude <- run_linreg(d, y = "mpg", indep = c("wt", "am"), crude = TRUE)
  expect_equal(nrow(plot_linreg(crude, type = "coefficients")$data), 2L)
  expect_built(plot_linreg(crude, model = "wt", type = "effects"))
})

test_that("plot_correldiff draws scatter and forest plots", {
  d <- mtcars
  d$am <- factor(d$am, labels = c("auto", "manual"))
  r <- run_correldiff(d, y = c("wt", "hp"), z = "mpg", group = "am")
  expect_built(plot_correldiff(r))
  expect_built(plot_correldiff(r, pairs = "wt vs mpg"))
  expect_built(plot_correldiff(r, type = "forest"))
  expect_error(plot_correldiff(r, pairs = "nope"), "pairs")
})

test_that("plot_diff returns one plot per outcome", {
  r <- suppressMessages(plot_diff(PlantGrowth, outcome = "weight", group = "group"))
  expect_named(r$plots, "weight")
  expect_built(r$plots$weight)
})

test_that("plot_volcano classifies features against thresholds", {
  d <- data.frame(f = paste0("f", 1:4), fc = c(4, 0.2, 1, 3), p = c(0.001, 0.001, 0.5, 0.5))
  v <- suppressMessages(plot_volcano(d, y = "fc", z = "p", features = "f",
                                     up = 2, down = 0.5))
  expect_s3_class(v, "plot_volcano")
  expect_built(v$plots[[1]])
  cl <- v$classified
  expect_true(is.data.frame(cl))
  expect_equal(cl$Regulation, c("Up", "Down", "NS", "NS"))
})

test_that("plot_fcmetric builds from run_foldchange", {
  fc <- run_foldchange(iv[, 1:4], metadata = iv["Species"], group = "Species")
  r  <- suppressMessages(plot_fcmetric(fc))
  expect_s3_class(r, "plot_fcmetric")
  expect_built(r$plots[[1]])
})

test_that("plot_score and plot_scree build from run_pca", {
  meta <- data.frame(Sample = rownames(iris), Species = iris$Species)
  pca <- run_pca(scale(iris[, 1:4]), meta, group = "Species", verbose = FALSE)
  expect_built(suppressMessages(plot_score(pca, color_by = "Species",
                                           points_from = "Sample")))
  expect_built(plot_scree(pca, verbose = FALSE))
})

test_that("plot_score builds from run_pcoa", {
  skip_if_not_installed("ape")
  skip_if_not_installed("vegan")
  p <- run_pcoa(as.matrix(iris[1:30, 1:4]), method = "euclidean")
  m <- data.frame(Sample = rownames(iris)[1:30], Species = iris$Species[1:30])
  expect_built(suppressMessages(plot_score(p, metadata = m, color_by = "Species",
                                           points_from = "Sample")))
})

test_that("plot_mixedmodel builds from run_mixedmodel", {
  skip_if_not_installed("lmerTest")
  set.seed(4)
  meta <- data.frame(subject_id = factor(rep(1:15, each = 2)),
                     time = rep(c("pre", "post"), 15))
  x <- data.frame(g = rnorm(30), i = rnorm(30))
  m <- suppressMessages(run_mixedmodel(x, meta, verbose = FALSE,
                        formula = ".feature ~ time + (1 | subject_id)"))
  expect_built(plot_mixedmodel(m))
})

test_that("plot_apim draws effect curves and the count fit", {
  set.seed(2)
  d <- data.frame(id = rep(1:30, each = 2), sex = rep(c("F", "M"), 30), x = rnorm(60))
  counts <- data.frame(y = rnbinom(60, size = 1, mu = exp(0.5 + 0.3 * d$x)), z = rpois(60, 2))
  r <- run_apim(counts, metadata = d, indep = "x", dyad = "id", role = "sex", family = "negbin")
  expect_built(plot_apim(r))
  expect_built(plot_apim(r, y = "z", type = "counts"))
})

test_that("plot_ahp draws every type, and says what a type needs", {
  survey <- data.frame(`X vs Y` = c(3, 9, -2), `X vs Z` = c(5, -9, 2), `Y vs Z` = c(2, 9, 3), check.names = FALSE)
  sub <- list(X = data.frame(`X1 vs X2` = c(-3, 2, 1), check.names = FALSE))
  scores <- data.frame(option = c("p", "q", "r"), X1 = c(8, 4, 1), X2 = c(9, 4, 2), Y = c(8, 6, 1), Z = c(9, 6, 3))
  r <- run_ahp(survey, subcriteria = sub, alternatives = scores, fuzzy = TRUE, method = "geometric",
               sensitivity = TRUE, n_sim = 5, seed = 1)
  for (type in eval(formals(plot_ahp)$type)) expect_built(plot_ahp(r, type))
  expect_built(plot_ahp(r, "sensitivity", show = c("X1", "Y")))
  expect_built(plot_ahp(r, "respondents", show = "X"))
  th <- plot_ahp(r, x_angle = 45, y_angle = 30)$theme
  expect_equal(c(th$axis.text.x$angle, th$axis.text.y$angle), c(45, 30))
  # the parts of each bar add up to its score, and the best alternative (p) is on top
  b <- ggplot2::ggplot_build(plot_ahp(r, "alternatives"))$data[[1]]
  expect_equal(sort(c(tapply(b$xmax - b$xmin, as.numeric(b$y), sum)), TRUE),
               sort(r$alternatives$Score, TRUE), ignore_attr = TRUE)
  expect_equal(ggplot2::ggplot_build(plot_ahp(r, "alternatives"))$layout$panel_params[[1]]$y$get_labels(),
               c("r", "q", "p"))

  crisp <- run_ahp(survey[1, ], alternatives = cbind(scores, X = 1:3), synthesis = "multiplicative")
  for (type in c("weights", "alternatives", "sensitivity", "consistency")) expect_built(plot_ahp(crisp, type))
  expect_error(plot_ahp(crisp, "simulation"), "sensitivity = TRUE")
  expect_error(plot_ahp(crisp, "respondents"), "more than one respondent")
  expect_error(plot_ahp(crisp, "fuzzy"), "fuzzy weights")
  expect_error(plot_ahp(r, "fuzzy", show = "Y"), "'show' must be one of: Criteria, X")
})

test_that("plot_relabund normalises counts to 100%", {
  counts <- data.frame(t1 = c(1, 3, 2, 2), t2 = c(3, 1, 2, 2))
  meta <- data.frame(SampleID = paste0("s", 1:4))
  p <- suppressMessages(plot_relabund(counts, metadata = meta))
  expect_built(p)
  b <- ggplot2::ggplot_build(p)$data[[1]]
  tot <- tapply(b$ymax - b$ymin, b$x, sum)
  expect_true(all(abs(tot - max(tot)) < 1e-6))        # every bar has the same total
})

test_that("plot_relabund group bars average per-sample proportions", {
  # Unequal sample totals: summing raw counts would give A = 0.48/0.52
  counts <- data.frame(t1 = c(10, 200, 5, 1), t2 = c(30, 200, 5, 9))
  meta <- data.frame(SampleID = paste0("s", 1:4), Group = c("A", "A", "B", "B"))
  p <- suppressWarnings(suppressMessages(
    plot_relabund(counts, metadata = meta, show_x_as = "Group", group_aggregate = TRUE)))
  b <- ggplot2::ggplot_build(p)$data[[1]]
  h <- b$ymax - b$ymin
  props <- unlist(tapply(h, b$x, function(v) sort(v / sum(v))))
  expect_equal(unname(sort(props)), sort(c(0.375, 0.625, 0.3, 0.7)), tolerance = 1e-6)
})

test_that("plot_relabund group_panel adds a group-average panel with the same features", {
  counts <- data.frame(t1 = c(10, 200, 5, 1), t2 = c(30, 200, 5, 9), t3 = c(1, 2, 3, 4))
  meta <- data.frame(SampleID = paste0("s", 1:4), Group = c("A", "A", "B", "B"))
  p <- suppressWarnings(suppressMessages(
    plot_relabund(counts, metadata = meta, show_x_as = "SampleID", limit = 2L, sort = "high",
                  group_brackets = Group ~ c("A", "B"), group_panel = TRUE)))
  expect_s3_class(p, "patchwork")
  g <- p[[2]]$data
  expect_setequal(levels(droplevels(g$.feature)), levels(droplevels(p[[1]]$data$.feature)))
  # Group A t1 = mean of per-sample proportions (10/41, 200/402)
  a_t1 <- g$.abundance[g$.sample == "A" & g$.feature == "t1"]
  expect_equal(a_t1, mean(c(10 / 41, 200 / 402)), tolerance = 1e-6)
  expect_error(plot_relabund(counts, metadata = meta, group_panel = TRUE), "group_brackets")
})

test_that("plot_diff hides post-hoc brackets when the adjusted omnibus p is not significant", {
  set.seed(1)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), each = 10)),
                  y1 = c(rnorm(10), rnorm(10, 3), rnorm(10)), y2 = rnorm(30))
  r <- run_diff(d, outcome = c("y1", "y2"), group = "g", summary_table = TRUE,
                simplify = FALSE, verbose = FALSE)
  p <- plot_diff(r, show_global_p = TRUE, plot_subtitle = FALSE, show_agg_val = FALSE)
  expect_null(p$plots$y2$labels$subtitle)
  n_layers <- function(pl) length(pl$layers)
  # y2 (null) has no bracket layer; y1 has one
  expect_lt(n_layers(p$plots$y2), n_layers(p$plots$y1))
  lab <- vapply(p$plots$y1$layers, function(l) {
    v <- l$aes_params$label; if (is.null(v)) "" else as.character(v)[1]
  }, "")
  expect_true(any(grepl("adj. p", lab, fixed = TRUE)))
})

test_that("plot_glmm, plot_gee and plot_survival build every type", {
  set.seed(1)
  d <- expand.grid(time = c(5, 30, 120), cond = c("U", "B", "T"), colony = paste0("C", 1:5),
                   stringsAsFactors = FALSE)
  d$arena <- paste(d$colony, d$cond)
  d$inside <- rbinom(nrow(d), 20, plogis(-1 + c(U = 0, B = -0.2, T = -1)[d$cond] + 0.3 * log(d$time / 30)))
  g <- run_gee(d, "inside", "cond", "time", "arena", trials = 20, time_effect = "log")
  expect_built(plot_gee(g))
  expect_built(plot_gee(g, type = "contrasts"))
  expect_built(plot_gee(run_gee(d, "inside", "cond", "time", "arena", trials = 20, interaction = FALSE),
                        type = "contrasts"))
  skip_if_not_installed("lme4")
  r <- suppressWarnings(run_glmm(d[d$time == 120, ], y = "inside", group = "cond", trials = 20,
                                 random = "colony"))
  expect_built(plot_glmm(r))
  expect_built(plot_glmm(r, type = "comparisons"))
  skip_if_not_installed("survival")
  s <- d[d$time == 120, ]
  s$event <- rep(c(1, 1, 0), 5)
  sv <- suppressWarnings(run_survival(s, "inside", "event", "cond"))
  expect_built(plot_survival(sv))
  expect_built(plot_survival(sv, type = "forest"))
})
