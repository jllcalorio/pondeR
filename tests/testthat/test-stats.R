# Inferential and descriptive statistics, checked against base R

iv <- droplevels(iris[iris$Species != "setosa", ])

test_that("run_diff reproduces a two-sample t-test and picks Kruskal/ANOVA for 3 groups", {
  r <- suppressMessages(run_diff(iv, outcome = "Sepal.Length", group = "Species"))
  expect_s3_class(r, "run_diff")
  ref <- t.test(Sepal.Length ~ Species, data = iv, var.equal = grepl("Student", r$test_used))
  expect_equal(unname(r$test_result$p.value), ref$p.value, tolerance = 1e-8)
  expect_equal(r$effect_size$metric, "Cohen's d")

  r3 <- suppressMessages(run_diff(iris, outcome = "Sepal.Length", group = "Species"))
  expect_equal(r3$n_groups, 3)
  expect_lt(r3$test_result$p.value, 1e-10)

  expect_error(run_diff(iv, outcome = "nope", group = "Species"))
})

test_that("run_diff multi-outcome summary_table and its gt rendering", {
  r <- run_diff(iv[, 1:4], iv["Species"], names(iv)[1:4], "Species",
                summary_table = TRUE, verbose = FALSE)
  st <- r$summary_table
  expect_s3_class(st, "run_diff_summary")
  expect_equal(nrow(st), 4)
  expect_true(all(.p_to_num(st[["Adjusted p-value"]]) >= .p_to_num(st[["p-value"]])))
  expect_s3_class(st[1:2, ], "run_diff_summary")        # `[` keeps the class
  skip_if_not_installed("gt")
  expect_s3_class(as_gt(st), "gt_tbl")
})

test_that("run_diff handles repeated measures", {
  set.seed(1)
  d <- data.frame(ID = factor(rep(1:12, each = 3)),
                  Time = factor(rep(c("T1", "T2", "T3"), 12)))
  d$HR <- 70 + as.integer(d$Time) * 3 + rnorm(36)
  r <- suppressWarnings(suppressMessages(
    run_diff(d, outcome = "HR", within = "Time", subject_id = "ID")))
  expect_s3_class(r, "run_diff")
  expect_lt(r$test_result$p.value, 0.001)
})

test_that("run_assoc matches chisq.test and run_single_assoc tests goodness of fit", {
  a <- suppressMessages(run_assoc(mtcars, "am", "vs", force_categorical = TRUE))
  expect_s3_class(a, "run_assoc")
  ref <- suppressWarnings(chisq.test(table(mtcars$am, mtcars$vs)))
  expect_equal(a$test_result$p.value, ref$p.value, tolerance = 1e-8)

  s <- run_single_assoc(iris, y = "Species")
  expect_equal(s$summary_table[["p-value"]], 1)              # perfectly balanced
})

test_that("run_correl matches cor() and as_gt renders it", {
  c1 <- run_correl(mtcars[, c("mpg", "wt", "hp")], method = "pearson")
  expect_s3_class(c1, "run_correl")
  r <- c1$correlations
  expect_equal(r$Correlation[r[["Variable 1"]] == "mpg" & r[["Variable 2"]] == "wt"],
               cor(mtcars$mpg, mtcars$wt), tolerance = 1e-10)
  expect_equal(nrow(run_correl(mtcars[, 1:4], y = "mpg", method = "pearson")$correlations), 3)
  skip_if_not_installed("gt")
  expect_s3_class(as_gt(c1), "gt_tbl")
  expect_s3_class(as_gt(head(mtcars)), "gt_tbl")
})

test_that("as_gt forwards gtsummary objects to gtsummary::as_gt", {
  skip_if_not_installed("gt")
  tb <- gtsummary::tbl_summary(iris[, c("Sepal.Length", "Species")])
  expect_s3_class(as_gt(tb), "gt_tbl")
})

test_that("run_foldchange computes ratios of group means", {
  fc <- run_foldchange(iv[, 1:4], metadata = iv["Species"], group = "Species")
  st <- fc$feature_stats
  row <- st[st$feature == "Petal.Length", ]
  m <- tapply(iv$Petal.Length, iv$Species, mean)
  expect_equal(row$fold_change, unname(m[row$num_group] / m[row$den_group]))
  expect_equal(row$log2_fc, log2(row$fold_change))
})

test_that("run_auc gives AUC 1 for a perfectly separating marker", {
  d <- data.frame(g = rep(0:1, each = 20), a = c(1:20, 31:50), b = rnorm(40))
  r <- run_auc(d, y = "g", plot = "none", compute_ci = FALSE)
  expect_s3_class(r, "run_auc")
  expect_equal(r$auc_table$AUC[r$auc_table$Predictor == "a"], 1)
  expect_equal(r$n_cases + r$n_controls, 40)
})

test_that("run_logreg matches glm() coefficients", {
  d <- mtcars
  d$am <- factor(d$am, labels = c("auto", "manual"))
  r <- run_logreg(d, y = "am", indep = "wt", ref = "auto", crude = TRUE,
                  apply_firth = FALSE)
  ref <- coef(glm(am ~ wt, family = binomial, data = d))
  expect_equal(r$`Log Odds`[r$Predictor == "wt"], unname(ref["wt"]), tolerance = 1e-6)
  expect_equal(r$OR[r$Predictor == "wt"], exp(unname(ref["wt"])), tolerance = 1e-6)
  # OR magnitude only for categorical predictors (Chen et al., 2010)
  d$vs <- factor(d$vs, labels = c("V", "S"))
  r2 <- run_logreg(d, y = "am", indep = c("wt", "vs"), ref = "auto", crude = TRUE)
  expect_true(is.na(r2$Magnitude[r2$Predictor == "wt"]))
  expect_equal(r2$Magnitude[r2$Predictor == "vsS"], "small-to-medium")    # OR = 2
})

test_that("effect size labels follow the sampsizer benchmarks", {
  expect_equal(.es_label(c(0.5, 0.35, 0.005, 1.25, 3, NA), "d"),
               c("medium", "small-to-medium", "below very small", "very large-to-huge",
                 "huge", NA))
  expect_equal(.es_label(c(1.5, 0.498, 0.17), "or"),                    # ORs < 1 inverted
               c("below small", "small-to-medium", "medium-to-large"))
  expect_equal(.es_source(c("medium", "very large"), "d"),
               c("Cohen, 1988", "Cohen, 1988; Sawilowsky, 2009"))
  expect_equal(.es_magnitude_rank(c("below small", "small", "small-to-medium", "huge")),
               c(1.5, 2, 2.5, 6))

  iv <- droplevels(iris[iris$Species != "setosa", ])
  expect_equal(run_diff(iv, outcome = "Sepal.Length", group = "Species")$effect_size$magnitude,
               "large-to-very large")                                    # d = -1.13
  a <- suppressMessages(run_assoc(mtcars, "am", "vs", force_categorical = TRUE))
  expect_equal(a$association$Metric, c("Phi", "Cohen's h", "Odds ratio"))
  he <- as.data.frame.table(HairEyeColor)
  v <- suppressWarnings(run_assoc(he[he$Sex == "Male", ], "Hair", "Eye", weight = "Freq"))$association
  expect_equal(v$Magnitude, .es_label(v$Estimate * sqrt(3), "w"))       # w = V sqrt(k - 1)
  s <- run_single_assoc(mtcars, y = "am", force_categorical = "am")$summary_table
  expect_equal(s$ES, 2 * asin(sqrt(19 / 32)) - 2 * asin(sqrt(0.5)))
  k <- run_correl(mtcars[c("mpg", "wt")], method = "kendall", interpretation = "cohen1988",
                  summary_table_only = TRUE)
  expect_equal(k$Interpretation, "large")                               # tau -0.73 -> r -0.92
})

test_that("run_linreg matches lm() and reports Cohen's f2", {
  d <- mtcars
  d$cyl <- factor(d$cyl)
  r <- run_linreg(d, y = "mpg", confounders = "cyl", indep = c("wt", "hp"))
  m <- lm(mpg ~ cyl + wt + hp, d)
  cf <- r$coefficients
  expect_equal(cf$Estimate, unname(coef(m)))
  expect_equal(cf[["p-value"]], unname(summary(m)$coefficients[, 4]))
  expect_equal(r$fit$R2, summary(m)$r.squared)
  expect_equal(r$fit$F, unname(summary(m)$fstatistic[1]))
  # f2 of a term = (R2 full - R2 without it) / (1 - R2 full), also for the 2-df factor
  r2 <- summary(m)$r.squared
  expect_equal(cf[["Partial f2"]][cf$Predictor == "cyl8"],
               (r2 - summary(lm(mpg ~ wt + hp, d))$r.squared) / (1 - r2))
  expect_equal(cf[["Std. beta"]][cf$Predictor == "wt"],
               unname(coef(m)["wt"]) * sd(d$wt) / sd(d$mpg))
  expect_equal(r$assumptions$Check[1], "Linearity")
  hc3 <- run_linreg(d, y = "mpg", indep = c("wt", "hp"), robust = TRUE)
  expect_equal(hc3$coefficients[["Std. error"]],
               unname(sqrt(diag(car::hccm(lm(mpg ~ wt + hp, d), type = "hc3")))))
  expect_named(run_linreg(d, y = "mpg", indep = c("wt", "cyl"), crude = TRUE)$models,
               c("wt", "cyl"))
  st <- run_linreg(d, y = "mpg", indep = c("disp", "cyl", "hp", "wt"), stepwise = TRUE)
  expect_equal(st$stepwise_removed$Removed, "disp")          # VIF 12.9; cyl GVIF 5.1 on 2 df = 2.3 stays
  expect_equal(names(st$models), "cyl + hp + wt")
  expect_output(print(r), "Assumption checks")
})

test_that("run_correldiff reproduces Fisher's z test and Cohen's q", {
  d <- mtcars
  d$am <- factor(d$am, labels = c("auto", "manual"))
  r <- run_correldiff(d, y = "wt", z = "mpg", group = "am")$comparisons
  a <- d[d$am == "auto", ]
  m <- d[d$am == "manual", ]
  q <- atanh(cor(a$wt, a$mpg)) - atanh(cor(m$wt, m$mpg))
  se <- sqrt(1 / (nrow(a) - 3) + 1 / (nrow(m) - 3))
  expect_equal(r[["Cohen's q"]], q)
  expect_equal(r[["p-value"]], 2 * pnorm(-abs(q / se)))
  expect_equal(r$Magnitude, "large")                                     # q = 0.51
  expect_error(run_correldiff(iris, y = "Sepal.Length", z = "Sepal.Width", group = "Species"),
               "exactly two groups")
})

test_that("run_summarytable returns a gt table", {
  skip_if_not_installed("gt")
  expect_s3_class(run_summarytable(iris, split_by = "Species"), "gt_tbl")
})

test_that("run_contentvaliditycvr follows Lawshe's formula", {
  skip_if_not_installed("contentValidity")
  r <- run_contentvaliditycvr(data.frame(i1 = c(1, 1, 1, 2, 1), i2 = c(3, 3, 1, 3, 3)),
                              essential = 1)
  expect_equal(r$CVR, c((4 - 2.5) / 2.5, (1 - 2.5) / 2.5))
})

test_that("run_contentvalidity computes I-CVI", {
  skip_if_not_installed("contentValidity")
  skip_if_not_installed("irrCAC")
  r <- run_contentvalidity(data.frame(i1 = c(4, 3, 4, 4, 3), i2 = c(2, 3, 2, 1, 2)))
  expect_equal(r$items$`I-CVI`, c(1, 0.2))             # share of ratings >= 3
  expect_equal(unname(r$scale["S-CVI/Ave"]), 0.6)
})

test_that("run_anthroindex returns WHO z-scores", {
  skip_if_not_installed("anthro")
  d <- data.frame(sex = c("Male", "Female"), age = c(12, 24),
                  wt = c(9.6, 11.5), ht = c(75.7, 86.4))
  r <- run_anthroindex(d, sex_col = "sex", age_col = "age", age_unit = "month",
                       weight_col = "wt", height_col = "ht",
                       height_measured = "L", return = "wfa")
  expect_true(all(abs(r[["Z-score"]]) < 0.5))                # WHO medians -> z near 0
  expect_true("Nutritional Status" %in% names(r))
})

test_that("run_mixedmodel recovers a fixed effect", {
  skip_if_not_installed("lmerTest")
  set.seed(42)
  meta <- data.frame(subject_id = factor(rep(1:15, each = 2)),
                     time = rep(c("pre", "post"), 15))
  x <- data.frame(g = rnorm(30, ifelse(meta$time == "post", 6, 5), 0.3),
                  i = rnorm(30, 80, 10))
  m <- suppressMessages(run_mixedmodel(x, meta, verbose = FALSE,
                        formula = ".feature ~ time + (1 | subject_id)"))
  fe <- m$combined_fixed_effects
  est <- fe$Estimate[fe$Feature == "g" & fe$Term == "timepre"]
  expect_equal(est, -1, tolerance = 0.25)
  expect_lt(fe[["p-value"]][fe$Feature == "g" & fe$Term == "timepre"], 0.001)
})

test_that("run_apim reproduces independent GEE fits of the APIM", {
  set.seed(1)
  n <- 150
  d <- data.frame(id = rep(seq_len(n), each = 2), role = rep(c("F", "M"), n),
                  x = rnorm(2 * n, 5, 2))
  px <- ave(d$x, d$id, FUN = rev)
  u <- rep(rnorm(n, sd = 0.8), each = 2)
  d$y <- rbinom(2 * n, 1, plogis(ifelse(d$role == "F", -0.3 + 0.3 * (d$x - 5) + 0.2 * (px - 5),
                                        0.2 - 0.1 * (d$x - 5) + 0.25 * (px - 5)) + u))
  r <- run_apim(d, y = "y", indep = "x", dyad = "id", role = "role")
  e <- r$effects
  # Estimates, robust SEs and ICC: geepack 1.3.13 geeglm(corstr = "exchangeable")
  # on the same two-intercept design (its estimator equals ours for complete dyads)
  expect_equal(e$Estimate, c(-0.119498, 0.220454, 0.364756, -0.170647, 0.018323, 0.177343),
               tolerance = 1e-5)
  expect_equal(e[["Std. error"]], c(0.172735, 0.1691, 0.096328, 0.083404, 0.091965, 0.08859),
               tolerance = 1e-5)
  expect_equal(r$models$ICC, 0.149978, tolerance = 1e-5)
  # Generalized score tests of the actor and partner effects: glmtoolbox 0.1.12
  # anova(test = "score"), which df-adjusts the correlation, hence the tolerance
  expect_equal(e[["Score p-value"]][3:6], c(0.000211653, 0.0423193, 0.84203, 0.0498247),
               tolerance = 2e-3)
  # The interaction model is a reparameterization of the two-intercept model
  i <- r$interaction
  expect_equal(i$Estimate[i$Effect == "Role x Actor"],
               (e$Estimate[3] - e$Estimate[4]) / 2, tolerance = 1e-6)
  expect_equal(r$distinguishability$df, 3)
})

test_that("run_apim fits each feature and adjusts p-values across features", {
  set.seed(7)
  n <- 40
  meta <- data.frame(id = rep(1:n, each = 2), role = rep(c("Mother", "Child"), n), x = rnorm(2 * n))
  px <- ave(meta$x, meta$id, FUN = rev)
  feats <- data.frame(f1 = 0.6 * meta$x + rnorm(2 * n), f2 = 0.5 * px + rnorm(2 * n),
                      f3 = rnorm(2 * n), flat = 1)
  expect_warning(m <- run_apim(feats, metadata = meta, indep = "x", dyad = "id", role = "role",
                               family = "gaussian"), "could not be fitted")
  expect_match(m$models$Status[m$models$Outcome == "flat"], "^failed")
  one <- run_apim(cbind(meta, feats["f2"]), y = "f2", indep = "x", dyad = "id", role = "role",
                  family = "gaussian")
  expect_equal(m$effects$Estimate[m$effects$Outcome == "f2"], one$effects$Estimate)
  pc <- m$effects[m$effects$Effect == "Partner" & m$effects$Role == "Child", ]
  expect_equal(pc[["Adjusted p-value"]], p.adjust(pc[["Score p-value"]], "BH"))
  expect_match(pc$Interpretation[pc$Outcome == "f2"],
               "^Significant partner effect: higher x in Mother goes with higher f2 in Child")
})

test_that("run_lefse ranks the planted biomarker first, including a single feature", {
  set.seed(1)
  x <- as.data.frame(matrix(rpois(40 * 5, 20), 40,
                            dimnames = list(NULL, paste0("t", 1:5))))
  meta <- data.frame(Group = rep(c("A", "B"), each = 20))
  x$t1[21:40] <- x$t1[21:40] + 40
  r <- suppressWarnings(run_lefse(x / rowSums(x) * 1e6, meta, verbose = FALSE))
  expect_equal(r$summary_table$Feature[1], "t1")
  expect_equal(nrow(r$lda), length(unique(r$lda$Feature)))   # one row per feature

  one <- suppressWarnings(run_lefse(data.frame(a = c(1:10, 31:40)),
                                    data.frame(Group = rep(c("A", "B"), each = 10)),
                                    verbose = FALSE))
  expect_equal(one$lda$Feature, "a")
})

test_that("get_volcanodata merges fold changes with p-values", {
  fc  <- run_foldchange(iv[, 1:4], metadata = iv["Species"], group = "Species")
  dif <- run_diff(iv[, 1:4], iv["Species"], names(iv)[1:4], "Species",
                  summary_table = TRUE, verbose = FALSE)
  v <- get_volcanodata(fc, dif, filter = FALSE)
  expect_equal(nrow(v), 4)
  expect_error(get_volcanodata(list()), "At least one")
})

test_that("get_groupsizes and get_removed_samples account for missing covariates", {
  meta <- data.frame(G = rep(c("a", "b"), 30), A = c(NA, 2:60))
  gs <- get_groupsizes(meta, pred = "G", not_penalized = "A", cv_folds = 5L)
  expect_equal(sum(gs[["Total n"]]), 59)

  rm <- get_removed_samples(data.frame(f = 1:4),
                            data.frame(G = c("a", "b", "a", "b"), A = c(NA, 1, 2, 3)),
                            not_penalized = "A", pred = "G")
  expect_equal(rm$Row, 1)
})

test_that("run_regreg and get_sigfeatures find the informative feature", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  skip_if_not_installed("caret")
  set.seed(3)
  n <- 80
  feat <- as.data.frame(matrix(rnorm(n * 10), n,
                               dimnames = list(NULL, paste0("f", 1:10))))
  meta <- data.frame(Score = 3 * feat$f1 + rnorm(n, sd = 0.3))
  res <- suppressWarnings(suppressMessages(
    run_regreg(feat, metadata = meta, pred = "Score", alpha = 1, seed = 1)))
  sf <- get_sigfeatures(res)
  expect_true("f1" %in% unlist(sf))
})

test_that("run_regreg picks alpha by CV error and can evaluate without a hold-out set", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  skip_if_not_installed("caret")
  set.seed(4)
  n <- 40
  feat <- as.data.frame(matrix(rnorm(n * 8), n, dimnames = list(paste0("s", 1:n), paste0("f", 1:8))))
  meta <- data.frame(Group = rep(c("A", "B"), each = n / 2))
  feat$f1 <- feat$f1 + 2 * (meta$Group == "B")
  res <- suppressWarnings(run_regreg(feat, meta, pred = "Group", ref = "A", alpha = c(0.5, 1),
                                     train_percent = 1, type_measure = "deviance", seed = 1))
  bm <- res$BestModel
  expect_equal(bm$Validation, "cross-validation")
  expect_equal(nrow(bm$Predictions), n)                  # every sample predicted out of fold
  expect_true(all(c("Sample", "Probability") %in% names(bm$Predictions)))
  expect_gt(bm$Performance$AUC, 0.8)
  # the best alpha has the lowest cross-validated error, whatever its test performance
  expect_equal(bm$Alpha, res$modelsummary$Alpha[which.min(res$modelsummary[["CV error"]])])
  ho <- suppressWarnings(run_regreg(feat, meta, pred = "Group", ref = "A", seed = 1))
  expect_equal(ho$BestModel$Validation, "hold-out")
  expect_equal(nrow(ho$BestModel$CVPredictions) + nrow(ho$BestModel$Predictions), n)
})

test_that("run_diff gives the same multi-outcome results on several cores", {
  skip_on_cran()
  oc <- c("Sepal.Length", "Sepal.Width", "Petal.Length")
  one <- run_diff(iris[oc], iris["Species"], oc, "Species", summary_table = TRUE,
                  calculate_effect_size = FALSE)
  two <- run_diff(iris[oc], iris["Species"], oc, "Species", summary_table = TRUE,
                  calculate_effect_size = FALSE, num_cores = 2)
  expect_equal(two$summary_table, one$summary_table)
})

test_that("run_summarytable test_letters fixes the letter key and lists it in full", {
  key <- c("One-way ANOVA" = "a", "Welch's ANOVA" = "b", "Kruskal-Wallis test" = "c")
  g <- suppressMessages(run_summarytable(iris, summarize_what = "Sepal.Width", split_by = "Species",
                                         add_inferential_pvalues = TRUE, test_letters = key))
  note <- paste(unlist(g[["_source_notes"]]), collapse = " ")
  for (k in names(key)) expect_true(grepl(k, note, fixed = TRUE))
  used <- g[["_data"]]$p.value[!is.na(g[["_data"]]$p.value) & g[["_data"]]$p.value != ""][1]
  test_used <- run_diff(iris, outcome = "Sepal.Width", group = "Species", verbose = FALSE)$test_used
  expect_true(grepl(paste0("(", key[[sub(" (forced)", "", test_used, fixed = TRUE)]], ")"), used, fixed = TRUE))
})

test_that("run_gee reproduces glmtoolbox's Mancl-DeRouen GEE and guards small designs", {
  set.seed(42)
  d <- expand.grid(time = c(5, 30, 120), cond = c("B", "T", "U", "P"), colony = paste0("C", 1:4),
                   stringsAsFactors = FALSE)
  d$arena <- paste(d$colony, d$cond)
  d$inside <- rbinom(nrow(d), 20, plogis(-1 + c(B = 0, T = -1, U = 0.2, P = -1.5)[d$cond] +
                                         0.3 * log(d$time) - 1 + rnorm(16, 0, 0.4)[as.integer(factor(d$arena))]))
  r <- run_gee(d, "inside", "cond", "time", "arena", trials = 20, covariates = "colony",
               time_effect = "log", ref = "B")
  k <- c(".groupT", ".t", ".groupT:.t")
  # glmtoolbox 0.1.12 glmgee(corstr = "Exchangeable"), vcov(type = "bias-corrected"),
  # on the same design with centred log time
  expect_equal(unname(r$fit$coefficients[k]), c(-0.9178027, 0.1945536, 0.1878676), tolerance = 1e-6)
  expect_equal(unname(sqrt(diag(r$fit$vcov))[k]), c(0.4108451, 0.1588030, 0.2849902), tolerance = 1e-6)
  expect_equal(r$model$Correlation, -0.05223495, tolerance = 1e-6)
  ar <- run_gee(d, "inside", "cond", "time", "arena", trials = 20, covariates = "colony",
                corstr = "ar1", time_effect = "log", ref = "B")
  expect_equal(unname(sqrt(diag(ar$fit$vcov))[".groupT"]), 0.4204630, tolerance = 1e-6)
  # contrast at a time = design-row difference; p-values adjusted within each time
  c120 <- r$contrasts[r$contrasts$Time == 120, ]
  expect_equal(c120[["Adjusted p-value"]], p.adjust(c120[["p-value"]], "bonferroni"))
  # time as a factor: 4 groups x 3 times + 3 colonies = 15 parameters fit 16 arenas;
  # one more covariate leaves the robust covariance singular
  expect_s3_class(run_gee(d, "inside", "cond", "time", "arena", trials = 20, covariates = "colony"),
                  "run_gee")
  expect_error(run_gee(transform(d, z = seq_along(time) %% 7), "inside", "cond", "time", "arena",
                       trials = 20, covariates = c("colony", "z")), "16 parameters but only 16 units")
  d$inside[d$cond == "P"] <- 0
  expect_error(run_gee(d, "inside", "cond", "time", "arena", trials = 20, time_effect = "log"),
               "Complete separation")
})

test_that("run_glmm matches glmer, prefers the LRT under separation, and reports reductions", {
  skip_if_not_installed("lme4")
  set.seed(3)
  d <- expand.grid(cond = c("U", "B", "T", "P"), colony = paste0("C", 1:5), stringsAsFactors = FALSE)
  d$inside <- rbinom(20, 20, plogis(-0.5 + c(U = 0, B = -0.2, T = -1, P = -2)[d$cond]))
  d$dead <- ifelse(d$cond == "P", rbinom(20, 20, 0.3), 0)
  r <- suppressWarnings(run_glmm(d, y = c("inside", "dead"), group = "cond", trials = 20,
                                 random = "colony", ref = "B", reduction = "U"))
  d$unit <- factor(seq_len(nrow(d)))
  d$cond <- factor(d$cond, levels = c("B", "P", "T", "U"))
  m1 <- suppressMessages(lme4::glmer(cbind(inside, 20 - inside) ~ cond + (1 | colony) + (1 | unit),
                                     data = d, family = binomial,
                                     control = lme4::glmerControl(optimizer = "bobyqa")))
  m0 <- suppressMessages(update(m1, . ~ . - cond))
  cmp <- r$comparisons[r$comparisons$Outcome == "inside", ]
  expect_equal(cmp[["Odds ratio"]][cmp$Comparison == "T vs B"], unname(exp(lme4::fixef(m1)["condT"])),
               tolerance = 1e-4)
  expect_equal(r$tests[["LRT p-value"]][1], anova(m0, m1)[2, "Pr(>Chisq)"], tolerance = 1e-4)
  expect_equal(cmp[["Adjusted p-value"]], pmin(1, cmp[["LRT p-value"]] * nrow(cmp)))
  # deaths only in P: the Wald test collapses (Hauck-Donner) but the LRT does not
  dt <- r$tests[r$tests$Outcome == "dead", ]
  expect_gt(dt[["Wald p-value"]], 0.5)
  expect_lt(dt[["LRT p-value"]], 0.001)
  expect_match(r$models$Warning[2], "no events in every unit of B, T, U")
  ds <- r$descriptives[r$descriptives$Outcome == "inside", ]
  mu <- ds[["Mean (%)"]][ds$Group == "U"]
  expect_equal(ds[["Reduction vs U (%)"]], 100 * (mu - ds[["Mean (%)"]]) / mu)
})

test_that("run_survival reproduces survival's log-rank and Cox fits", {
  skip_if_not_installed("survival")
  set.seed(3)
  d <- expand.grid(cond = c("B", "T", "U"), colony = paste0("C", 1:6), stringsAsFactors = FALSE)
  t <- round(rexp(18, c(B = 0.3, T = 0.05, U = 0.4)[d$cond]), 1)
  d$latency <- pmin(t, 60)
  d$crossed <- as.integer(t <= 60)
  r <- run_survival(d, "latency", "crossed", "cond", strata = "colony", comparisons = "all")
  Surv <- survival::Surv
  strata <- survival::strata
  lr <- survival::survdiff(Surv(latency, crossed) ~ cond + strata(colony), data = d)
  expect_equal(r$logrank[["Chi-square"]], lr$chisq)
  cx <- survival::coxph(Surv(latency, crossed) ~ factor(cond, c("B", "T", "U")) + strata(colony), data = d)
  hr <- r$hazard_ratios
  expect_equal(hr[["Hazard ratio"]][hr$Comparison == "U vs T"], unname(exp(coef(cx)[2] - coef(cx)[1])))
  two <- survival::survdiff(Surv(latency, crossed) ~ cond + strata(colony), data = d[d$cond != "U", ])
  expect_equal(hr[["Log-rank p-value"]][hr$Comparison == "T vs B"],
               pchisq(two$chisq, 1, lower.tail = FALSE))
  km <- summary(survival::survfit(Surv(latency, crossed) ~ cond, data = d), rmean = r$model$tau)$table
  expect_equal(r$km$RMST, unname(km[, "rmean"]))
})
