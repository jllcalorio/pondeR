skip_if_not_installed("dimsprepr")

make_files <- function(dir) {
  set.seed(2741)
  n <- 120
  grp <- rep("QC", n)  # a QC every 5th injection: enough QCs per batch for drift correction
  grp[-seq(1, n, by = 5)] <- sample(rep(c("A", "B"), each = 48))
  meta <- data.frame(Sample = paste0("S", 1:n), Group = grp,
                     Batch = sort(rep(1:3, length.out = n)), InjectionSequence = 1:n)
  feat <- as.data.frame(matrix(rlnorm(n * 10, 11, 0.3), n, 10,
                               dimnames = list(NULL, paste0("m", 1:10))))
  feat[grp == "B", 1:2] <- feat[grp == "B", 1:2] * 3
  utils::write.csv(meta, file.path(dir, "meta.csv"), row.names = FALSE)
  utils::write.csv(cbind(Sample = meta$Sample, feat), file.path(dir, "feat.csv"), row.names = FALSE)
  utils::write.csv(feat, file.path(dir, "feat_noid.csv"), row.names = FALSE)
  utils::write.csv(cbind(meta, feat), file.path(dir, "combined.csv"), row.names = FALSE)
  invisible(list(meta = meta, feat = feat))
}

test_that(".wf_prepare aligns separate, id-less, transposed and combined inputs", {
  d <- withr::local_tempdir(); m <- make_files(d)
  p <- function(...) suppressMessages(pondeR:::.wf_prepare(
    ..., sample_id_col = "Sample", group_col = "Group", batch_col = "Batch",
    injection_col = "InjectionSequence"))

  a <- p(file.path(d, "feat.csv"), file.path(d, "meta.csv"), NULL, NULL, NULL)
  expect_equal(rownames(a$features), m$meta$Sample)
  expect_equal(ncol(a$features), 10)

  b <- p(file.path(d, "feat_noid.csv"), file.path(d, "meta.csv"), NULL, NULL, NULL)
  expect_equal(unname(as.matrix(b$features)), unname(as.matrix(a$features)))

  cmb <- p(file.path(d, "combined.csv"), NULL, NULL, NULL, NULL)
  expect_equal(ncol(cmb$features), 10)

  tr <- data.frame(feature = names(m$feat), t(m$feat), check.names = FALSE)
  names(tr)[-1] <- m$meta$Sample
  t_ <- p(tr, file.path(d, "meta.csv"), NULL, NULL, NULL)
  expect_equal(unname(as.matrix(t_$features)), unname(as.matrix(m$feat)))
})

test_that(".wf_prepare gives clear errors", {
  d <- withr::local_tempdir(); make_files(d)
  p <- function(f, md, ...) pondeR:::.wf_prepare(f, md, NULL, NULL, NULL, "Sample", "Group",
                                                 "Batch", "InjectionSequence")
  expect_error(p(file.path(d, "nope.csv"), file.path(d, "meta.csv")), "not found")
  expect_error(p(file.path(d, "feat.csv"), data.frame(Id = 1:3)), "no sample ID column")
  expect_error(p(file.path(d, "feat_noid.csv")[1], data.frame(Sample = "x", Group = "A",
                                                              Batch = 1, InjectionSequence = 1)),
               "Cannot match")
})

test_that("function overrides are validated", {
  expect_equal(pondeR:::.wf_check_overrides(list(run_foldchange = list(up = 2)))$run_foldchange$up, 2)
  expect_error(pondeR:::.wf_check_overrides(list(run_foldchange = list(upp = 2))), "not allowed")
  expect_error(pondeR:::.wf_check_overrides(list(run_foo = list(a = 1))), "Unknown function")
  expect_error(pondeR:::.wf_check_overrides(list(run_pca = c(1, 2))), "named list")
  expect_error(pondeR:::.wf_check_overrides(list(run_pca = list(x = 1))), "not allowed")
  expect_equal(pondeR:::.wf_merge(list(a = 1, b = 2), list(b = NULL))$b, NULL)
  # the workflow sets the groups compared and the shared thresholds itself
  expect_error(pondeR:::.wf_check_overrides(list(run_foldchange = list(filter = "A"))), "not allowed")
  expect_error(pondeR:::.wf_check_overrides(list(plot_volcano = list(pval = 0.01))), "not allowed")
  # the same function given twice is one list; a repeated argument is an error
  two <- pondeR:::.wf_check_overrides(list(run_DIpreprocess = list(transform_method = "log10"),
                                           run_DIpreprocess = list(rsd_threshold = 0.2)))
  expect_equal(two$run_DIpreprocess, list(transform_method = "log10", rsd_threshold = 0.2))
  expect_error(pondeR:::.wf_check_overrides(list(run_DIpreprocess = list(rsd_threshold = 0.3),
                                                 run_DIpreprocess = list(rsd_threshold = 0.2))),
               "more than once")
  # run_foldchange arrange: arrange[1] / arrange[2], the last group is the reference
  a <- pondeR:::.wf_arrange(list(run_foldchange = list(arrange = c("Case", "Ctrl"), up = 2)),
                            c("Ctrl", "Case"), NULL, NULL)
  expect_equal(a$over$run_foldchange, list(up = 2))
  gp <- pondeR:::.wf_groups(c("Ctrl", "Case"), a$control_group, a$group_order)
  expect_equal(names(gp$pairs), "Case vs Ctrl")
  # an auto-detected control never overrides the order arrange asks for
  b <- pondeR:::.wf_arrange(list(run_foldchange = list(arrange = c("Normal", "Sick"))),
                            c("Normal", "Sick"), NULL, NULL)
  expect_equal(names(pondeR:::.wf_groups(c("Normal", "Sick"), b$control_group, b$group_order)$pairs),
               "Normal vs Sick")
  expect_error(pondeR:::.wf_arrange(list(run_foldchange = list(arrange = c("Case", "Ctrl"))),
                                    c("Ctrl", "Case"), "Case", NULL), "last group")
  expect_error(pondeR:::.wf_arrange(list(run_foldchange = list(arrange = "Case")),
                                    c("Ctrl", "Case"), NULL, NULL), "at least two")
  thr <- pondeR:::.wf_thresholds(list(run_foldchange = list(up = 2), run_diff = list(test_alpha = 0.01)))
  expect_equal(c(thr$up, thr$down, thr$p), c(2, 0.5, 0.01))
  expect_error(pondeR:::.wf_thresholds(list(run_foldchange = list(up = 0.5))), "up > 1")
})

test_that("sample types, reference group and comparison direction are detected", {
  ty <- pondeR:::.wf_types(c("A", "SQC", "EQC", "Pooled QC", "Process blank", "Healthy control", "B"),
                           c("QC", "SQC", "EQC"), NULL)
  expect_setequal(ty$qc, c("SQC", "EQC", "Pooled QC"))
  expect_equal(ty$blank, "Process blank")
  expect_setequal(ty$groups, c("A", "Healthy control", "B"))
  # explicit labels are used as given
  expect_equal(pondeR:::.wf_types(c("A", "PQC"), "QC", character(0), auto_qc = FALSE, auto_blank = FALSE)$qc,
               character(0))
  gp <- pondeR:::.wf_groups(c("Severe", "Mild", "Healthy control"))
  expect_equal(gp$ref, "Healthy control")
  expect_equal(names(gp$pairs), c("Mild vs Healthy control", "Severe vs Healthy control", "Severe vs Mild"))
  expect_equal(names(pondeR:::.wf_groups(c("A", "B"), group_order = c("B", "A"))$pairs), "A vs B")
  expect_error(pondeR:::.wf_groups(c("A", "B"), control_group = "C"), "not a study group")
})

test_that("an 'Injection' column is found and too few QCs skip drift correction with a reason", {
  d <- withr::local_tempdir(); m <- make_files(d)
  meta <- m$meta
  names(meta)[names(meta) == "InjectionSequence"] <- "Injection"
  meta$Batch <- 1L
  meta$Group[meta$Group == "QC"][-(1:3)] <- "A"   # only 3 QC injections left
  w <- pondeR:::.wf_prepare(cbind(Sample = meta$Sample, m$feat), meta, NULL, NULL, NULL,
                            "Sample", "Group", "Batch", "InjectionSequence")
  expect_equal(w$cols$injection, "Injection")
  pp <- pondeR:::.wf_preprocess(w, pondeR:::.wf_types(meta$Group, "QC", NULL),
                                list(normalize_method = "median", norm_factor_col = NULL,
                                     normalize_qc_method = "none"), list())
  expect_equal(pp$di$parameters$drift_method, "none")
  expect_true(any(grepl("too few QC injections", pp$log$Reason)))
})

test_that("assets are injected into the page byte for byte", {
  d <- withr::local_tempdir()
  writeBin(as.raw(1:10), file.path(d, "wf-fig-1.png"))
  h <- file.path(d, "page.html")
  writeBin(charToRaw(enc2utf8(paste0("<p>R² ≥ 0.5</p><img src=\"data:image/png;base64,",
                                     pondeR:::.wf_token("wf-fig-1.png"), "\">"))), h)
  pondeR:::.wf_inject(h, d)
  x <- rawToChar(readBin(h, "raw", file.size(h)))
  Encoding(x) <- "UTF-8"
  expect_true(grepl("R² ≥ 0.5", x, fixed = TRUE))
  expect_true(grepl(pondeR:::.wf_b64(file.path(d, "wf-fig-1.png")), x, fixed = TRUE))
  expect_false(grepl("WFASSET_", x, fixed = TRUE))
})

test_that("every analysis of a comparison agrees with its feature table", {
  skip_on_cran(); skip_if_not_installed("ropls"); skip_if_not_installed("glmnet")
  skip_if_not_installed("caret")
  d <- withr::local_tempdir(); m <- make_files(d)
  w <- pondeR:::.wf_prepare(file.path(d, "feat.csv"), file.path(d, "meta.csv"), NULL, NULL, NULL,
                            "Sample", "Group", "Batch", "InjectionSequence")
  ty <- pondeR:::.wf_types(w$metadata$Group, "QC", NULL)
  thr <- pondeR:::.wf_thresholds(list())
  pp <- pondeR:::.wf_preprocess(w, ty, list(normalize_method = "median", norm_factor_col = NULL,
                                            normalize_qc_method = "none"), list())
  res <- suppressMessages(pondeR:::.wf_analyse(pp, w, ty, NULL, NULL, thr, list(), cores = 1L, seed = 1))
  expect_named(res$pairs, "B vs A")                      # later vs earlier: A is the reference
  tb <- res$pairs[[1]]$table
  padj <- tb[["FDR-adjusted p-value"]]; lfc <- tb[["log2 fold change"]]
  up <- !is.na(padj) & padj < thr$p & lfc >= log2(thr$up)
  expect_equal(startsWith(tb$Regulation, "Higher"), up)
  expect_true(all(c("m1", "m2") %in% tb$Feature[up]))   # the simulated 3-fold features
  expect_true(all(tb$AUC[tb$Feature %in% c("m1", "m2")] > 0.9))
  expect_equal(res$summary[["Significant (FDR)"]], sum(padj < thr$p, na.rm = TRUE))
  expect_false(pondeR:::.wf_failed(res$pairs[[1]]$enet))
})

test_that("render_metabolomics writes one standalone report into results/", {
  skip_on_cran(); skip_if_not_installed("quarto"); skip_if(is.null(quarto::quarto_path()))
  # Quarto renders in a fresh R process, which needs the *installed* current pondeR
  inst <- find.package("pondeR", lib.loc = .libPaths(), quiet = TRUE)
  same <- length(inst) == 1 && file.exists(file.path(inst, "workflows", "metabolomics_report.qmd")) &&
    identical(readLines(file.path(inst, "workflows", "metabolomics_report.qmd")),
              readLines(system.file("workflows", "metabolomics_report.qmd", package = "pondeR")))
  skip_if_not(same,
              "install the current pondeR (devtools::install()) to run this test")
  d <- withr::local_tempdir(); make_files(d)
  out <- suppressMessages(render_metabolomics(
    file.path(d, "feat.csv"), file.path(d, "meta.csv"), qc_types = "QC"))
  expect_true(file.exists(out))
  expect_equal(normalizePath(dirname(out)), normalizePath(file.path(d, "results")))
  expect_equal(sort(list.files(file.path(d, "results"))), c("feat_report.html", "feat_results.rds"))
  expect_true(any(grepl("data:image/png;base64", readLines(out, warn = FALSE), fixed = TRUE)))
})

test_that("injection pattern, sample flags, filter bins and hover text are computed as reported", {
  # 3 conditioning QCs, then a QC after every 4 study samples, 2 samples after the last QC
  ty <- c(rep("QC", 3), rep(c(rep("Study sample", 4), "QC"), 2), rep("Study sample", 2))
  des <- data.frame(Sample = paste0("s", seq_along(ty)), Type = ty, Batch = "1", Injection = seq_along(ty))
  rp <- pondeR:::.wf_run_pattern(des[sample(nrow(des)), ])           # order comes from Injection
  expect_equal(unlist(rp[1, c("qc.before", "qc.gap_med", "qc.after")]),
               c(qc.before = 3, qc.gap_med = 4, qc.after = 2))
  expect_equal(rp$blank.before, 0)

  # a sample with almost no signal is flagged against its own batch, not the other batch
  set.seed(3)
  x <- matrix(rlnorm(40 * 50, 10), 40, 50, dimnames = list(paste0("s", 1:40), paste0("m", 1:50)))
  x[21:40, 1:20] <- 0                       # batch 2 detects fewer features: no flag
  x["s5", 1:40] <- 0                        # s5 detects 10 of 50 features: flagged
  md <- data.frame(Sample = rownames(x), Group = rep(c("A", "B"), 20), Batch = rep(1:2, each = 20),
                   Inj = 1:40)
  ov <- pondeR:::.wf_overview(list(features = as.data.frame(x), metadata = md, notes = character(),
                                   cols = list(sample = "Sample", group = "Group", batch = "Batch",
                                               injection = "Inj")),
                              list(qc = character(), blank = character(), groups = c("A", "B")))
  expect_equal(ov$design$Sample[nzchar(ov$design$Flag)], "s5")
  expect_equal(ov$design$Flag[5], "Little or no signal")

  # bins of 10%: every feature counted once, NA and >= lim in their own bars
  v <- c(5, 15, 29.9, 30, 31, 200, NA)
  pb <- pondeR:::.wf_plot_bins(v, !is.na(v) & v < 30, 0.3, "x", lim = 150, overflow = TRUE)
  expect_equal(sum(pb$data$n), length(v))
  expect_equal(pb$data$n[pb$data$lab == "20-30%"], 1)
  expect_equal(sort(pb$data$lab[pb$data$x > 150]), c("150% or more", "not computable"))

  # hover text is added to a copy; the static plot keeps its layers
  p <- ggplot2::ggplot(data.frame(a = 1:2, b = 1:2, id = c("u", "v")), ggplot2::aes(a, b)) +
    ggplot2::geom_point()
  h <- pondeR:::.wf_hover(p, "id", c(u = "U", v = "V"))
  expect_null(p$layers[[1]]$mapping$text)
  expect_equal(ggplot2::layer_data(h)$text, c("U", "V"))
})

test_that("output names are stamped instead of overwriting unless asked", {
  d <- withr::local_tempdir()
  f <- pondeR:::.wf_output_name
  expect_equal(f(d, "x", FALSE, FALSE), "x")
  expect_match(f(d, "x", FALSE, TRUE), "^x_[0-9]{8}-[0-9]{6}$")
  file.create(file.path(d, "x_report.html"))
  expect_match(f(d, "x", FALSE, FALSE), "^x_[0-9]{8}-[0-9]{6}$")
  expect_equal(f(d, "x", TRUE, FALSE), "x")
})

test_that("plot_score.pca / plot_score.pls overrides are accepted and layered over plot_score", {
  ok <- pondeR:::.wf_check_overrides(list(plot_score = list(title = "a"),
                                          plot_score.pca = list(color_by = "Batch")))
  expect_named(ok, c("plot_score", "plot_score.pca"))
  expect_error(pondeR:::.wf_check_overrides(list(plot_score.pca = list(res = 1))), "not allowed")
  # same underlying function; the specific override wins over the shared one
  testthat::local_mocked_bindings(getExportedValue = function(ns, name) function(...) list(...),
                                  .package = "base")
  got <- pondeR:::.wf_call("plot_score.pca", list(a = 1, title = "default"),
                           list(plot_score = list(title = "shared", b = 2),
                                plot_score.pca = list(title = "pca")))
  expect_equal(got$title, "pca"); expect_equal(got$b, 2); expect_equal(got$a, 1)
})
