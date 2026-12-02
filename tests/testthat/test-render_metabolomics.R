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
  expect_error(pondeR:::.wf_check_overrides(list(run_foldchange = list(arrange = "A"))), "not allowed")
  expect_error(pondeR:::.wf_check_overrides(list(plot_volcano = list(pval = 0.01))), "not allowed")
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
