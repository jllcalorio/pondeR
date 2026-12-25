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
  expect_error(pondeR:::.wf_check_overrides(list(run_pca = c(1, 2))), "Name every argument")
  expect_error(pondeR:::.wf_check_overrides(list(run_pca = list(x = 1))), "not allowed")
  # dimsprepr's diagnostic plots take settings, but not the data or the pipeline's rule
  if ("plot_qc_markers" %in% getNamespaceExports("dimsprepr")) {
    expect_equal(pondeR:::.wf_check_overrides(list(plot_qc_markers = list(plot_what = "m1")))$plot_qc_markers$plot_what, "m1")
    expect_error(pondeR:::.wf_check_overrides(list(plot_missing = list(threshold = 0.5))), "not allowed")
  } else {
    expect_error(pondeR:::.wf_check_overrides(list(plot_missing = list(threshold = 0.5))), "newer dimsprepr")
  }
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
                            c("Ctrl", "Case"))
  expect_equal(a$over$run_foldchange, list(up = 2))
  gp <- pondeR:::.wf_groups(c("Ctrl", "Case"), a$control_group, a$group_order)
  expect_equal(names(gp$pairs), "Case vs Ctrl")
  # an auto-detected control never overrides the order arrange asks for
  b <- pondeR:::.wf_arrange(list(run_foldchange = list(arrange = c("Normal", "Sick"))),
                            c("Normal", "Sick"))
  expect_equal(names(pondeR:::.wf_groups(c("Normal", "Sick"), b$control_group, b$group_order)$pairs),
               "Normal vs Sick")
  expect_error(pondeR:::.wf_arrange(list(run_foldchange = list(arrange = "Case")),
                                    c("Ctrl", "Case")), "at least two")
  thr <- pondeR:::.wf_thresholds(list(run_foldchange = list(up = 2), run_diff = list(test_alpha = 0.01)))
  expect_equal(c(thr$up, thr$down, thr$p), c(2, 0.5, 0.01))
  expect_error(pondeR:::.wf_thresholds(list(run_foldchange = list(up = 0.5))), "up > 1")
})

test_that("steps written as calls are read, not run, and misplaced settings are pointed home", {
  th <- 0.2
  st <- pondeR:::.wf_steps(rlang::quos(
    run_DIpreprocess(qc_types = "QC", rsd_threshold = th, blank_types = NULL),
    pondeR::run_pls(),                       # run as written, this would fail: no data
    run_diff = list(test_alpha = 0.01)))
  expect_named(st, c("run_DIpreprocess", "run_pls", "run_diff"))
  expect_equal(st$run_DIpreprocess, list(qc_types = "QC", rsd_threshold = 0.2, blank_types = NULL))
  expect_equal(st$run_pls, list())
  expect_equal(st$run_diff, list(test_alpha = 0.01))
  expect_null(pondeR:::.wf_step_name(quote(read.csv("m.csv"))))
  expect_error(pondeR:::.wf_check_overrides(list(normalize_method = "sum")),
               "write run_DIpreprocess\\(normalize_method = \\.\\.\\.\\)")
  expect_error(pondeR:::.wf_check_overrides(list(control_group = "A")), "run_foldchange\\(arrange")
  expect_error(pondeR:::.wf_check_overrides(pondeR:::.wf_steps(rlang::quos(run_pca(2)))),
               "Name every argument of run_pca")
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
                                list(run_DIpreprocess = list(normalize_method = "median")))
  expect_equal(pp$di$parameters$drift_method, "none")
  expect_true(any(grepl("too few QC injections", pp$log$Reason)))
})

test_that("with the sample check turned off, the samples it would remove are kept and reported", {
  d <- withr::local_tempdir(); m <- make_files(d)
  feat <- m$feat
  feat[2, 3:10] <- 0                                   # S2 (a study sample): a failed injection
  w <- pondeR:::.wf_prepare(cbind(Sample = m$meta$Sample, feat), m$meta, NULL, NULL, NULL,
                            "Sample", "Group", "Batch", "InjectionSequence")
  ty <- pondeR:::.wf_types(w$metadata$Group, "QC", NULL)
  on  <- pondeR:::.wf_preprocess(w, ty, list())
  off <- pondeR:::.wf_preprocess(w, ty, list(run_DIpreprocess = list(missing_sample_iqr = NULL)))
  expect_equal(on$di$samples_removed, "S2")
  expect_length(off$di$samples_removed, 0)
  expect_equal(pondeR:::.wf_prep_detail(off$di, w, ty)$sample_check_kept, "S2")
  expect_length(pondeR:::.wf_prep_detail(on$di, w, ty)$sample_check_kept, 0)
})

test_that("the re-computed filters follow dimsprepr's order and reproduce its features", {
  d <- withr::local_tempdir(); m <- make_files(d)
  w <- pondeR:::.wf_prepare(cbind(Sample = m$meta$Sample, m$feat), m$meta, NULL, NULL, NULL,
                            "Sample", "Group", "Batch", "InjectionSequence")
  ty <- pondeR:::.wf_types(w$metadata$Group, "QC", NULL)
  di <- pondeR:::.wf_preprocess(w, ty, list())$di
  pd <- pondeR:::.wf_prep_detail(di, w, ty)
  expect_true(pd$consistent)
  # the RSD is judged on every drift-corrected feature, the variance on those that passed it
  expect_setequal(names(pd$rsd), colnames(di$data_corrected))
  expect_setequal(names(pd$variance), pd$rsd_kept)
  # dimsprepr >= 1.0.0.9000 imputes the features that passed the RSD filter; earlier ones all of them
  expect_equal(pd$imputed_cells, nrow(di$data_corrected) *
                 if (pd$imputed_last) length(pd$rsd_kept) else ncol(di$data_corrected))
})

test_that("conditioning QCs are set aside as such, not as outliers, and leave the sample check", {
  skip_if_not("conditioning_qc" %in% names(formals(dimsprepr::run_DIpreprocess)))
  d <- withr::local_tempdir(); m <- make_files(d)
  w <- pondeR:::.wf_prepare(cbind(Sample = m$meta$Sample, m$feat), m$meta, NULL, NULL, NULL,
                            "Sample", "Group", "Batch", "InjectionSequence")
  ty <- pondeR:::.wf_types(w$metadata$Group, "QC", NULL)
  pp <- pondeR:::.wf_preprocess(w, ty, list(run_DIpreprocess = list(conditioning_qc = 1)))
  cq <- pp$di$parameters$conditioning_qc
  expect_setequal(cq, c("S1", "S41", "S81"))               # the first QC of each batch
  expect_null(pp$di$parameters$outliers)
  expect_false(any(cq %in% rownames(pp$di$metadata)))
  sc <- pondeR:::.wf_prep_detail(pp$di, w, ty)$sample_check
  expect_gt(length(sc), 0)
  expect_false(any(cq %in% names(sc)))
})

test_that("figures hide sample names, fit long titles and get toggles", {
  pondeR:::.wf_reset(withr::local_tempdir())
  st <- pondeR:::.wf_state
  st$samples <- c("S1", "S2", "S3")
  d <- data.frame(Sample = c("S1", "S2", "S3"), x = 1:3, y = 1:3)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_point() +
    ggplot2::geom_point(data = d[1, ], shape = 1, size = 4, colour = "black") +
    ggplot2::geom_text(data = d[2, ], ggplot2::aes(label = .data$Sample)) +
    ggplot2::geom_text(ggplot2::aes(label = "not a sample")) +
    ggplot2::labs(title = strrep("A rather long title ", 10)) + pondeR:::.wf_theme(11)
  expect_length(pondeR:::.wf_drop_names(p)$layers, 3)   # only the sample-name labels go
  expect_match(pondeR:::.wf_fit(p, 4)$labels$title, "\n", fixed = TRUE)
  skip_if_not_installed("plotly")
  h <- pondeR:::.wf_plotly(pondeR:::.wf_hover(p, "Sample"), "cap", 4, 3, "wf-fig-1")
  expect_true(attr(h, "toggles"))
  expect_match(h, "Show sample names", fixed = TRUE)
  expect_match(h, "Show black circles", fixed = TRUE)
})

test_that("tables get a dropdown for columns with few values, and a reset button", {
  pondeR:::.wf_reset(withr::local_tempdir())
  out <- capture.output(pondeR:::.wf_tab(data.frame(g = c("a", "b", "a"), v = c(0.5, 1.25, 0.5), z = 1:3),
                                         "cap", id = "t1"))
  expect_true(any(grepl("wfReset('t1')", out, fixed = TRUE)))
  expect_true(any(grepl('data-type=\\\\"factor\\\\"', out)))
  expect_equal(pondeR:::.wf_state$tables[[1]]$data$v, c(0.5, 1.25, 0.5))   # Excel keeps numbers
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
  pp <- pondeR:::.wf_preprocess(w, ty, list(run_DIpreprocess = list(normalize_method = "median")))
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
  # Quarto's R process loads this same pondeR (installed, or the source under load_all())
  d <- withr::local_tempdir(); make_files(d)
  # a step right after `features` (workbook, combined table) is read, not taken as metadata
  expect_error(suppressWarnings(suppressMessages(render_metabolomics(
    file.path(d, "none.xlsx"), run_foldchange(up = 2), metadata_sheet = "m"))), "features file not found")
  out <- suppressMessages(render_metabolomics(
    file.path(d, "feat.csv"), file.path(d, "meta.csv"), run_DIpreprocess(qc_types = "QC")))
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
