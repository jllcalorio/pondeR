# pondeR (development version)

## Breaking changes

* `render_metabolomics()`: every setting is written inside the function it
  belongs to, e.g. `render_metabolomics("f.csv", "m.csv",
  run_DIpreprocess(qc_types = "QC", rsd_threshold = 0.2), run_foldchange(up = 2))`
  (`run_foldchange = list(up = 2)` still works). `sample_id_col`, `group_col`,
  `batch_col`, `injection_col`, `qc_types`, `blank_types`, `normalize_method`,
  `norm_factor_col` and `normalize_qc_method` moved into `run_DIpreprocess()`;
  `control_group` and `group_order` are replaced by
  `run_foldchange(arrange = )`, which sets the direction of every comparison;
  `cores` by `run_diff(num_cores = )`. Given on their own, they stop with a
  message saying where they belong.
* `render_metabolomics()`: `get_volcanodata` is no longer a valid override
  (the workflow no longer calls it), and arguments that choose the groups
  compared (e.g. `run_foldchange(filter)`) or the thresholds shared
  by several steps (e.g. `plot_volcano(up, down, pval)`) can no longer be
  overridden. Thresholds are set once, in `run_foldchange` (`up`, `down`),
  `run_diff` (`test_alpha`, `p_adjust_method`) and `run_auc` (`min_vip`), so
  every table and figure uses the same ones.
* `run_regreg()`: `modelsummary` reports `CV error` and `CV rank` instead of
  `Accuracy rank` / `RMSE rank` (see Bug fixes).
* Effect size magnitudes now use the benchmarks of the sampsizer package, so
  `Magnitude` labels change: Cohen (1988) for every index, extended with very
  small, very large and huge by Sawilowsky (2009) for d, f and eta-squared,
  and Chen, Cohen and Chen (2010) for odds ratios. Values between two
  benchmarks get in-between labels (`"small-to-medium"`), and values below
  the first are `"below small"`. `run_diff()`'s rank-biserial correlations
  use Cohen's benchmarks for r (0.1, 0.3, 0.5) instead of Funder and Ozer's,
  and its eta-squared, epsilon-squared and repeated-measures (partial or
  generalized) eta-squared use 0.01, 0.06, 0.14, 0.265, 0.5. The effect size
  `interpretation` names the measure and cites the source.
* `run_assoc()`: `association` has one row per measure. 2x2 tables report
  phi, Cohen's h and the odds ratio; phi and Cramer's V are labelled as
  Cohen's w (`w = V * sqrt(k - 1)`), and odds ratios with Chen et al. (2010).

## New features

* `run_app()` opens a point-and-click app for the pondeR analyses. Load a CSV
  or Excel file, a Google Sheets link or a template (or a DIMS preprocessing
  result from `run_dims_app()`); run 27 analyses with sensible defaults; and
  export every result to one Excel workbook and one HTML report. Every plot
  can be customized with all the arguments of its plot function, in the
  analysis options or plot by plot, and downloaded on its own or all
  together as PNG, TIFF, JPEG, PDF or SVG (600 dpi by default). Pickers that
  cannot share a column (e.g. predictors and "Adjust for") grey out the
  columns the other holds, and a button moves a column between them. A
  result's settings can be sent back to its analysis to run it again. A log
  and an R script with a data fingerprint (`check_data()`) reproduce the
  session, plot customizations included, and confirm that the same data are
  used.

* `run_dims_app()` opens a point-and-click app for DIMS metabolomics data:
  set the sample information once; check the raw data with dimsprepr's
  missing-value plots, QC control charts (Westgard rules), quality markers
  and QC PCA (Hotelling T², DModX); preprocess with every option of
  `dimsprepr::run_DIpreprocess()`, comparing method combinations; check the
  result before and after (drift correction, QC-RSD and D-ratio, PCA,
  mean-SD trend, distributions); and save the processed data of any stage
  (CSV, or every stage in one Excel file), the result for `run_app()`
  (`.rds`), an Excel workbook, an HTML report and the R script.

* Every plot function takes the same style arguments: `theme`, `base_size`,
  `font_family` and the new `x_angle` and `y_angle`, the angles of the tick
  labels in degrees (45 for category names on the x axis by default, 0 for
  numbers). `plot_diff()` gains `theme` (default `"classic"`, its look so
  far); `plot_bar()`, `plot_dend()`, `plot_diff()`, `plot_fcmetric()`,
  `plot_heatmap()`, `plot_meanmap()`, `plot_multi_y()`, `plot_volcano()` and
  `run_auc()` gain `font_family`. `plot_heatmap(clab_angle)`,
  `plot_dend(leaf_label_angle)` and `plot_relabund(angle)` still work but are
  replaced by `x_angle` and `y_angle`.

* `run_diff()` without `outcome` analyses every numeric column of `x` except
  `group`, `within` and `subject_id` (before, every column, so a data frame
  with a text column stopped with an error).

* `run_linreg()` and `run_logreg()`: a column given both in `indep` and in
  `confounders` stays a predictor only, with a warning, instead of entering
  the model twice.

* `save_plots()` saves raster files at 600 dpi by default (was 300), as the
  apps do.

* `render_metabolomics()` adds dimsprepr's diagnostic plots to the report,
  each with its callouts: missing values by sample, group and batch
  (`plot_missing()`); before and after drift/batch correction, the QC RSD
  with the D-ratio (`plot_qc_rsd()`), the PCA by injection order
  (`plot_pca_beforeafter()`), Westgard control charts (`plot_qc_trend()`) and
  QC intensity tolerance windows (`plot_qc_metrics()`); the mean-SD relation
  before and after transformation (`plot_meansd_beforeafter()`); Hotelling's
  T2 and DModX outliers of the final data (`plot_qc_pca()`); and
  pre-analytical quality markers (`plot_qc_markers()`), when their features
  are named, e.g. `plot_qc_markers(plot_what = c(...))`. Each plot takes its
  own settings, like the other steps. Needs dimsprepr 1.0.0.9000 or later.

* New functions for designed experiments, such as bioassays run as a
  randomized complete block design:
  * `run_glmm()` compares groups on a binomial (events out of trials) or
    count outcome with a generalized linear mixed model (lme4), with random
    intercepts for blocks and, by default, for each unit to absorb
    overdispersion. It reports the overall group test and pairwise
    comparisons (odds or rate ratios) with both likelihood-ratio and Wald
    p-values; the likelihood ratio drives the adjusted p-values, because the
    Wald test collapses when a group has no events. Observed summaries use
    the unit as replicate (mean, SD, SE, t interval) and can add the
    percentage reduction against a control (Abbott, 1925).
    `plot_glmm()` draws the units with the model estimates, or the pairwise
    ratios.
  * `run_gee()` analyses repeated measurements of the same units with
    generalized estimating equations (exchangeable, AR(1) or independence
    working correlation; binomial, Poisson or gaussian), with the
    Mancl-DeRouen small-sample correction and t/F tests by default. It gives
    Type III tests of group, time and their interaction, and group
    comparisons at each time. It stops with advice when the model has at
    least as many parameters as units, or when a group has no events.
    Checked against glmtoolbox. `plot_gee()` draws observed means with model
    trajectories, or the comparisons over time.
  * `run_survival()` gives Kaplan-Meier medians and restricted mean times,
    the log-rank test, and Cox hazard ratios with Wald and log-rank p-values,
    optionally stratified by a block (survival, now in Suggests).
    `plot_survival()` draws the Kaplan-Meier curves, or the hazard ratios.
* `render_metabolomics()`: conditioning QC injections given in
  `run_DIpreprocess(conditioning_qc = )` (sample IDs, or `n` for the first `n`
  QC injections of every batch; needs dimsprepr with that argument) are
  reported as conditioning QCs set aside, not as samples excluded by the user,
  in the preprocessing steps and both audit trails. The QC counts per batch and
  the check that the QCs bracket the study samples now use the QCs the
  pipeline kept, and the report suggests `conditioning_qc` when QCs precede
  the first study sample but none were set aside.
* `render_metabolomics()`: with the sample missingness check turned off
  (`run_DIpreprocess(missing_sample_iqr = NULL)`), the report names the samples
  the default rule would have removed and marks them as kept in the sample
  audit trail.
* `render_metabolomics()` report:
  * one button downloads every figure as a ZIP of 600-dpi PNGs, one folder
    per section (study design, each preprocessing step, PCA, each comparison
    and analysis); the per-figure buttons stay.
  * sample names start hidden in every figure and in the downloads; toggles
    show the names (samples outside their ellipse, flagged samples) and hide
    the black rings, and those figures download as currently shown. A ringed
    point shows one hover text, the ring's, instead of two.
  * every table has column filters, with a dropdown for columns of up to 15
    distinct values (numbers too), and a button that resets all filters and
    the sorting.
  * long plot titles shrink and wrap to fit the figure, and facet labels fit
    their strips in the interactive figures.
  * new figures: the sample missingness check (each sample's missing share
    against its group's removal threshold) and the variance filter
    (histogram of feature variances with the cut-off).
  * new table after each volcano plot: group means, fold change, log2 fold
    change, effect size with magnitude and a plain-language interpretation of
    the features that pass the fold-change threshold or the FDR (either); the
    Excel sheet holds all features.
  * the distribution figure compares the raw data (no log transformation)
    with the auto-scaled final data, both for the final samples and features,
    and moved to its own section after scaling.
  * the one-way ANOVA tables of the PC scores on batch and group report
    eta-squared with its sampsizer magnitude (it equals R-squared and partial
    eta-squared with one factor) and explain why the ANOVA is used and what
    p < 0.05 means.
  * the VIP figure explains why the threshold is 1 and how the higher group
    is determined; the QC RSD before/after plot shows every RSD at its true
    value with the threshold line; the input-missingness table has a total
    row; the injection-order plot is drawn in one colour.
* `run_linreg()` fits linear regression with the arguments of `run_logreg()`
  (`confounders`, `indep`, `ref_levels`, `remove`, `crude`, `iterate`,
  `stepwise`, `add_vif`) plus HC3 robust standard errors (`robust`). It
  reports standardized coefficients, Cohen's f-squared per predictor and per
  model with its magnitude, and six assumption checks (RESET linearity,
  residual normality, Breusch-Pagan homoscedasticity, Durbin-Watson, VIF,
  Cook's distance). `plot_linreg()` draws the checks in one four-panel
  figure, predictor effect plots with partial residuals, and a coefficient
  forest plot.
* `run_correldiff()` tests whether a correlation differs between two
  independent groups (Fisher's z test) with Cohen's q as the effect size,
  for one or many variable pairs; `plot_correldiff()` draws grouped scatter
  plots or a forest plot of the correlations.
* `run_single_assoc()` reports Cohen's h for binomial tests and Cohen's w for
  goodness-of-fit tests, with their magnitude.
* `run_logreg()` adds a `Magnitude` column for the odds ratios of categorical
  predictors (Chen et al., 2010).
* `run_correl(interpretation = )` accepts `"cohen1988"` and `"funder2019"`
  (Funder and Ozer, 2019); rank correlations are converted to the equivalent
  Pearson r before labelling.

* `render_metabolomics()` writes a full, self-contained report that explains
  and interprets every table and figure (from basic reading to advanced
  notes, in callouts) for any dataset laid out like its input: dimensions and
  missing values of the input, the design (groups, batches, injection order,
  group-batch balance), every preprocessing step with what it removed and why,
  an audit trail of every feature and sample, QC assessment, PCA, PLS-DA /
  OPLS-DA with permutation tests, fold changes, tests with FDR control, volcano
  plots, ROC curves, an elastic-net classifier with an explained choice of
  lambda, an integrated feature table per comparison, a synthesis across
  comparisons, an analysis log and the session information. With three or
  more groups it adds an overall analysis (PLS-DA, ANOVA/Kruskal-Wallis with
  post hoc tests, multinomial elastic net) and analyses every pair of groups
  exactly as a two-group study, so the tables and figures of a comparison
  always agree. Every figure downloads as a 600 dpi PNG and one button
  downloads all tables as an Excel workbook (one sheet each, always complete).
  When the data do not allow a step it falls back and says why (drift
  correction with too few QC injections, OPLS-DA without a significant
  component, a lambda that keeps no feature, groups with fewer than three
  samples). New arguments `blank_types`, `group_order`, `cores` and `seed`;
  QC and blank labels, a control group and an `Injection` column are
  recognised automatically.
* `run_regreg()`: `train_percent = 1` holds out no test set and evaluates the
  model by out-of-fold cross-validation predictions, for small datasets. Every
  model also returns `CVPerformance`, `CVPredictions`, `CVError` and
  `Validation`; predictions carry the sample IDs and predicted probabilities,
  and two-class performance includes the AUC.
* `run_diff()` with several outcomes and `num_cores > 1` now analyses the
  outcomes in parallel (previously it only parallelised the per-group
  normality checks of each outcome, which was slower than one core).

* `run_apim()` fits the actor-partner interdependence model to dyadic data
  with generalized estimating equations, following Loeys and Molenberghs
  (2013) and Loeys et al. (2014), for binary, count (Poisson or negative
  binomial) and continuous outcomes, with distinguishable or
  indistinguishable dyads. It reports actor and partner effects with robust
  standard errors, robust Wald and generalized score tests, the residual
  intraclass correlation, role differences, a test of distinguishability and
  a one-line interpretation of each effect. Features such as metabolites or
  microbial taxa can be analysed together through `metadata`, with p-values
  adjusted across features and an `offset` for sequencing depth.
* `plot_apim()` draws predicted actor and partner effect curves, and compares
  observed counts with those expected under Poisson and negative binomial
  models.

* `plot_relabund()` gains `group_panel`, `group_panel_width` and
  `group_panel_title`. With `group_brackets`, `group_panel = TRUE` adds a
  panel with the average composition of each bracket group next to the
  per-sample bars, with the same features and colours and one shared legend.
* `plot_diff()` gains `global_p_label` and `gate_posthoc`, and
  `plot_subtitle = FALSE` removes the subtitle.
* `run_summarytable()` gains `test_letters`, a fixed key of test letters
  (e.g. a = one-way ANOVA, b = Welch's ANOVA, c = Kruskal-Wallis) so letters
  mean the same test across tables; the whole key is listed in the footnote.

## Bug fixes

* With a dimsprepr 1.0.0.9000 result, which imputes after normalizing,
  `run_pcoa()`, `run_foldchange(from = "normalized")` and the report's group
  means and ROC curves used the normalized data before imputation, so
  `run_pcoa()` failed on missing values. They now use the normalized,
  imputed data, as with dimsprepr 1.0.0.
* `render_metabolomics()` follows dimsprepr's new preprocessing order (drift
  correction, QC-RSD filter on the measured corrected values, normalization,
  imputation, transformation, variance filter over the study samples). It
  stopped with "'x' must be a matrix or data frame" in `run_filterRSD()`,
  because `data_imputed` now holds only the final features. The report's
  preprocessing sections are in the new order too.
* `plot_scree()`: the variance and cumulative labels of PC1, which have the
  same value, were drawn on top of each other. With both shown, variance
  labels now sit below their points and cumulative labels above.
* `run_assoc()` returned `NA` for Cramer's V (with magnitude `"unknown"`) on
  every table larger than 2x2, and `NA` for the 2x2 interpretation, because
  effectsize 1.0 renamed the estimate columns (`Cramers_v_adjusted`,
  `Odds_ratio`). Estimates are now read by position.
* `run_logreg(remove = )` turned rows with a missing value in the named
  column into empty rows, which were then dropped. They are now kept, and
  dropped only when that column is in the model.
* `run_regreg()` chose the best `alpha` by its accuracy (or RMSE) on the
  test set, so the reported test performance was optimistic whenever several
  `alpha` values were compared. It now chooses by cross-validated error at the
  selected lambda; the test set is only used for the final evaluation.
* `render_metabolomics()`: with three or more groups, the volcano plots gave
  every pairwise comparison the p-value of the overall (ANOVA /
  Kruskal-Wallis) test, so they could disagree with the fold-change tables;
  each comparison is now tested on its own two groups. The "before vs after
  drift correction" plot compared the corrected data with themselves (both
  panels were identical); it now shows the data before correction.
* `plot_diff()` with a `run_diff` object no longer draws post-hoc brackets
  when the adjusted omnibus p-value is not significant (`gate_posthoc = TRUE`,
  the default), matching the `Significant pairs` and `Interpretation`
  columns of `run_diff()$summary_table`. The omnibus label now reads
  "adj. p" when the adjusted p-value is shown, and sits above the brackets
  instead of overlapping them.
* `run_correl()` no longer reports p = 0 for strong Spearman correlations
  with 10 to 1289 observations. R's "exact" Spearman p-value uses the AS 89
  Edgeworth series there, which underflows to exactly 0 (e.g. n = 13,
  rho = 0.88); such p-values now use the t approximation. A zero p-value
  could survive any multiple-testing correction.
* `run_logreg()` now also applies Firth's correction when a continuous
  predictor separates the outcome (glm() fitted probabilities of 0 or 1, or
  no convergence). Previously only zero cells of categorical predictors were
  detected, so such models returned diverging odds ratios (e.g. OR = 0,
  95% CI 0 to Inf, p = 0.99).

## Documentation

* Help pages no longer lose text after a percent sign. With markdown
  roxygen, a written `\%` became `\\%`, which comments out the rest of the
  line: the `plot_relabund()` page was broken (warnings when building the
  package), and `get_volcanodata()`, `plot_apim()`, `plot_multi_y()`,
  `run_apim()`, `run_logreg()`, `run_mixedmodel()` and `run_summarytable()`
  silently dropped words.
* `run_mixedmodel()` explains that a random intercept can hide negative
  within-dyad dependence, and points to `run_apim()` for dyadic data.

# pondeR 1.0.0

First CRAN release.

## Breaking changes

* Plot text now has one control. `base_size` defaults to 11, which suits a
  default 7 x 5 inch Quarto figure, and scales all text. `global_font_size` and
  `zoom` are removed. `title_size`, `subtitle_size`, `xlab_size`, `ylab_size`,
  `axis_text_size`, `legend_size`, `label_size` and similar arguments default
  to `NULL`, which follows `base_size`.
* Duplicate or unused arguments are removed: `plot_bar(values_position,
  axis_title_size)`, `plot_diff(plot_vars, posthoc)` (use `outcome`),
  `run_auc(compute_auc)` and `plot_dend(leaf_label_size)`.
* Output tables have report-ready column names, such as `Adjusted p-value`,
  `95% CI lower` and `Fold change`, so code that reads the old names needs
  updating. `run_foldchange()` keeps per-feature values under short names in
  `$feature_stats`.
* `run_randomize()`, `run_subset()` and `run_regreg()` set a random seed only
  when `seed` is supplied.
* `save_excel()` and `save_plots()` no longer write to the working directory by
  default. Supply `filename`, `folder`, or both.

## New features

* Functions that take data accept `dimsprepr::run_DIpreprocess()` results
  directly, including custom group columns and merged replicates. Results from
  several preprocessing methods give a clear error asking you to pick one.
* `plot_score()` works without `color_by` and `points_from`, using the fitted
  groups and row names.
* `run_lefse()` gains a `print()` method.

## Bug fixes

* `plot_meanmap()`: rows no longer appear mirrored against the dendrogram, and
  cluster labels are no longer clipped.
* `plot_diff()` now reads formatted p-values correctly when given a `run_diff()`
  summary table.
* `run_correl()`: automatic selection no longer rejects Pearson correlation
  because of unequal variances, and Spearman and Kendall confidence intervals
  use the Fieller (1957) standard errors.
* `run_pca()` always centers the data, and `run_pca()` and `run_pls()` now
  record which groups were excluded.
* `run_pls()` no longer draws diagnostic plots while fitting. These wrote
  `Rplots.pdf` to the working directory in non-interactive sessions and added
  unwanted figures to reports.
* `run_diff(calculate_effect_size = FALSE)` is now honoured.
* `print()` and `summary()` work for multi-outcome `run_diff()` results.
* `run_relabel()` recodes all labels at once, so chained labels such as
  `A -> B, B -> C` are correct, and several labels can merge into one.
* `run_reduce()` results now have their class, so they print correctly.
* `run_lefse()` handles missing values.
* `get_groupsizes(show_summary_table = TRUE)` no longer fails.
* `plot_relabund()` honours `ignore_normalization`, no longer prints from inside
  the function, and no longer needs a dimsprepr method that was removed.
* `run_auc()`: the legend title follows `ci_level`, and labels stay correct when
  confidence intervals are turned off.
* `plot_multi_y()`: default colours are distinct across all series.
* `plot_dend()`: long leaf labels are no longer cut off.
* `plot_heatmap()`: non-significant crosses no longer hide the coefficients.
* `run_randomize()`: the default `per = "none"` samples intact rows. The previous
  default scrambled every cell across the table.
* `run_lefse()`: LDA effect sizes follow Segata et al. (2011).
* `run_pca()` and `run_pls()` need 'dimsprepr' only when `scale_method` or
  `transform_method` is used.
* `print()` and `as_gt()` for `run_correl()` results show the correlation table.
* `as_gt()` forwards gtsummary tables to `gtsummary::as_gt()`.
* `save_excel(list())` no longer calls a missing internal function.
* `plot_bar()` value labels follow dodged, stacked and filled bars.
* `run_summarytable()` no longer warns about `mark_posthoc_significance` on
  default calls.
* `plot_scree()` no longer warns when `max_pc` exceeds the number of components.

## Package infrastructure

* Examples run without `\dontrun{}`, and slow ones use `\donttest{}`.
* Unit tests cover every exported function.
* References with DOIs are given for the statistical methods.
* Fewer required dependencies: 'magrittr', 'moments', 'purrr', 'reshape2',
  'scales', 'tibble' and 'viridis' are no longer used, and 'lme4' and 'lmerTest'
  are optional.
