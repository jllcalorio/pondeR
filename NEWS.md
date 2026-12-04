# pondeR (development version)

## Breaking changes

* `render_metabolomics()`: `get_volcanodata` is no longer a valid override
  (the workflow no longer calls it), and arguments that choose the groups
  compared (e.g. `run_foldchange(arrange, filter)`) or the thresholds shared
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
