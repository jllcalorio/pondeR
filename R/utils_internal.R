# Internal helpers shared by the plot_* and run_* functions. Not exported.

# ---- Plot text --------------------------------------------------------------

# Text sizes in points. Everything follows `base_size` unless given explicitly,
# so one number rescales a whole figure. The default of 11 suits the 7 x 5 in
# figures of a default Quarto or R Markdown document.
.text_sizes <- function(base_size = 11, title = NULL, subtitle = NULL,
                        xlab = NULL, ylab = NULL, axis_text = NULL,
                        legend = NULL, caption = NULL, strip = NULL,
                        label = NULL) {
  args <- list(base_size = base_size, title_size = title,
               subtitle_size = subtitle, xlab_size = xlab, ylab_size = ylab,
               axis_text_size = axis_text, legend_size = legend,
               caption_size = caption, strip_size = strip, label_size = label)
  for (nm in names(args)) {
    v <- args[[nm]]
    if (!is.null(v) && (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= 0))
      stop("`", nm, "` must be a single positive number.", call. = FALSE)
  }
  list(
    base      = base_size,
    title     = title     %||% (base_size * 1.2),
    subtitle  = subtitle  %||% base_size,
    xlab      = xlab      %||% base_size,
    ylab      = ylab      %||% base_size,
    axis_text = axis_text %||% (base_size * 0.9),
    legend    = legend    %||% (base_size * 0.9),
    caption   = caption   %||% (base_size * 0.8),
    strip     = strip     %||% (base_size * 0.9),
    label     = label     %||% (base_size * 0.8)
  )
}

# Text geoms take their size in millimetres, not points.
.pt_to_mm <- function(pt) pt / ggplot2::.pt

# Tick labels turned by `angle` degrees (counter-clockwise), justified so each
# label ends at its tick; NULL keeps the theme's own. `axis` is "x" or "y";
# `...` goes to element_text() (e.g. size).
.angle_text <- function(angle, axis = "x", ...) {
  if (is.null(angle)) return(NULL)
  if (!is.numeric(angle) || length(angle) != 1L || is.na(angle) || abs(angle) > 360)
    stop("`", axis, "_angle` must be a single number of degrees between -360 and 360.",
         call. = FALSE)
  a <- angle %% 360
  if (a > 180) a <- a - 360
  if (axis == "x")
    ggplot2::element_text(angle = angle, hjust = if (a == 0) 0.5 else if (a > 0) 1 else 0,
                          vjust = if (abs(a) == 90) 0.5 else 1, ...)
  else ggplot2::element_text(angle = angle, hjust = if (abs(a) == 90) 0.5 else 1, vjust = 0.5, ...)
}

# Default angle of category names on the x axis: level, unless together they
# are longer than 40 characters.
# simplified: the room the names need also depends on the figure width
.cat_angle <- function(labels) if (sum(nchar(unique(as.character(labels))), na.rm = TRUE) > 40) 45 else 0

# The theme used by every plot_* function; `sizes` comes from .text_sizes().
# `x_angle` and `y_angle` turn the tick labels (NULL: unchanged).
.ponder_theme <- function(theme = "nature", sizes = .text_sizes(),
                          font_family = "", x_angle = NULL, y_angle = NULL) {
  valid <- c("nature", "classic", "plos", "minimal", "bw", "light", "dark", "gray")
  if (!is.character(theme) || length(theme) != 1L || !tolower(theme) %in% valid)
    stop("`theme` must be one of: ", paste(valid, collapse = ", "), ".",
         call. = FALSE)
  theme <- tolower(theme)
  base_fn <- switch(theme,
    nature = , bw = ggplot2::theme_bw,
    classic = , plos = ggplot2::theme_classic,
    minimal = ggplot2::theme_minimal,
    light = ggplot2::theme_light,
    dark = ggplot2::theme_dark,
    gray = ggplot2::theme_gray
  )
  out <- base_fn(base_size = sizes$base, base_family = font_family) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(size = sizes$title, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = sizes$subtitle, colour = "grey30"),
      plot.caption  = ggplot2::element_text(size = sizes$caption, colour = "grey40"),
      axis.title.x  = ggplot2::element_text(size = sizes$xlab),
      axis.title.y  = ggplot2::element_text(size = sizes$ylab),
      axis.text     = ggplot2::element_text(size = sizes$axis_text),
      legend.title  = ggplot2::element_text(size = sizes$legend, face = "bold"),
      legend.text   = ggplot2::element_text(size = sizes$legend),
      strip.text    = ggplot2::element_text(size = sizes$strip, face = "bold")
    )
  if (theme == "nature")
    out <- out + ggplot2::theme(
      panel.grid       = ggplot2::element_blank(),
      panel.border     = ggplot2::element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = "grey70")
    )
  turn <- Filter(Negate(is.null), list(axis.text.x = .angle_text(x_angle, "x"),
                                       axis.text.y = .angle_text(y_angle, "y")))
  if (length(turn)) out <- out + do.call(ggplot2::theme, turn)
  out
}

# ---- Predictors ---------------------------------------------------------------

# run_linreg() and run_logreg(): a variable named both in `indep` and in
# `confounders` stays a predictor only (one term per variable), with a warning.
.split_confounders <- function(confounders, indep) {
  both <- intersect(confounders, indep)
  if (!length(both)) return(confounders)
  warning("Also given in 'indep', so left out of 'confounders': ",
          paste(both, collapse = ", "), call. = FALSE)
  out <- setdiff(confounders, both)
  if (length(out)) out
}

# ---- Effect size benchmarks -------------------------------------------------

# The benchmarks of the sampsizer package (its interpret_es()): Cohen (1988)
# for every index, extended for d with very small, very large and huge by
# Sawilowsky (2009), and the same extension carried to f (f = d/2) and to
# eta-squared; Funder and Ozer (2019) for correlations; Chen, Cohen and Chen
# (2010) for odds ratios. "dz" (paired d) uses the d benchmarks.
.es_bench <- list(
  d        = list(source = "Cohen, 1988", ext = "Sawilowsky, 2009",
                  cut = c(`very small` = 0.01, small = 0.2, medium = 0.5, large = 0.8,
                          `very large` = 1.2, huge = 2)),
  r        = list(source = "Cohen, 1988", cut = c(small = 0.1, medium = 0.3, large = 0.5)),
  r_funder = list(source = "Funder & Ozer, 2019",
                  cut = c(`very small` = 0.05, small = 0.1, medium = 0.2, large = 0.3,
                          `very large` = 0.4)),
  q        = list(source = "Cohen, 1988", cut = c(small = 0.1, medium = 0.3, large = 0.5)),
  f        = list(source = "Cohen, 1988", ext = "Sawilowsky, 2009",
                  cut = c(`very small` = 0.005, small = 0.1, medium = 0.25, large = 0.4,
                          `very large` = 0.6, huge = 1)),
  eta2     = list(source = "Cohen, 1988", ext = "Sawilowsky, 2009",
                  cut = c(small = 0.01, medium = 0.06, large = 0.14, `very large` = 0.265,
                          huge = 0.5)),
  f2       = list(source = "Cohen, 1988", cut = c(small = 0.02, medium = 0.15, large = 0.35)),
  R2       = list(source = "Cohen, 1988", cut = c(small = 0.02, medium = 0.13, large = 0.26)),
  w        = list(source = "Cohen, 1988", cut = c(small = 0.1, medium = 0.3, large = 0.5)),
  h        = list(source = "Cohen, 1988", cut = c(small = 0.2, medium = 0.5, large = 0.8)),
  or       = list(source = "Chen et al., 2010", cut = c(small = 1.68, medium = 3.47, large = 6.71))
)
.es_bench$dz <- .es_bench$d

# Magnitude label of each value; the sign is ignored and odds ratios below 1
# are inverted. A value within 1% of a benchmark takes that benchmark's name,
# a value between two benchmarks is "lower-to-upper" (e.g. "small-to-medium"),
# and a value below the first is "below <first>".
.es_label <- function(value, type) {
  cut <- .es_bench[[type]]$cut
  nm  <- names(cut)
  vapply(value, function(v) {
    if (is.na(v) || !is.finite(v)) return(NA_character_)
    v <- abs(v)
    if (type == "or" && v < 1) v <- 1 / v
    hit <- which(abs(v - cut) <= 0.01 * cut)
    if (length(hit)) return(nm[hit[1L]])
    if (v < cut[1L]) return(paste("below", nm[1L]))
    if (v > cut[length(cut)]) return(nm[length(cut)])
    i <- max(which(cut < v))
    paste0(nm[i], "-to-", nm[i + 1L])
  }, character(1), USE.NAMES = FALSE)
}

# Citation for a label; the extension's author is cited for its labels.
.es_source <- function(label, type) {
  b <- .es_bench[[type]]
  ifelse(!is.null(b$ext) & grepl("very|huge", label), paste(b$source, b$ext, sep = "; "),
         b$source)
}

# ---- Category maps ----------------------------------------------------------

# `remove` and `ref_levels` of run_logreg() and run_linreg(): lists of
# "column" ~ "category" formulas. "remove" drops the rows of each category;
# "ref_levels" makes each category the reference level of its column.
.apply_level_maps <- function(x, maps, arg = c("remove", "ref_levels")) {
  arg <- match.arg(arg)
  if (is.null(maps)) return(x)
  if (!is.list(maps))
    stop(sprintf("'%s' must be a list of formulas (e.g., list(\"Sex\" ~ \"%s\")).", arg,
                 if (arg == "remove") "Unknown" else "Female"), call. = FALSE)
  for (m in maps) {
    if (!inherits(m, "formula") || length(m) != 3L)
      stop(sprintf("Each element in '%s' must be a two-sided formula.", arg), call. = FALSE)
    col <- as.character(m[[2L]])
    val <- as.character(m[[3L]])
    if (!col %in% names(x))
      stop(sprintf("Column '%s' from '%s' not found in data.", col, arg), call. = FALSE)
    if (arg == "ref_levels") x[[col]] <- as.factor(x[[col]])
    if (!val %in% (if (arg == "remove") as.character(x[[col]]) else levels(x[[col]])))
      stop(sprintf("Category '%s' not found in column '%s'.", val, col), call. = FALSE)
    if (arg == "remove") x <- x[!as.character(x[[col]]) %in% val, , drop = FALSE]
    else x[[col]] <- stats::relevel(x[[col]], ref = val)
  }
  x
}

# ---- Report tables ----------------------------------------------------------

# Report-ready headers for test-result tables; drops columns that only repeat
# another column as text.
.report_names <- function(d) {
  hdr <- c(group = "Group", mean = "Mean", sd = "SD", se = "SE", median = "Median",
           q25 = "Q1", q75 = "Q3", min = "Min", max = "Max", check = "Check",
           result = "Result", p_value = "p-value", decision = "Decision",
           group1 = "Group 1", group2 = "Group 2", n1 = "n (group 1)",
           n2 = "n (group 2)", mean1 = "Mean (group 1)", mean2 = "Mean (group 2)",
           statistic = "Statistic", estimate = "Estimate", conf.low = "95% CI lower",
           conf.high = "95% CI upper", p = "p-value", p.adj = "Adjusted p-value",
           p.adj.signif = "Significance", posthoc_test = "Test",
           significant = "Significant", interpretation = "Interpretation",
           effect = "Effect", metric = "Metric", ci_low = "95% CI lower",
           ci_high = "95% CI upper", magnitude = "Magnitude")
  d <- as.data.frame(d)
  d$p.format <- d$p.adj.format <- d$.y. <- d$method <- d$alternative <- NULL
  hit <- names(d) %in% names(hdr)
  names(d)[hit] <- hdr[names(d)[hit]]
  d
}

# ---- Designed experiments: run_glmm(), run_gee(), run_survival() -------------

.sig_stars <- function(p)
  ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))

# "p = 0.012" or "p < 0.001", for running text.
.p_eq <- function(p, lab = "p") vapply(p, function(v) {
  f <- .fmt_pval(v)
  paste(lab, if (startsWith(f, "<")) sub("<", "< ", f, fixed = TRUE) else paste("=", f))
}, character(1))

# Rounds a results table for printing: p-values as text, ratio columns (and
# their CIs, when `ratio_ci`) through .fmt_ratio(), other numbers to `digits`.
.fmt_table <- function(d, digits = 3L, ratio_ci = FALSE) {
  pc <- grepl("p-value", names(d), fixed = TRUE)
  rc <- grepl(" ratio$", names(d)) | (ratio_ci & grepl("^95% CI", names(d)))
  num <- vapply(d, is.numeric, logical(1)) & !pc & !rc
  d[num] <- lapply(d[num], round, digits = digits)
  d[pc]  <- lapply(d[pc], function(p) vapply(p, .fmt_pval, character(1)))
  d[rc]  <- lapply(d[rc], .fmt_ratio)
  d
}

# Odds, rate or hazard ratio as text: 2 decimals, extremes (separation) capped.
.fmt_ratio <- function(r) vapply(r, function(v) {
  if (is.na(v)) "NA" else if (v < 0.001) "<0.001" else if (v > 1000) ">1000"
  else if (v < 0.01 || v >= 100) format(signif(v, 2)) else sprintf("%.2f", v)
}, character(1))

# Group pairs to compare, each c(a, b) read as "a vs b". `lv` starts with the
# reference level, so "all" puts the later level first (e.g. "T1 vs Control").
.group_pairs <- function(lv, comparisons, ref) {
  if (identical(comparisons, "all")) return(lapply(utils::combn(lv, 2L, simplify = FALSE), rev))
  if (identical(comparisons, "reference")) return(lapply(setdiff(lv, ref), function(l) c(l, ref)))
  ok <- is.list(comparisons) && length(comparisons) && all(vapply(comparisons, function(p)
    is.character(p) && length(p) == 2L && all(p %in% lv) && p[1L] != p[2L], logical(1)))
  if (!ok)
    stop("'comparisons' must be \"all\", \"reference\", or a list of pairs of groups, e.g. ",
         sprintf("list(c(\"%s\", \"%s\")). Groups: %s.", lv[2L], lv[1L], paste(lv, collapse = ", ")),
         call. = FALSE)
  comparisons
}

# Fixed-effects design rows for `cells` (a data frame of focal factors), with
# factor covariates averaged over their levels and numeric ones at their mean:
# equal weights on the link scale, as in emmeans (Searle et al., 1980).
# `data` supplies the covariate levels and means; `rhs` is a one-sided formula.
.design_rows <- function(rhs, data, cells, contrasts = NULL) {
  grid <- cbind(cells, .cell = seq_len(nrow(cells)))
  for (v in setdiff(all.vars(rhs), names(cells))) {
    val <- if (is.numeric(data[[v]])) mean(data[[v]]) else factor(levels(data[[v]]), levels(data[[v]]))
    grid <- merge(grid, stats::setNames(data.frame(val), v), by = NULL)
  }
  X <- stats::model.matrix(rhs, grid, contrasts.arg = contrasts)
  rowsum(X, grid$.cell) / tabulate(grid$.cell)
}

# One row per cell of `cells` (Group, and Time when present): n units, mean,
# SD, SE and t-based 95% CI on n - 1 df, the experimental unit being the
# replicate. With `reduction`, also the percentage reduction of each mean
# relative to that group at the same time, (ref - mean) / ref x 100 (Abbott,
# 1925); NA when the reference mean is 0.
.unit_summary <- function(v, cells, reduction = NULL, pct = FALSE) {
  ok <- !is.na(v)
  v <- v[ok]
  cells <- cells[ok, , drop = FALSE]
  key <- do.call(paste, c(cells, sep = "\r"))
  out <- unique(cells)
  out <- out[do.call(order, unname(as.list(out))), , drop = FALSE]
  s <- split(v, factor(key, levels = do.call(paste, c(out, sep = "\r"))))
  n <- lengths(s)
  m <- vapply(s, mean, numeric(1))
  sdv <- vapply(s, function(z) if (length(z) > 1L) stats::sd(z) else NA_real_, numeric(1))
  se <- sdv / sqrt(n)
  h <- suppressWarnings(stats::qt(0.975, n - 1)) * se
  res <- data.frame(out, Units = n, Mean = m, SD = sdv, SE = se, `95% CI lower` = m - h,
                    `95% CI upper` = m + h, check.names = FALSE, row.names = NULL)
  if (pct) names(res)[names(res) == "Mean"] <- "Mean (%)"
  if (!is.null(reduction)) {
    rk <- if (ncol(out) > 1L) do.call(paste, c(list(reduction), out[-1L], sep = "\r"))
          else rep(reduction, nrow(out))
    ref_m <- m[match(rk, names(s))]
    res[[sprintf("Reduction vs %s (%%)", reduction)]] <- ifelse(!is.na(ref_m) & ref_m != 0,
                                                              100 * (ref_m - m) / ref_m, NA_real_)
  }
  res
}

# Named group colours: Okabe-Ito in a fixed order (as render_metabolomics), never
# recycled. The pink-green pair is close for deuteranopes, so plots using these
# add a second encoding (shape or line type).
.group_colors <- function(lv, colors = NULL) {
  colors <- colors %||% c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                          "#000000", "#F0E442")
  if (!is.character(colors) || length(colors) < length(lv))
    stop(sprintf("'colors' must be a character vector of at least %d colours, one per group.", length(lv)),
         call. = FALSE)
  stats::setNames(colors[seq_along(lv)], lv)
}

# One-line reading of a pairwise comparison a vs b (ratio = exp(estimate), or
# the difference for the gaussian family).
.pair_interpret <- function(a, b, est, p, sig, family, y) {
  what <- switch(family, binomial = paste("odds of", y), poisson = paste("expected", y), y)
  lab  <- switch(family, binomial = "OR", poisson = "RR", gaussian = "difference")
  val  <- if (family == "gaussian") sprintf("%.3g", est) else .fmt_ratio(exp(est))
  ifelse(is.na(p), "Not tested",
         ifelse(p < sig, sprintf("Significantly %s %s in %s than in %s (%s = %s)",
                                 ifelse(est < 0, "lower", "higher"), what, a, b, lab, val),
                sprintf("No significant difference in %s between %s and %s", what, a, b)))
}

# ---- dimsprepr input --------------------------------------------------------

.is_di <- function(x) inherits(x, c("run_DIpreprocess", "run_DIpreprocess_multi"))

# Unpacks a dimsprepr::run_DIpreprocess() result. Its metadata always uses the
# standard column names, whatever the original group column was called.
# stage: "scaled" (final non-PLS), "pls" (final PLS), or an earlier step.
.di_unpack <- function(x, stage = "scaled") {
  if (inherits(x, "run_DIpreprocess_multi"))
    stop("`x` holds several preprocessing combinations. Pick one first, e.g. ",
         "x[[\"", names(x)[1L], "\"]]. Available: ",
         paste(names(x), collapse = ", "), ".", call. = FALSE)
  if (!is.null(x$error))
    stop("`x` is a failed preprocessing run: ", x$error, call. = FALSE)
  # Only the final scaled data have merged-replicate versions
  use_merged <- !is.null(x$metadata_merged) && stage %in% c("scaled", "pls")
  # dimsprepr >= 1.0.0.9000 imputes after normalizing, so its normalized data
  # without missing values are data_imputed (1.0.0 imputed first). Only those
  # results record batch_method.
  imputed_last <- "batch_method" %in% names(x$parameters)
  data <- switch(stage,
    scaled      = if (use_merged) x$data_nonpls_merged else x$data_nonpls,
    pls         = if (use_merged) x$data_pls_merged else x$data_pls,
    normalized  = if (imputed_last) x$data_imputed else x$data_normalized,
    corrected   = x$data_corrected,
    transformed = x$data_transformed
  )
  if (is.null(data))
    stop("Data stage '", stage, "' is not available in `x`.", call. = FALSE)
  list(
    data     = data,
    metadata = if (use_merged) x$metadata_merged else x$metadata,
    group    = "Group",
    qc       = x$parameters$qc_types %||% c("QC", "SQC", "EQC")
  )
}
