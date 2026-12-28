#' @title Plot a Linear Regression: Assumption Checks, Effects and Coefficients
#'
#' @description
#' Draws the figures of a \code{\link{run_linreg}} result.
#' \code{type = "diagnostics"} (default) checks the regression assumptions in
#' one figure of four panels: linearity (residuals against fitted values),
#' normality of the residuals (normal Q-Q plot), homoscedasticity
#' (scale-location plot) and influential observations (standardized residuals
#' against leverage, with Cook's distance contours). Each panel's subtitle
#' gives the matching test from \code{run_linreg()$assumptions}.
#' \code{type = "effects"} shows the predicted outcome against each predictor
#' with its 95% confidence band and the partial residuals.
#' \code{type = "coefficients"} is a forest plot of the coefficients with
#' their 95% confidence intervals.
#'
#' @param x A \code{\link{run_linreg}} result.
#' @param model The name of the model to plot (see \code{names(x$models)}).
#'   Defaults to the first model. For \code{type = "coefficients"} several
#'   models may be given, and the default for a crude result is every model,
#'   so that all crude coefficients appear in one forest plot.
#' @param type \code{"diagnostics"} (default), \code{"effects"}, or
#'   \code{"coefficients"}.
#' @param standardized Logical. For \code{type = "coefficients"}, plot
#'   standardized coefficients (\code{TRUE}, default), which are comparable
#'   across predictors measured in different units, or the raw estimates.
#' @param n_labels The number of most extreme observations labelled in each
#'   diagnostic panel (by row name): the largest absolute standardized
#'   residuals, or the largest Cook's distances in the leverage panel. Use
#'   \code{0} for no labels. Default: \code{3}.
#' @param colors A character vector of two colours: the points and fitted
#'   lines, and the smoothers (or significant coefficients). Defaults to
#'   Okabe-Ito blue and vermillion.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default `x_angle = NULL`: `0`, or `45` for the categories
#'   of a categorical predictor in the effects plot when together they are
#'   longer than 40 characters; `y_angle = 0`.
#'
#' @details
#' \strong{Diagnostics.} \emph{Linearity}: the residuals should scatter
#' evenly around zero at every fitted value; a curved smoother (loess) points
#' to a missed non-linear relation. \emph{Normality}: the standardized
#' residuals should follow the diagonal; S-shapes and curved tails indicate
#' skewed or heavy-tailed errors. \emph{Homoscedasticity}: the square root of
#' the absolute standardized residuals should show a flat smoother; a rising
#' or falling trend means the spread changes with the fitted value (consider
#' \code{run_linreg(robust = TRUE)}). \emph{Influential observations}: points
#' beyond the dashed Cook's distance contours (0.5 and 1) change the
#' coefficients noticeably when removed (Cook, 1977; Fox and Weisberg, 2019).
#'
#' \strong{Effects.} Each panel varies one predictor over its observed range
#' (or its categories) and holds every other predictor at its mean, with
#' categorical predictors at their observed proportions. The band is the
#' pointwise 95% confidence interval from the model's covariance matrix (HC3
#' when \code{run_linreg(robust = TRUE)}). The points are partial residuals:
#' each observation's prediction at its own value of the predictor plus its
#' residual, so a straight line through them supports a linear effect (Fox
#' and Weisberg, 2018).
#'
#' \strong{Coefficients.} Points are estimates, coloured by whether
#' \eqn{p < 0.05}, and lines their 95% confidence intervals. The intercept is
#' omitted.
#'
#' Add titles or relabel axes with \code{ggplot2::labs()}; for the
#' multi-panel figures use \code{patchwork::plot_annotation()}.
#'
#' @return A \code{ggplot} object, or a \pkg{patchwork} of several, which can
#'   be modified or saved with \code{\link{save_plots}()}.
#'
#' @note
#' The input each plot needs:
#'
#' | **Plot** | **`type`** | **Input needed** |
#' |---|---|---|
#' | Assumption checks | `"diagnostics"` | A [run_linreg()] result; one `model` |
#' | Predicted outcome per predictor | `"effects"` | One `model` |
#' | Coefficients with 95% CI | `"coefficients"` | One or more models |
#'
#' For a crude result, the coefficients plot shows every model by default.
#'
#' @references
#' Cook RD (1977). Detection of influential observation in linear
#'   regression. \emph{Technometrics}, 19(1), 15-18.
#'   \doi{10.1080/00401706.1977.10489493}
#'
#' Fox J, Weisberg S (2018). Visualizing fit and lack of fit in complex
#'   regression models with predictor effect plots and partial residuals.
#'   \emph{Journal of Statistical Software}, 87(9), 1-27.
#'   \doi{10.18637/jss.v087.i09}
#'
#' Fox J, Weisberg S (2019). \emph{An R Companion to Applied Regression}, 3rd
#'   ed. Sage.
#'
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @seealso \code{\link{run_linreg}}
#'
#' @examples
#' d <- mtcars
#' d$am <- factor(d$am, labels = c("auto", "manual"))
#' fit <- run_linreg(d, y = "mpg", indep = c("wt", "hp", "am"))
#'
#' plot_linreg(fit)
#' plot_linreg(fit, type = "effects")
#' plot_linreg(fit, type = "coefficients")
#'
#' crude <- run_linreg(d, y = "mpg", indep = c("wt", "hp", "am"), crude = TRUE)
#' plot_linreg(crude, type = "coefficients")
#' @author John Lennon L. Calorio
#'
#' @export
plot_linreg <- function(x, model = NULL, type = c("diagnostics", "effects", "coefficients"),
                        standardized = TRUE, n_labels = 3L,
                        colors = c("#0072B2", "#D55E00"),
                        theme = "nature", base_size = 11, font_family = "",
                        x_angle = NULL, y_angle = 0) {
  if (!inherits(x, "run_linreg"))
    stop("'x' must be a run_linreg() result.", call. = FALSE)
  type <- match.arg(type)
  if (!is.character(colors) || length(colors) < 2L)
    stop("'colors' must be a character vector of two colours.", call. = FALSE)
  if (!is.numeric(n_labels) || length(n_labels) != 1L || is.na(n_labels) || n_labels < 0)
    stop("'n_labels' must be a single non-negative number.", call. = FALSE)
  if (!isTRUE(standardized) && !isFALSE(standardized))
    stop("'standardized' must be TRUE or FALSE.", call. = FALSE)
  fitted_models <- names(x$models)
  if (is.null(model))
    model <- if (type == "coefficients" && isTRUE(x$parameters$crude)) fitted_models else
      fitted_models[1L]
  if (!is.character(model) || !length(model) || !all(model %in% fitted_models))
    stop("'model' must name fitted model(s), such as: ",
         paste(utils::head(fitted_models, 5L), collapse = ", "), ".", call. = FALSE)
  if (type != "coefficients" && length(model) != 1L)
    stop(sprintf("'model' must name one model for type = \"%s\".", type), call. = FALSE)
  sizes <- .text_sizes(base_size)
  thm   <- .ponder_theme(theme, sizes, font_family, x_angle %||% 0, y_angle)
  ylab  <- x$parameters$y

  if (type == "coefficients") return(.lr_plot_coefs(x, model, standardized, colors, thm))
  fit <- x$models[[model]]
  if (type == "effects") return(.lr_plot_effects(fit, x$vcov[[model]], ylab, colors, thm, is.null(x_angle)))

  # ---- diagnostics: four panels ------------------------------------------------
  a <- x$assumptions[x$assumptions$Model == model, , drop = FALSE]
  subtitle <- function(check, short) {
    r <- a[a$Check == check, , drop = FALSE]
    if (r$Decision == "N/A") return(paste(short, "not applicable"))
    paste0(short, " p = ", .fmt_pval(r[["p-value"]]), ": ", tolower(r$Decision))
  }
  infl <- a[a$Check == "Influential observations", , drop = FALSE]
  d <- data.frame(id = names(stats::residuals(fit)), fitted = stats::fitted(fit),
                  resid = stats::residuals(fit), std = stats::rstandard(fit),
                  lev = stats::hatvalues(fit), cook = stats::cooks.distance(fit))
  d <- d[is.finite(d$std), , drop = FALSE]          # leverage-1 points have no std. residual
  d$theo <- stats::qqnorm(d$std, plot.it = FALSE)$x
  d$sl   <- sqrt(abs(d$std))
  top <- function(v) {
    lab <- character(nrow(d))
    i <- utils::head(order(-v), n_labels)
    lab[i] <- d$id[i]
    lab
  }
  d$lab_r <- top(abs(d$std))
  d$lab_c <- top(d$cook)

  dot <- ggplot2::geom_point(colour = colors[1], alpha = 0.7, size = 1.6)
  # a smoother needs several distinct fitted values (not e.g. one binary predictor)
  smooth <- if (length(unique(round(d$fitted, 10))) >= 5L)
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                         colour = colors[2], linewidth = 0.8)
  # fixed seed: reproducible label positions that leave the user's random numbers alone
  labels <- function(col) if (n_labels > 0)
    ggrepel::geom_text_repel(data = d[d[[col]] != "", , drop = FALSE],
                             ggplot2::aes(label = .data[[col]]), size = .pt_to_mm(sizes$label),
                             colour = "grey30", segment.size = 0.3, max.overlaps = Inf,
                             min.segment.length = 0, seed = 1)
  zero <- ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40",
                              linewidth = 0.45)
  panel <- function(p, title, subtitle, xl, yl) p + ggplot2::labs(title = title, subtitle = subtitle,
                                                                 x = xl, y = yl) + thm +
    ggplot2::theme(plot.title = ggplot2::element_text(size = sizes$base, face = "bold"),
                   plot.subtitle = ggplot2::element_text(size = sizes$caption, colour = "grey30"))

  p1 <- panel(ggplot2::ggplot(d, ggplot2::aes(.data$fitted, .data$resid)) + zero + dot + smooth +
                labels("lab_r"),
              "Linearity", subtitle("Linearity", "Ramsey RESET"), "Fitted values", "Residuals")
  norm_test <- sub(" test.*$", "", a$Result[a$Check == "Normality of residuals"])
  p2 <- panel(ggplot2::ggplot(d, ggplot2::aes(.data$theo, .data$std)) +
                ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                                     colour = "grey40", linewidth = 0.45) + dot + labels("lab_r"),
              "Normality of residuals", subtitle("Normality of residuals", norm_test),
              "Theoretical quantiles", "Standardized residuals")
  p3 <- panel(ggplot2::ggplot(d, ggplot2::aes(.data$fitted, .data$sl)) + dot + smooth +
                labels("lab_r"),
              "Homoscedasticity", subtitle("Homoscedasticity", "Breusch-Pagan"), "Fitted values",
              expression(sqrt("|Standardized residuals|")))
  # Cook's distance contours: D = r^2 h / (k (1 - h)) for k coefficients
  k  <- sum(!is.na(stats::coef(fit)))
  hg <- seq(max(min(d$lev), 1e-3), max(d$lev) * 1.05, length.out = 100L)
  hg <- hg[hg < 1]
  cont <- do.call(rbind, lapply(c(0.5, 1), function(D) {
    r <- sqrt(D * k * (1 - hg) / hg)
    data.frame(lev = c(hg, hg), std = c(r, -r), D = D, side = rep(c("+", "-"), each = length(hg)))
  }))
  ylim <- range(d$std) + c(-0.5, 0.5)
  cont_lab <- cont[cont$lev == max(cont$lev) & cont$std <= ylim[2] & cont$std >= ylim[1], ,
                   drop = FALSE]
  p4 <- panel(ggplot2::ggplot(d, ggplot2::aes(.data$lev, .data$std)) + zero +
                ggplot2::geom_line(data = cont, ggplot2::aes(group = interaction(.data$D, .data$side)),
                                   linetype = "dashed", colour = "grey55", linewidth = 0.45) +
                ggplot2::geom_text(data = cont_lab, ggplot2::aes(label = .data$D), hjust = -0.2,
                                   size = .pt_to_mm(sizes$label), colour = "grey40") +
                dot + labels("lab_c") +
                ggplot2::coord_cartesian(ylim = ylim, xlim = c(0, max(d$lev) * 1.12)),
              "Influential observations",
              paste0(sub(";.*$", "", infl$Result), ": ", tolower(infl$Decision)),
              "Leverage", "Standardized residuals")
  patchwork::wrap_plots(p1, p2, p3, p4, ncol = 2L)
}


# ---- internal helpers -----------------------------------------------------------

# Forest plot of the (standardized) coefficients of one or more models.
.lr_plot_coefs <- function(x, model, standardized, colors, thm) {
  cf <- x$coefficients[x$coefficients$Model %in% model & x$coefficients$Predictor != "(Intercept)", ,
                       drop = FALSE]
  if (!nrow(cf)) stop("The model has no coefficients besides the intercept.", call. = FALSE)
  k <- rep(1, nrow(cf))
  if (standardized) {
    # beta = b * sd(x) / sd(y), from each model's own matrix and outcome
    sc <- unlist(lapply(model, function(m) {
      f <- x$models[[m]]
      X <- stats::model.matrix(f)
      s <- apply(X, 2, stats::sd) / stats::sd(stats::model.response(stats::model.frame(f)))
      stats::setNames(s, paste(m, gsub("`", "", colnames(X)), sep = "\r"))
    }))
    k <- unname(sc[paste(cf$Model, cf$Predictor, sep = "\r")])
  }
  lv <- c("p < 0.05", "p >= 0.05")
  d <- data.frame(model = cf$Model, pred = cf$Predictor, est = cf$Estimate * k,
                  lo = cf[["95% CI lower"]] * k, hi = cf[["95% CI upper"]] * k,
                  sig = factor(ifelse(cf[["p-value"]] < 0.05, lv[1], lv[2]), levels = lv))
  d$pred <- factor(d$pred, levels = rev(unique(d$pred)))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$est, .data$pred, colour = .data$sig)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), linewidth = 0.8) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::scale_colour_manual(values = stats::setNames(c(colors[2], "grey55"), lv)) +
    ggplot2::labs(x = if (standardized) "Standardized coefficient (beta) with 95% CI"
                      else sprintf("Change in %s with 95% CI", x$parameters$y),
                  y = NULL, colour = NULL) +
    thm + ggplot2::theme(legend.position = "bottom")
  # the same predictor in several models (iterate): one panel per model
  if (anyDuplicated(cf$Predictor)) p <- p + ggplot2::facet_wrap(~ model)
  p
}

# Predictor effect panels with partial residuals: the focal predictor varies,
# every other model-matrix column is held at its mean.
.lr_plot_effects <- function(fit, V, ylab, colors, thm, tilt_names = FALSE) {
  b   <- stats::coef(fit)
  b   <- b[!is.na(b)]
  X   <- stats::model.matrix(fit)
  asg <- attr(X, "assign")[match(names(b), colnames(X))]
  X   <- X[, names(b), drop = FALSE]
  avg <- colMeans(X)
  mf  <- stats::model.frame(fit)
  tt  <- stats::delete.response(stats::terms(fit))
  tl  <- attr(tt, "term.labels")
  e   <- stats::residuals(fit)
  crit <- stats::qt(0.975, stats::df.residual(fit))
  hold <- function(M, k) {
    other <- asg != k & asg != 0L
    M[, other] <- rep(avg[other], each = nrow(M))
    M
  }
  panels <- lapply(seq_along(tl)[seq_along(tl) %in% asg], function(k) {
    v   <- gsub("`", "", tl[k])
    col <- mf[[v]]
    num <- is.numeric(col)
    grid <- if (num) seq(min(col), max(col), length.out = 100L) else if (is.logical(col))
      c(FALSE, TRUE) else fit$xlevels[[v]]
    nd <- mf[rep(1L, length(grid)), , drop = FALSE]
    nd[[v]] <- grid
    G <- stats::model.matrix(tt, nd, contrasts.arg = fit$contrasts, xlev = fit$xlevels)
    G <- hold(G[, names(b), drop = FALSE], k)
    est <- drop(G %*% b)
    se  <- sqrt(rowSums((G %*% V) * G))
    cur <- data.frame(x = grid, fit = est, lo = est - crit * se, hi = est + crit * se)
    obs <- data.frame(x = col, y = drop(hold(X, k) %*% b) + e)
    if (!num) {
      lv <- as.character(grid)
      cur$x <- factor(lv, levels = lv)
      obs$x <- factor(as.character(col), levels = lv)
    }
    p <- ggplot2::ggplot(cur, ggplot2::aes(.data$x, .data$fit))
    p <- if (num) {
      p + ggplot2::geom_point(data = obs, ggplot2::aes(.data$x, .data$y), colour = "grey45",
                              alpha = 0.5, size = 1.4) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = colors[1],
                             alpha = 0.18) +
        ggplot2::geom_line(colour = colors[1], linewidth = 0.9)
    } else {
      # fixed jitter seed: drawing does not change the user's random numbers
      p + ggplot2::geom_point(data = obs, ggplot2::aes(.data$x, .data$y), colour = "grey45",
                              alpha = 0.5, size = 1.4,
                              position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1)) +
        ggplot2::geom_pointrange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), colour = colors[1],
                                 size = 0.5, linewidth = 0.9)
    }
    p <- p + ggplot2::labs(x = v, y = ylab) + thm
    if (!num && tilt_names) p <- p + ggplot2::theme(axis.text.x = .angle_text(.cat_angle(lv)))
    p
  })
  note <- "Other predictors held at their means; points are partial residuals."
  if (length(panels) == 1L) return(panels[[1L]] + ggplot2::labs(caption = note))
  panels[[length(panels)]] <- panels[[length(panels)]] + ggplot2::labs(caption = note)
  patchwork::wrap_plots(panels)
}
