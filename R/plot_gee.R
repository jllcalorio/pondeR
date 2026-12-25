#' @title Plot Repeated Measurements Analysed by GEE
#'
#' @description
#' Draws a \code{\link{run_gee}} result. \code{type = "trajectories"}
#' (default) shows the observed mean of each group at each time as points and
#' the model-estimated course as a line with a 95% confidence band.
#' \code{type = "contrasts"} shows how each group comparison (odds ratio,
#' rate ratio, or difference, with 95% CI) changes over time, one panel per
#' comparison.
#'
#' @param x A \code{\link{run_gee}} result.
#' @param type \code{"trajectories"} (default) or \code{"contrasts"}.
#' @param colors Optional character vector of colours, one per group (in the
#'   order of \code{x$parameters$groups}). Defaults to the Okabe-Ito palette.
#'   In the contrasts plot only the first is used.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default: `0` (time and estimates are numbers).
#'
#' @details
#' Time is drawn on a log scale when the model uses log time, with breaks at
#' the observation times. With time as a factor, the estimates at the
#' observation times are joined by straight lines. Model estimates average
#' over factor covariates (such as blocks), and the bands use the same
#' (small-sample) covariance and reference distribution as the tests. Groups
#' are told apart by point shape as well as colour. Without the group-by-time
#' interaction, the contrasts are the same at every time and are drawn as a
#' forest plot. Add titles or relabel axes with \code{ggplot2::labs()}.
#'
#' @return A \code{ggplot} object, which can be modified with \pkg{ggplot2}
#'   or saved with \code{\link{save_plots}()}.
#'
#' @note
#' The input each plot needs:
#'
#' | **Plot** | **`type`** | **Input needed** |
#' |---|---|---|
#' | Group means over time | `"trajectories"` | A [run_gee()] result |
#' | Group comparisons over time | `"contrasts"` | A [run_gee()] result |
#'
#' @references
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @seealso \code{\link{run_gee}}
#'
#' @examples
#' set.seed(1)
#' d <- expand.grid(time = c(5, 15, 30, 60, 120),
#'                  condition = c("Untreated", "Blank", "Product", "Positive"),
#'                  colony = paste0("C", 1:5), stringsAsFactors = FALSE)
#' d$arena <- paste(d$colony, d$condition)
#' shift <- c(Untreated = 0, Blank = -0.2, Product = -1, Positive = -2)[d$condition]
#' d$inside <- rbinom(nrow(d), 20, plogis(-1 + shift + 0.3 * log(d$time / 30)))
#' res <- run_gee(d, y = "inside", group = "condition", time = "time", id = "arena",
#'                trials = 20, covariates = "colony", time_effect = "log", ref = "Blank")
#' plot_gee(res)
#' plot_gee(res, type = "contrasts")
#' @author John Lennon L. Calorio
#'
#' @export
plot_gee <- function(x, type = c("trajectories", "contrasts"), colors = NULL,
                     theme = "nature", base_size = 11, font_family = "",
                     x_angle = 0, y_angle = 0) {
  if (!inherits(x, "run_gee")) stop("'x' must be a run_gee() result.", call. = FALSE)
  type <- match.arg(type)
  pa  <- x$parameters
  ft  <- x$fit
  lv  <- pa$groups
  cols <- .group_colors(lv, colors)
  thm <- .ponder_theme(theme, .text_sizes(base_size), font_family, x_angle, y_angle)
  log_x <- pa$time_effect == "log"
  xscale <- if (log_x) ggplot2::scale_x_log10(breaks = ft$times) else ggplot2::scale_x_continuous(breaks = ft$times)
  ratio <- switch(pa$family, binomial = "Odds ratio", poisson = "Rate ratio", gaussian = NULL)

  if (type == "contrasts") {
    d <- x$contrasts
    d$v  <- if (is.null(ratio)) d$Estimate else d[[ratio]]
    d$lo <- d[["95% CI lower"]]
    d$hi <- d[["95% CI upper"]]
    d$Comparison <- factor(d$Comparison, levels = unique(d$Comparison))
    ref_line <- if (is.null(ratio)) 0 else 1
    xlab <- if (is.null(ratio)) "Difference with 95% CI" else sprintf("%s with 95%% CI", ratio)
    if (all(is.na(d$Time))) {                      # no interaction: one value per comparison
      d$Comparison <- factor(d$Comparison, levels = rev(levels(d$Comparison)))
      p <- ggplot2::ggplot(d, ggplot2::aes(.data$v, .data$Comparison)) +
        ggplot2::geom_vline(xintercept = ref_line, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
        ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), colour = cols[[1L]],
                                linewidth = 0.8) +
        ggplot2::geom_point(colour = cols[[1L]], size = 2.4) +
        ggplot2::labs(x = xlab, y = NULL) + thm
      return(if (is.null(ratio)) p else p + ggplot2::scale_x_log10())
    }
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$Time, .data$v)) +
      ggplot2::geom_hline(yintercept = ref_line, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
      ggplot2::geom_line(colour = cols[[1L]], linewidth = 0.6) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), colour = cols[[1L]],
                              linewidth = 0.6) +
      ggplot2::geom_point(colour = cols[[1L]], size = 2) +
      ggplot2::facet_wrap(~ Comparison) +
      xscale +
      ggplot2::labs(x = pa$time, y = xlab) + thm
    return(if (is.null(ratio)) p else p + ggplot2::scale_y_log10())
  }

  # ---- observed means and model curves ------------------------------------------------
  obs <- x$descriptives
  obs$Group <- factor(obs$Group, levels = lv)
  obs$m <- obs[[4L]]
  tt <- if (pa$time_effect == "factor") ft$times else if (log_x)
    exp(seq(log(min(ft$times)), log(max(ft$times)), length.out = 100L))
    else seq(min(ft$times), max(ft$times), length.out = 100L)
  tv <- switch(pa$time_effect, factor = factor(tt, levels = ft$times), log = log(tt) - ft$time_center,
               linear = tt - ft$time_center)
  cells <- data.frame(.group = factor(rep(lv, length(tt)), levels = lv), .t = rep(tv, each = length(lv)))
  L   <- .design_rows(ft$rhs, x$data, cells)
  eta <- drop(L %*% ft$coefficients)
  se  <- sqrt(rowSums((L %*% ft$vcov) * L))
  inv <- switch(pa$family, binomial = function(e) 100 * stats::plogis(e), poisson = exp, gaussian = identity)
  cur <- data.frame(Group = cells$.group, time = rep(tt, each = length(lv)), fit = inv(eta),
                    lo = inv(eta - ft$crit * se), hi = inv(eta + ft$crit * se))
  shapes <- stats::setNames(c(16, 17, 15, 18, 1, 2, 0, 5)[seq_along(lv)], lv)

  ggplot2::ggplot(cur, ggplot2::aes(.data$time, .data$fit, colour = .data$Group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi, fill = .data$Group),
                         alpha = 0.12, colour = NA) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(data = obs, ggplot2::aes(.data$Time, .data$m, shape = .data$Group), size = 2.4) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_shape_manual(values = shapes) +
    xscale +
    ggplot2::labs(x = pa$time, y = if (pa$family == "binomial") sprintf("%s (%%)", pa$y) else pa$y,
                  colour = pa$group, fill = pa$group, shape = pa$group,
                  caption = "Points: observed means. Lines and bands: model estimates with 95% CI.") +
    thm
}
