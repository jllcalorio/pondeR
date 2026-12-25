#' @title Plot a Generalized Linear Mixed Model Group Comparison
#'
#' @description
#' Draws a \code{\link{run_glmm}} result. \code{type = "estimates"} (default)
#' shows each unit's observed outcome (percentage of events, or count) as a
#' point, with the model-estimated value per group and its 95% confidence
#' interval. \code{type = "comparisons"} shows the odds (or rate) ratio of
#' each pairwise comparison with its 95% confidence interval on a log scale.
#'
#' @param x A \code{\link{run_glmm}} result.
#' @param y A single outcome to plot, for a result with several. Defaults to
#'   the first fitted outcome.
#' @param type \code{"estimates"} (default) or \code{"comparisons"}.
#' @param colors A character vector of two colours: the model estimates (or
#'   ratios) and the observed units. Defaults to Okabe-Ito blue and grey.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default `x_angle = NULL`: `0`, or `45` for the group names of
#'   `type = "estimates"` when together they are longer than 40 characters;
#'   `0` for the ratios of `type = "comparisons"`;
#'   `y_angle = 0`.
#'
#' @details
#' The model estimate is for a typical block and unit (random effects at
#' zero), so it can sit away from the middle of the observed points; see
#' \code{\link{run_glmm}}. In the comparisons plot, \code{*}, \code{**} and
#' \code{***} after a comparison mark adjusted \eqn{p < .05}, \eqn{.01},
#' \eqn{.001}, and comparisons involving a group with no events (or only
#' events) in every unit are left out, because their ratio is not finite;
#' the caption names them. Add titles or relabel axes with
#' \code{ggplot2::labs()}.
#'
#' @return A \code{ggplot} object, which can be modified with \pkg{ggplot2}
#'   or saved with \code{\link{save_plots}()}.
#'
#' @note
#' The input each plot needs:
#'
#' | **Plot** | **`type`** | **Input needed** |
#' |---|---|---|
#' | Unit values and group estimates | `"estimates"` | A [run_glmm()] result |
#' | Pairwise odds or rate ratios | `"comparisons"` | A [run_glmm()] result with finite ratios |
#'
#' For a result with several outcomes, \code{y} picks one.
#'
#' @references
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @seealso \code{\link{run_glmm}}
#'
#' @examplesIf requireNamespace("lme4", quietly = TRUE)
#' set.seed(1)
#' arenas <- expand.grid(condition = c("Untreated", "Blank", "Product", "Positive"),
#'                       colony = paste0("C", 1:5), stringsAsFactors = FALSE)
#' shift <- c(Untreated = 0, Blank = -0.2, Product = -1.2, Positive = -2.5)
#' arenas$inside <- rbinom(20, 20, plogis(-0.5 + shift[arenas$condition]))
#' res <- run_glmm(arenas, y = "inside", group = "condition", trials = 20, random = "colony")
#' plot_glmm(res)
#' plot_glmm(res, type = "comparisons")
#' @author John Lennon L. Calorio
#'
#' @export
plot_glmm <- function(x, y = NULL, type = c("estimates", "comparisons"),
                      colors = c("#0072B2", "grey55"),
                      theme = "nature", base_size = 11, font_family = "",
                      x_angle = NULL, y_angle = 0) {
  if (!inherits(x, "run_glmm")) stop("'x' must be a run_glmm() result.", call. = FALSE)
  type <- match.arg(type)
  if (!is.character(colors) || length(colors) < 2L)
    stop("'colors' must be a character vector of two colours.", call. = FALSE)
  pa <- x$parameters
  fitted <- x$models$Outcome[x$models$Status == "success"]
  if (is.null(y)) y <- fitted[1L]
  if (!is.character(y) || length(y) != 1L || !y %in% fitted)
    stop("'y' must name one fitted outcome: ", paste(fitted, collapse = ", "), ".", call. = FALSE)
  sizes <- .text_sizes(base_size)
  thm <- .ponder_theme(theme, sizes, font_family,
                       x_angle %||% if (type == "estimates") .cat_angle(pa$groups) else 0, y_angle)
  binom <- pa$family == "binomial"

  if (type == "comparisons") {
    d  <- x$comparisons[x$comparisons$Outcome == y, , drop = FALSE]
    ds <- x$descriptives[x$descriptives$Outcome == y, , drop = FALSE]
    sep <- if (binom) ds$Group[ds$Events == 0 | ds$Events == ds$Trials] else ds$Group[ds$Mean == 0]
    drop <- d[["Group 1"]] %in% sep | d[["Group 2"]] %in% sep
    d <- d[!drop, , drop = FALSE]
    if (!nrow(d)) stop("No comparison has a finite ratio to plot.", call. = FALSE)
    rat <- if (binom) "Odds ratio" else "Rate ratio"
    lab <- paste0(d$Comparison, ifelse(nzchar(d$Significance), paste0(" ", d$Significance), ""))
    d$lab <- factor(lab, levels = rev(lab))
    d$r  <- d[[rat]]
    d$lo <- d[["95% CI lower"]]
    d$hi <- d[["95% CI upper"]]
    return(
      ggplot2::ggplot(d, ggplot2::aes(.data$r, .data$lab)) +
        ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
        ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), colour = colors[1L],
                                linewidth = 0.8) +
        ggplot2::geom_point(colour = colors[1L], size = 2.4) +
        ggplot2::scale_x_log10() +
        ggplot2::labs(x = sprintf("%s (log scale) with 95%% CI", rat), y = NULL,
                      caption = if (any(drop))
                        sprintf("Not shown, ratio not finite (%s: %s in every unit): %s",
                                paste(sep, collapse = ", "), if (binom) "no events or only events" else "no events",
                                paste(x$comparisons$Comparison[x$comparisons$Outcome == y][drop],
                                      collapse = ", "))) +
        thm
    )
  }

  # ---- observed units with model estimates ---------------------------------------
  dd <- x$data
  n  <- if (!binom) 1 else if (is.character(pa$trials)) dd[[pa$trials]] else pa$trials %||% 1
  obs <- data.frame(Group = dd$.group, v = if (binom) 100 * dd[[y]] / n else dd[[y]])
  obs <- obs[!is.na(obs$v), , drop = FALSE]
  est <- x$estimates[x$estimates$Outcome == y, , drop = FALSE]
  est$Group <- factor(est$Group, levels = pa$groups)
  est$e <- est[[3L]]
  ggplot2::ggplot(est, ggplot2::aes(.data$Group, .data$e)) +
    ggplot2::geom_point(data = obs, ggplot2::aes(y = .data$v), colour = colors[2L], alpha = 0.8,
                        size = 1.8, position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data[["95% CI lower"]], ymax = .data[["95% CI upper"]]),
                           width = 0.15, colour = colors[1L], linewidth = 0.7) +
    ggplot2::geom_point(colour = colors[1L], size = 3) +
    ggplot2::labs(x = pa$group, y = if (binom) sprintf("%s (%%)", y) else y,
                  caption = "Small points: units. Large points and bars: model estimate with 95% CI.") +
    thm
}
