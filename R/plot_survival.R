#' @title Plot Kaplan-Meier Curves and Hazard Ratios
#'
#' @description
#' Draws a \code{\link{run_survival}} result. \code{type = "km"} (default)
#' shows the Kaplan-Meier curve of each group, with censored units marked
#' \code{+} and the log-rank p-value in the caption. \code{type = "forest"}
#' shows the hazard ratios with 95% confidence intervals on a log scale.
#'
#' @param x A \code{\link{run_survival}} result.
#' @param type \code{"km"} (default) or \code{"forest"}.
#' @param colors Optional character vector of colours, one per group (in the
#'   order of \code{x$parameters$groups}). Defaults to the Okabe-Ito palette.
#'   The forest plot uses the first.
#' @param pval Logical. If \code{TRUE} (default), prints the log-rank p-value
#'   on the Kaplan-Meier plot.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default: `0` (both axes show numbers).
#'
#' @details
#' The curves step down at each event; groups are told apart by line type as
#' well as colour. The forest plot leaves out comparisons with a group that
#' had no events, whose hazard ratio is 0 or infinite (the caption names
#' them), and marks adjusted log-rank \eqn{p < .05}, \eqn{.01}, \eqn{.001}
#' with \code{*}, \code{**}, \code{***}. Add titles or relabel axes with
#' \code{ggplot2::labs()}, e.g. \code{labs(y = "Barrier not yet crossed")}.
#'
#' @return A \code{ggplot} object, which can be modified with \pkg{ggplot2}
#'   or saved with \code{\link{save_plots}()}.
#'
#' @note
#' The input each plot needs:
#'
#' | **Plot** | **`type`** | **Input needed** |
#' |---|---|---|
#' | Kaplan-Meier curves | `"km"` | A [run_survival()] result |
#' | Hazard ratios | `"forest"` | A [run_survival()] result with finite hazard ratios |
#'
#' @references
#' Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete
#'   observations. \emph{Journal of the American Statistical Association},
#'   53(282), 457-481. \doi{10.1080/01621459.1958.10501452}
#'
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @seealso \code{\link{run_survival}}
#'
#' @examplesIf requireNamespace("survival", quietly = TRUE)
#' set.seed(3)
#' arenas <- expand.grid(condition = c("Untreated", "Blank", "Product"),
#'                       colony = paste0("C", 1:5), stringsAsFactors = FALSE)
#' t <- round(rexp(15, c(Untreated = 0.5, Blank = 0.3, Product = 0.02)[arenas$condition]), 1)
#' arenas$latency <- pmin(t, 120)
#' arenas$crossed <- as.integer(t <= 120)
#' res <- run_survival(arenas, time = "latency", event = "crossed", group = "condition",
#'                     ref = "Blank")
#' plot_survival(res)
#' plot_survival(res, type = "forest")
#' @author John Lennon L. Calorio
#'
#' @export
plot_survival <- function(x, type = c("km", "forest"), colors = NULL, pval = TRUE,
                          theme = "nature", base_size = 11, font_family = "",
                          x_angle = 0, y_angle = 0) {
  if (!inherits(x, "run_survival")) stop("'x' must be a run_survival() result.", call. = FALSE)
  type <- match.arg(type)
  if (!isTRUE(pval) && !isFALSE(pval)) stop("'pval' must be TRUE or FALSE.", call. = FALSE)
  pa <- x$parameters
  lv <- pa$groups
  cols  <- .group_colors(lv, colors)
  sizes <- .text_sizes(base_size)
  thm   <- .ponder_theme(theme, sizes, font_family, x_angle, y_angle)

  if (type == "forest") {
    d <- x$hazard_ratios
    none <- x$km$Group[x$km$Events == 0]
    drop <- d[["Group 1"]] %in% none | d[["Group 2"]] %in% none
    d <- d[!drop, , drop = FALSE]
    if (!nrow(d)) stop("No comparison has a finite hazard ratio to plot.", call. = FALSE)
    lab <- paste0(d$Comparison, ifelse(nzchar(d$Significance), paste0(" ", d$Significance), ""))
    d$lab <- factor(lab, levels = rev(lab))
    return(
      ggplot2::ggplot(d, ggplot2::aes(.data[["Hazard ratio"]], .data$lab)) +
        ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
        ggplot2::geom_linerange(ggplot2::aes(xmin = .data[["95% CI lower"]], xmax = .data[["95% CI upper"]]),
                                colour = cols[[1L]], linewidth = 0.8) +
        ggplot2::geom_point(colour = cols[[1L]], size = 2.4) +
        ggplot2::scale_x_log10() +
        ggplot2::labs(x = "Hazard ratio (log scale) with 95% CI", y = NULL,
                      caption = if (any(drop)) sprintf("Not shown, no events in %s: %s",
                                                        paste(none, collapse = ", "),
                                                        paste(x$hazard_ratios$Comparison[drop], collapse = ", "))) +
        thm
    )
  }

  cv <- x$curves
  cens <- cv[cv$n.censor > 0, , drop = FALSE]
  ltys <- stats::setNames(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash",
                            "solid", "dashed")[seq_along(lv)], lv)
  p <- ggplot2::ggplot(cv, ggplot2::aes(.data$time, .data$surv, colour = .data$Group,
                                        linetype = .data$Group)) +
    ggplot2::geom_step(linewidth = 0.7) +
    ggplot2::geom_point(data = cens, shape = 3, size = 2.2, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_linetype_manual(values = ltys) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = pa$time, y = "Event-free probability", colour = pa$group, linetype = pa$group) +
    thm
  # in the caption, where it cannot cover a curve (curves often run along the top)
  if (pval) p <- p + ggplot2::labs(caption = paste0(x$logrank$Test, ": ", .p_eq(x$logrank[["p-value"]])))
  p
}
