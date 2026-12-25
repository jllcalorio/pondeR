#' @title Plot Correlations Compared Between Two Groups
#'
#' @description
#' Draws a \code{\link{run_correldiff}} result. \code{type = "scatter"}
#' (default) shows each variable pair as a scatter plot coloured by group,
#' with a least-squares line and 95% confidence band per group, and Cohen's q
#' with its p-value above the panel. \code{type = "forest"} shows the
#' correlation of every pair in each group with its 95% confidence interval,
#' which compares many pairs at once.
#'
#' @param x A \code{\link{run_correldiff}} result.
#' @param pairs The pairs to draw: row numbers of \code{x$comparisons}, or
#'   labels such as \code{"wt vs mpg"} (\code{Variable 1} vs
#'   \code{Variable 2}). Default \code{NULL} draws every pair.
#' @param type \code{"scatter"} (default) or \code{"forest"}.
#' @param colors A character vector of two colours, one per group. Defaults
#'   to Okabe-Ito blue and vermillion.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default: `0` (the pair names are on the y axis).
#'
#' @details
#' In the scatter plot, lines that differ in slope suggest different
#' correlations, but the slope also depends on the spread of each variable:
#' judge the difference by Cohen's q, which compares the correlations
#' themselves. The p-value is the adjusted one when several pairs were
#' compared. With Spearman's rho, the lines are still least-squares fits,
#' drawn for orientation. In the forest plot, \code{*}, \code{**} and
#' \code{***} after a pair mark a significant difference
#' (\eqn{p < .05}, \eqn{.01}, \eqn{.001}).
#'
#' Add titles or relabel axes with \code{ggplot2::labs()}.
#'
#' @return A \code{ggplot} object, which can be modified with \pkg{ggplot2}
#'   or saved with \code{\link{save_plots}()}.
#'
#' @note
#' The input each plot needs:
#'
#' | **Plot** | **`type`** | **Input needed** |
#' |---|---|---|
#' | Scatter plot per pair | `"scatter"` | A [run_correldiff()] result; `pairs` picks the pairs |
#' | Correlations of all pairs | `"forest"` | A [run_correldiff()] result |
#'
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral
#'   Sciences} (2nd ed.). Lawrence Erlbaum Associates.
#'
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @seealso \code{\link{run_correldiff}}
#'
#' @examples
#' d <- mtcars
#' d$am <- factor(d$am, labels = c("automatic", "manual"))
#' res <- run_correldiff(d, y = c("wt", "hp", "qsec"), z = "mpg", group = "am")
#' plot_correldiff(res)
#' plot_correldiff(res, pairs = "wt vs mpg")
#' plot_correldiff(res, type = "forest")
#' @author John Lennon L. Calorio
#'
#' @export
plot_correldiff <- function(x, pairs = NULL, type = c("scatter", "forest"),
                            colors = c("#0072B2", "#D55E00"),
                            theme = "nature", base_size = 11, font_family = "",
                            x_angle = 0, y_angle = 0) {
  if (!inherits(x, "run_correldiff"))
    stop("'x' must be a run_correldiff() result.", call. = FALSE)
  type <- match.arg(type)
  if (!is.character(colors) || length(colors) < 2L)
    stop("'colors' must be a character vector of two colours.", call. = FALSE)
  cmp <- x$comparisons
  pa  <- x$parameters
  lab <- paste(cmp[["Variable 1"]], "vs", cmp[["Variable 2"]])
  idx <- if (is.null(pairs)) seq_len(nrow(cmp)) else if (is.character(pairs)) match(pairs, lab) else pairs
  if (!length(idx) || anyNA(idx) || !is.numeric(idx) || any(idx < 1 | idx > nrow(cmp)))
    stop(sprintf("'pairs' must be row numbers of x$comparisons or labels such as \"%s\".", lab[1L]),
         call. = FALSE)
  sizes <- .text_sizes(base_size)
  thm   <- .ponder_theme(theme, sizes, font_family, x_angle, y_angle)
  cols  <- stats::setNames(colors[1:2], pa$groups)
  sym   <- if (pa$method == "pearson") "r" else "rho"

  if (type == "forest") {
    d <- x$correlations
    d$pair <- paste(d[["Variable 1"]], "vs", d[["Variable 2"]])
    d <- d[d$pair %in% lab[idx], , drop = FALSE]
    ylab <- paste0(lab, ifelse(nzchar(cmp$Significance), paste0(" ", cmp$Significance), ""))
    d$pair  <- factor(ylab[match(d$pair, lab)], levels = rev(ylab[idx]))
    # reversed levels: after the flip the first group is drawn on top
    d$Group <- factor(d$Group, levels = rev(pa$groups))
    names(d)[names(d) %in% c("95% CI lower", "95% CI upper")] <- c("lo", "hi")
    pd <- ggplot2::position_dodge(width = 0.5)
    # drawn vertically and flipped, so the dodge separates the groups
    return(
      ggplot2::ggplot(d, ggplot2::aes(.data$pair, .data$Correlation, colour = .data$Group)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
        ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), position = pd,
                                linewidth = 0.8) +
        ggplot2::geom_point(position = pd, size = 2.4) +
        ggplot2::scale_colour_manual(values = cols, breaks = pa$groups) +
        ggplot2::coord_flip() +
        ggplot2::labs(x = NULL, y = sprintf("Correlation (%s) with 95%% CI", sym), colour = pa$group) +
        thm + ggplot2::theme(legend.position = "bottom")
    )
  }

  # ---- scatter: one panel per pair, q and p above it --------------------------
  p_col <- if ("Adjusted p-value" %in% names(cmp)) "Adjusted p-value" else "p-value"
  # short lines, so the panel strips stay readable side by side
  note  <- sprintf("q = %.2f, %s\n%s = %s", cmp[["Cohen's q"]], cmp$Magnitude,
                   if (p_col == "p-value") "p" else "adjusted p",
                   vapply(cmp[[p_col]], .fmt_pval, character(1)))
  d <- x$data
  sd <- do.call(rbind, lapply(idx, function(i) data.frame(
    pair = paste0(lab[i], "\n", note[i]), vx = d[[cmp[["Variable 1"]][i]]],
    vy = d[[cmp[["Variable 2"]][i]]], group = d$.group)))
  sd <- sd[stats::complete.cases(sd), , drop = FALSE]
  sd$pair <- factor(sd$pair, levels = unique(sd$pair))
  p <- ggplot2::ggplot(sd, ggplot2::aes(.data$vx, .data$vy, colour = .data$group, fill = .data$group)) +
    ggplot2::geom_point(alpha = 0.7, size = 1.6) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, alpha = 0.15, linewidth = 0.8) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::labs(colour = pa$group, fill = pa$group) +
    thm + ggplot2::theme(legend.position = "bottom")
  if (length(idx) == 1L)
    return(p + ggplot2::labs(x = cmp[["Variable 1"]][idx], y = cmp[["Variable 2"]][idx],
                             subtitle = sub("\n", "; ", note[idx], fixed = TRUE)))
  p + ggplot2::facet_wrap(~ pair, scales = "free") +
    ggplot2::labs(x = "Variable 1", y = "Variable 2")
}
