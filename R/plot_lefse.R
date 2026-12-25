#' Plot the LDA scores of a LEfSe analysis
#'
#' Draws the discriminative features found by \code{\link{run_lefse}} as
#' horizontal bars of their LDA score, coloured by the class in which each
#' feature is most abundant: the standard LEfSe plot (Segata et al., 2011).
#' With two classes, the bars of the first class point left; with more, the
#' bars are grouped by class.
#'
#' @param x A \code{\link{run_lefse}} result.
#' @param top Maximum number of features to show (those with the largest LDA
#'   scores), or \code{NULL} (default) for all.
#' @param colors Colours of the classes, in the order of their levels.
#'   Default: the Okabe-Ito palette.
#' @param theme Character string specifying the ggplot2 theme. One of
#'   \code{"nature"} (default), \code{"classic"}, \code{"plos"},
#'   \code{"minimal"}, \code{"bw"}, \code{"light"}, \code{"dark"}, or
#'   \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}.
#' @param font_family Character string. Font family for all text elements.
#'   Default: \code{""} (the graphics device's default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels.
#'   Default: \code{0}.
#' @return A \code{ggplot2} object.
#' @note
#' Input needed:
#'
#' | **Input** | **Form needed** |
#' |---|---|
#' | `x` | A [run_lefse()] result |
#' | Features | At least one discriminative feature (rows in `x$summary_table`) |
#'
#' @references
#' Segata N, Izard J, Waldron L, et al. (2011). Metagenomic biomarker
#'   discovery and explanation. \emph{Genome Biology}, 12(6), R60.
#'   \doi{10.1186/gb-2011-12-6-r60}
#' @seealso \code{\link{run_lefse}}
#' @examples
#' set.seed(1)
#' x <- as.data.frame(matrix(rpois(40 * 6, 20), 40,
#'                           dimnames = list(NULL, paste0("taxon", 1:6))))
#' meta <- data.frame(Group = rep(c("Control", "Case"), each = 20))
#' x$taxon1[meta$Group == "Case"] <- x$taxon1[meta$Group == "Case"] + 30
#' x$taxon2[meta$Group == "Control"] <- x$taxon2[meta$Group == "Control"] + 20
#' res <- run_lefse(x / rowSums(x) * 1e6, meta, class = "Group")
#' plot_lefse(res)
#' @export
plot_lefse <- function(x, top = NULL, colors = NULL, theme = "nature", base_size = 11,
                       font_family = "", x_angle = 0, y_angle = 0) {
  if (!inherits(x, "run_lefse"))
    stop("'x' must be a run_lefse() result.", call. = FALSE)
  d <- x$summary_table
  if (!NROW(d))
    stop("There are no discriminative features to plot.", call. = FALSE)
  if (!is.null(top)) {
    if (!is.numeric(top) || length(top) != 1L || is.na(top) || top < 1)
      stop("'top' must be a single positive number or NULL.", call. = FALSE)
    d <- d[seq_len(min(top, nrow(d))), , drop = FALSE]
  }
  cls  <- x$parameters$classes
  cols <- .group_colors(cls, colors)
  two  <- length(cls) == 2L
  cl   <- match(d[["Enriched in"]], cls)
  d$score <- d[["LDA score"]] * if (two) ifelse(cl == 1L, -1, 1) else 1
  # Bottom to top: by class, then by score
  d <- d[order(if (two) d$score else -cl, d$score), , drop = FALSE]
  d$Feature <- factor(d$Feature, levels = unique(d$Feature))
  d[["Enriched in"]] <- factor(d[["Enriched in"]], levels = cls)

  ggplot2::ggplot(d, ggplot2::aes(.data$score, .data$Feature, fill = .data[["Enriched in"]])) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = cols, name = x$parameters$class) +
    ggplot2::scale_x_continuous(labels = function(v) format(abs(v), trim = TRUE),
                                expand = ggplot2::expansion(mult = c(0.02, 0.05))) +
    ggplot2::labs(x = "LDA score (log10)", y = NULL) +
    .ponder_theme(theme, .text_sizes(base_size), font_family, x_angle, y_angle) +
    ggplot2::theme(legend.position = "top")
}
