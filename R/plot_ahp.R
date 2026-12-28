#' @title Plot an Analytic Hierarchy Process
#'
#' @description
#' Draws the figures of an ordinary or fuzzy AHP from a \code{\link{run_ahp}}
#' result: the criterion weights, the ranking of the alternatives, the
#' sensitivity analysis, the consistency and agreement of the respondents, and
#' the fuzzy weights.
#'
#' @param x A \code{\link{run_ahp}} result.
#' @param type What to plot:
#'   \itemize{
#'     \item \code{"weights"} (default): the weights of the lowest-level criteria,
#'       largest first.
#'     \item \code{"alternatives"}: the score of each alternative, split by the
#'       criteria that it comes from.
#'     \item \code{"sensitivity"}: how the scores change as the weight of one
#'       criterion moves from 0 to 1.
#'     \item \code{"simulation"}: the spread of the weights and scores when the
#'       judgments are moved at random. Needs \code{sensitivity = TRUE} in
#'       \code{\link{run_ahp}}.
#'     \item \code{"consistency"}: the consistency ratio of every comparison set
#'       and respondent, against the largest acceptable value.
#'     \item \code{"respondents"}: the weights of each respondent around those of
#'       the group.
#'     \item \code{"fuzzy"}: the fuzzy weights as triangles.
#'   }
#' @param show What to show, for three of the types. \code{"sensitivity"}: the
#'   names of one or more criteria, one panel each (default: the top-level
#'   criteria). \code{"respondents"} and \code{"fuzzy"}: one comparison set,
#'   either \code{"Criteria"} (default) or the criterion whose subcriteria or
#'   alternatives were compared.
#' @param colors A character vector of at least two colours. The first is used
#'   where one colour is enough; \code{"consistency"} marks sets that are too
#'   inconsistent with the second. Criteria and alternatives take them in order,
#'   and if there are more of them than colours, the smallest are drawn in grey
#'   as "Other". Defaults to the Okabe-Ito colours.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. \code{0}, \code{45} or \code{90}. Default: \code{0} (numbers on the x
#'   axis, names on the y axis).
#'
#' @details
#' \strong{Weights and alternatives.} With subcriteria, bars are coloured by the
#' top-level criterion. The parts of an alternative's bar add up to its score:
#' each is the weight of a criterion times the priority of the alternative under
#' it. The multiplicative synthesis has no such parts, so its bars are plain.
#'
#' \strong{Sensitivity.} The dashed line is the current weight. Where two lines
#' cross, the two alternatives swap ranks. The other weights keep their
#' proportions as the weight changes (Triantaphyllou and Sanchez, 1997).
#'
#' \strong{Simulation.} Points are the weights and scores of the analysis, and
#' lines span the middle 95\% of the simulated values.
#'
#' \strong{Consistency and respondents.} Each point is one respondent, always at
#' the same height within a row. In \code{"consistency"}, up to three respondents
#' per comparison set are named, those furthest above the largest acceptable
#' ratio. Respondents left out by \code{exclude_inconsistent = TRUE} are not
#' shown by \code{"respondents"}.
#'
#' \strong{Fuzzy weights.} Each triangle runs from the lower to the upper limit
#' and peaks at the middle value. The point is the single-number weight used in
#' the ranking. For \code{method = "extent"} the triangles are the synthetic
#' extents (Chang, 1996), from which the weights are derived by comparing them: a
#' criterion whose triangle does not reach that of a larger one gets a weight of
#' 0. Those weights are on another scale, so no points are drawn.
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
#' | Criterion weights | `"weights"` | A [run_ahp()] result |
#' | Ranking of the alternatives | `"alternatives"` | [run_ahp()] with `alternatives` |
#' | Scores as one weight changes | `"sensitivity"` | [run_ahp()] with `alternatives` |
#' | Spread under random changes | `"simulation"` | [run_ahp()] with `sensitivity = TRUE` |
#' | Consistency ratios | `"consistency"` | A [run_ahp()] result |
#' | Respondents against the group | `"respondents"` | [run_ahp()] with two or more respondents |
#' | Fuzzy weights | `"fuzzy"` | [run_ahp()] with a fuzzy `method` other than `"fpp"` or `"lfpp"` |
#'
#' @references
#' Chang DY (1996). Applications of the extent analysis method on fuzzy AHP.
#'   \emph{European Journal of Operational Research}, 95(3), 649-655.
#'   \doi{10.1016/0377-2217(95)00300-2}
#'
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' Triantaphyllou E, Sanchez A (1997). A sensitivity analysis approach for some
#'   deterministic multi-criteria decision-making methods. \emph{Decision
#'   Sciences}, 28(1), 151-194. \doi{10.1111/j.1540-5915.1997.tb01306.x}
#'
#' @seealso \code{\link{run_ahp}}
#'
#' @examples
#' experts <- data.frame(
#'   `Impact vs Cost`          = c(3, 5, 2, -2, 4),
#'   `Impact vs Acceptability` = c(5, 7, 3, 2, 5),
#'   `Cost vs Acceptability`   = c(2, 2, 2, 3, 1),
#'   check.names = FALSE
#' )
#' scores <- data.frame(
#'   Strategy      = c("Vaccine", "Larvicide", "Clean-up"),
#'   Impact        = c(85, 40, 45),
#'   Cost          = c(20, 60, 85),
#'   Acceptability = c(55, 60, 90)
#' )
#' res <- run_ahp(experts, alternatives = scores, fuzzy = TRUE, method = "geometric",
#'                sensitivity = TRUE, n_sim = 100, seed = 1)
#' plot_ahp(res)
#' plot_ahp(res, type = "alternatives")
#' plot_ahp(res, type = "sensitivity")
#' plot_ahp(res, type = "sensitivity", show = "Cost")
#' plot_ahp(res, type = "simulation")
#' plot_ahp(res, type = "consistency")
#' plot_ahp(res, type = "respondents")
#' plot_ahp(res, type = "fuzzy")
#'
#' @author John Lennon L. Calorio
#'
#' @export
plot_ahp <- function(x, type = c("weights", "alternatives", "sensitivity", "simulation",
                                 "consistency", "respondents", "fuzzy"),
                     show = NULL,
                     colors = c("#0072B2", "#D55E00", "#009E73", "#56B4E9",
                                "#E69F00", "#CC79A7", "#F0E442", "#000000"),
                     theme = "nature", base_size = 11, font_family = "",
                     x_angle = 0, y_angle = 0) {
  if (!inherits(x, "run_ahp"))
    stop("'x' must be a run_ahp() result.", call. = FALSE)
  type <- match.arg(type)
  if (!is.character(colors) || length(colors) < 2L)
    stop("'colors' must be a character vector of at least two colours.", call. = FALSE)
  sizes  <- .text_sizes(base_size)
  thm    <- .ponder_theme(theme, sizes, font_family, x_angle, y_angle)
  pa     <- x$parameters
  h      <- pa$hierarchy
  global <- stats::setNames(x$weights[["Global weight"]] %||% x$weights[["Weight"]], h$name)
  leaves <- setdiff(h$name, h$parent)

  # ---- shared pieces ---------------------------------------------------------------
  wrap <- function(s) vapply(as.character(s), function(v) paste(strwrap(v, 24), collapse = "\n"), character(1),
                             USE.NAMES = FALSE)
  bars <- function(p, labels) p +
    ggplot2::geom_text(data = labels, ggplot2::aes(.data$value, .data$item, label = sprintf("%.3f", .data$value)),
                       inherit.aes = FALSE, hjust = -0.15, size = .pt_to_mm(sizes$label), family = font_family) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
    ggplot2::scale_y_discrete(labels = wrap) +
    ggplot2::coord_cartesian(clip = "off") +
    thm
  # Rows are numbered, so that respondents can be spread out within a row
  rows_scale <- function(labels, add = 0.6) ggplot2::scale_y_continuous(
    breaks = seq_along(labels), labels = wrap(labels), expand = ggplot2::expansion(add = add))
  lane <- function(n) 0.6 * (seq_len(n) / (n + 1) - 0.5)
  # one comparison set that has what the plot needs
  pick <- function(what, need) {
    sets <- names(x$comparisons)[!vapply(x$comparisons, function(s) is.null(s[[what]]), logical(1))]
    if (!length(sets)) stop("type = \"", type, "\" needs ", need, ".", call. = FALSE)
    s <- show %||% sets[1L]
    if (!is.character(s) || length(s) != 1L || !s %in% sets)
      stop("'show' must be one of: ", paste(sets, collapse = ", "), ".", call. = FALSE)
    s
  }

  # ---- weights -------------------------------------------------------------------
  if (type == "weights") {
    top <- .ahp_top(h)
    fill <- .ahp_palette(global[h$level == 1L], colors)
    d <- data.frame(item = leaves, value = global[leaves], group = fill$group[top[leaves]])
    d$item <- stats::reorder(d$item, d$value)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$value, .data$item))
    p <- if (max(h$level) == 1L) p + ggplot2::geom_col(fill = colors[1L], width = 0.6) else
      p + ggplot2::geom_col(ggplot2::aes(fill = .data$group), width = 0.6) +
        ggplot2::scale_fill_manual("Criterion", values = fill$colors, labels = wrap)
    return(bars(p, d) + ggplot2::labs(x = if (max(h$level) == 1L) "Weight" else "Global weight", y = NULL))
  }

  # ---- alternatives and their sensitivity -------------------------------------------
  if (type %in% c("alternatives", "sensitivity")) {
    if (is.null(x$alternatives))
      stop("type = \"", type, "\" needs alternatives in run_ahp().", call. = FALSE)
    P <- as.matrix(x$priorities[-1L])
    rownames(P) <- x$priorities$Alternative
    res <- c(list(local = stats::setNames(x$weights[["Local weight"]] %||% x$weights[["Weight"]], h$name),
                  global = global), .ahp_synthesis(P, global[leaves], pa$synthesis))
  }
  if (type == "alternatives") {
    total <- data.frame(item = stats::reorder(rownames(P), res$score), value = res$score)
    p <- ggplot2::ggplot(total, ggplot2::aes(.data$value, .data$item))
    if (pa$synthesis == "multiplicative") {
      p <- p + ggplot2::geom_col(fill = colors[1L], width = 0.6)
    } else {
      fill  <- .ahp_palette(global[h$level == 1L], colors)
      parts <- sweep(res$U, 2L, global[leaves], "*") / sum(res$raw)
      d <- as.data.frame(as.table(rowsum(t(parts), fill$group[.ahp_top(h)[leaves]], reorder = FALSE)))
      names(d) <- c("group", "item", "value")
      d$group <- factor(d$group, levels(fill$group))
      d$item  <- factor(d$item, levels(total$item))
      p <- p + ggplot2::geom_col(ggplot2::aes(fill = .data$group), d, width = 0.6, colour = "white", linewidth = 0.5,
                                 position = ggplot2::position_stack(reverse = TRUE)) +
        ggplot2::scale_fill_manual("Criterion", values = fill$colors, labels = wrap)
    }
    return(bars(p, total) + ggplot2::labs(x = "Score", y = NULL))
  }
  if (type == "sensitivity") {
    path <- .ahp_paths(h, h$parent[1L], res, leaves)
    show <- show %||% h$name[h$level == 1L]
    if (!is.character(show) || !length(show) || !all(show %in% h$name))
      stop("'show' must name criteria, such as: ", paste(head(h$name, 5L), collapse = ", "), ".", call. = FALSE)
    show <- unique(show[path$w[show] < 1])
    if (!length(show))
      stop("This weight cannot be varied, since every other weight is 0.", call. = FALSE)
    at <- seq(0, 1, by = 0.01)
    d <- do.call(rbind, lapply(show, function(k) {
      s <- outer(path$own[, k], at) + outer(path$rest[, k], 1 - at)
      if (pa$synthesis == "multiplicative") s <- exp(s)
      data.frame(criterion = k, item = rownames(P), weight = rep(at, each = nrow(P)),
                 score = c(sweep(s, 2L, colSums(s), "/")))
    }))
    line <- .ahp_palette(res$score, colors)
    d$group <- line$group[d$item]
    d$criterion <- factor(d$criterion, show)
    now <- data.frame(criterion = factor(show, show), weight = path$w[show])
    return(ggplot2::ggplot(d, ggplot2::aes(.data$weight, .data$score, colour = .data$group, group = .data$item)) +
      ggplot2::geom_vline(data = now, ggplot2::aes(xintercept = .data$weight), linetype = "dashed", colour = "grey40") +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::facet_wrap(~ criterion, labeller = ggplot2::label_wrap_gen(22)) +
      ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
      ggplot2::scale_colour_manual("Alternative", values = line$colors, labels = wrap) +
      ggplot2::labs(x = "Weight of the criterion", y = "Score") +
      thm)
  }

  # ---- simulated judgments --------------------------------------------------------------
  if (type == "simulation") {
    d <- x$sensitivity$simulation
    if (is.null(d)) stop("type = \"simulation\" needs run_ahp(..., sensitivity = TRUE).", call. = FALSE)
    d$panel <- factor(ifelse(d$Type == "Criterion", "Criteria", "Alternatives"), c("Criteria", "Alternatives"))
    d$Item  <- factor(d$Item, unique(d$Item[order(d$Estimate)]))
    return(ggplot2::ggplot(d, ggplot2::aes(.data$Estimate, .data$Item)) +
      ggplot2::geom_pointrange(ggplot2::aes(xmin = .data[["95% lower"]], xmax = .data[["95% upper"]]),
                               colour = colors[1L], size = 0.5, linewidth = 0.8) +
      ggplot2::facet_grid(ggplot2::vars(.data$panel), scales = "free_y", space = "free_y") +
      ggplot2::scale_y_discrete(labels = wrap) +
      ggplot2::labs(x = "Weight or score, with the middle 95% of the simulations", y = NULL) +
      thm)
  }

  # ---- consistency ------------------------------------------------------------------------
  if (type == "consistency") {
    d    <- x$consistency
    sets <- rev(unique(d$Comparison))
    d$who  <- d$Respondent %||% rep("", nrow(d))
    d$kind <- factor(ifelse(d$who == "Group", "Group", "Respondent"), c("Respondent", "Group"))
    each   <- setdiff(unique(d$who), "Group")
    d$y    <- match(d$Comparison, sets) + ifelse(d$who == "Group", 0, lane(length(each))[match(d$who, each)])
    status <- c("Acceptable", "Too inconsistent")
    d$status <- factor(status[1L + (d$CR > pa$cr_max)], status)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$CR, .data$y)) +
      ggplot2::geom_vline(xintercept = pa$cr_max, linetype = "dashed", colour = "grey40") +
      ggplot2::geom_point(ggplot2::aes(fill = .data$status, shape = .data$kind, size = .data$kind), colour = "white") +
      ggplot2::scale_fill_manual("Consistency", values = stats::setNames(colors[1:2], status),
                                 guide = ggplot2::guide_legend(override.aes = list(shape = 21, size = 3))) +
      ggplot2::scale_shape_manual("Judgments of", values = c(Respondent = 21, Group = 23),
                                  guide = ggplot2::guide_legend(override.aes = list(fill = "grey50"))) +
      ggplot2::scale_size_manual("Judgments of", values = c(Respondent = 2.6, Group = 4)) +
      rows_scale(sets) +
      ggplot2::expand_limits(x = 0) +
      ggplot2::labs(x = sprintf("Consistency ratio (acceptable up to %s)", format(pa$cr_max)), y = NULL) +
      thm
    if (is.null(d$Respondent)) return(p + ggplot2::guides(shape = "none", size = "none"))
    r <- d[d$kind == "Respondent", ]
    place   <- stats::ave(-r$CR, r$Comparison, FUN = function(v) rank(v, ties.method = "first"))
    r$label <- ifelse(r$status == status[2L] & place <= 3, r$who, "")   # empty labels keep names off the other points
    return(p + ggrepel::geom_text_repel(data = r, ggplot2::aes(label = .data$label), seed = 1, max.overlaps = Inf,
                                        size = .pt_to_mm(sizes$label), family = font_family))
  }

  # ---- each respondent against the group -----------------------------------------------------
  if (type == "respondents") {
    s <- x$comparisons[[pick("individual", "judgments from more than one respondent")]]
    W <- s$individual
    items <- names(sort(s$weights))
    kinds <- c("Respondent", "Group")
    d <- data.frame(weight = c(W), y = match(rownames(W), items) + rep(lane(ncol(W)), each = nrow(W)),
                    kind = factor(kinds[1L], kinds))
    g <- data.frame(weight = s$weights[items], y = seq_along(items), kind = factor(kinds[2L], kinds))
    return(ggplot2::ggplot(d, ggplot2::aes(.data$weight, .data$y, colour = .data$kind)) +
      ggplot2::geom_segment(data = g, ggplot2::aes(xend = .data$weight, y = .data$y - 0.36, yend = .data$y + 0.36),
                            linewidth = 1.2, key_glyph = "vline") +
      ggplot2::geom_point(size = 2, alpha = 0.7, key_glyph = "point") +
      ggplot2::scale_colour_manual(values = stats::setNames(c("grey55", colors[1L]), kinds), drop = FALSE) +
      rows_scale(items) +
      ggplot2::expand_limits(x = 0) +
      ggplot2::labs(x = "Weight", y = NULL, colour = "Weights of") +
      thm)
  }

  # ---- fuzzy weights ---------------------------------------------------------------------------
  s <- x$comparisons[[pick("fuzzy", "fuzzy weights, from a fuzzy method other than \"fpp\" or \"lfpp\"")]]
  items <- names(sort(s$weights))
  n <- length(items)
  d <- data.frame(item = rep(items, 3L), weight = c(s$fuzzy[items, ]),
                  y = seq_len(n) + rep(c(0, 0.75, 0), each = n))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$weight, .data$y)) +
    ggplot2::geom_polygon(ggplot2::aes(group = .data$item), fill = colors[1L], alpha = 0.25,
                          colour = colors[1L], linewidth = 0.6) +
    rows_scale(items, 0.3) +
    ggplot2::labs(x = if (pa$method == "extent") "Synthetic extent" else "Fuzzy weight", y = NULL) +
    thm
  if (pa$method == "extent") return(p)             # its weights are on another scale
  g <- data.frame(weight = s$weights[items], y = seq_len(n), kind = "Single-number weight")
  p + ggplot2::geom_point(data = g, ggplot2::aes(shape = .data$kind), size = 2.4, colour = colors[2L]) +
    ggplot2::labs(shape = NULL)
}


# ---- internal helpers ---------------------------------------------------------------

# Top-level criterion that every criterion belongs to.
.ahp_top <- function(h) {
  top <- stats::setNames(h$name, h$name)
  while (any(deep <- h$level[match(top, h$name)] > 1L))
    top[deep] <- h$parent[match(top[deep], h$name)]
  top
}

# One colour per item, in the given order. If there are more items than colours,
# the ones with the smallest values share grey as "Other".
.ahp_palette <- function(value, colors) {
  keep <- if (length(value) <= length(colors)) names(value) else
    names(value)[rank(-value, ties.method = "first") < length(colors)]
  group <- ifelse(names(value) %in% keep, names(value), "Other")
  cols  <- stats::setNames(c(colors[seq_along(keep)], "grey70"), c(keep, "Other"))
  list(group = stats::setNames(factor(group, names(cols)), names(value)), colors = cols)
}
