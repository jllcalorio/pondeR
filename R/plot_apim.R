#' @title Plot an Actor-Partner Interdependence Model
#'
#' @description
#' Draws the figures of Loeys et al. (2014) from a \code{\link{run_apim}}
#' result. \code{type = "effects"} shows the predicted outcome (probability,
#' expected count, or mean) against the actor's own score and against the
#' partner's score, one line per role, with 95% confidence bands.
#' \code{type = "counts"} compares the observed distribution of a count
#' outcome with the distributions expected under Poisson and negative
#' binomial models, to check for overdispersion (Atkins and Gallop, 2007;
#' Loeys et al., 2012).
#'
#' @param x A \code{\link{run_apim}} result.
#' @param y A single string naming the outcome to plot, for a result with
#'   several outcomes (such as metabolites or taxa). Defaults to the first
#'   fitted outcome.
#' @param type \code{"effects"} (default) or \code{"counts"}. \code{"counts"}
#'   needs a count outcome (\code{family = "poisson"} or \code{"negbin"}).
#' @param colors A character vector of at least two colours: one per role
#'   (the first is used for indistinguishable dyads) for \code{"effects"}, or
#'   the Poisson and negative binomial lines for \code{"counts"}. Defaults to
#'   Okabe-Ito blue and vermillion.
#' @param theme Character string. One of \code{"nature"} (default),
#'   \code{"classic"}, \code{"plos"}, \code{"minimal"}, \code{"bw"},
#'   \code{"light"}, \code{"dark"}, or \code{"gray"}.
#' @param base_size Base font size in points; every text element scales from
#'   it. Default: \code{11}, which suits a default 7 x 5 inch Quarto figure.
#' @param font_family Character. Font family. Default: \code{""} (system
#'   default).
#' @param x_angle,y_angle Angles in degrees of the x- and y-axis tick labels,
#'   e.g. `0`, `45` or `90`. Default `x_angle = NULL`: `45` when the counts plot
#'   shows more than 20 counts, else `0`; `y_angle = 0`.
#'
#' @details
#' \strong{Effects.} Each curve varies one score over its observed range and
#' holds all other scores at the grand mean, which is 0 after centring
#' (Loeys et al., 2014). The left panel shows the actor effect: a person's
#' predicted outcome against their own score. The right panel shows the
#' partner effect: a person's predicted outcome against their partner's
#' score. For distinguishable dyads the line for a role is that member's
#' outcome, so in the partner panel it reflects the other member's score. The
#' bands are pointwise 95% Wald intervals from the robust covariance matrix,
#' computed on the link scale and back-transformed (Atkins and Gallop, 2007).
#' With an \code{offset} (such as the log library size), the curves are drawn
#' at its mean. With several predictors, each gets its own pair of panels.
#'
#' \strong{Counts.} The bars are the observed number of individuals with each
#' count. The lines are the numbers expected under Poisson and negative
#' binomial regressions with the same actor and partner terms (and offset),
#' fitted under independence: the sum over individuals of each fitted
#' probability. Each count up to 20 gets its own bar, as in Loeys et al.
#' (2014, Figure 3). Larger counts, such as sequencing reads, are grouped:
#' zeros on their own, equal-width bins up to the 95th percentile, and one bar
#' for the rest (Loeys and Molenberghs, 2013, Figure 6, similarly pooled
#' counts above 10). A Poisson line that
#' misses the zeros and the long right tail indicates overdispersion, and
#' favours \code{family = "negbin"}; if the negative binomial line also misses
#' the zeros, the counts may be zero-inflated (Loeys et al., 2012).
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
#' | Actor and partner effects | `"effects"` | A [run_apim()] result |
#' | Observed and expected counts | `"counts"` | [run_apim()] with a count outcome |
#'
#' A count outcome is fitted with \code{family = "poisson"} or
#' \code{"negbin"}. For a result with several outcomes, \code{y} picks one.
#'
#' @references
#' Atkins DC, Gallop RJ (2007). Rethinking how family researchers model
#'   infrequent outcomes: a tutorial on count regression and zero-inflated
#'   models. \emph{Journal of Family Psychology}, 21(4), 726-735.
#'   \doi{10.1037/0893-3200.21.4.726}
#'
#' Loeys T, Cook W, De Smet O, Wietzker A, Buysse A (2014). The
#'   actor-partner interdependence model for categorical dyadic data: a
#'   user-friendly guide to GEE. \emph{Personal Relationships}, 21(2),
#'   225-241. \doi{10.1111/pere.12028}
#'
#' Loeys T, Moerkerke B, De Smet O, Buysse A (2012). The analysis of
#'   zero-inflated count data: beyond zero-inflated Poisson regression.
#'   \emph{British Journal of Mathematical and Statistical Psychology}, 65(1),
#'   163-180. \doi{10.1111/j.2044-8317.2011.02031.x}
#'
#' Loeys T, Molenberghs G (2013). Modeling actor and partner effects in
#'   dyadic data when outcomes are categorical. \emph{Psychological Methods},
#'   18(2), 220-236. \doi{10.1037/a0030640}
#'
#' Okabe M, Ito K (2008). \emph{Color Universal Design (CUD): How to make
#'   figures and presentations that are friendly to colorblind people}.
#'   \url{https://jfly.uni-koeln.de/color/}
#'
#' @seealso \code{\link{run_apim}}
#'
#' @examples
#' set.seed(1)
#' n <- 40
#' couples <- data.frame(
#'   couple       = rep(seq_len(n), each = 2),
#'   gender       = rep(c("Woman", "Man"), n),
#'   satisfaction = round(rnorm(2 * n, 5, 1.5), 1)
#' )
#' partner <- ave(couples$satisfaction, couples$couple, FUN = rev)
#' couples$pursuits <- rnbinom(2 * n, size = 1.2, mu = exp(0.3 + 0.2 * (partner - 5)))
#'
#' fit <- run_apim(couples, y = "pursuits", indep = "satisfaction",
#'                 dyad = "couple", role = "gender", family = "negbin")
#' plot_apim(fit)
#' plot_apim(fit, type = "counts")
#'
#' metab <- data.frame(
#'   Cortisol = 2 + 0.05 * couples$satisfaction + rnorm(2 * n, 0, 0.3),
#'   Lactate  = 3 + rnorm(2 * n, 0, 0.3)
#' )
#' res <- run_apim(metab, metadata = couples, indep = "satisfaction",
#'                 dyad = "couple", role = "gender", family = "gaussian")
#' plot_apim(res, y = "Cortisol")
#' @author John Lennon L. Calorio
#'
#' @export
plot_apim <- function(x, y = NULL, type = c("effects", "counts"),
                      colors = c("#0072B2", "#D55E00"),
                      theme = "nature", base_size = 11, font_family = "",
                      x_angle = NULL, y_angle = 0) {
  if (!inherits(x, "run_apim"))
    stop("'x' must be a run_apim() result.", call. = FALSE)
  type <- match.arg(type)
  if (!is.character(colors) || length(colors) < 2L)
    stop("'colors' must be a character vector of at least two colours.", call. = FALSE)
  fitted <- names(x$fits)
  if (is.null(y)) y <- fitted[1L]
  if (!is.character(y) || length(y) != 1L || !y %in% fitted)
    stop("'y' must name one fitted outcome, such as: ",
         paste(utils::head(fitted, 5L), collapse = ", "), ".", call. = FALSE)
  thm  <- .ponder_theme(theme, .text_sizes(base_size), font_family, x_angle, y_angle)
  pa   <- x$parameters
  d    <- x$data
  keep <- !is.na(d[[y]])                     # the rows analysed for this outcome
  A    <- as.matrix(d[keep, paste0(pa$indep, "_A"), drop = FALSE])
  P    <- as.matrix(d[keep, paste0(pa$indep, "_P"), drop = FALSE])
  g    <- if (!is.null(pa$role)) ifelse(as.character(d[[pa$role]][keep]) == pa$roles[1L], 1, -1)
  off  <- if (is.null(pa$offset)) numeric(sum(keep)) else d[[pa$offset]][keep]

  # ---- observed vs expected count distribution ---------------------------------
  if (type == "counts") {
    if (!pa$family %in% c("poisson", "negbin"))
      stop("type = \"counts\" needs a count outcome (family \"poisson\" or \"negbin\").",
           call. = FALSE)
    yv <- d[[y]][keep]
    X  <- .apim_design(A, P, g)
    mu_pois <- stats::glm.fit(X, yv, family = stats::poisson(), offset = off)$fitted.values
    nb <- suppressWarnings(MASS::glm.nb(yv ~ X - 1 + offset(off)))
    # bins [a, b): one per count up to 20; otherwise zero, equal widths up to
    # the 95th percentile, and the rest
    hi <- max(yv)
    edges <- if (hi <= 20) 0:(hi + 1) else
      c(sort(unique(c(0, 1, ceiling(pretty(c(1, stats::quantile(yv, 0.95, names = FALSE)), n = 15))))), Inf)
    lv <- vapply(seq_len(length(edges) - 1L), function(j) {
      a <- edges[j]
      b <- edges[j + 1L]
      if (is.infinite(b)) paste0(a, "+") else if (b - a == 1) as.character(a) else paste0(a, "-", b - 1)
    }, character(1))
    expect_in <- function(cdf) diff(c(0, vapply(edges[-1L] - 1, function(v) sum(cdf(v)), numeric(1))))
    observed <- data.frame(count = factor(lv, levels = lv),
                           n = tabulate(findInterval(yv, edges), length(lv)))
    expected <- data.frame(
      count = factor(rep(lv, 2L), levels = lv),
      model = factor(rep(c("Poisson", "Negative binomial"), each = length(lv)),
                     levels = c("Poisson", "Negative binomial")),
      n     = c(expect_in(function(v) stats::ppois(v, mu_pois)),
                expect_in(function(v) stats::pnbinom(v, size = nb$theta, mu = nb$fitted.values)))
    )
    p <- ggplot2::ggplot(observed, ggplot2::aes(.data$count, .data$n)) +
      ggplot2::geom_col(fill = "grey85", colour = "grey55", width = 0.8) +
      ggplot2::geom_line(data = expected, ggplot2::aes(colour = .data$model, group = .data$model),
                         linewidth = 0.8) +
      ggplot2::geom_point(data = expected, ggplot2::aes(colour = .data$model), size = 1.8) +
      ggplot2::scale_colour_manual(values = colors[1:2]) +
      ggplot2::labs(x = y, y = "Number of individuals", colour = "Expected") +
      thm
    if (hi > 20 && is.null(x_angle)) p <- p + ggplot2::theme(axis.text.x = .angle_text(45))
    return(p)
  }

  # ---- actor and partner effect curves -----------------------------------------
  K <- length(pa$indep)
  roles <- if (is.null(pa$role)) "All" else pa$roles
  mid   <- if (pa$center) numeric(K) else pa$means   # grand mean on the model scale
  shift <- if (pa$center) pa$means else numeric(K)   # back to the original scale
  inv <- switch(pa$family, binomial = stats::plogis, gaussian = identity, exp)
  b <- x$fits[[y]]$coefficients
  V <- x$fits[[y]]$vcov
  z <- stats::qnorm(0.975)
  curves <- list()
  for (k in seq_len(K)) for (eff in c("Actor", "Partner")) for (r in seq_along(roles)) {
    src <- if (eff == "Actor") A[, k] else P[, k]
    v  <- seq(min(src), max(src), length.out = 100L)
    Ag <- matrix(mid, 100L, K, byrow = TRUE)
    Pg <- Ag
    if (eff == "Actor") Ag[, k] <- v else Pg[, k] <- v
    Xg  <- .apim_design(Ag, Pg, if (!is.null(pa$role)) rep(c(1, -1)[r], 100L))
    eta <- drop(Xg %*% b) + mean(off)
    se  <- sqrt(rowSums((Xg %*% V) * Xg))
    curves[[length(curves) + 1L]] <- data.frame(
      panel = paste0(eff, " effect", if (K > 1L) paste0(": ", pa$indep[k])),
      role  = roles[r], value = v + shift[k],
      fit = inv(eta), lo = inv(eta - z * se), hi = inv(eta + z * se)
    )
  }
  cd <- do.call(rbind, curves)
  cd$panel <- factor(cd$panel, levels = unique(cd$panel))
  cd$role  <- factor(cd$role, levels = roles)
  y_lab <- switch(pa$family,
    binomial = sprintf("Predicted probability (%s = %s)", y,
                       x$models$Event[x$models$Outcome == y]),
    gaussian = sprintf("Predicted %s", y),
    sprintf("Expected %s", y)
  )
  cols <- stats::setNames(colors[seq_along(roles)], roles)

  p <- ggplot2::ggplot(cd, ggplot2::aes(.data$value, .data$fit,
                                        colour = .data$role, fill = .data$role)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~ panel, scales = "free_x") +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::labs(x = if (K == 1L) pa$indep else "Score", y = y_lab,
                  colour = pa$role, fill = pa$role) +
    thm
  if (is.null(pa$role)) p <- p + ggplot2::theme(legend.position = "none")
  p
}
