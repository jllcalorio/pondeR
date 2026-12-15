test_that("plot_scree keeps the variance and cumulative labels of PC1 apart", {
  skip_if_not_installed("ggrepel")
  pca <- run_pca(scale(iris[, 1:4]), iris["Species"], group = "Species", verbose = FALSE)
  lab_y <- function(p) {
    b <- ggplot2::ggplot_build(p)
    txt <- vapply(b$plot$layers, function(l) inherits(l$geom, c("GeomTextRepel", "GeomText")), TRUE)
    lapply(b$data[txt], function(d) d$y[d$x == 1])
  }
  # Both shown: at PC1 the two values are equal, so the variance label goes
  # below the point and the cumulative one above
  y <- lab_y(plot_scree(pca))
  expect_length(y, 2)
  expect_lt(y[[1]], pca$variance_explained[1])
  expect_gt(y[[2]], pca$variance_explained[1])
  # Either one alone: one label layer, above its point
  expect_gt(lab_y(plot_scree(pca, show_cumulative = FALSE))[[1]], pca$variance_explained[1])
  expect_length(lab_y(plot_scree(pca, show_values = FALSE)), 1)
})
