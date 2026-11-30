test_that("draw_circle and annotate_circle use non-deprecated aesthetics (#103)", {
  testthat::skip_if_not_installed("ggplot2")
  # turn any lifecycle deprecation (e.g. ggplot2::aes_()) into an error
  old <- options(lifecycle_verbosity = "error")
  on.exit(options(old), add = TRUE)

  expect_no_error(circ <- draw_circle(use = "cent"))
  expect_no_error(draw_circle(use = "focus", max.circle = 3))
  expect_no_error(annot <- annotate_circle(1:10, format = "", pos = "bottom"))
  expect_equal(all.vars(circ$mapping$group), "grp")
  expect_equal(all.vars(annot$mapping$label), "val")

  g <- igraph::make_star(10, mode = "undirected")
  xy <- layout_with_centrality(g, igraph::degree(g))
  p <- ggplot2::ggplot(
    data.frame(x = xy[, 1], y = xy[, 2]),
    ggplot2::aes(x = !!quote(x), y = !!quote(y))
  ) +
    draw_circle(use = "cent") +
    annotate_circle(igraph::degree(g), format = "", pos = "bottom")
  expect_no_error(ggplot2::ggplot_build(p))
})
