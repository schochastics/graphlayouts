test_that("backbone layout works", {
  testthat::skip_if_not_installed("oaqc")
  xy <- layout_as_backbone(igraph::make_full_graph(10))
  expect_is(xy$xy, "matrix")
  expect_type(xy$backbone, "integer")
  expect_error(layout_as_backbone(5))
  expect_error(layout_as_backbone(igraph::make_empty_graph(5)))
  expect_error(layout_as_backbone(igraph::graph_from_adjacency_matrix(
    matrix(c(0, 2, 2, 0), 2, 2),
    weighted = NULL,
    mode = "undirected"
  )))
  expect_error(layout_as_backbone(igraph::make_full_graph(5, directed = TRUE)))
  expect_warning(layout_as_backbone(
    igraph::make_full_graph(5) + igraph::make_full_graph(5)
  ))
})

test_that("max-prefix jaccard reweighting includes top-ranked neighbours", {
  # explicit 0-based edge list: igraph versions differ in formula edge order
  el <- matrix(c(0L, 1L, 0L, 2L, 1L, 2L, 0L, 3L, 1L, 4L), ncol = 2, byrow = TRUE)
  w <- reweighting(el, c(5, 4, 4, 1, 1), 5L)
  expect_equal(w, c(1 / 3, 1 / 2, 1 / 2, 0, 0))
})

test_that("backbone layout validates keep", {
  testthat::skip_if_not_installed("oaqc")
  g <- igraph::make_full_graph(10)
  expect_error(layout_as_backbone(g, keep = 0))
  expect_error(layout_as_backbone(g, keep = 1.5))
})
