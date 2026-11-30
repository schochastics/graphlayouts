test_that("layout_with_pmds works", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  expect_is(layout_with_pmds(g, 5), "matrix")
  expect_equal(ncol(layout_with_pmds(g, 5, dim = 3)), 3)
  expect_error(layout_with_pmds(g))
  expect_error(layout_with_pmds(g, 10))
  expect_error(layout_with_pmds(1))
  expect_no_error(layout_with_pmds(g, pivots = 5, weights = rep(4, 5)))

  g <- igraph::make_full_graph(10) + igraph::make_full_graph(10)
  expect_error(layout_with_pmds(g, D = matrix(1, 20, 2)))
})

test_that("layout_with_sparse_stress works", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  expect_is(layout_with_sparse_stress(g, 5), "matrix")
  expect_error(layout_with_sparse_stress(g))
  expect_error(layout_with_sparse_stress(g, 10))
  expect_error(layout_with_sparse_stress(1))

})


test_that("large graph layouts handle disconnected graphs", {
  g <- igraph::disjoint_union(
    igraph::make_ring(30),
    igraph::make_full_graph(5),
    igraph::make_graph(c(1, 2), directed = FALSE),
    igraph::make_empty_graph(1, directed = FALSE)
  )
  for (xy in list(layout_with_pmds(g, 10), layout_with_sparse_stress(g, 10))) {
    expect_equal(dim(xy), c(igraph::vcount(g), 2))
    expect_true(all(is.finite(xy)))
  }
  expect_equal(ncol(layout_with_pmds(g, 10, dim = 3)), 3)
})

test_that("large graph layouts are reproducible and keep the RNG state", {
  set.seed(1)
  g <- igraph::sample_gnp(200, 0.05)
  g <- igraph::induced_subgraph(g, igraph::components(g)$membership == 1)
  set.seed(5)
  a <- layout_with_sparse_stress(g, 20)
  r1 <- runif(1)
  set.seed(5)
  b <- layout_with_sparse_stress(g, 20)
  r2 <- runif(1)
  expect_equal(a, b)
  expect_equal(r1, r2)
  expect_equal(layout_with_pmds(g, 20), layout_with_pmds(g, 20))
})

test_that("sparse stress converges before the iteration limit", {
  g <- igraph::make_lattice(c(30, 30))
  xy_tol <- layout_with_sparse_stress(g, 30)
  xy_max <- layout_with_sparse_stress(g, 30, tol = 0)
  D <- igraph::distances(g)
  W <- 1 / D^2
  diag(W) <- 0
  expect_lt(stress(xy_tol, W, D) / stress(xy_max, W, D), 1.01)
  expect_equal(colMeans(xy_tol), c(0, 0))
})


test_that("sparse stress uses edge weights as lengths", {
  g <- igraph::make_ring(4, circular = FALSE)
  len <- c(1, 3, 1)
  xy <- layout_with_sparse_stress(g, pivots = 4, weights = len)
  el <- igraph::as_edgelist(g, names = FALSE)
  drawn <- sqrt(rowSums((xy[el[, 1], ] - xy[el[, 2], ])^2))
  expect_equal(drawn, len, tolerance = 1e-3)

  # NULL uses the weight attribute, NA ignores it
  igraph::E(g)$weight <- len
  expect_equal(layout_with_sparse_stress(g, 4, weights = NULL), xy)
  expect_equal(
    layout_with_sparse_stress(g, 4, weights = NA),
    layout_with_sparse_stress(igraph::delete_edge_attr(g, "weight"), 4)
  )
})

test_that("weighted sparse stress works on disconnected graphs", {
  g <- igraph::disjoint_union(
    igraph::make_ring(4, circular = FALSE),
    igraph::make_ring(3, circular = FALSE)
  )
  len <- c(1, 3, 1, 2, 2)
  xy <- layout_with_sparse_stress(g, pivots = 4, weights = len)
  el <- igraph::as_edgelist(g, names = FALSE)
  drawn <- sqrt(rowSums((xy[el[, 1], ] - xy[el[, 2], ])^2))
  expect_equal(drawn, len, tolerance = 1e-3)
})

test_that("sparse stress rejects invalid weights", {
  g <- igraph::make_ring(10)
  expect_error(layout_with_sparse_stress(g, 5, weights = c(0, rep(1, 9))), "positive")
  expect_error(layout_with_sparse_stress(g, 5, weights = c(-1, rep(1, 9))), "positive")
  expect_error(layout_with_sparse_stress(g, 5, weights = rep(1, 3)), "one per edge")
})
