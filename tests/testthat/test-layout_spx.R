el0 <- function(g) {
  el <- igraph::as_edgelist(g, names = FALSE) - 1L
  storage.mode(el) <- "integer"
  el
}

test_that("count_crossings counts proper crossings only", {
  # two crossing diagonals of a square, plus edges sharing endpoints
  xy <- rbind(c(0, 0), c(1, 1), c(0, 1), c(1, 0))
  el <- matrix(c(0L, 1L, 2L, 3L, 0L, 2L), ncol = 2, byrow = TRUE)
  expect_equal(count_crossings(xy, el), 1)
  expect_equal(count_crossings(xy, el[c(1, 3), ]), 0)
})

test_that("layout_with_spx reduces crossings without hurting stress much", {
  g <- igraph::make_graph("Zachary")
  D <- igraph::distances(g)
  W <- .stress_weights(D)
  x_stress <- layout_with_stress(g)
  x_spx <- layout_with_spx(g)
  expect_equal(dim(x_spx), c(igraph::vcount(g), 2))
  expect_lt(count_crossings(x_spx, el0(g)), count_crossings(x_stress, el0(g)))
  expect_lt(stress(x_spx, W, D) / stress(x_stress, W, D), 1.25)
})

test_that("layout_with_spx finds the optimum for K5 and keeps planar drawings", {
  g <- igraph::make_full_graph(5)
  expect_equal(count_crossings(layout_with_spx(g), el0(g)), 1)
  g <- igraph::make_lattice(c(6, 6))
  expect_equal(count_crossings(layout_with_spx(g), el0(g)), 0)
})

test_that("crossing_weight = 0 gives the stress layout", {
  g <- igraph::make_graph("Zachary")
  expect_equal(layout_with_spx(g, crossing_weight = 0), layout_with_stress(g))
})

test_that("layout_with_spx handles weights, disconnected graphs and errors", {
  g <- igraph::make_graph("Zachary")
  w <- seq_len(igraph::ecount(g)) %% 3 + 1
  expect_false(isTRUE(all.equal(
    layout_with_spx(g, weights = w),
    layout_with_spx(g)
  )))
  igraph::E(g)$weight <- w
  expect_equal(layout_with_spx(g, weights = NULL), layout_with_spx(g, weights = w))

  g2 <- igraph::disjoint_union(
    igraph::make_full_graph(5),
    igraph::make_ring(10),
    igraph::make_empty_graph(1, directed = FALSE)
  )
  xy <- layout_with_spx(g2)
  expect_equal(dim(xy), c(16, 2))
  expect_true(all(is.finite(xy)))

  expect_error(layout_with_spx(g, crossing_weight = -1))
  expect_error(layout_with_spx(1))
})

test_that("layout_with_spx is reproducible and keeps the RNG state", {
  g <- igraph::make_graph("Zachary")
  set.seed(3)
  a <- layout_with_spx(g)
  r1 <- runif(1)
  set.seed(3)
  b <- layout_with_spx(g)
  r2 <- runif(1)
  expect_equal(a, b)
  expect_equal(r1, r2)
})
