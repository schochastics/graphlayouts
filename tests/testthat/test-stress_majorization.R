test_that("it works on directed graph with 2 components, in the presence of weights", {
  adj <- matrix(
    c(
      0,
      2,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      3,
      1,
      0,
      0,
      1,
      0,
      1,
      0,
      0,
      0,
      0,
      0
    ),
    nrow = 5
  )
  g <- igraph::graph_from_adjacency_matrix(adj, weighted = TRUE)
  expect_silent(
    r <- layout_with_stress(g, weights = igraph::E(g)$weight)
  )
  expect_is(r, "matrix")
})


test_that("it works on directed connected graph", {
  g <- igraph::make_graph(~ a - +b + -+c - +d:e:f)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})


test_that("it works on undirected connected graph", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected connected weighted graph", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  igraph::E(g)$weight <- c(1, 2, 3, 4, 5)
  expect_silent(
    r <- layout_with_stress(g, weights = NULL)
  )
  expect_is(r, "matrix")
})

test_that("weights = NA ignores the weight attribute on connected graphs (#101)", {
  g <- igraph::make_graph(~ 1 - 2, 2 - 3, 3 - 4, 4 - 5, 5 - 6, 6 - 1, 1 - 4)
  igraph::E(g)$weight <- c(1, 2, 1, 3, 10, 1, 1)
  g2 <- igraph::delete_edge_attr(g, "weight")

  expect_equal(
    layout_with_stress(g, weights = NA),
    layout_with_stress(g2, weights = NA)
  )
  expect_false(isTRUE(all.equal(
    layout_with_stress(g, weights = NA),
    layout_with_stress(g, weights = NULL)
  )))
})

test_that("weights = NA ignores the weight attribute on connected graphs in 3D (#101)", {
  g <- igraph::make_graph(~ 1 - 2, 2 - 3, 3 - 4, 4 - 5, 5 - 6, 6 - 1, 1 - 4)
  igraph::E(g)$weight <- c(1, 2, 1, 3, 10, 1, 1)
  g2 <- igraph::delete_edge_attr(g, "weight")

  expect_equal(
    layout_with_stress3D(g, weights = NA),
    layout_with_stress3D(g2, weights = NA)
  )
  expect_false(isTRUE(all.equal(
    layout_with_stress3D(g, weights = NA),
    layout_with_stress3D(g, weights = NULL)
  )))
})

test_that("it works on an isolates", {
  g <- igraph::make_graph(~a)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on a graph of 5 isolates", {
  g <- igraph::make_graph(~a, b, c, d, e)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on an undirected graph of two connected dyads", {
  g <- igraph::make_graph(~ a - -b, c - -d)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})


test_that("it works on an undirected graph of two connected dyads with 5 isolates", {
  g <- igraph::make_graph(~ a - -b, c - -d, e, f, g, h, i)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})


context("Test layout_with_stress3D() on connected graphs")

test_that("that works on directed graph with 2 components, in the presence of weights", {
  adj <- matrix(
    c(
      0,
      2,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      3,
      1,
      0,
      0,
      1,
      0,
      1,
      0,
      0,
      0,
      0,
      0
    ),
    nrow = 5
  )
  g <- igraph::graph_from_adjacency_matrix(adj, weighted = TRUE)
  expect_silent(
    r <- layout_with_stress3D(g, weights = igraph::E(g)$weight)
  )
  expect_is(r, "matrix")
})

test_that("it works on directed connected graph", {
  g <- igraph::make_graph(~ a - +b + -+c - +d:e:f)
  expect_silent(
    r <- layout_with_stress3D(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected connected weighted graph", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  igraph::E(g)$weight <- c(1, 2, 3, 4, 5)
  expect_silent(
    r <- layout_with_stress3D(g, weights = NULL)
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected connected graph", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  expect_silent(
    r <- layout_with_stress3D(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected disconnected graph", {
  g <- igraph::make_full_graph(5) + igraph::make_full_graph(5)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})

context("layout_with_stress3D() works on disconnected graphs")

test_that("it works on an isolate", {
  g <- igraph::make_graph(~a)
  expect_silent(
    r <- layout_with_stress(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on a graph of 5 isolates", {
  g <- igraph::make_graph(~a, b, c, d, e)
  expect_silent(
    r <- layout_with_stress3D(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on an undirected graph of two connected dyads", {
  g <- igraph::make_graph(~ a - -b, c - -d)
  expect_silent(
    r <- layout_with_stress3D(g)
  )
  expect_is(r, "matrix")
})


test_that("it works on an undirected graph of two connected dyads with 5 isolates", {
  g <- igraph::make_graph(~ a - -b, c - -d, e, f, g, h, i)
  expect_silent(
    r <- layout_with_stress3D(g)
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected disconnected graph", {
  g <- igraph::make_full_graph(5) + igraph::make_full_graph(5)
  expect_silent(
    r <- layout_with_stress3D(g)
  )
  expect_is(r, "matrix")
})

context("Test layout_with_focus() on connected graphs")

test_that("it works on undirected connected graphs", {
  g <- igraph::make_star(5, mode = "undirected", center = 1)
  expect_error(layout_with_focus(g))
  expect_silent(
    r <- layout_with_focus(g, v = 1)$xy
  )
  expect_is(r, "matrix")
})


test_that("it fails for disconnected graphs", {
  expect_error(layout_with_focus(igraph::make_empty_graph(n = 10, directed = FALSE)))
})

context("Test layout_with_centrality() on connected graphs")

test_that("it works on undirected connected graphs", {
  g <- igraph::make_star(5, mode = "undirected", center = 1)
  expect_error(layout_with_centrality(g))
  expect_silent(
    r <- layout_with_centrality(g, cent = igraph::degree(g))
  )
  expect_is(r, "matrix")
})


test_that("it fails for disconnected graphs", {
  expect_error(layout_with_centrality(igraph::make_empty_graph(
    n = 10,
    directed = FALSE
  )))
})

context("Test layout_with_constrained_stress()")


test_that("it works on undirected connected graph", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  expect_error(layout_with_constrained_stress(g))
  expect_silent(
    r <- layout_with_constrained_stress(g, coord = rep(1, 6))
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected disconnected graph", {
  g <- igraph::make_full_graph(5) + igraph::make_full_graph(5)
  fix <- rep(c(1, 2), each = 5)
  expect_silent(
    r <- layout_with_constrained_stress(g, coord = fix)
  )
  expect_is(r, "matrix")
  expect_true(all(r[, 1] == fix))
})


context("Test layout_with_constrained_stress3D() on connected graphs")
test_that("it works on undirected connected graph", {
  g <- igraph::make_graph(~ a - -b - -c - -d:e:f)
  expect_error(layout_with_constrained_stress3D(g))
  expect_silent(
    r <- layout_with_constrained_stress3D(g, coord = rep(1, 6))
  )
  expect_is(r, "matrix")
})

test_that("it works on undirected disconnected graph", {
  g <- igraph::make_full_graph(5) + igraph::make_full_graph(5)
  fix <- rep(c(1, 2), each = 5)
  expect_silent(
    r <- layout_with_constrained_stress3D(g, coord = fix)
  )
  expect_is(r, "matrix")
  expect_true(all(r[, 1] == fix))
})

context("Test layout_with_*_grouped()")
test_that("grouped layouts work", {
  g <- igraph::make_full_graph(10)
  grp <- rep(c(1, 2), each = 5)
  expect_is(layout_with_focus_group(g, v = 1, grp), "matrix")

  g <- igraph::make_star(10)
  grp <- rep(c(1, 2), each = 5)
  expect_is(
    layout_with_centrality_group(g, cent = igraph::degree(g), grp),
    "matrix"
  )
})

test_that("test errors in stress layouts", {
  expect_error(layout_with_stress(5))
  expect_error(layout_with_constrained_stress(5))
  expect_error(layout_with_stress3D(5))
  expect_error(layout_with_focus(5))

  expect_error(layout_with_focus(igraph::make_full_graph(5)))
  expect_error(layout_with_centrality(igraph::make_full_graph(5)))

  expect_error(layout_with_constrained_stress(
    igraph::make_full_graph(5),
    fixdim = "z"
  ))
  expect_error(layout_with_constrained_stress(
    igraph::make_full_graph(5),
    fixdim = "x"
  ))

  expect_error(layout_with_focus_group(igraph::make_full_graph(5)))
  expect_error(layout_with_centrality_group(igraph::make_full_graph(5)))
  expect_error(layout_with_focus_group(igraph::make_full_graph(5), v = 2))
  expect_error(layout_with_centrality_group(
    igraph::make_full_graph(5),
    cent = igraph::degree(g)
  ))
})

test_that("layout_with_fixed_nodes works", {
  set.seed(12)
  g <- sample_bipartite_gnp(10, 5, 0.5)
  fxy <- cbind(c(rep(0, 10), rep(1, 5)), NA)
  expect_silent(
    r <- layout_with_fixed_coords(g, fxy)
  )
  expect_is(r, "matrix")
  expect_error(layout_with_fixed_coords(g))
  expect_warning(layout_with_fixed_coords(g, matrix(1, 15, 2)))
  expect_error(layout_with_fixed_coords(g, matrix(1, 12, 2)))
})

test_that("layout_with_fixed_coords keeps fixed coordinates and moves free ones", {
  set.seed(1)
  g <- igraph::sample_gnp(20, 0.3)
  coords <- matrix(NA_real_, 20, 2)
  coords[1:3, ] <- cbind(c(0, 5, 10), 0)
  xy <- layout_with_fixed_coords(g, coords)
  expect_equal(xy[1:3, ], coords[1:3, ])
  expect_true(all(xy[4:20, ] != 0))
})

test_that("constrained stress keeps the fixed dimension", {
  g <- igraph::make_ring(10)
  coord <- rep(1:5, 2)
  expect_equal(layout_with_constrained_stress(g, coord, fixdim = "y")[, 2], coord)
  expect_equal(layout_with_constrained_stress3D(g, coord, fixdim = "z")[, 3], coord)
})

test_that("zero edge weights give an informative error", {
  g <- igraph::make_ring(5)
  expect_error(layout_with_stress(g, weights = c(0, 1, 1, 1, 1)), "positive")
})

test_that("two-node graphs do not warn", {
  g <- igraph::make_graph(~ 1 - 2)
  expect_silent(layout_with_stress(g))
  expect_silent(xyz <- layout_with_stress3D(g))
  expect_equal(dim(xyz), c(2, 3))
})

test_that("stress_radii puts nodes on their radii at t = 1", {
  g <- igraph::make_ring(8)
  D <- igraph::distances(g)
  W <- .stress_weights(D)
  set.seed(1)
  x <- matrix(rnorm(16), 8, 2)
  r <- 1:8
  xr <- stress_radii(x, W, D, r, tseq = 1)
  expect_equal(sqrt(rowSums(xr^2)), r)
})

test_that("stress_major does not increase stress", {
  set.seed(3)
  g <- igraph::sample_pa(100, 2, directed = FALSE)
  D <- igraph::distances(g)
  W <- .stress_weights(D)
  x0 <- matrix(runif(200), 100, 2)
  expect_lt(stress(stress_major(x0, W, D, 500, 1e-4), W, D), stress(x0, W, D))
})
