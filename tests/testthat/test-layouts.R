test_that("igraph function calls work", {
  testthat::skip_if_not_installed("oaqc")
  g <- igraph::make_full_graph(10, FALSE)
  igraph::V(g)$lvl <- rep(c(1, 2), each = 5)
  expect_no_error(layout_igraph_centrality(g, cent = igraph::degree(g)))
  expect_no_error(layout_igraph_constrained_stress(
    g,
    fixdim = "x",
    coord = rep(1, 10)
  ))
  expect_no_error(layout_igraph_eigen(g))
  expect_no_error(layout_igraph_focus(g, v = 1))
  expect_no_error(layout_igraph_multilevel(g))
  expect_no_error(layout_igraph_pmds(g, pivots = 5))
  expect_no_error(layout_igraph_sparse_stress(g, pivots = 5))
  expect_no_error(layout_igraph_stress(g))
  expect_no_error(layout_igraph_backbone(g))
})

test_that("layout_igraph_* work on graphs without vertex attributes", {
  g <- igraph::make_ring(10)
  grp <- rep(1:2, each = 5)
  coords <- cbind(c(0, rep(NA, 9)), NA)
  tables <- list(
    layout_igraph_stress(g),
    layout_igraph_spx(g),
    layout_igraph_focus(g, v = 1),
    layout_igraph_centrality(g, cent = 1:10),
    layout_igraph_constrained_stress(g, fixdim = "x", coord = rep(1, 10)),
    layout_igraph_eigen(g),
    layout_igraph_pmds(g, pivots = 5),
    layout_igraph_sparse_stress(g, pivots = 5),
    layout_igraph_focus_group(g, v = 1, group = grp),
    layout_igraph_centrality_group(g, cent = 1:10, group = grp),
    layout_igraph_fixed_coords(g, coords = coords),
    layout_igraph_tree_unrooted(igraph::make_tree(10, 2, mode = "undirected"))
  )
  if (requireNamespace("oaqc", quietly = TRUE)) {
    tables <- c(tables, list(layout_igraph_backbone(igraph::make_full_graph(10))))
  }
  for (nodes in tables) {
    expect_equal(names(nodes), c("x", "y", "circular"))
    expect_equal(nrow(nodes), 10)
  }
})

test_that("layout_igraph_* keep vertex attributes that do not clash", {
  g <- igraph::make_ring(5)
  igraph::V(g)$name <- letters[1:5]
  igraph::V(g)$x <- 1:5
  nodes <- layout_igraph_stress(g)
  expect_equal(names(nodes), c("x", "y", "circular", "name"))
  expect_equal(nodes$name, letters[1:5])
  expect_false(isTRUE(all.equal(nodes$x, 1:5)))
})
