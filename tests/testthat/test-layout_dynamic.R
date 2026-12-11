test_that("layout_dynamic works", {
  library(igraph)
  expect_error(layout_as_dynamic(3))
  expect_error(layout_as_dynamic(list(
    igraph::make_full_graph(3),
    igraph::make_full_graph(5)
  )))
  expect_is(
    layout_as_dynamic(list(igraph::make_full_graph(5), igraph::make_full_graph(5))),
    "list"
  )
  expect_no_error(layout_as_dynamic(list(igraph::make_full_graph(3))))
  expect_error(layout_as_dynamic(igraph::make_full_graph(3)))
})
