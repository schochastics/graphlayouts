# sparse stress graph layout

stress majorization for larger graphs based on a set of pivot nodes.

## Usage

``` r
layout_with_sparse_stress(
  g,
  pivots,
  weights = NA,
  iter = 500,
  tol = 1e-04,
  bbox = 30
)

layout_igraph_sparse_stress(
  g,
  pivots,
  weights = NA,
  iter = 500,
  tol = 1e-04,
  circular
)
```

## Arguments

- g:

  igraph object

- pivots:

  number of pivots

- weights:

  possibly a numeric vector with edge weights. If this is NULL and the
  graph has a weight edge attribute, then the attribute is used. If this
  is NA then no weights are used (even if the graph has a weight
  attribute). By default, weights are ignored. See details for more.

- iter:

  maximum number of iterations during stress optimization

- tol:

  stopping criterion for stress optimization

- bbox:

  width of layout. Only relevant to determine the placement of
  disconnected graphs

- circular:

  not used

## Value

matrix of xy coordinates

## Details

Weights are interpreted as edge lengths: an edge with weight w is drawn
with length close to w, and distances to pivots are weighted shortest
paths. In most cases, the inverse of the edge weights should be used to
ensure that the endpoints of an edges with higher weights are closer
together (weights=1/E(g)\$weight).

Pivots are sampled with a fixed seed, so the layout is reproducible.
Disconnected graphs are laid out per component (with at most `pivots`
pivots each) and the components are arranged next to each other.

The layout_igraph\_\* function should not be used directly. It is only
used as an argument for plotting with 'igraph'. 'ggraph' natively
supports the layout.

## References

Ortmann, M. and Klimenta, M. and Brandes, U. (2016). A Sparse Stress
Model. https://arxiv.org/pdf/1608.08909.pdf

## Author

David Schoch

## Examples

``` r
if (FALSE) { # \dontrun{
library(igraph)
library(ggraph)

g <- sample_gnp(1000, 0.005)

ggraph(g, layout = "sparse_stress", pivots = 100) +
    geom_edge_link0(edge_colour = "grey66") +
    geom_node_point(shape = 21, fill = "grey25", size = 5) +
    theme_graph()
} # }
```
