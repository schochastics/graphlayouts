# stress plus edge crossings (SPX) layout

Stress majorization with an additional penalty for edge crossings
("Stress-Plus-X" with X = crossings). Starting from a stress layout,
crossing edges are pushed apart while keeping the stress low.

## Usage

``` r
layout_with_spx(
  g,
  weights = NA,
  crossing_weight = 2,
  iter = 500,
  tol = 1e-04,
  mds = TRUE,
  bbox = 30
)

layout_igraph_spx(
  g,
  weights = NA,
  crossing_weight = 2,
  iter = 500,
  tol = 1e-04,
  mds = TRUE,
  bbox = 30,
  circular
)
```

## Arguments

- g:

  igraph object

- weights:

  possibly a numeric vector with edge weights. If this is NULL and the
  graph has a weight edge attribute, then the attribute is used. If this
  is NA then no weights are used (even if the graph has a weight
  attribute). By default, weights are ignored. See details for more.

- crossing_weight:

  weight of the crossing penalty relative to stress. Larger values
  remove more crossings at the cost of a higher stress. See details.

- iter:

  number of iterations during stress and crossing optimization

- tol:

  stopping criterion for stress optimization

- mds:

  should an MDS layout be used as initial layout (default: TRUE)

- bbox:

  width of layout. Only relevant to determine the placement of
  disconnected graphs

- circular:

  not used

## Value

matrix of xy coordinates

## Details

For every pair of crossing edges, the optimal separating line (in the
sense of Devkota et al. 2019) is computed, and the endpoints that lie on
its wrong side are pushed across. The penalty enters the stress
majorization update as an additional force, so no step size has to be
tuned. Since a resolved crossing no longer contributes to the penalty,
the layout can oscillate around it; the layout with the fewest crossings
(and among those the lowest stress) seen during the optimization is
returned.

Checking all pairs of edges for crossings takes \\O(m^2)\\ time per
iteration, so the layout is intended for graphs with up to a few hundred
edges.

Be careful when using weights. In most cases, the inverse of the edge
weights should be used to ensure that the endpoints of an edges with
higher weights are closer together (weights=1/E(g)\$weight).

The layout_igraph\_\* function should not be used directly. It is only
used as an argument for plotting with 'igraph'. With 'ggraph', use the
coordinates via the manual layout (see examples).

## References

Devkota, S., Ahmed, R., De Luca, F., Isaacs, K. E., & Kobourov, S.
(2019). Stress-Plus-X (SPX) Graph Layout. *In International Symposium on
Graph Drawing and Network Visualization*. Springer.

## See also

[layout_stress](https://schochastics.github.io/graphlayouts/reference/layout_stress.md)

## Examples

``` r
library(igraph)
g <- make_graph("Zachary")
xy <- layout_with_spx(g)

if (FALSE) { # \dontrun{
library(ggraph)
ggraph(g, layout = "manual", x = xy[, 1], y = xy[, 2]) +
    geom_edge_link0(edge_colour = "grey66") +
    geom_node_point(shape = 21, fill = "grey25", size = 3) +
    theme_graph()
} # }
```
