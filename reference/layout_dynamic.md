# dynamic graph layout

Create layouts for longitudinal networks.

## Usage

``` r
layout_as_dynamic(gList, weights = NA, alpha = 0.5, iter = 500, tol = 1e-04)
```

## Arguments

- gList:

  list of igraph objects. Each network must contain the same set of
  nodes.

- weights:

  possibly a numeric vector with edge weights. If this is NULL and the
  graph has a weight edge attribute, then the attribute is used. If this
  is NA then no weights are used (even if the graph has a weight
  attribute). By default, weights are ignored. See details for more.

- alpha:

  weighting of reference layout. See details.

- iter:

  number of iterations during stress optimization

- tol:

  stopping criterion for stress optimization

## Value

list of coordinates for each graph

## Details

The reference layout is calculated based on the union of all graphs. The
parameter alpha controls the influence of the reference layout. For
alpha=1, only the reference layout is used and all graphs have the same
layout. For alpha=0, the stress layout of each individual graph is used.
Values in-between interpolate between the two layouts.

Be careful when using weights. In most cases, the inverse of the edge
weights should be used to ensure that the endpoints of an edges with
higher weights are closer together (weights=1/E(g)\$weight).

## References

Brandes, U. and Indlekofer, N. and Mader, M. (2012). Visualization
methods for longitudinal social networks and stochastic actor-oriented
modeling. *Social Networks* 34 (3) 291-308

## Examples

``` r
library(igraph)
g1 <- sample_gnp(20, 0.2)
g2 <- sample_gnp(20, 0.2)
g3 <- sample_gnp(20, 0.2)

xy <- layout_as_dynamic(list(g1, g2, g3))

# layout for first network
xy[[1]]
#>             [,1]        [,2]
#>  [1,] -0.1362349  0.03366465
#>  [2,]  0.9580757 -2.02524720
#>  [3,] -1.1067388  1.71762799
#>  [4,] -1.6247527  0.09834751
#>  [5,] -0.5837200 -0.55674550
#>  [6,]  1.7248128  0.12550680
#>  [7,]  0.2344194 -0.70016754
#>  [8,] -0.7571040  0.67622346
#>  [9,]  0.7885491 -0.03416784
#> [10,]  0.1520804 -1.73662524
#> [11,] -0.3387424  1.33789014
#> [12,]  0.4042455  1.42518314
#> [13,] -0.8509656 -1.27066177
#> [14,]  0.1102660 -1.33057862
#> [15,]  1.4399541  1.35956756
#> [16,]  0.7944425  0.33507095
#> [17,]  1.2830118 -0.45693652
#> [18,] -0.5453022  2.95872073
#> [19,] -0.1369138 -0.59024816
#> [20,] -2.2145002 -0.91202062
```
