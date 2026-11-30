#' pivot MDS graph layout
#'
#' @name layout_pmds
#' @description similar to \link[igraph]{layout_with_mds} but uses only a small set of pivots for MDS. Considerably faster than MDS and thus applicable for larger graphs.
#' @param g igraph object
#' @param pivots number of pivots
#' @param D precomputed distances from pivots to all nodes (if available, default: NULL). Requires a connected graph.
#' @param dim dimensionality of layout (defaults to 2)
#' @param bbox width of layout. Only relevant to determine the placement of disconnected graphs
#' @param weights possibly a numeric vector with edge weights. If this is NULL and the graph has a weight edge attribute, then the attribute is used. If this is NA then no weights are used (even if the graph has a weight attribute). By default, weights are ignored. See details for more.
#' @details Be careful when using weights. In most cases, the inverse of the edge weights should be used to ensure that the endpoints of an edges with higher weights are closer together (weights=1/E(g)$weight)
#'
#' Pivots are sampled with a fixed seed, so the layout is reproducible. Disconnected graphs are laid out per component (with at most `pivots` pivots each) and the components are arranged next to each other.
#'
#' The layout_igraph_* function should not be used directly. It is only used as an argument for plotting with 'igraph'.
#' 'ggraph' natively supports the layout.
#' @author David Schoch
#' @return matrix of coordinates
#' @references Brandes, U. and Pich, C. (2006). Eigensolver Methods for Progressive Multidimensional Scaling of Large Data. In *International Symposium on Graph Drawing* (pp. 42-53). Springer
#' @examples
#' \dontrun{
#' library(igraph)
#' library(ggraph)
#'
#' g <- sample_gnp(1000, 0.01)
#'
#' xy <- layout_with_pmds(g, pivots = 100)
#' }
#' @export
layout_with_pmds <- function(
  g,
  pivots,
  weights = NA,
  D = NULL,
  dim = 2,
  bbox = 30
) {
  ensure_igraph(g)

  if (missing(pivots) && is.null(D)) {
    stop('argument "pivots" is missing, with no default.')
  }
  if (!missing(pivots)) {
    if (pivots > igraph::vcount(g)) {
      stop('"pivots" must be less than the number of nodes in the graph.')
    }
  }
  if (!is.null(D)) {
    ensure_connected(g)
    return(.pmds(D, dim))
  }
  .layout_by_component(g, weights, bbox, dim, function(sg, w) {
    n <- igraph::vcount(sg)
    pivs <- .sample_pivots(n, min(pivots, n))
    .pmds(t(igraph::distances(sg, v = pivs, weights = w)), dim)
  })
}

# classical MDS from the n x k distances to k pivots (Brandes & Pich 2006)
.pmds <- function(D, dim) {
  D2 <- D^2
  C <- D2 - outer(rowMeans(D2), colMeans(D2), "+") + mean(D2)
  C %*% svd(C, nu = 0, nv = dim)$v
}

# pivots are sampled with a fixed seed so layouts are reproducible; the
# caller's RNG state is restored
.sample_pivots <- function(n, k) {
  oldseed <- get_seed()
  set.seed(42)
  on.exit(restore_seed(oldseed))
  sample(n, k)
}

# Apply `FUN(subgraph, weights)` to each weak component and pack the
# component layouts with `.component_mover()`. Components with one or two
# nodes are placed directly.
.layout_by_component <- function(g, weights, bbox, dim, FUN) {
  comps <- igraph::components(g, "weak")
  if (comps$no == 1) {
    return(FUN(g, weights))
  }
  per_edge <- !is.null(weights) && !all(is.na(weights))
  if (per_edge) {
    igraph::edge_attr(g, "_weight") <- weights
  }
  lg <- lapply(seq_len(comps$no), function(i) {
    sg <- igraph::induced_subgraph(g, which(comps$membership == i))
    n <- igraph::vcount(sg)
    if (n <= 2) {
      return(rbind(rep(0, dim), c(1, rep(0, dim - 1)))[seq_len(n), , drop = FALSE])
    }
    FUN(sg, if (per_edge) igraph::edge_attr(sg, "_weight") else weights)
  })
  lg <- .component_mover(lapply(lg, mv_to_null), order(comps$csize), bbox)
  xy <- do.call(rbind, lg)
  xy[order(order(comps$membership)), , drop = FALSE]
}


#' sparse stress graph layout
#'
#' @name layout_sparse_stress
#' @description stress majorization for larger graphs based on a set of pivot nodes.
#' @param g igraph object
#' @param pivots number of pivots
#' @param weights possibly a numeric vector with edge weights. If this is NULL and the graph has a weight edge attribute, then the attribute is used. If this is NA then no weights are used (even if the graph has a weight attribute). By default, weights are ignored. See details for more.
#' @param iter maximum number of iterations during stress optimization
#' @param tol stopping criterion for stress optimization
#' @param bbox width of layout. Only relevant to determine the placement of disconnected graphs
#' @details Weights are interpreted as edge lengths: an edge with weight w is drawn with length close to w, and distances to pivots are weighted shortest paths. In most cases, the inverse of the edge weights should be used to ensure that the endpoints of an edges with higher weights are closer together (weights=1/E(g)$weight).
#'
#' Pivots are sampled with a fixed seed, so the layout is reproducible. Disconnected graphs are laid out per component (with at most `pivots` pivots each) and the components are arranged next to each other.
#'
#' The layout_igraph_* function should not be used directly. It is only used as an argument for plotting with 'igraph'.
#' 'ggraph' natively supports the layout.
#' @author David Schoch
#' @return matrix of xy coordinates
#' @references Ortmann, M. and Klimenta, M. and Brandes, U. (2016). A Sparse Stress Model. https://arxiv.org/pdf/1608.08909.pdf
#' @examples
#' \dontrun{
#' library(igraph)
#' library(ggraph)
#'
#' g <- sample_gnp(1000, 0.005)
#'
#' ggraph(g, layout = "sparse_stress", pivots = 100) +
#'     geom_edge_link0(edge_colour = "grey66") +
#'     geom_node_point(shape = 21, fill = "grey25", size = 5) +
#'     theme_graph()
#' }
#' @export

layout_with_sparse_stress <- function(
  g,
  pivots,
  weights = NA,
  iter = 500,
  tol = 0.0001,
  bbox = 30
) {
  ensure_igraph(g)
  if (missing(pivots)) {
    stop('argument "pivots" is missing, with no default.')
  }
  if (pivots > igraph::vcount(g)) {
    stop('"pivots" must be less than the number of nodes in the graph.')
  }
  .layout_by_component(g, weights, bbox, 2, function(sg, w) {
    len <- .edge_lengths(sg, w)
    prep <- .sparse_prepare(sg, min(pivots, igraph::vcount(sg)), len)
    el <- igraph::as_edgelist(sg, names = FALSE) - 1L
    storage.mode(el) <- "integer"
    xy <- sparseStress(prep$y, prep$D, prep$RpL, prep$pivs, el, len, iter, tol)
    sweep(xy, 2, colMeans(xy))
  })
}

# Resolve `weights` (NA: ignore, NULL: "weight" edge attribute, or a numeric
# vector) into edge lengths.
.edge_lengths <- function(g, weights) {
  if (is.null(weights)) {
    weights <- igraph::edge_attr(g, "weight")
  }
  if (is.null(weights) || all(is.na(weights))) {
    return(rep(1, igraph::ecount(g)))
  }
  if (
    length(weights) != igraph::ecount(g) ||
      anyNA(weights) ||
      any(weights <= 0)
  ) {
    stop("weights must be positive numbers, one per edge.", call. = FALSE)
  }
  as.numeric(weights)
}

.sparse_prepare <- function(g, pivots, len) {
  pivs <- .sample_pivots(igraph::vcount(g), pivots)

  # unit lengths: BFS (weights = NA) is much faster than Dijkstra
  dist_w <- if (all(len == 1)) NA else len
  D <- t(igraph::distances(g, v = pivs, weights = dist_w))
  Rp <- max.col(-D, ties.method = "first")
  y <- .pmds(D, 2)

  # rescale so that the summed edge lengths match the layout
  el <- igraph::as_edgelist(g, names = FALSE)
  norm1 <- sum(sqrt(
    (y[el[, 1], 1] - y[el[, 2], 1])^2 + (y[el[, 1], 2] - y[el[, 2], 2])^2
  ))
  y <- y * (sum(len) / norm1)

  RpL <- lapply(seq_along(pivs), function(x) which(Rp == x) - 1L)
  list(RpL = RpL, pivs = pivs - 1L, y = y, D = D)
}
