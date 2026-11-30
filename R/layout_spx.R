#' stress plus edge crossings (SPX) layout
#'
#' @name layout_spx
#' @description Stress majorization with an additional penalty for edge
#' crossings ("Stress-Plus-X" with X = crossings). Starting from a stress
#' layout, crossing edges are pushed apart while keeping the stress low.
#' @param g igraph object
#' @param weights possibly a numeric vector with edge weights. If this is NULL and the graph has a weight edge attribute, then the attribute is used. If this is NA then no weights are used (even if the graph has a weight attribute). By default, weights are ignored. See details for more.
#' @param crossing_weight weight of the crossing penalty relative to stress. Larger values remove more crossings at the cost of a higher stress. See details.
#' @param iter number of iterations during stress and crossing optimization
#' @param tol stopping criterion for stress optimization
#' @param mds should an MDS layout be used as initial layout (default: TRUE)
#' @param bbox width of layout. Only relevant to determine the placement of disconnected graphs
#' @details For every pair of crossing edges, the optimal separating line (in
#' the sense of Devkota et al. 2019) is computed, and the endpoints that lie
#' on its wrong side are pushed across. The penalty enters the stress
#' majorization update as an additional force, so no step size has to be
#' tuned. Since a resolved crossing no longer contributes to the penalty, the
#' layout can oscillate around it; the layout with the fewest crossings (and
#' among those the lowest stress) seen during the optimization is returned.
#'
#' Checking all pairs of edges for crossings takes \eqn{O(m^2)} time per
#' iteration, so the layout is intended for graphs with up to a few hundred
#' edges.
#'
#' Be careful when using weights. In most cases, the inverse of the edge weights should be used to ensure that the endpoints of an edges with higher weights are closer together (weights=1/E(g)$weight).
#'
#' The layout_igraph_* function should not be used directly. It is only used as an argument for plotting with 'igraph'.
#' With 'ggraph', use the coordinates via the manual layout (see examples).
#' @return matrix of xy coordinates
#' @seealso [layout_stress]
#' @references Devkota, S., Ahmed, R., De Luca, F., Isaacs, K. E., & Kobourov, S. (2019). Stress-Plus-X (SPX) Graph Layout. *In International Symposium on Graph Drawing and Network Visualization*. Springer.
#' @examples
#' library(igraph)
#' g <- make_graph("Zachary")
#' xy <- layout_with_spx(g)
#'
#' \dontrun{
#' library(ggraph)
#' ggraph(g, layout = "manual", x = xy[, 1], y = xy[, 2]) +
#'     geom_edge_link0(edge_colour = "grey66") +
#'     geom_node_point(shape = 21, fill = "grey25", size = 3) +
#'     theme_graph()
#' }
#' @export
layout_with_spx <- function(
  g,
  weights = NA,
  crossing_weight = 2,
  iter = 500,
  tol = 0.0001,
  mds = TRUE,
  bbox = 30
) {
  ensure_igraph(g)
  if (
    !is.numeric(crossing_weight) ||
      length(crossing_weight) != 1 ||
      crossing_weight < 0
  ) {
    stop("`crossing_weight` must be a single non-negative number.")
  }

  oldseed <- get_seed()
  set.seed(42) # deterministic initial layout
  on.exit(restore_seed(oldseed))

  .layout_by_component(g, weights, bbox, 2, function(sg, w) {
    D <- igraph::distances(sg, weights = w)
    W <- .stress_weights(D)
    xinit <- .init_layout(sg, D, mds, igraph::vcount(sg), dim = 2)
    x0 <- stress_major(xinit, W, D, iter, tol)
    if (crossing_weight == 0) {
      return(x0)
    }
    el <- igraph::as_edgelist(sg, names = FALSE) - 1L
    storage.mode(el) <- "integer"
    spx_major(x0, W, D, el, crossing_weight, iter, tol)
  })
}
