#' backbone graph layout
#' @description emphasizes a hidden group structure if it exists in the graph. Calculates a layout for a sparsified network only including the most embedded edges. Deleted edges are added back after the layout is calculated.
#' @name layout_backbone
#' @param g igraph object
#' @param keep fraction of edges to keep during backbone calculation
#' @param backbone logical. Return edge ids of the backbone (Default: TRUE)
#' @details
#' The layout_igraph_* function should not be used directly. It is only used as an argument for plotting with 'igraph'.
#' 'ggraph' natively supports the layout.
#' @return list of xy coordinates and vector of edge ids included in the backbone
#' @examples
#' library(igraph)
#' \dontrun{
#' g <- sample_islands(9, 20, 0.4, 9)
#' g <- simplify(g)
#' V(g)$grp <- as.character(rep(1:9, each = 20))
#' bb <- layout_as_backbone(g, keep = 0.4)
#'
#' # add backbone links as edge attribute
#' E(g)$col <- FALSE
#' E(g)$col[bb$backbone] <- TRUE
#' }
#' @references Nocaj, A., Ortmann, M., & Brandes, U. (2015). Untangling the hairballs of multi-centered, small-world online social media networks. Journal of Graph Algorithms and Applications: JGAA, 19(2), 595-618.
#' @export
#'

layout_as_backbone <- function(g, keep = 0.2, backbone = TRUE) {
  ensure_igraph(g)
  if (!requireNamespace("oaqc", quietly = TRUE)) {
    stop(
      "oaqc is needed for this function to work. Please install it.",
      call. = FALSE
    )
  }
  if (!is.numeric(keep) || length(keep) != 1 || keep <= 0 || keep > 1) {
    stop("`keep` must be a single number in (0, 1].")
  }
  if (igraph::ecount(g) == 0) {
    stop("graph is empty")
  }
  if (igraph::any_multiple(g)) {
    stop("backbone layout does not work with multiple edges.")
  }
  if (igraph::is_directed(g)) {
    stop("backbone layout does not work with directed edges.")
  }
  if (igraph::any_loop(g)) {
    stop("backbone layout does not work with loops.")
  }
  if (!igraph::is_connected(g)) {
    warning(
      "input graph is disconnected. The algorithm works best on connected graphs and may lead to misleading results for graphs with disconnected components. Run the algorithm on each component separately and delete isolated nodes to mitigate this issue."
    )
  }

  n <- igraph::vcount(g)
  el <- igraph::as_edgelist(g, names = FALSE) - 1L

  # quadrangle embeddedness: number of 4-cycles containing an edge,
  # normalized by the 4-cycle counts at both endpoints
  e11 <- oaqc::oaqc(el, non_ind_freq = TRUE)$e_orbits_non_ind[, 11]
  qu <- igraph::strength(g, weights = e11)
  w <- e11 / sqrt(qu[el[, 1] + 1] * qu[el[, 2] + 1])
  w[!is.finite(w)] <- 0

  # max-prefix Jaccard reweighting
  w <- reweighting(el, w, n)

  # union of maximum spanning trees + top `keep` fraction of edges
  top <- w >= sort(w, decreasing = TRUE)[ceiling(length(w) * keep)]
  bone <- which(umst_edges(el, w, n) | top)

  g_lay <- igraph::subgraph_from_edges(g, bone, delete.vertices = FALSE)
  xy <- layout_with_stress(g_lay, weights = NA)
  list(xy = xy, backbone = if (backbone) bone)
}
