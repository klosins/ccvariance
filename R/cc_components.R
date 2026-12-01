#' Joint unobservability graph
#'
#' The joint unobservability graph has one node for each unit-exposure
#' cell. Nodes `k` and `l` share an edge when `EZZ[k, l] = 0`, meaning that the
#' two cells can never be observed together. `tol = 0` implements that exact
#' definition.
#'
#' @param EZZ Square, symmetric matrix of joint observation probabilities.
#'   Entry `[k, l]` is the probability that cells `k` and `l` are both
#'   observed. Diagonal entries are marginal probabilities and must be positive.
#' @param tol Nonnegative threshold for declaring a pair jointly unobservable.
#'
#' @return A symmetric logical adjacency matrix. `TRUE` means an edge in the
#'   joint unobservability graph. The diagonal is always `FALSE`.
#' @export
joint_unobservability_graph <- function(EZZ, tol = 0) {
  .validate_ezz(EZZ)
  .validate_tol(tol)

  graph <- EZZ <= tol
  diag(graph) <- FALSE
  attr(graph, "tol") <- tol
  graph
}

#' Connected components of a graph
#'
#' Groups nodes that can be reached from one another by following edges.
#' Isolated nodes each form their own component.
#'
#' @param graph A symmetric logical adjacency matrix.
#'
#' @return An integer vector assigning each node to a connected component. The
#'   vector carries attributes `count` and `sizes`.
#' @export
connected_components <- function(graph) {
  if (!is.matrix(graph) || nrow(graph) != ncol(graph) || anyNA(graph)) {
    stop("`graph` must be a square adjacency matrix with no missing values.", call. = FALSE)
  }
  if (!isTRUE(all.equal(graph, t(graph), tolerance = 0))) {
    stop("`graph` must be symmetric.", call. = FALSE)
  }

  K <- nrow(graph)
  storage.mode(graph) <- "logical"

  components <- integer(K)
  component_id <- 0L

  for (start in seq_len(K)) {
    if (components[start] != 0L) {
      next
    }

    component_id <- component_id + 1L
    queue <- start
    components[start] <- component_id
    head <- 1L

    while (head <= length(queue)) {
      node <- queue[head]
      head <- head + 1L
      neighbors <- which(graph[node, ])

      if (length(neighbors) == 0L) {
        next
      }

      new_nodes <- neighbors[components[neighbors] == 0L]
      if (length(new_nodes) == 0L) {
        next
      }

      components[new_nodes] <- component_id
      queue <- c(queue, new_nodes)
    }
  }

  attr(components, "count") <- component_id
  attr(components, "sizes") <- .component_sizes(components)
  components
}

#' Components of the joint unobservability graph
#'
#' Builds the graph with [joint_unobservability_graph()] and returns each
#' cell's connected-component membership.
#'
#' @inheritParams joint_unobservability_graph
#'
#' @return An integer membership vector with attributes `count`, `sizes`,
#'   and `tol`.
#' @export
joint_unobservability_components <- function(EZZ, tol = 0) {
  components <- connected_components(joint_unobservability_graph(EZZ, tol = tol))
  attr(components, "tol") <- tol
  components
}
