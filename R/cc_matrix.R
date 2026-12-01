#' Prepare the connected-components estimator
#'
#' Computes the matrices needed for CC variance estimation in order:
#' `EZZ -> joint unobservability graph -> connected components -> slack matrix
#' -> CC weight matrix (V + S)`.
#'
#' @inheritParams joint_unobservability_graph
#'
#' @return A named list containing the graph, its components, `V`, `S`,
#'   and the final CC weight matrix `V + S`.
#' @export
prepare_cc_estimator <- function(EZZ, tol = 0) {
  .validate_ezz(EZZ)
  .validate_tol(tol)

  pi <- diag(EZZ)
  graph <- joint_unobservability_graph(EZZ, tol = tol)
  components <- connected_components(graph)
  attr(components, "tol") <- tol
  C <- attr(components, "count")
  V <- ht_covariance_weights(EZZ)
  S <- cc_slack_matrix(components)
  B <- V + S

  list(
    joint_probabilities = EZZ,
    first_order_probabilities = pi,
    joint_unobservability_graph = graph,
    components = components,
    n_components = C,
    ht_covariance_weights = V,
    slack_matrix = S,
    cc_weight_matrix = B,
    observable_pairs = EZZ > 0,
    tol = tol
  )
}

#' CC weight matrix
#'
#' Adds the Horvitz-Thompson covariance weights to the connected-components
#' slack matrix computed from `EZZ`.
#'
#' @inheritParams joint_unobservability_graph
#'
#' @return The matrix `V + S`, as computed by [prepare_cc_estimator()].
#' @export
cc_weight_matrix <- function(EZZ, tol = 0) {
  prepare_cc_estimator(EZZ, tol = tol)$cc_weight_matrix
}
