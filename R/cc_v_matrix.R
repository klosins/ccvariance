#' Horvitz-Thompson covariance weights
#'
#' Computes the covariance of observation indicators divided by the product
#' of their marginal observation probabilities.
#'
#' @inheritParams joint_unobservability_graph
#'
#' @return The matrix `V`, with entries
#'   `(pi_kl - pi_k * pi_l) / (pi_k * pi_l)`.
#' @export
ht_covariance_weights <- function(EZZ) {
  .validate_ezz(EZZ)

  pi <- diag(EZZ)
  EZZ / outer(pi, pi) - 1
}
