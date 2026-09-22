#' Horvitz-Thompson covariance weights
#'
#' @param EZZ Square matrix of second-order probabilities.
#'
#' @return The matrix `V` in the paper, with entries
#'   `(pi_kl - pi_k * pi_l) / (pi_k * pi_l)`.
#' @export
ht_covariance_weights <- function(EZZ) {
  .validate_ezz(EZZ)

  pi <- diag(EZZ)
  EZZ / outer(pi, pi) - 1
}
