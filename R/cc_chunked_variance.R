# Chunked evaluation of the connected-components variance formula over many
# draws at once. `cc_variance_one_draw()` evaluates the same formula for one draw.

#' Observable-pair weights in the CC estimator
#'
#' The connected-components (CC) estimator is
#' `denom^-2 sum_{k,l: pi_kl > 0} (v_kl + s_kl) W_k W_l Y_k Y_l / pi_kl`.
#' This function prepares the fixed part of that formula:
#'
#' `Q_kl = (v_kl + s_kl) / pi_kl` when `pi_kl > 0`, and `Q_kl = 0` otherwise.
#'
#' Here `W_k` indicates whether cell `k` is observed, `Y_k` is its outcome,
#' `pi_kl` is the joint observation probability, and `v_kl` and `s_kl` are
#' entries of the covariance and slack matrices in `prepared`.
#'
#' `Q` is fixed by the design probabilities, so it is computed once before a
#' Monte Carlo simulation. It is a dense K-by-K matrix.
#'
#' @param prepared A list returned by [prepare_cc_estimator()].
#'
#' @return A numeric matrix `Q` of observable-pair weights. It has attributes
#'   recording the formula and tolerance used to define the graph.
#' @export
cc_observable_pair_weights <- function(prepared) {
  required <- c("joint_probabilities", "cc_weight_matrix", "observable_pairs", "tol")
  if (!is.list(prepared) || !all(required %in% names(prepared))) {
    stop("`prepared` must be a list returned by `prepare_cc_estimator()`.", call. = FALSE)
  }

  Q <- matrix(0, nrow = nrow(prepared$joint_probabilities), ncol = ncol(prepared$joint_probabilities))
  observable <- prepared$observable_pairs
  Q[observable] <- prepared$cc_weight_matrix[observable] /
    prepared$joint_probabilities[observable]
  attr(Q, "formula") <- "(V + S) / joint_probabilities for observable pairs"
  attr(Q, "tol") <- prepared$tol
  Q
}

#' Connected-components variance estimates for a chunk of draws
#'
#' Each column of `observed_outcomes` is one realized draw of the
#' vector `W_k Y_k`: observed cells contain their signed outcome and every
#' unobserved cell is zero. If `Y` denotes this K-by-D matrix and `Q` is the
#' observable-pair weight matrix from [cc_observable_pair_weights()], then this
#' function returns one estimate per draw:
#'
#' `Vhat_CC[d] = denom^-2 sum_{k,l} Y[k,d] Q[k,l] Y[l,d]`.
#'
#' The matrix expression `colSums(Y * (Q %*% Y)) / denom^2` is exactly the
#' same sum, evaluated for all D draws together, reusing the precomputed joint
#' unobservability graph, components, slack matrix, and CC weights.
#'
#' @param observed_outcomes Numeric K-by-D matrix. Column `d` is the realized
#'   vector `W_k Y_k` for draw `d`.
#' @param observable_pair_weights Numeric K-by-K matrix returned by
#'   [cc_observable_pair_weights()].
#' @param denom Denominator in the Horvitz-Thompson estimand. For a contrast
#'   between two exposures encoded as `(+Y_A, -Y_B)`, use `N = K / 2`.
#'
#' @return A numeric vector of D CC variance estimates, one per input column.
#' @export
cc_variance_chunked <- function(observed_outcomes, observable_pair_weights, denom) {
  if (!is.matrix(observed_outcomes) || !is.numeric(observed_outcomes) || any(!is.finite(observed_outcomes))) {
    stop("`observed_outcomes` must be a numeric K-by-D matrix with no missing values.", call. = FALSE)
  }
  if (!is.matrix(observable_pair_weights) || !is.numeric(observable_pair_weights) || any(!is.finite(observable_pair_weights))) {
    stop("`observable_pair_weights` must be a numeric K-by-K matrix with no missing values.", call. = FALSE)
  }
  if (nrow(observable_pair_weights) != ncol(observable_pair_weights)) {
    stop("`observable_pair_weights` must be square.", call. = FALSE)
  }
  if (nrow(observed_outcomes) != nrow(observable_pair_weights)) {
    stop("Rows of `observed_outcomes` must match `observable_pair_weights`.", call. = FALSE)
  }
  if (!is.numeric(denom) || length(denom) != 1L || !is.finite(denom) || denom <= 0) {
    stop("`denom` must be one positive number.", call. = FALSE)
  }

  weighted_outcomes <- observable_pair_weights %*% observed_outcomes
  colSums(observed_outcomes * weighted_outcomes) / (denom ^ 2)
}
