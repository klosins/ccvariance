#' One CC variance estimate from a prepared estimator
#'
#' Evaluates the CC quadratic form for one assignment using the matrices
#' returned by [prepare_cc_estimator()].
#'
#' @param y_obs Length-K numeric vector containing the outcome for each
#'   observed unit-exposure cell and zero for each unobserved cell. For a
#'   contrast, outcomes for the second exposure are negated.
#' @param prepared A list returned by [prepare_cc_estimator()].
#' @param denom Denominator in the Horvitz-Thompson estimand. Defaults to the
#'   number of cells `K`. For a two-exposure contrast with signed, unscaled
#'   outcomes, use the number of units `N = K / 2`.
#'
#' @return A scalar variance estimate.
#' @export
cc_variance_one_draw <- function(
  y_obs,
  prepared,
  denom = nrow(prepared$joint_probabilities)
) {
  required <- c("joint_probabilities", "cc_weight_matrix", "observable_pairs")
  if (!is.list(prepared) || !all(required %in% names(prepared))) {
    stop("`prepared` must be a list returned by `prepare_cc_estimator()`.", call. = FALSE)
  }

  if (!is.numeric(y_obs) || any(!is.finite(y_obs)) || length(y_obs) != nrow(prepared$joint_probabilities)) {
    stop("`y_obs` must be a numeric length-K vector with no missing values.", call. = FALSE)
  }

  if (!is.numeric(denom) || length(denom) != 1L || !is.finite(denom) || denom <= 0) {
    stop("`denom` must be one positive number.", call. = FALSE)
  }

  YY <- tcrossprod(y_obs)
  sum(
    prepared$cc_weight_matrix[prepared$observable_pairs] *
      YY[prepared$observable_pairs] /
      prepared$joint_probabilities[prepared$observable_pairs]
  ) / (denom ^ 2)
}

#' One CC variance estimate directly from EZZ
#'
#' Prepares the graph, components, and weight matrices from `EZZ`, then
#' evaluates one draw. For repeated evaluations, use
#' [prepare_cc_estimator()] and [cc_variance_one_draw()] instead.
#'
#' @inheritParams cc_variance_one_draw
#' @inheritParams joint_unobservability_graph
#' @param denom Denominator in the Horvitz-Thompson estimand. By default this is
#'   `K = nrow(EZZ)`, for a finite-population mean over cells.
#'   For a two-exposure contrast encoded with signed, unscaled outcomes, use `N = K/2`.
#' @param components Optional length-K vector of positive integer component
#'   labels. May merge connected components but must not split any jointly
#'   unobservable pair. `NULL` computes components from `EZZ`.
#' @param tol Nonnegative threshold used to define the joint-unobservability
#'   graph if `components` are not supplied.
#'
#' @return A scalar variance estimate.
#' @export
cc_variance_from_ezz <- function(y_obs, EZZ, denom = nrow(EZZ), components = NULL, tol = 0) {
  .validate_ezz(EZZ)
  .validate_tol(tol)

  K <- nrow(EZZ)
  if (!is.numeric(y_obs) || any(!is.finite(y_obs)) || length(y_obs) != K) {
    stop("`y_obs` must be a numeric length-K vector with no missing values.", call. = FALSE)
  }

  if (is.null(components)) {
    prepared <- prepare_cc_estimator(EZZ, tol = tol)
  } else {
    components <- .normalize_components(components, K)
    prepared <- prepare_cc_estimator(EZZ, tol = tol)
    zeros <- prepared$joint_unobservability_graph
    if (any(outer(components, components, "!=")[zeros])) {
      stop("`components` must not split jointly unobservable pairs.", call. = FALSE)
    }
    prepared$components <- components
    prepared$n_components <- .component_count(components)
    prepared$slack_matrix <- cc_slack_matrix(components)
    prepared$cc_weight_matrix <- prepared$ht_covariance_weights + prepared$slack_matrix
  }

  cc_variance_one_draw(y_obs, prepared = prepared, denom = denom)
}

#' Two-exposure wrapper for the CC estimator
#'
#' Selects the denominator for a contrast between two exposures and calls
#' [cc_variance_from_ezz()]. The caller must supply `y_obs` in the selected
#' convention; this function does not rescale outcomes.
#'
#' @param y_obs Length-K vector equal to `W_k * Y_k`, where the first `N`
#'   entries correspond to exposure A and the last `N` entries correspond to
#'   exposure B. `W_k` is 1 for observed cells and 0 otherwise; `Y_k` uses
#'   the signs and scaling specified by `y_convention`.
#' @inheritParams joint_unobservability_graph
#' @inheritParams cc_variance_from_ezz
#' @param y_convention Either `"signed_unscaled"` for `(+Y_A, -Y_B)` with
#'   denominator `N`, or `"finite_population_mean"` for `( +2Y_A, -2Y_B )` with
#'   denominator `K = 2N`.
#' @param tol Nonnegative threshold used to define the joint-unobservability
#'   graph if `components` are not supplied.
#'
#' @return A scalar variance estimate.
#' @export
cc_two_exposure_variance <- function(
  y_obs,
  EZZ,
  y_convention = c("signed_unscaled", "finite_population_mean"),
  components = NULL,
  tol = 0
) {
  .validate_ezz(EZZ)
  y_convention <- match.arg(y_convention)

  K <- nrow(EZZ)
  if (K %% 2L != 0L) {
    stop("`EZZ` must have an even number of rows for the two-exposure wrapper.", call. = FALSE)
  }

  denom <- switch(
    y_convention,
    signed_unscaled = K / 2,
    finite_population_mean = K
  )

  cc_variance_from_ezz(y_obs, EZZ, denom = denom, components = components, tol = tol)
}
