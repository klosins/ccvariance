#' Horvitz--Thompson estimate of a two-exposure average treatment effect
#'
#' @param outcome Numeric vector of observed outcomes, one per analysis unit.
#' @param exposure Realized exposure label for each unit.
#' @param probability_a Probability that each unit realizes `exposure_a` under
#'   the assignment design.
#' @param probability_b Probability that each unit realizes `exposure_b` under
#'   the assignment design.
#' @param exposure_a Label for the first exposure level.
#' @param exposure_b Label for the second exposure level.
#'
#' @return The Horvitz--Thompson estimate of the average effect of exposure A
#'   minus exposure B.
#' @export
ht_ate <- function(outcome, exposure, probability_a, probability_b, exposure_a, exposure_b) {
  inputs <- .validate_ate_inputs(
    outcome, exposure, probability_a, probability_b, exposure_a, exposure_b
  )
  with(inputs, mean((exposure == exposure_a) * outcome / probability_a -
                       (exposure == exposure_b) * outcome / probability_b))
}

#' Hájek estimate of a two-exposure average treatment effect
#'
#' @inheritParams ht_ate
#'
#' @return The Hájek estimate of the average effect of exposure A minus
#'   exposure B.
#' @export
hajek_ate <- function(outcome, exposure, probability_a, probability_b, exposure_a, exposure_b) {
  inputs <- .validate_ate_inputs(
    outcome, exposure, probability_a, probability_b, exposure_a, exposure_b
  )

  with(inputs, {
    weight_a <- (exposure == exposure_a) / probability_a
    weight_b <- (exposure == exposure_b) / probability_b
    if (sum(weight_a) == 0 || sum(weight_b) == 0) {
      stop("Neither H\u00e1jek exposure mean can be computed when its realized weighted count is zero.", call. = FALSE)
    }
    sum(weight_a * outcome) / sum(weight_a) - sum(weight_b * outcome) / sum(weight_b)
  })
}
