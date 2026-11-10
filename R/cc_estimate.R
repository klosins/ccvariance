#' Estimate a treatment effect with a CC standard error
#'
#' Estimates the average effect of a binary treatment and its connected-
#' components (CC) variance, using the same [cc_design()] for both. The
#' design supplies each unit-period's treatment probability `pi_i` and the
#' joint probabilities the CC variance needs.
#'
#' * `"hajek"` (default): inverse-probability weighted means, normalised
#'   within each arm. Equal to `lm(y ~ d, weights = 1 / Pr(observed arm))`.
#'   Its variance uses the CC formula on the linearised outcomes
#'   `Y_i - mean_arm`.
#' * `"ht"`: Horvitz-Thompson,
#'   `(1/N) sum_i [D_i Y_i / pi_i - (1 - D_i) Y_i / (1 - pi_i)]`. Exactly
#'   unbiased for the average treatment effect over the N unit-periods.
#' * `"ols"`: the unweighted difference in means, equal to `lm(y ~ d)`. It
#'   compares arm means weighted by `pi_i` and `1 - pi_i`. Its variance is the
#'   CC formula on the linearised difference in means.
#'
#' CC estimates an upper bound on the design-based variance. For `"ht"` the
#' bound is exact when effect totals are equal across connected components,
#' including under the sharp null of no effect. For `"hajek"` and `"ols"` it
#' applies to their linearisation around the arm means.
#'
#' @param formula `outcome ~ treatment`.
#' @param data Panel data frame with the design's unit and period columns.
#'   Rows outside the design (e.g. treated with probability 0 or 1) are dropped.
#' @param design A [cc_design()] object.
#' @param estimator One of `"hajek"` (default), `"ht"`, or `"ols"`.
#'
#' @importFrom stats confint nobs vcov
#' @return A `cc_fit` object with methods for `coef()`, `vcov()`, `confint()`,
#'   `nobs()`, `summary()`, `broom::tidy()`, and `broom::glance()`. The raw CC
#'   variance is stored in `cc_variance`. When it is negative, `vcov()` is
#'   `NA`, so standard errors, tests, and intervals are `NA`.
#' @export
cc_estimate <- function(formula, data, design, estimator = c("hajek", "ht", "ols")) {
  call <- match.call()
  estimator <- match.arg(estimator)
  if (!inherits(design, "cc_design")) {
    stop("`design` must be created by `cc_design()`.", call. = FALSE)
  }
  vars <- if (inherits(formula, "formula") && length(formula) == 3L) all.vars(formula)
  if (length(vars) != 2L || !is.name(formula[[2L]]) || !is.name(formula[[3L]])) {
    stop("`formula` must be `outcome ~ treatment` with a single treatment and no covariates.",
         call. = FALSE)
  }
  outcome_name <- vars[1L]
  treatment_name <- vars[2L]
  .check_columns(data, c(outcome_name, treatment_name, design$unit, design$period))

  keys <- .make_keys(data, design$unit, design$period)
  if (anyDuplicated(keys)) {
    stop("`data` must have one row per unit-period.", call. = FALSE)
  }
  unknown <- setdiff(keys, c(design$keys, design$dropped))
  if (length(unknown) > 0L) {
    message("Dropping ", length(unknown), " row(s) of `data` that are not in the design, e.g. ",
            unknown[1L], ".")
  }
  row <- match(design$keys, keys)
  if (anyNA(row)) {
    stop(sum(is.na(row)), " unit-period(s) in the design are missing from `data`, e.g. ",
         design$keys[is.na(row)][1L], ".", call. = FALSE)
  }

  y <- data[[outcome_name]][row]
  if (!is.numeric(y) || any(!is.finite(y))) {
    stop("`", outcome_name, "` must be numeric with no missing values.", call. = FALSE)
  }
  d <- .as_binary(data[[treatment_name]][row], treatment_name)
  if (!is.null(design$treatment) && treatment_name != design$treatment) {
    stop("The treatment variable must match the design's treatment column.", call. = FALSE)
  }
  observed <- c(which(d == 1), NROW(d) + which(d == 0))
  if (any(design$prepared$joint_probabilities[observed, observed, drop = FALSE] == 0)) {
    stop("Observed treatment assignment contains a pair that is impossible under the design.",
         call. = FALSE)
  }
  p <- design$probability
  N <- length(y)

  estimate <- switch(
    estimator,
    ht = ht_ate(y, d, p, 1 - p, 1, 0),
    hajek = hajek_ate(y, d, p, 1 - p, 1, 0),
    ols = {
      if (all(d == 1) || all(d == 0)) {
        stop("OLS needs at least one treated and one untreated unit-period.", call. = FALSE)
      }
      mean(y[d == 1]) - mean(y[d == 0])
    }
  )

  # Observed cells W_k Y_k in the HT form the CC formula expects:
  # treated cells first, then untreated cells with a negative sign.
  y_obs <- switch(
    estimator,
    ht = c(d * y, -(1 - d) * y),
    hajek = {
      mu1 <- sum(d * y / p) / sum(d / p)
      mu0 <- sum((1 - d) * y / (1 - p)) / sum((1 - d) / (1 - p))
      c(d * (y - mu1), -(1 - d) * (y - mu0))
    },
    ols = {
      # Var(sum_k W_k c_k) is the HT variance of outcomes pi_k c_k.
      c(d * p * (y - mean(y[d == 1])) * N / sum(p),
        -(1 - d) * (1 - p) * (y - mean(y[d == 0])) * N / sum(1 - p))
    }
  )
  variance <- cc_variance_one_draw(y_obs, design$prepared, denom = N)
  if (variance < 0) {
    warning("The CC variance estimate is negative (", signif(variance, 3),
            "); the standard error is reported as NA.", call. = FALSE)
  }

  structure(
    list(
      coefficients = stats::setNames(estimate, treatment_name),
      vcov = matrix(if (variance < 0) NA_real_ else variance, 1L, 1L,
                    dimnames = list(treatment_name, treatment_name)),
      cc_variance = variance,
      estimator = estimator,
      nobs = N,
      n_components = design$prepared$n_components,
      design = design,
      call = call
    ),
    class = "cc_fit"
  )
}

#' CC variance-covariance matrix
#'
#' Returns the CC variance of a [cc_estimate()] fit as a 1-by-1 matrix, for
#' use with tools such as `lmtest::coeftest()` or `modelsummary`.
#'
#' @param x A `cc_fit` object.
#' @param ... Unused.
#'
#' @return A 1-by-1 variance matrix named by the treatment variable.
#' @export
vcovCC <- function(x, ...) {
  if (!inherits(x, "cc_fit")) {
    stop("`x` must be a fit from `cc_estimate()`.", call. = FALSE)
  }
  x$vcov
}

.estimator_label <- c(
  ht = "Horvitz-Thompson",
  hajek = "Hajek",
  ols = "OLS (difference in means)"
)

.cc_coef_table <- function(x) {
  est <- x$coefficients
  se <- sqrt(diag(x$vcov))
  z <- est / se
  cbind(Estimate = est, `Std. Error` = se, `z value` = z,
        `Pr(>|z|)` = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}

#' @export
confint.cc_fit <- function(object, parm, level = 0.95, ...) {
  .validate_conf_level(level)
  if (missing(parm)) parm <- names(object$coefficients)
  if (is.numeric(parm)) parm <- names(object$coefficients)[parm]
  estimate <- object$coefficients[parm]
  se <- sqrt(diag(object$vcov)[parm])
  alpha <- c((1 - level) / 2, (1 + level) / 2)
  result <- outer(se, stats::qnorm(alpha)) + estimate
  dimnames(result) <- list(parm, paste0(format(100 * alpha, trim = TRUE), " %"))
  result
}

.validate_conf_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("Confidence level must be a number strictly between 0 and 1.", call. = FALSE)
  }
}

#' @export
vcov.cc_fit <- function(object, ...) object$vcov

#' @export
nobs.cc_fit <- function(object, ...) object$nobs

#' @export
summary.cc_fit <- function(object, ...) {
  structure(
    list(
      call = object$call,
      estimator = object$estimator,
      coefficients = .cc_coef_table(object),
      nobs = object$nobs,
      n_components = object$n_components,
      design = object$design
    ),
    class = "summary.cc_fit"
  )
}

#' @export
print.summary.cc_fit <- function(x, digits = 4, ...) {
  cat("Design-based treatment effect with CC standard errors\n\n")
  cat("Call:\n", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  cat("Estimator:", .estimator_label[[x$estimator]], "\n\n")
  stats::printCoefmat(x$coefficients, digits = digits, signif.stars = TRUE, ...)
  cat("\nN =", x$nobs, " CC components =", x$n_components,
      " design:", x$design$type,
      if (x$design$type == "draws") paste0("(", x$design$n_draws, " draws)"), "\n")
  invisible(x)
}

#' @export
print.cc_fit <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' Tidy a cc_fit
#'
#' @param x A `cc_fit` object.
#' @param conf.int Include a normal confidence interval?
#' @param conf.level Confidence level.
#' @param ... Unused.
#' @exportS3Method generics::tidy
tidy.cc_fit <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  tab <- .cc_coef_table(x)
  out <- data.frame(
    term = rownames(tab),
    estimate = tab[, 1L],
    std.error = tab[, 2L],
    statistic = tab[, 3L],
    p.value = tab[, 4L],
    row.names = NULL
  )
  if (conf.int) {
    .validate_conf_level(conf.level)
    z <- stats::qnorm(1 - (1 - conf.level) / 2)
    out$conf.low <- out$estimate - z * out$std.error
    out$conf.high <- out$estimate + z * out$std.error
  }
  out
}

#' Glance at a cc_fit
#'
#' @param x A `cc_fit` object.
#' @param ... Unused.
#' @exportS3Method generics::glance
glance.cc_fit <- function(x, ...) {
  data.frame(
    estimator = x$estimator,
    nobs = x$nobs,
    components = x$n_components,
    design = x$design$type,
    draws = x$design$n_draws
  )
}
