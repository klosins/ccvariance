#' Design-weighted treatment effect from a fitted regression
#'
#' Estimates the average effect of a binary treatment over the regression's
#' unit-periods whose treatment probability is at least `trim` and strictly
#' between 0 and 1. The regression supplies a prediction of each outcome with and
#' without treatment; the design's treatment probabilities reweight what the
#' regression leaves unexplained. The estimate is
#'
#' `mean(predicted effect) + weighted difference in residuals between arms`,
#'
#' the regression-adjusted (augmented inverse-probability weighted) estimator
#' with known treatment probabilities. It is consistent for the unweighted
#' average effect whether or not the regression is correctly specified,
#' whereas the regression coefficient is a variance-weighted average.
#'
#' * `"hajek"` (default): the residual difference uses inverse-probability
#'   weighted means, normalised within each arm.
#' * `"ht"`: Horvitz-Thompson,
#'   `(1/N) sum_i [D_i e_i / pi_i - (1 - D_i) e_i / (1 - pi_i)]`.
#'
#' The CC variance is computed on the residuals and does not account for the
#' estimation of the regression coefficients, so it can be too small when the
#' regression has many controls relative to observations. Weights in `fit`
#' affect only the regression coefficients. For estimates with no regression
#' adjustment, see [ht_estimate()] and [hajek_estimate()].
#'
#' @inheritParams vcovCC
#' @param estimator `"hajek"` (default) or `"ht"`.
#' @inheritSection vcovCC Trimming
#'
#' @importFrom stats confint nobs vcov
#' @return A `cc_fit` object with methods for `coef()`, `vcov()`, `confint()`,
#'   `nobs()`, `summary()`, `broom::tidy()`, and `broom::glance()`. The raw CC
#'   variance is stored in `cc_variance`. When it is negative, `vcov()` is
#'   `NA`, so standard errors, tests, and intervals are `NA`.
#' @export
cc_estimate <- function(fit, design, estimator = c("hajek", "ht"), data = NULL,
                        trim = 0.05) {
  call <- match.call()
  estimator <- match.arg(estimator)
  kept <- .cc_trim(fit, design, data, trim)
  design <- kept$design
  m <- .cc_model(kept$fit, design, kept$data)
  # Rows treated with probability 0 or 1 inform the regression but have no
  # comparison arm, so the average is over the rest.
  use <- !m$fixed
  e <- m$e[use]
  d <- m$D[use]
  p <- m$p[use]
  N <- length(e)

  # Average predicted effect, plus the design-weighted residual difference.
  predicted <- mean(drop((m$X1 - m$X0)[use, , drop = FALSE] %*% m$coef))
  estimate <- predicted + switch(
    estimator,
    ht = ht_estimate(e, d, p, 1 - p, 1, 0),
    hajek = hajek_estimate(e, d, p, 1 - p, 1, 0)
  )
  # Hajek's variance uses residuals centred on the weighted arm means.
  mu <- if (estimator == "hajek") {
    c(sum(d * e / p) / sum(d / p), sum((1 - d) * e / (1 - p)) / sum((1 - d) / (1 - p)))
  } else {
    c(0, 0)
  }
  # Observed cells W_k Y_k: treated cells first, untreated cells negated.
  # Design unit-periods outside the regression contribute zero.
  .cc_cells(m, design)
  y_obs <- numeric(2L * length(design$keys))
  y_obs[m$row[use]] <- d * (e - mu[1L])
  y_obs[length(design$keys) + m$row[use]] <- -(1 - d) * (e - mu[2L])
  variance <- cc_variance_one_draw(y_obs, design$prepared, denom = N)
  if (variance < 0) {
    warning("The CC variance estimate is negative (", signif(variance, 3),
            "); the standard error is reported as NA.", call. = FALSE)
  }

  structure(
    list(
      coefficients = stats::setNames(estimate, m$treatment),
      vcov = matrix(if (variance < 0) NA_real_ else variance, 1L, 1L,
                    dimnames = list(m$treatment, m$treatment)),
      cc_variance = variance,
      estimator = estimator,
      nobs = N,
      trim = trim,
      n_trimmed = kept$n_trimmed,
      n_components = design$prepared$n_components,
      design = design,
      call = call
    ),
    class = "cc_fit"
  )
}

.estimator_label <- c(
  ht = "Horvitz-Thompson",
  hajek = "Hajek"
)

# Coefficient estimates, normal standard errors, z statistics, and p-values.
.cc_coef_table <- function(x) {
  est <- x$coefficients
  se <- sqrt(diag(x$vcov))
  z <- est / se
  cbind(Estimate = est, `Std. Error` = se, `z value` = z,
        `Pr(>|z|)` = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}

#' Methods for a design-weighted treatment effect
#'
#' Extract estimates, variance, and sample size from a [cc_estimate()] result,
#' or print a coefficient table. Confidence intervals use normal quantiles.
#' Negative CC variance estimates give `NA` standard errors and intervals.
#'
#' @param object,x A `cc_fit` object; for `print.summary.cc_fit()`, a
#'   `summary.cc_fit` object.
#' @param parm Names or indices of coefficients to include. Defaults to all.
#' @param level Confidence level, strictly between 0 and 1.
#' @param digits Number of significant digits used when printing.
#' @param ... Additional arguments passed to printing functions; unused by
#'   the extraction and summary methods.
#'
#' @return `confint()` returns a matrix of confidence limits; `vcov()` returns
#'   the variance matrix; `nobs()` returns the number of units used in the
#'   effect estimate. `summary()` returns a `summary.cc_fit` object containing
#'   the coefficient table and design information. Print methods return their
#'   input invisibly.
#' @name cc_fit_methods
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

# Require a scalar confidence level strictly between zero and one.
.validate_conf_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("Confidence level must be a number strictly between 0 and 1.", call. = FALSE)
  }
}

#' @rdname cc_fit_methods
#' @export
vcov.cc_fit <- function(object, ...) object$vcov

#' @rdname cc_fit_methods
#' @export
nobs.cc_fit <- function(object, ...) object$nobs

#' @rdname cc_fit_methods
#' @export
summary.cc_fit <- function(object, ...) {
  structure(
    list(
      call = object$call,
      estimator = object$estimator,
      coefficients = .cc_coef_table(object),
      nobs = object$nobs,
      trim = object$trim,
      n_trimmed = object$n_trimmed,
      n_components = object$n_components,
      design = object$design
    ),
    class = "summary.cc_fit"
  )
}

#' @rdname cc_fit_methods
#' @export
print.summary.cc_fit <- function(x, digits = 4, ...) {
  cat("Design-based treatment effect with CC standard errors\n\n")
  cat("Call:\n", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  cat("Estimator:", .estimator_label[[x$estimator]], "\n\n")
  stats::printCoefmat(x$coefficients, digits = digits, signif.stars = TRUE, ...)
  cat("\nN =", x$nobs, " CC components =", x$n_components,
      " design:", x$design$type,
      if (x$design$type == "draws") paste0("(", x$design$n_draws, " draws)"), "\n")
  .cat_trimmed(x$n_trimmed, x$trim)
  invisible(x)
}

#' @rdname cc_fit_methods
#' @export
print.cc_fit <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' Coefficient table for a design-weighted treatment effect
#'
#' Returns the estimate, CC standard error, z statistic, and two-sided normal
#' p-value from a [cc_estimate()] result, with optional confidence limits.
#'
#' @param x A `cc_fit` object.
#' @param conf.int Include a normal confidence interval?
#' @param conf.level Confidence level.
#' @param ... Unused.
#' @return A data frame with columns `term`, `estimate`, `std.error`,
#'   `statistic`, and `p.value`, plus `conf.low` and `conf.high` when requested.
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

#' Model information for a design-weighted treatment effect
#'
#' Summarises the estimator, sample size, and assignment design of a
#' [cc_estimate()] result.
#'
#' @param x A `cc_fit` object.
#' @param ... Unused.
#' @return A one-row data frame with columns `estimator`, `nobs`, `components`,
#'   `design`, and `draws`. `draws` is `NA` for designs not built from draws.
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
