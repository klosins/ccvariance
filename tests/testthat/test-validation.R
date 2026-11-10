valid_ezz <- function() {
  matrix(c(.5, 0, .25, .25, 0, .5, .25, .25,
           .25, .25, .5, 0, .25, .25, 0, .5), 4)
}

test_that("backend rejects invalid probability matrices and tolerances", {
  expect_error(prepare_cc_estimator(data.frame(a = 1)), "matrix")
  expect_error(prepare_cc_estimator(matrix(TRUE, 2, 2)), "numeric")
  expect_error(prepare_cc_estimator(matrix(.5, 2, 3)), "square")
  expect_error(prepare_cc_estimator(matrix(Inf, 2, 2)), "non-finite")
  expect_error(prepare_cc_estimator(matrix(NA_real_, 2, 2)), "missing")
  bad <- valid_ezz(); bad[1, 2] <- .1
  expect_error(prepare_cc_estimator(bad), "symmetric")
  bad <- valid_ezz(); bad[1, 1] <- 0
  expect_error(prepare_cc_estimator(bad), "positive")
  bad <- valid_ezz(); bad[1, 1] <- 1.1
  expect_error(prepare_cc_estimator(bad), "probabilities")
  bad <- valid_ezz(); bad[1, 2] <- bad[2, 1] <- -.1
  expect_error(prepare_cc_estimator(bad), "probabilities")
  bad <- valid_ezz(); bad[1, 2] <- bad[2, 1] <- .6
  expect_error(prepare_cc_estimator(bad), "marginal")
  for (tol in list(-1, NA_real_, Inf, c(0, 1), "zero")) {
    expect_error(prepare_cc_estimator(valid_ezz(), tol), "tol")
  }
  expect_error(connected_components(matrix(FALSE, 2, 3)), "square")
  expect_error(connected_components(matrix(c(FALSE, TRUE, FALSE, FALSE), 2)), "symmetric")
  for (labels in list(c(1, NA), c(1, 0), c(1, 1.2), c(1, Inf), c("a", "b"))) {
    expect_error(cc_slack_matrix(labels), "components")
  }
  expect_error(cc_slack_matrix(c(1, 1)), "one component")
  expect_equal(cc_slack_matrix(c(10, 10, 50, 50)), cc_slack_matrix(c(1, 1, 2, 2)))
})

test_that("variance APIs reject invalid outcomes, denominators, and components", {
  EZZ <- valid_ezz()
  prepared <- prepare_cc_estimator(EZZ)
  Q <- cc_observable_pair_weights(prepared)
  expect_error(cc_variance_one_draw(1:4, list()), "prepared")
  expect_error(cc_observable_pair_weights(list()), "prepared")
  for (y in list(1:3, c(1, 2, 3, NA), c(1, 2, 3, Inf), letters[1:4])) {
    expect_error(cc_variance_one_draw(y, prepared), "y_obs")
    expect_error(cc_variance_from_ezz(y, EZZ), "y_obs")
  }
  for (denom in list(0, -1, NA_real_, Inf, c(1, 2), "two")) {
    expect_error(cc_variance_one_draw(1:4, prepared, denom), "denom")
    expect_error(cc_variance_chunked(matrix(1:4, 4), Q, denom), "denom")
  }
  expect_error(cc_variance_chunked(1:4, Q, 2), "observed_outcomes")
  expect_error(cc_variance_chunked(matrix(Inf, 4), Q, 2), "observed_outcomes")
  expect_error(cc_variance_chunked(matrix(1:4, 4), 1, 2), "observable_pair_weights")
  expect_error(cc_variance_chunked(matrix(1:4, 4), matrix(0, 4, 3), 2), "square")
  expect_error(cc_variance_chunked(matrix(1:3, 3), Q, 2), "Rows")
  expect_error(cc_ate_variance(1:3, matrix(.5, 3, 3)), "even")
  expect_error(cc_variance_from_ezz(1:4, EZZ, components = c(1, 2, 3, 4)), "must not split")
  expect_error(cc_variance_from_ezz(1:4, EZZ, components = 1:3), "length-K")
})

test_that("frontend validates probability bounds and retains rare observable cells", {
  P <- matrix(c(.2, .3, .3, .4), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(cc_design(probs = P, unit = "id"), "marginal")
  diag(P) <- .9; P[1, 2] <- P[2, 1] <- .1
  expect_error(cc_design(probs = P, unit = "id"), "marginal")
  diag(P) <- .5; P[1, 2] <- P[2, 1] <- 1e-14
  design <- cc_design(probs = P, unit = "id")
  expect_equal(design$prepared$n_components, 2L)
  expect_identical(design$prepared$joint_probabilities[1, 2], 1e-14)
  dimnames(P) <- list(c("a", "a"), c("a", "a"))
  expect_error(cc_design(probs = P, unit = "id"), "unique")
  expect_error(cc_design(probs = P, unit = NA_character_), "unit")
  expect_error(cc_design(probs = P, unit = "id", period = NA_character_), "period")
  expect_error(cc_design(probs = P, unit = "id", tol = Inf), "tol")
  empty <- toy_draws[FALSE, ]
  expect_error(cc_design(draws = empty, unit = "county", period = "year", treatment = "hit"), "non-empty")
  bad <- toy_draws; bad$draw[1] <- NA
  expect_error(cc_design(draws = bad, unit = "county", period = "year", treatment = "hit"), "draw identifiers")
  bad <- toy_panel(); bad$county[1] <- NA
  expect_error(cc_design(bad, hit ~ year | storm, unit = "county"), "identifiers")
  bad <- toy_panel(); bad$county <- paste0("a:", bad$county)
  expect_error(cc_design(bad, hit ~ year | storm, unit = "county"), "must not contain")
})

test_that("observed treatment must agree with the design and outcomes must be finite", {
  data <- toy_panel(); data$y <- seq_len(nrow(data))
  design <- cc_design(data, hit ~ year | storm, unit = "county")
  bad <- data; bad$other <- bad$hit
  expect_error(cc_estimate(y ~ other, bad, design), "match")
  bad <- data; bad$y[1] <- Inf
  expect_error(cc_estimate(y ~ hit, bad, design), "numeric")
  # Counties 1 and 5 always have the same exposure.
  bad <- data; bad$hit[bad$county == 5 & bad$year == 1] <- 1 - bad$hit[bad$county == 1 & bad$year == 1]
  expect_error(cc_estimate(y ~ hit, bad, design), "impossible")
  ref <- bernoulli_reference(rep(.5, 4))
  all_treated <- data.frame(id = letters[1:4], d = 1, y = 1:4)
  expect_no_error(suppressWarnings(cc_estimate(y ~ d, all_treated, ref$design, "ht")))
  expect_error(cc_estimate(y ~ d, all_treated, ref$design), "weighted count")
  expect_error(cc_estimate(y ~ d, all_treated, ref$design, "ols"), "at least one")
})

test_that("confidence intervals and summaries use the same negative variance convention", {
  data <- toy_panel(); data$y <- seq_len(nrow(data))
  design <- cc_design(data, hit ~ year | storm, unit = "county")
  fit <- cc_estimate(y ~ hit, data, design)
  fit$vcov[,] <- NA
  expect_true(is.na(summary(fit)$coefficients[1, 2]))
  expect_true(all(is.na(confint(fit))))
  expect_equal(confint(fit, parm = 1), confint(fit, parm = "hit"))
  for (level in list(0, 1, Inf, NA_real_, c(.8, .9))) {
    expect_error(confint(fit, level = level), "Confidence level")
  }
  expect_error(vcovCC(list()), "cc_estimate")
})

test_that("simulation and two-exposure estimators reject malformed inputs", {
  for (x in list(0, -1, 1.5, NA_real_, Inf)) {
    expect_error(simulate_storms(n_counties = x), "integer")
  }
  expect_error(simulate_storms(max_radius = -1), "integer")
  expect_error(simulate_storms(sd = -1), "sd")
  expect_error(simulate_storms(tau = Inf), "tau")
  expect_error(ht_ate(numeric(), numeric(), numeric(), numeric(), 1, 0), "outcome")
  expect_error(ht_ate(c(1, Inf), c(1, 0), c(.5, .5), c(.5, .5), 1, 0), "outcome")
  expect_error(ht_ate(1:2, 1, c(.5, .5), c(.5, .5), 1, 0), "exposure")
  expect_error(ht_ate(1:2, c(1, 0), .5, c(.5, .5), 1, 0), "probability")
  expect_error(ht_ate(1:2, c(1, 0), c(.5, 0), c(.5, .5), 1, 0), "probability")
  expect_error(ht_ate(1:2, c(1, 0), c(.5, .5), c(.5, .5), 1, 1), "distinct")
  expect_error(ht_ate(1:2, c(1, 0), c(.8, .8), c(.8, .8), 1, 0), "sum")
})

test_that("negative variance draws warn and retain the raw variance", {
  D <- as.matrix(expand.grid(rep(list(0:1), 4)))
  mass <- (1:16)^2 / sum((1:16)^2)
  P <- crossprod(D, D * mass)
  dimnames(P) <- list(letters[1:4], letters[1:4])
  design <- cc_design(probs = P, unit = "id")
  data <- data.frame(id = letters[1:4], d = 0, y = c(.24, .33, .76, .51))
  expect_warning(fit <- cc_estimate(y ~ d, data, design, "ht"), "negative")
  expect_lt(fit$cc_variance, 0)
  expect_true(is.na(vcov(fit)[1, 1]))
  expect_true(is.na(summary(fit)$coefficients[1, 2]))
  expect_true(all(is.na(confint(fit))))
  skip_if_not_installed("broom")
  expect_true(is.na(broom::tidy(fit, conf.int = TRUE)$std.error))
  expect_error(broom::tidy(fit, conf.int = TRUE, conf.level = 2), "Confidence level")
})

test_that("logical treatment works and designs require some overlap", {
  data <- toy_panel(); data$hit <- as.logical(data$hit)
  expect_no_error(cc_design(data, hit ~ year | storm, unit = "county"))
  expect_error(cc_design(matrix(0, 2, 2), hit ~ year | storm, unit = "county"), "data frame")
  P <- matrix(0, 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_warning(expect_error(cc_design(probs = P, unit = "id"), "no unit-periods"), "dropped")
})
