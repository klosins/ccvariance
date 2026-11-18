test_that("unequal-probability HT is unbiased and its variance slack is exact", {
  p <- c(.2, .4, .6, .8)
  ref <- bernoulli_reference(p)
  y0 <- c(2, -1, 4, 7)
  tau <- c(1, 3, -2, 4)
  estimates <- variances <- numeric(nrow(ref$D))
  for (r in seq_len(nrow(ref$D))) {
    d <- ref$D[r, ]
    y <- y0 + d * tau
    data <- data.frame(id = letters[1:4], d = d, y = y)
    estimates[r] <- ht_estimate(y, d, p, 1 - p, 1, 0)
    variances[r] <- cc_two_exposure_variance(c(d * y, -(1 - d) * y),
                                             ref$design$prepared$joint_probabilities)
    expect_equal(variances[r], scalar_cc_reference(y, d, p, "ht",
      ref$design$prepared$joint_probabilities, rep(1:4, 2)))
  }
  expected <- sum(ref$mass * estimates)
  true_variance <- sum(ref$mass * (estimates - expected)^2)
  expect_equal(expected, mean(tau))
  # S induces C/(C-1) times the dispersion of component effect totals.
  slack <- 4 / 3 * sum((tau - mean(tau))^2) / 4^2
  expect_equal(sum(ref$mass * variances) - true_variance, slack)
})

test_that("Hajek variance scores match the scalar estimating equations", {
  p <- c(.2, .4, .6, .8)
  ref <- bernoulli_reference(p)
  for (r in which(rowSums(ref$D) > 0 & rowSums(ref$D) < 4)) {
    d <- ref$D[r, ]
    y <- c(2, -1, 4, 7) + d * c(1, 3, -2, 4)
    data <- data.frame(id = letters[1:4], d = d, y = y)
    for (estimator in "hajek") {
      fit <- suppressWarnings(cc_estimate(lm(y ~ 0 + d, data), ref$design, estimator))
      expect_equal(vcov(fit)[1, 1], scalar_cc_reference(y, d, p, estimator,
        ref$design$prepared$joint_probabilities, rep(1:4, 2)))
      weights <- ifelse(d == 1, 1 / p, 1 / (1 - p))
      expect_equal(unname(coef(fit)), unname(coef(lm(y ~ d, weights = weights))[2]))
      shifted <- transform(data, y = y + 100)
      fit_shift <- suppressWarnings(cc_estimate(lm(y ~ 0 + d, shifted), ref$design, estimator))
      expect_equal(coef(fit_shift), coef(fit))
      expect_equal(vcov(fit_shift), vcov(fit))
    }
  }
})

test_that("complete randomization reduces to the Neyman variance for both estimators", {
  D <- t(combn(6, 3, function(i) as.integer(1:6 %in% i)))
  P <- crossprod(D) / nrow(D)
  dimnames(P) <- list(letters[1:6], letters[1:6])
  design <- cc_design(probs = P, unit = "id", treatment = "d")
  for (r in seq_len(nrow(D))) {
    d <- D[r, ]
    y <- c(2, 4, 1, 5, 7, -2) + d * c(1, 0, -1, 3, 2, 4)
    data <- data.frame(id = letters[1:6], d = d, y = y)
    neyman <- var(y[d == 1]) / 3 + var(y[d == 0]) / 3
    for (estimator in c("ht", "hajek")) {
      fit <- cc_estimate(lm(y ~ d, data), design, estimator)
      expect_equal(unname(coef(fit)), mean(y[d == 1]) - mean(y[d == 0]))
      expect_equal(vcov(fit)[1, 1], neyman)
    }
  }
})

test_that("chunked evaluation matches a weighted finite-design expectation", {
  ref <- bernoulli_reference(c(.2, .4, .6, .8))
  y0 <- c(2, -1, 4, 7)
  y1 <- y0 + c(1, 3, -2, 4)
  Z <- cbind(ref$D, 1 - ref$D)
  Y <- t(sweep(Z, 2, c(y1, -y0), "*"))
  prepared <- ref$design$prepared
  Q <- cc_observable_pair_weights(prepared)
  v <- cc_variance_chunked(Y, Q, 4)
  expect_equal(v, apply(Y, 2, cc_variance_one_draw, prepared = prepared, denom = 4))
  potential <- c(y1, -y0)
  target <- drop(crossprod(potential, prepared$cc_weight_matrix %*% potential)) / 16
  expect_equal(sum(ref$mass * v), target)
})

test_that("row order and outcome scale preserve the expected fit transformations", {
  data <- toy_panel()
  data$y <- seq_len(nrow(data))^2
  design <- cc_design(data, hit ~ year | storm, unit = "county")
  for (estimator in c("ht", "hajek")) {
    fit <- cc_estimate(lm(y ~ 0 + hit, data), design, estimator)
    reversed <- cc_estimate(lm(y ~ 0 + hit, data[nrow(data):1, ]), design, estimator)
    scaled <- cc_estimate(lm(y ~ 0 + hit, transform(data, y = -3 * y)), design, estimator)
    expect_equal(coef(reversed), coef(fit))
    expect_equal(vcov(reversed), vcov(fit))
    expect_equal(coef(scaled), -3 * coef(fit))
    expect_equal(vcov(scaled), 9 * vcov(fit))
  }
})
