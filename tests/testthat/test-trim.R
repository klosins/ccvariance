# Four units, enumerated draws. A, B and D are independent fair coins. C is
# treated in 2 of 48 draws, and only when A and B are not, so C links A and B.
trim_draws <- local({
  base <- expand.grid(A = 0:1, B = 0:1, D = 0:1, copy = 1:6)
  base$C <- as.integer(base$A == 0 & base$B == 0 & base$copy == 1)
  do.call(rbind, lapply(seq_len(nrow(base)), function(b) {
    data.frame(draw = b, id = c("A", "B", "C", "D"),
               d = unlist(base[b, c("A", "B", "C", "D")], use.names = FALSE))
  }))
})
trim_des <- cc_design(draws = trim_draws, unit = "id", treatment = "d")
rest_des <- cc_design(draws = trim_draws[trim_draws$id != "C", ], unit = "id", treatment = "d")

test_that("trimming a design equals building it on the retained units", {
  trimmed <- ccvariance:::.trim_design(trim_des, 0.05)
  expect_equal(trimmed$keys, c("A", "B", "D"))
  expect_equal(trimmed$probability, rest_des$probability)
  expect_equal(trimmed$prepared, rest_des$prepared)
  # C's link between A and B goes with it.
  expect_equal(trim_des$prepared$n_components, 2L)
  expect_equal(trimmed$prepared$n_components, 3L)
  expect_equal(trimmed$redraw(NULL), rest_des$redraw(NULL))
  expect_identical(ccvariance:::.trim_design(trim_des, 0), trim_des)
})

test_that("only the lower side is trimmed, and the cutoff itself is kept", {
  p <- c(a = 0, b = 0.04, c = 1 - exp(log(19) - log(20)), d = 0.5, e = 0.97, f = 1)
  P <- outer(p, p)
  diag(P) <- p
  des <- suppressWarnings(cc_design(probs = P, unit = "id", treatment = "d"))
  trimmed <- ccvariance:::.trim_design(des, 0.05)
  expect_equal(trimmed$keys, c("c", "d", "e"))
  expect_equal(trimmed$dropped, "f")
  data <- data.frame(id = names(p), d = c(0, 0, 1, 0, 1, 1), y = c(1, 4, 2, 7, 5, 3))
  s <- suppressWarnings(cc_summary(lm(y ~ d, data), des, "plugin", "sample"))
  expect_equal(s$n_trimmed, 2L)
  expect_equal(s$nobs, 4L)
  expect_equal(nobs(s$fit), 4)
})

# A storm panel long enough that one-storm counties fall below 5%.
set.seed(31)
long <- simulate_storms(n_counties = 20, n_years = 26, storms_per_year = 2, max_radius = 1)
long$x <- rnorm(nrow(long))
long$w <- runif(nrow(long), 0.5, 2)
long$cell <- paste(long$county, long$year, sep = ":")
long_des <- suppressWarnings(cc_design(long, hit ~ year | storm, unit = "county"))
long_p <- cc_propensity(long_des, long)
kept <- long[long_p >= 0.05, ]
keep_cell <- long_des$probability >= 0.05
P <- long_des$prepared$joint_probabilities[seq_along(keep_cell), seq_along(keep_cell)]
dimnames(P) <- list(long_des$keys, long_des$keys)
kept_des <- cc_design(probs = P[keep_cell, keep_cell], unit = "cell", treatment = "hit")

test_that("every front end matches the regression and design on the retained rows", {
  expect_true(any(long_p == 0) && any(long_p > 0 & long_p < 0.05) && nrow(kept) > 0L)
  fits <- list(
    list(lm(attendance ~ hit + x, long, weights = w), lm(attendance ~ hit + x, kept, weights = w))
  )
  if (requireNamespace("fixest", quietly = TRUE)) {
    fits <- c(fits, list(list(fixest::feols(attendance ~ hit + x | county + year, long),
                              fixest::feols(attendance ~ hit + x | county + year, kept))))
  }
  for (f in fits) {
    s <- cc_summary(f[[1L]], long_des)
    ref <- cc_summary(f[[2L]], kept_des, trim = 0)
    expect_equal(s$tidy, ref$tidy)
    expect_equal(s$n_trimmed, nrow(long) - nrow(kept))
    expect_equal(coef(s$fit), coef(f[[2L]]))
    expect_message(V <- vcovCC(f[[1L]], long_des), "Dropped")
    expect_equal(V, ref$vcov)
    expect_message(ci <- suppressWarnings(cc_confint(f[[1L]], long_des)), "Dropped")
    expect_equal(ci, suppressWarnings(cc_confint(f[[2L]], kept_des, trim = 0)))
    # Trimming by hand first gives the same answer as the default.
    expect_silent(by_hand <- vcovCC(f[[2L]], long_des))
    expect_equal(by_hand, ref$vcov)
  }
  expect_output(print(s), "below 0.05 dropped")
  expect_no_message(cc_summary(fits[[1L]][[1L]], long_des, trim = 0))
  expect_equal(cc_summary(fits[[1L]][[1L]], long_des, trim = 0)$nobs, nrow(long))
})

test_that("the sharp-null check runs on the retained rows", {
  set.seed(4)
  a <- cc_sharp_null(lm(attendance ~ hit + x, long), long_des, B = 15)
  set.seed(4)
  b <- cc_sharp_null(lm(attendance ~ hit + x, kept), long_des, B = 15)
  expect_equal(a$estimates, b$estimates)
  expect_equal(a$calibration, b$calibration)
  expect_equal(a$n_trimmed, nrow(long) - nrow(kept))
  expect_output(print(a), "below 0.05 dropped")
})

test_that("cc_estimate refits and averages over retained rows", {
  fit <- lm(attendance ~ hit + x, long)
  refit <- lm(attendance ~ hit + x, kept)
  use <- long_p >= 0.05
  e <- resid(refit)
  d <- kept$hit
  p <- long_p[use]
  i <- match(paste(kept$county, kept$year, sep = ":"), kept_des$keys)
  for (estimator in c("ht", "hajek")) {
    est <- suppressWarnings(cc_estimate(fit, long_des, estimator))
    fun <- if (estimator == "ht") ht_estimate else hajek_estimate
    expect_equal(unname(coef(est)), coef(refit)[["hit"]] + unname(fun(e, d, p, 1 - p, 1, 0)))
    v <- scalar_cc_reference(e[order(i)], d[order(i)], p[order(i)], estimator,
                             kept_des$prepared$joint_probabilities,
                             kept_des$prepared$components)
    expect_equal(est$cc_variance, v)
    expect_equal(nobs(est), sum(use))
    # Trimming by hand first gives the same answer as the default.
    by_hand <- suppressWarnings(cc_estimate(refit, long_des, estimator))
    expect_equal(coef(est), coef(by_hand))
    expect_equal(est$cc_variance, by_hand$cc_variance)
    expect_equal(est$n_trimmed, sum(!use))
  }
  expect_output(print(est), "below 0.05 dropped")
  expect_equal(nobs(suppressWarnings(cc_estimate(fit, long_des, trim = 0))), sum(long_p > 0))
})

test_that("trim is checked, and failed refits say what to do", {
  fit <- lm(attendance ~ hit, long)
  for (bad in list(-0.1, 1, 5, NA_real_, "a", c(0.1, 0.2))) {
    expect_error(vcovCC(fit, long_des, trim = bad), "`trim` must be")
    expect_error(cc_estimate(fit, long_des, trim = bad), "`trim` must be")
  }
  expect_error(vcovCC(fit, long_des, trim = 0.99), "below `trim`")
  expect_error(vcovCC(lm(y ~ d, data.frame(id = c("A", "B", "C", "D"), d = c(1, 0, 0, 1), y = 1:4)),
                      trim_des, trim = 0.9), "below `trim`")
  outside <- long$w
  by_vector <- lm(attendance ~ hit, long, weights = outside)
  expect_error(vcovCC(by_vector, long_des), "Could not refit")
  skip_if_not_installed("fixest")
  first <- seq_len(nrow(long)) <= 500
  by_index <- fixest::feols(attendance ~ hit, long, subset = first)
  expect_error(vcovCC(by_index, long_des), "Could not refit|every remaining row")
})
