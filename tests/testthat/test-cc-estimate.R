set.seed(12345)

panel <- simulate_storms(n_counties = 40, n_years = 12, storms_per_year = 3, tau = -2)
design <- suppressWarnings(cc_design(panel, hit ~ year | storm, unit = "county"))
fit_ht <- cc_estimate(employment ~ hit, data = panel, design = design, estimator = "ht")
fit_hajek <- cc_estimate(employment ~ hit, data = panel, design = design)
fit_ols <- cc_estimate(employment ~ hit, data = panel, design = design, estimator = "ols")

used <- panel[match(design$keys, paste(panel$county, panel$year, sep = ":")), ]
p <- design$probability

test_that("point estimates match the backend estimators and lm", {
  expect_equal(unname(coef(fit_ht)), ht_ate(used$employment, used$hit, p, 1 - p, 1, 0))
  expect_equal(unname(coef(fit_hajek)), hajek_ate(used$employment, used$hit, p, 1 - p, 1, 0))
  expect_equal(unname(coef(fit_ols)), unname(coef(lm(employment ~ hit, data = used))[2]))

  # Hajek is WLS with inverse probability of the observed arm.
  w <- ifelse(used$hit == 1, 1 / p, 1 / (1 - p))
  expect_equal(unname(coef(fit_hajek)), unname(coef(lm(employment ~ hit, data = used, weights = w))[2]))
})

test_that("HT variance equals the backend CC ATE variance", {
  y_obs <- c(used$hit * used$employment, -(1 - used$hit) * used$employment)
  expect_equal(
    vcov(fit_ht)[1, 1],
    cc_ate_variance(y_obs, design$prepared$joint_probabilities)
  )
})

test_that("Hajek recovers tau and OLS picks up the coastal selection", {
  se <- sqrt(vcov(fit_hajek)[1, 1])
  expect_lt(abs(coef(fit_hajek) - (-2)), 3 * se)
  # Coastal counties are hit more and have lower employment.
  expect_lt(coef(fit_ols), -2 - 3 * sqrt(vcov(fit_ols)[1, 1]))
})

test_that("CC is exact for HT under the sharp null, and conservative otherwise", {
  design_toy <- cc_design(toy_panel(), hit ~ year | storm, unit = "county")
  y0 <- c(12.1, 11.8, 10.2, 10.5, 11.2, 10.7, 9.4, 12.6, 11.0, 10.1, 12.3, 9.9)
  effect <- c(1, -2, 0.5, 3, -1, 2, 0, 1.5, -0.5, 2.5, 1, -3)

  over_design <- function(tau) {
    t(apply(toy_perms, 1, function(slots) {
      data <- toy_panel(slots)
      data$y <- y0 + tau * data$hit
      fit <- cc_estimate(y ~ hit, data = data, design = design_toy, estimator = "ht")
      c(coef(fit), vcov(fit))
    }))
  }

  # Sharp null: same outcome under every assignment.
  null <- over_design(0)
  expect_equal(mean(null[, 2]), mean((null[, 1] - mean(null[, 1]))^2))

  # Heterogeneous effects: unbiased point estimate, conservative variance.
  het <- over_design(effect)
  expect_equal(mean(het[, 1]), mean(effect))
  expect_gte(mean(het[, 2]), mean((het[, 1] - mean(het[, 1]))^2))
})

test_that("methods return the estimate and its CC variance", {
  expect_equal(fit_hajek$estimator, "hajek")
  expect_identical(vcovCC(fit_ht), vcov(fit_ht))
  expect_equal(dimnames(vcov(fit_ht)), list("hit", "hit"))
  expect_named(coef(fit_ht), "hit")
  expect_equal(nobs(fit_ht), length(design$keys))

  se <- sqrt(vcov(fit_hajek)[1, 1])
  expect_equal(
    unname(confint(fit_hajek)[1, ]),
    unname(coef(fit_hajek) + c(-1, 1) * qnorm(0.975) * se)
  )

  expect_output(print(fit_ht), "Horvitz-Thompson")
  expect_output(print(summary(fit_ols)), "OLS")
  expect_s3_class(summary(fit_hajek), "summary.cc_fit")
})

test_that("broom, lmtest, and modelsummary work with cc_fit", {
  skip_if_not_installed("broom")
  tidy_fit <- broom::tidy(fit_hajek, conf.int = TRUE)
  expect_named(tidy_fit, c("term", "estimate", "std.error", "statistic", "p.value",
                           "conf.low", "conf.high"))
  expect_equal(tidy_fit$std.error, sqrt(vcov(fit_hajek)[1, 1]))
  expect_equal(broom::glance(fit_hajek)$components, design$prepared$n_components)

  skip_if_not_installed("lmtest")
  ct <- lmtest::coeftest(fit_hajek, vcov. = vcovCC)
  expect_equal(ct[1, "Std. Error"], sqrt(vcov(fit_hajek)[1, 1]))

  skip_if_not_installed("modelsummary")
  expect_no_error(modelsummary::modelsummary(list(HT = fit_ht, Hajek = fit_hajek),
                                             output = "data.frame"))
})

test_that("cc_estimate rejects malformed inputs", {
  # Formula
  expect_error(cc_estimate(employment ~ hit + year, panel, design), "no covariates")
  expect_error(cc_estimate(~ hit, panel, design), "no covariates")
  expect_error(cc_estimate(jobs ~ hit, panel, design), "jobs")
  expect_error(cc_estimate(employment ~ treated, panel, design), "treated")

  # Design and estimator
  expect_error(cc_estimate(employment ~ hit, panel, list()), "cc_design")
  expect_error(cc_estimate(employment ~ hit, panel, design, estimator = "iv"))

  # Data problems
  bad <- panel
  bad$hit[1] <- 0.5
  expect_error(cc_estimate(employment ~ hit, bad, design), "binary")
  bad <- panel
  bad$employment[bad$hit == 1][1] <- NA
  expect_error(cc_estimate(employment ~ hit, bad, design), "missing")
  expect_error(cc_estimate(employment ~ hit, panel[-which(panel$hit == 1)[1], ], design),
               "missing from `data`")
  extra <- rbind(panel, transform(panel[1, ], county = 99))
  expect_message(cc_estimate(employment ~ hit, extra, design), "not in the design")
  expect_error(cc_estimate(employment ~ hit, rbind(panel, panel[1, ]), design), "one row")
})

test_that("a negative CC variance gives NA standard errors, not zero or NaN", {
  set.seed(21)
  panel <- simulate_storms(n_counties = 15, n_years = 20, storms_per_year = 2)
  design <- suppressWarnings(cc_design(panel, hit ~ year | storm, unit = "county"))
  expect_warning(fit <- cc_estimate(employment ~ hit, panel, design), "negative")

  expect_lt(fit$cc_variance, 0)
  expect_true(is.na(vcov(fit)[1, 1]))
  expect_identical(vcovCC(fit), vcov(fit))
  expect_true(all(is.na(summary(fit)$coefficients[, -1])))
  expect_true(all(is.na(confint(fit))))
  tidy_fit <- tidy.cc_fit(fit, conf.int = TRUE)
  expect_true(all(is.na(tidy_fit[c("std.error", "statistic", "p.value", "conf.low", "conf.high")])))
  expect_false(is.na(coef(fit)))

  skip_if_not_installed("lmtest")
  expect_no_warning(ct <- lmtest::coeftest(fit, vcov. = vcovCC))
  expect_true(is.na(ct[1, "Std. Error"]))
})

test_that("negative single-draw CC variances are noise around a conservative mean", {
  # Re-randomise storms on the panel above: individual CC estimates can be
  # negative, but their mean is at least the true variance of the estimator.
  set.seed(21)
  panel <- simulate_storms(n_counties = 15, n_years = 20, storms_per_year = 2)
  design <- suppressWarnings(cc_design(panel, hit ~ year | storm, unit = "county"))
  rows <- match(design$keys, paste(panel$county, panel$year, sep = ":"))
  y0 <- panel$employment[rows] + 2 * panel$hit[rows]

  hits <- panel[panel$hit == 1, ]
  labels <- strsplit(hits$storm, ";")
  storm <- unlist(labels)
  storm_year <- tapply(rep(hits$year, lengths(labels)), storm, unique)
  footprint <- split(rep(hits$county, lengths(labels)), storm)
  county <- panel$county[rows]
  year <- panel$year[rows]
  p <- design$probability
  N <- length(rows)

  set.seed(1)
  draws <- t(replicate(2000, {
    new_year <- stats::setNames(sample(storm_year), names(storm_year))
    d <- integer(N)
    for (s in names(storm_year)) d[year == new_year[[s]] & county %in% footprint[[s]]] <- 1L
    y <- y0 - 2 * d
    c(ht_ate(y, d, p, 1 - p, 1, 0),
      cc_variance_one_draw(c(d * y, -(1 - d) * y), design$prepared, denom = N))
  }))
  expect_gt(mean(draws[, 2] < 0), 0)
  expect_gte(mean(draws[, 2]), 0.9 * var(draws[, 1]))
  expect_lt(abs(mean(draws[, 1]) - (-2)), 4 * sd(draws[, 1]) / sqrt(nrow(draws)))
})
