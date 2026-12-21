set.seed(12345)

panel <- simulate_storms(n_counties = 40, n_years = 12, storms_per_year = 3, tau = -2)
design <- suppressWarnings(cc_design(panel, hit ~ year | storm, unit = "county"))
used <- panel[match(design$keys, paste(panel$county, panel$year, sep = ":")), ]
p <- unname(design$probability)
raw <- lm(attendance ~ 0 + hit, used)
fit_ht <- cc_estimate(raw, design, estimator = "ht")
fit_hajek <- cc_estimate(raw, design)
EZZ <- design$prepared$joint_probabilities

test_that("the estimate is the predicted effect plus weighted residuals", {
  e <- resid(raw)
  expect_equal(unname(coef(fit_ht)), coef(raw)[["hit"]] + ht_estimate(e, used$hit, p, 1 - p, 1, 0))
  expect_equal(vcov(fit_ht)[1, 1],
               cc_two_exposure_variance(c(used$hit * e, -(1 - used$hit) * e), EZZ))
  # With no controls, Hajek is the plain Hajek estimator: WLS with inverse
  # probability of the observed arm.
  expect_equal(unname(coef(fit_hajek)), hajek_estimate(used$attendance, used$hit, p, 1 - p, 1, 0))
  w <- ifelse(used$hit == 1, 1 / p, 1 / (1 - p))
  expect_equal(unname(coef(fit_hajek)), unname(coef(lm(attendance ~ hit, data = used, weights = w))[2]))
})

test_that("controls and fixed effects enter through the fit", {
  skip_if_not_installed("fixest")
  fit <- fixest::feols(attendance ~ hit | county + year, used)
  e <- resid(fit)
  tau <- coef(fit)[["hit"]]
  adj_ht <- cc_estimate(fit, design, "ht")
  adj_hajek <- cc_estimate(fit, design)
  expect_equal(unname(coef(adj_ht)), tau + ht_estimate(e, used$hit, p, 1 - p, 1, 0))
  expect_equal(unname(coef(adj_hajek)), tau + hajek_estimate(e, used$hit, p, 1 - p, 1, 0))
  expect_equal(vcov(adj_ht)[1, 1],
               cc_two_exposure_variance(c(used$hit * e, -(1 - used$hit) * e), EZZ))
  # Same answer from explicit dummies; HT is now as tight as Hajek.
  dummies <- lm(attendance ~ hit + factor(county) + factor(year), used)
  expect_equal(coef(cc_estimate(dummies, design, "ht")), coef(adj_ht), tolerance = 1e-6)
  expect_lt(vcov(adj_ht)[1, 1], 2 * vcov(adj_hajek)[1, 1])
  expect_lt(abs(coef(adj_hajek) - (-2)), 3 * sqrt(vcov(adj_hajek)[1, 1]))
  expect_lt(abs(coef(adj_ht) - (-2)), 3 * sqrt(vcov(adj_ht)[1, 1]))

  # With treatment interacted with a control, the predicted effect is averaged
  # over rows.
  used$x <- used$county / 40
  inter <- lm(attendance ~ hit * x, used)
  b <- coef(inter)
  expect_equal(unname(coef(suppressWarnings(cc_estimate(inter, design, "ht")))),
               mean(b[["hit"]] + b[["hit:x"]] * used$x) +
                 ht_estimate(resid(inter), used$hit, p, 1 - p, 1, 0))

  # A regression on part of the design averages over its own rows.
  half <- used[used$year <= 6, ]
  part <- cc_estimate(lm(attendance ~ hit, half), design, "ht")
  expect_equal(nobs(part), nrow(half))
  ph <- p[used$year <= 6]
  half_fit <- lm(attendance ~ hit, half)
  expect_equal(unname(coef(part)),
               coef(half_fit)[["hit"]] + ht_estimate(resid(half_fit), half$hit, ph, 1 - ph, 1, 0))
})

test_that("CC is exact for HT under the sharp null, and conservative otherwise", {
  design_toy <- cc_design(toy_panel(), hit ~ year | storm, unit = "county")
  y0 <- c(12.1, 11.8, 10.2, 10.5, 11.2, 10.7, 9.4, 12.6, 11.0, 10.1, 12.3, 9.9)
  effect <- c(1, -2, 0.5, 3, -1, 2, 0, 1.5, -0.5, 2.5, 1, -3)

  over_design <- function(tau) {
    t(apply(toy_perms, 1, function(slots) {
      data <- toy_panel(slots)
      data$y <- y0 + tau * data$hit
      i <- match(design_toy$keys, paste(data$county, data$year, sep = ":"))
      y <- data$y[i]
      d <- data$hit[i]
      pt <- unname(design_toy$probability)
      c(ht_estimate(y, d, pt, 1 - pt, 1, 0),
        cc_two_exposure_variance(c(d * y, -(1 - d) * y), design_toy$prepared$joint_probabilities))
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

test_that("cc_summary reports a cc_estimate fit with confidence intervals", {
  for (fit in list(fit_ht, fit_hajek)) {
    s <- cc_summary(fit, level = 0.9)
    expect_equal(s$tidy$estimate, unname(coef(fit)))
    expect_equal(s$tidy$std.error, sqrt(vcov(fit)[1, 1]))
    expect_equal(c(s$tidy$conf.low, s$tidy$conf.high), unname(confint(fit, level = 0.9)[1, ]))
    expect_equal(s$nobs, nobs(fit))
  }
  expect_output(print(cc_summary(fit_ht)), "Horvitz-Thompson treatment effect.*95% low")
  expect_output(print(cc_summary(fit_hajek, level = 0.9)), "Hajek treatment effect.*90% low")
  expect_equal(names(cc_summary(fit_hajek)$tidy), names(cc_summary(raw, design)$tidy))
  expect_error(cc_summary(fit_hajek, trim = 0), "Set `trim` in `cc_estimate\\(\\)`")
  expect_error(cc_summary(fit_hajek, residual = "plugin"), "do not apply")
  expect_error(cc_summary(fit_hajek, level = 2), "Confidence level")

  skip_if_not_installed("modelsummary")
  tab <- modelsummary::modelsummary(list(reg = cc_summary(raw, design), Hajek = cc_summary(fit_hajek)),
                                    statistic = "conf.int", output = "data.frame")
  expect_true(any(grepl("CC (Hajek)", tab$Hajek, fixed = TRUE)))
})

test_that("cc_estimate rejects malformed inputs", {
  expect_error(cc_estimate(attendance ~ hit, design), "`lm` or `feols`")
  expect_error(cc_estimate(raw, list()), "cc_design")
  expect_error(cc_estimate(raw, design, estimator = "ols"))
  extra <- rbind(used, transform(used[1, ], county = 99))
  expect_error(cc_estimate(lm(attendance ~ 0 + hit, extra), design), "not unit-periods of the design")
  expect_error(cc_estimate(lm(attendance ~ 0 + hit, rbind(used, used[1, ])), design), "one row")
  expect_error(cc_estimate(lm(attendance ~ 0 + year, used), design), "must enter the regression")
})

test_that("a negative CC variance gives NA standard errors, not zero or NaN", {
  set.seed(21)
  panel <- simulate_storms(n_counties = 15, n_years = 20, storms_per_year = 2)
  design <- suppressWarnings(cc_design(panel, hit ~ year | storm, unit = "county"))
  used <- panel[paste(panel$county, panel$year, sep = ":") %in% design$keys, ]
  expect_warning(fit <- cc_estimate(lm(attendance ~ 0 + hit, used), design), "negative")

  expect_lt(fit$cc_variance, 0)
  expect_true(is.na(vcov(fit)[1, 1]))
  expect_identical(vcovCC(fit), vcov(fit))
  expect_true(all(is.na(summary(fit)$coefficients[, -1])))
  expect_true(all(is.na(confint(fit))))
  expect_output(print(cc_summary(fit)), "NA")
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
  y0 <- panel$attendance[rows] + 2 * panel$hit[rows]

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
    c(ht_estimate(y, d, p, 1 - p, 1, 0),
      cc_variance_one_draw(c(d * y, -(1 - d) * y), design$prepared, denom = N))
  }))
  expect_gt(mean(draws[, 2] < 0), 0)
  expect_gte(mean(draws[, 2]), 0.9 * var(draws[, 1]))
  expect_lt(abs(mean(draws[, 1]) - (-2)), 4 * sd(draws[, 1]) / sqrt(nrow(draws)))
})
