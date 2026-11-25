skip_if_not_installed("fixest")

set.seed(11)
vc_panel <- simulate_storms(n_counties = 14, n_years = 6, storms_per_year = 2)
vc_des <- suppressWarnings(cc_design(vc_panel, hit ~ year | storm, unit = "county"))
vc_sub <- vc_panel[paste(vc_panel$county, vc_panel$year, sep = ":") %in% vc_des$keys, ]
vc_sub$x <- rnorm(nrow(vc_sub))
vc_sub$w <- runif(nrow(vc_sub), 0.5, 2)

# Pair weights from the memo's formula, one pair at a time.
memo_A <- function(data, des) {
  i <- match(paste(data$county, data$year, sep = ":"), des$keys)
  cell <- ifelse(data$hit == 1, i, length(des$keys) + i)
  P <- des$prepared$joint_probabilities
  comp <- des$prepared$components
  C <- des$prepared$n_components
  n <- nrow(data)
  A <- matrix(NA_real_, n, n)
  for (a in seq_len(n)) for (b in seq_len(n)) {
    s <- if (comp[cell[a]] == comp[cell[b]]) 1 else -1 / (C - 1)
    A[a, b] <- 1 + (s - 1) * P[cell[a], cell[a]] * P[cell[b], cell[b]] / P[cell[a], cell[b]]
  }
  A
}

test_that("plug-in treatment variance matches the memo's scalar formula", {
  fit <- lm(employment ~ hit + x, vc_sub)
  Dt <- resid(lm(hit ~ x, vc_sub))
  l <- Dt * resid(fit) / sum(Dt^2)
  A <- memo_A(vc_sub, vc_des)
  V <- vcovCC(fit, vc_des, "plugin", "sample")
  expect_equal(V["hit", "hit"], drop(l %*% A %*% l))
  expect_equal(dim(V), c(3L, 3L))
  expect_equal(V, t(V))
})

test_that("restricted residuals equal those of the fit without the regressor", {
  fit <- lm(employment ~ hit + x, vc_sub)
  A <- memo_A(vc_sub, vc_des)
  Dt <- resid(lm(hit ~ x, vc_sub))
  l <- Dt * resid(lm(employment ~ x, vc_sub)) / sum(Dt^2)
  xt <- resid(lm(x ~ hit, vc_sub))
  lx <- xt * resid(lm(employment ~ hit, vc_sub)) / sum(xt^2)
  V <- vcovCC(fit, vc_des, "restricted", "sample")
  expect_equal(V["hit", "hit"], drop(l %*% A %*% l))
  expect_equal(V["x", "x"], drop(lx %*% A %*% lx))
})

test_that("design bread for the treatment is D minus the projected propensity", {
  fit <- lm(employment ~ hit + x, vc_sub)
  pi <- unname(vc_des$probability[match(paste(vc_sub$county, vc_sub$year, sep = ":"), vc_des$keys)])
  g <- fitted(lm(pi ~ x, vc_sub))
  Dt <- resid(lm(hit ~ x, vc_sub))
  l <- (vc_sub$hit - g) * resid(lm(employment ~ x, vc_sub)) / sum(Dt^2)
  A <- memo_A(vc_sub, vc_des)
  expect_equal(vcovCC(fit, vc_des)["hit", "hit"], drop(l %*% A %*% l))
})

test_that("absorbed fixed effects match explicit dummies for every score", {
  dummies <- lm(employment ~ hit + x + hit:x + factor(county) + factor(year), vc_sub, weights = w)
  absorbed <- fixest::feols(employment ~ hit + x + hit:x | county + year, vc_sub, weights = ~w)
  keep <- c("hit", "x", "hit:x")
  for (residual in c("restricted", "plugin")) for (bread in c("design", "sample")) {
    expect_equal(vcovCC(absorbed, vc_des, residual, bread),
                 vcovCC(dummies, vc_des, residual, bread)[keep, keep],
                 tolerance = 1e-6, info = paste(residual, bread))
  }
})

test_that("leave-out residuals match refits without the component", {
  fit <- lm(employment ~ hit + x, vc_sub, weights = w)
  i <- match(paste(vc_sub$county, vc_sub$year, sep = ":"), vc_des$keys)
  comp <- vc_des$prepared$components[i]
  e <- numeric(nrow(vc_sub))
  for (c in unique(comp)) {
    out <- comp == c
    e[out] <- vc_sub$employment[out] -
      predict(lm(employment ~ hit + x, vc_sub[!out, ], weights = w), vc_sub[out, ])
  }
  Dt <- resid(lm(hit ~ x, vc_sub, weights = w))
  l <- vc_sub$w * Dt * e / sum(vc_sub$w * Dt^2)
  A <- memo_A(vc_sub, vc_des)
  expect_equal(vcovCC(fit, vc_des, "leaveout", "sample")["hit", "hit"], drop(l %*% A %*% l))

  one_way <- fixest::feols(employment ~ hit + x | year, vc_sub)
  explicit <- lm(employment ~ hit + x + factor(year), vc_sub)
  for (bread in c("design", "sample")) {
    expect_equal(vcovCC(one_way, vc_des, "leaveout", bread),
                 vcovCC(explicit, vc_des, "leaveout", bread)[c("hit", "x"), c("hit", "x")],
                 tolerance = 1e-6)
  }
  county <- fixest::feols(employment ~ hit | county + year, vc_sub)
  expect_error(vcovCC(county, vc_des, "leaveout"), "not identified")
})

test_that("confidence sets invert the restricted test", {
  fit <- lm(employment ~ hit + x, vc_sub)
  ci <- suppressWarnings(cc_confint(fit, vc_des, level = 0.9))
  expect_equal(ci$type[ci$term == "hit"], "interval")
  A <- memo_A(vc_sub, vc_des)
  pi <- unname(vc_des$probability[match(paste(vc_sub$county, vc_sub$year, sep = ":"), vc_des$keys)])
  g <- fitted(lm(pi ~ x, vc_sub))
  S <- sum(resid(lm(hit ~ x, vc_sub))^2)
  # At each edge b, the statistic restricted at b equals the critical value.
  for (b in unlist(ci[ci$term == "hit", c("lower", "upper")])) {
    l <- (vc_sub$hit - g) * resid(lm(employment - b * hit ~ x, vc_sub)) / S
    expect_equal(abs(coef(fit)[["hit"]] - b) / sqrt(drop(l %*% A %*% l)), qnorm(0.95))
  }

  s <- cc_summary(fit, vc_des, level = 0.9)
  expect_equal(s$tidy$std.error, unname(sqrt(diag(vcovCC(fit, vc_des)))))
  # Zero is inside the set exactly when the test of zero does not reject.
  expect_equal(s$tidy$conf.low <= 0 & s$tidy$conf.high >= 0, s$tidy$p.value >= 0.1)

  plug <- cc_confint(fit, vc_des, "plugin", "sample")
  se <- sqrt(diag(vcovCC(fit, vc_des, "plugin", "sample")))
  expect_equal(plug$lower, unname(coef(fit) - qnorm(0.975) * se))
  expect_equal(plug$upper, unname(coef(fit) + qnorm(0.975) * se))
})

test_that("unbounded and empty sets are reported", {
  core <- list(coef = c(a = 1, b = 1, c = 1), v0 = c(1, 1, -1), v1 = c(0, 2, 0), v2 = c(0.5, 1, 0))
  expect_warning(ci <- ccvariance:::.cc_confint(core, 0.95), "not a bounded interval")
  expect_equal(ci$type, c("unbounded", "unbounded", "empty"))
  expect_equal(ci$lower, c(-Inf, -Inf, NA))
  expect_equal(ci$upper, c(Inf, Inf, NA))
  # `b` rejects only inside a finite gap, which is recorded.
  gap <- attr(ci, "excluded")
  expect_equal(gap$term, "b")
  V <- function(b) 1 + 2 * 2 * (1 - b) + (1 - b)^2
  for (edge in c(gap$lower, gap$upper)) expect_equal((1 - edge)^2, qnorm(0.975)^2 * V(edge))
  expect_lt(gap$lower, gap$upper)
})

test_that("summary plugs into modelsummary and coeftest", {
  skip_if_not_installed("modelsummary")
  skip_if_not_installed("lmtest")
  fit <- fixest::feols(employment ~ hit + x | year, vc_sub)
  s <- cc_summary(fit, vc_des)
  expect_output(print(s), "CC \\(restricted residuals, design bread\\)")
  tab <- modelsummary::modelsummary(list(cc = s, usual = fit), statistic = "conf.int",
                                    output = "data.frame")
  expect_true(any(grepl(sprintf("%.3f", s$tidy$conf.low[1L]), tab$cc, fixed = TRUE)))
  ct <- lmtest::coeftest(fit, vcov. = vcovCC(fit, vc_des), df = Inf)
  expect_equal(unname(ct[, "Pr(>|z|)"]), s$tidy$p.value)
})

test_that("inputs are checked", {
  extra <- rbind(vc_sub, transform(vc_sub[1, ], county = 99))
  expect_error(vcovCC(lm(employment ~ hit, extra), vc_des), "not unit-periods of the design")
  wrong <- vc_panel
  flip <- which(!paste(wrong$county, wrong$year, sep = ":") %in% vc_des$keys)[1L]
  wrong$hit[flip] <- 1 - wrong$hit[flip]
  expect_error(vcovCC(lm(employment ~ hit, wrong), vc_des), "other treatment status")
  expect_error(vcovCC(lm(employment ~ x, vc_sub), vc_des), "must enter the regression")
  expect_error(vcovCC(glm(hit ~ x, binomial, vc_sub), vc_des), "`lm` or `feols`")
  expect_error(vcovCC(lm(employment ~ hit, vc_sub), "design"), "cc_design")
})

test_that("rows treated with probability 0 or 1 are held fixed as their own components", {
  expect_gt(length(vc_des$dropped), 0L)
  full <- vc_panel
  full$x <- rnorm(nrow(full))
  keys <- paste(full$county, full$year, sep = ":")
  i <- match(keys, vc_des$keys)
  fixed <- is.na(i)
  expect_equal(cc_propensity(vc_des, full)[fixed], full$hit[fixed])

  # Memo weights with p = 1 for fixed rows: A_ij = s_ij whenever one is fixed.
  cell <- ifelse(full$hit == 1, i, length(vc_des$keys) + i)
  P <- vc_des$prepared$joint_probabilities
  comp <- vc_des$prepared$components
  C <- vc_des$prepared$n_components + sum(fixed)
  n <- nrow(full)
  A <- matrix(NA_real_, n, n)
  for (a in seq_len(n)) for (b in seq_len(n)) {
    if (a == b) { A[a, b] <- 1; next }
    if (fixed[a] || fixed[b]) { A[a, b] <- -1 / (C - 1); next }
    s <- if (comp[cell[a]] == comp[cell[b]]) 1 else -1 / (C - 1)
    A[a, b] <- 1 + (s - 1) * P[cell[a], cell[a]] * P[cell[b], cell[b]] / P[cell[a], cell[b]]
  }
  fit <- lm(employment ~ hit + x, full)
  Dt <- resid(lm(hit ~ x, full))
  l <- Dt * resid(fit) / sum(Dt^2)
  expect_equal(vcovCC(fit, vc_des, "plugin", "sample", trim = 0)["hit", "hit"], drop(l %*% A %*% l))

  # Design bread: the propensity of a fixed row is its observed treatment.
  pi <- cc_propensity(vc_des, full)
  g <- fitted(lm(pi ~ x, full))
  lr <- (full$hit - g) * resid(lm(employment ~ x, full)) / sum(Dt^2)
  expect_equal(vcovCC(fit, vc_des, trim = 0)["hit", "hit"], drop(lr %*% A %*% lr))

  skip_if_not_installed("fixest")
  absorbed <- fixest::feols(employment ~ hit + x | county + year, full)
  dummies <- lm(employment ~ hit + x + factor(county) + factor(year), full)
  expect_equal(vcovCC(absorbed, vc_des, trim = 0),
               vcovCC(dummies, vc_des, trim = 0)[c("hit", "x"), c("hit", "x")],
               tolerance = 1e-6)
  # The design-weighted average is over rows that can be in either arm.
  expect_equal(nobs(cc_estimate(absorbed, vc_des)), sum(!fixed))
  set.seed(2)
  sn <- cc_sharp_null(absorbed, vc_des, B = 20, compare = NULL, trim = 0)
  expect_equal(sn$undefined, 0L)
})
