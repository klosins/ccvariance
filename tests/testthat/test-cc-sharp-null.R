toy_keys <- function(d) paste(d$county, d$year, sep = ":")

test_that("permutation designs redraw from their own distribution", {
  des <- suppressWarnings(cc_design(toy_panel(), hit ~ year | storm, unit = "county"))
  set.seed(3)
  draws <- des$redraw(3000)
  expect_equal(dim(draws), c(3000L, length(des$keys)))
  # Every draw is one of the 24 enumerated assignments.
  support <- vapply(seq_len(nrow(toy_perms)), function(d) {
    p <- toy_panel(toy_perms[d, ])
    paste(p$hit[match(des$keys, toy_keys(p))], collapse = "")
  }, character(1))
  expect_true(all(apply(draws, 1, paste, collapse = "") %in% support))
  expect_equal(colMeans(draws), unname(des$probability), tolerance = 0.05)
})

test_that("propensities line up with data rows", {
  des <- suppressWarnings(cc_design(toy_panel(), hit ~ year | storm, unit = "county"))
  panel <- toy_panel()[12:1, ]
  pi <- cc_propensity(des, panel)
  inside <- toy_keys(panel) %in% des$keys
  expect_equal(pi[inside], unname(des$probability[toy_keys(panel)[inside]]))
  expect_true(all(is.na(pi[!inside])))
})

test_that("sharp-null check reproduces refits over an enumerated design", {
  des <- suppressWarnings(cc_design(draws = toy_draws, unit = "county", period = "year",
                                    treatment = "hit"))
  set.seed(5)
  panel <- toy_panel()
  panel <- panel[toy_keys(panel) %in% des$keys, ]
  panel$y <- rnorm(nrow(panel)) + panel$county
  fit <- lm(y ~ hit, panel)
  sn <- suppressWarnings(cc_sharp_null(fit, des, B = NULL, residual = "plugin", bread = "sample"))
  expect_true(sn$exhaustive)
  expect_equal(sn$B, 24L)

  manual <- vapply(1:24, function(d) {
    hit <- toy_draws$hit[toy_draws$draw == d]
    hit <- hit[match(toy_keys(panel), toy_keys(toy_draws[toy_draws$draw == d, ]))]
    if (length(unique(hit)) < 2L) NA_real_ else coef(lm(panel$y ~ hit))[[2L]]
  }, numeric(1))
  expect_equal(sort(sn$estimates[, "hit"], na.last = TRUE), sort(manual, na.last = TRUE))
  expect_equal(sn$undefined, sum(is.na(manual)))
  cal <- sn$calibration
  expect_equal(cal$null_mean[1L], mean(manual, na.rm = TRUE))
  expect_equal(cal$sd[1L], sd(manual, na.rm = TRUE))
  expect_null(sn$p_values)
  expect_setequal(cal$method, c("CC", "comparison"))
  expect_output(print(sn), "Sharp-null check")
})

test_that("designs without a sampler are refused", {
  P <- matrix(c(0.5, 0.25, 0.25, 0.5), 2, dimnames = list(c("a", "b"), c("a", "b")))
  des <- cc_design(probs = P, unit = "id", treatment = "d")
  expect_null(des$redraw)
  fit <- lm(y ~ d, data.frame(id = c("a", "b"), d = c(1, 0), y = c(1, 2)))
  expect_error(cc_sharp_null(fit, des), "cannot generate assignments")
})
