test_that("cc_variance matches a hand calculation", {
  EZZ <- matrix(
    c(
      0.5, 0.0, 0.25, 0.25,
      0.0, 0.5, 0.25, 0.25,
      0.25, 0.25, 0.5, 0.0,
      0.25, 0.25, 0.0, 0.5
    ),
    nrow = 4,
    byrow = TRUE
  )

  y_obs <- c(2, 0, 1, 0)
  expected <- 0.25

  expect_equal(cc_variance_from_ezz(y_obs, EZZ), expected)

  components <- c(1L, 1L, 2L, 2L)
  expect_equal(cc_variance_from_ezz(y_obs, EZZ, components = components), expected)
  expect_equal(cc_variance_one_draw(y_obs, prepare_cc_estimator(EZZ)), expected)
})

test_that("cc_two_exposure_variance applies the intended denominator", {
  EZZ <- matrix(
    c(
      0.5, 0.0, 0.25, 0.25,
      0.0, 0.5, 0.25, 0.25,
      0.25, 0.25, 0.5, 0.0,
      0.25, 0.25, 0.0, 0.5
    ),
    nrow = 4,
    byrow = TRUE
  )
  y_obs <- c(2, 0, -1, 0)

  expect_equal(
    cc_two_exposure_variance(y_obs, EZZ, y_convention = "signed_unscaled"),
    cc_variance_from_ezz(y_obs, EZZ, denom = 2)
  )
  expect_equal(
    cc_two_exposure_variance(2 * y_obs, EZZ, y_convention = "finite_population_mean"),
    cc_variance_from_ezz(2 * y_obs, EZZ, denom = 4)
  )
})

test_that("chunked CC evaluation equals one-draw reference evaluation", {
  EZZ <- matrix(
    c(
      0.5, 0.0, 0.25, 0.25,
      0.0, 0.5, 0.25, 0.25,
      0.25, 0.25, 0.5, 0.0,
      0.25, 0.25, 0.0, 0.5
    ),
    nrow = 4,
    byrow = TRUE
  )
  prepared <- prepare_cc_estimator(EZZ)
  Q <- cc_observable_pair_weights(prepared)
  observed_outcomes <- cbind(c(2, 0, 1, 0), c(0, 3, 0, -2))

  expect_equal(
    cc_variance_chunked(observed_outcomes, Q, denom = 2),
    c(
      cc_variance_one_draw(observed_outcomes[, 1], prepared, denom = 2),
      cc_variance_one_draw(observed_outcomes[, 2], prepared, denom = 2)
    )
  )
})
