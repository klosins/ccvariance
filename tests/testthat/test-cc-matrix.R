test_that("prepare_cc_estimator exposes the paper's mathematical objects", {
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

  expect_equal(prepared$first_order_probabilities, rep(0.5, 4))
  expect_equal(as.integer(prepared$components), c(1L, 1L, 2L, 2L), ignore_attr = TRUE)
  expect_equal(prepared$n_components, 2L)

  expected_V <- matrix(
    c(
      1, -1, 0, 0,
      -1, 1, 0, 0,
      0, 0, 1, -1,
      0, 0, -1, 1
    ),
    nrow = 4,
    byrow = TRUE
  )
  expect_equal(prepared$ht_covariance_weights, expected_V)

  expected_S <- matrix(
    c(
      1, 1, -1, -1,
      1, 1, -1, -1,
      -1, -1, 1, 1,
      -1, -1, 1, 1
    ),
    nrow = 4,
    byrow = TRUE
  )
  expect_equal(prepared$slack_matrix, expected_S)
  expect_equal(prepared$cc_weight_matrix, expected_V + expected_S)
})

test_that("prepare_cc_estimator uses paper-named objects", {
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
  expect_true(prepared$joint_unobservability_graph[1, 2])
  expect_equal(prepared$n_components, 2L)
  expect_equal(prepared$cc_weight_matrix, prepared$ht_covariance_weights + prepared$slack_matrix)
  expect_equal(cc_weight_matrix(EZZ), prepared$cc_weight_matrix)
})
