test_that("two-exposure point estimators use unit-specific design probabilities", {
  outcome <- c(10, 20, 30, 40)
  exposure <- c("near", "none", "near", "other")
  probability_near <- c(0.5, 0.5, 0.25, 0.5)
  probability_none <- c(0.25, 0.5, 0.5, 0.25)

  expect_equal(
    ht_estimate(outcome, exposure, probability_near, probability_none, "near", "none"),
    (10 / 0.5 + 30 / 0.25 - 20 / 0.5) / 4
  )
  expect_equal(
    hajek_estimate(outcome, exposure, probability_near, probability_none, "near", "none"),
    (10 / 0.5 + 30 / 0.25) / (1 / 0.5 + 1 / 0.25) - 20
  )
})

test_that("Hájek estimator rejects an unrealized exposure arm", {
  expect_error(
    hajek_estimate(c(1, 2), c("A", "other"), c(.5, .5), c(.5, .5), "A", "B"),
    "weighted count"
  )
})
