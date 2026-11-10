source(testthat::test_path("scripts", "neyman_jackknife_cycle.R"), local = TRUE)

test_that("cycle probabilities and CC expectation agree with exhaustive randomization", {
  # Include n=4: opposite units have identical exposure neighborhoods.
  for (n in c(3L, 4L, 6L)) {
    population <- make_cycle_population(n, x = seq(-1, 1, length.out = n),
                                       epsilon = rep(0, n))
    assignments <- as.matrix(expand.grid(rep(list(0:1), n)))
    data <- lapply(seq_len(nrow(assignments)), function(i) {
      draw_cycle_data(population, assignments[i, ])
    })
    exposures <- do.call(rbind, lapply(data, `[[`, "exposure"))
    indicators <- 1 * cbind(exposures, 1 - exposures)
    ezz <- cycle_joint_probabilities(n)
    expect_equal(ezz, crossprod(indicators) / nrow(indicators))
    prepared <- prepare_cc_estimator(ezz)
    ht <- vapply(data, `[[`, numeric(1), "ht")
    cc <- vapply(data, function(d) cc_variance_one_draw(d$y_obs, prepared, n), numeric(1))
    result <- run_cycle_cc(population, draws = 10L)
    expect_equal(mean(ht), population$true_tau)
    expect_equal(mean((ht - mean(ht))^2), result$summary$true_variance)
    expect_equal(mean(cc), result$summary$expected_cc)
    expect_gte(mean(cc) + 1e-12, result$summary$true_variance)
    expect_equal(prepared$n_components, if (n == 4L) 2L else n)
  }
})

test_that("own treatment is excluded and cycle indices wrap", {
  expect_equal(cycle_exposure(c(1, 0, 1, 0, 1)), c(0L, 1L, 0L, 1L, 0L))
  expect_equal(cycle_exposure(c(0, 0, 1, 0, 1))[1L], 0L)
  expect_equal(cycle_exposure(c(0, 1, 0, 0, 1))[1L], 1L)
})

test_that("Monte Carlo batching leaves assignments and populations fixed", {
  population <- make_cycle_population(10L)
  a <- run_cycle_cc(population, draws = 25L, chunk_size = 1L, keep_draws = TRUE)
  b <- run_cycle_cc(population, draws = 25L, chunk_size = 7L, keep_draws = TRUE)
  expect_equal(a$draws, b$draws)
  expect_equal(a$population, population)
  expect_error(make_cycle_population(2L), "n must")
  expect_error(draw_cycle_data(population, rep(2, 10)), "binary")
})
