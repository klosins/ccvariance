test_that("joint_unobservability_components finds zero-pattern components", {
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

  components <- joint_unobservability_components(EZZ)
  expect_equal(as.integer(components), c(1L, 1L, 2L, 2L), ignore_attr = TRUE)
  expect_equal(attr(components, "count"), 2L)
  expect_equal(attr(components, "sizes"), c(2L, 2L))
})

test_that("paper-named graph and component functions expose the construction", {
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

  graph <- joint_unobservability_graph(EZZ)
  expect_false(any(diag(graph)))
  expect_true(graph[1, 2])
  expect_false(graph[1, 3])
  expect_equal(
    as.integer(connected_components(graph)),
    c(1L, 1L, 2L, 2L),
    ignore_attr = TRUE
  )
})

test_that("joint_unobservability_components respects a positive tolerance", {
  EZZ <- matrix(
    c(
      0.5, 1e-4, 0.25,
      1e-4, 0.5, 0.25,
      0.25, 0.25, 0.5
    ),
    nrow = 3,
    byrow = TRUE
  )

  expect_equal(as.integer(joint_unobservability_components(EZZ, tol = 0)), c(1L, 2L, 3L), ignore_attr = TRUE)
  expect_equal(as.integer(joint_unobservability_components(EZZ, tol = 1e-4)), c(1L, 1L, 2L), ignore_attr = TRUE)
})
