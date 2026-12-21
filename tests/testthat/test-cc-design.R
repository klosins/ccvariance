test_that("permutation formula, draws, and probs give the same design", {
  from_formula <- cc_design(toy_panel(), hit ~ year | storm, unit = "county")
  from_draws <- cc_design(draws = toy_draws, unit = "county", period = "year", treatment = "hit")
  P <- from_formula$prepared$joint_probabilities[1:12, 1:12]
  dimnames(P) <- list(from_formula$keys, from_formula$keys)
  from_probs <- cc_design(probs = P, unit = "cell")

  # The 24 permutations are the whole design, so exact = enumerated.
  expect_equal(from_formula$keys, from_draws$keys)
  expect_equal(from_formula$prepared$joint_probabilities, from_draws$prepared$joint_probabilities)
  expect_equal(from_formula$prepared$joint_probabilities, from_probs$prepared$joint_probabilities)
  expect_equal(from_formula$probability, rep(0.5, 12), ignore_attr = TRUE)
  expect_equal(from_formula$prepared$n_components, 4L)
})

test_that("joint matrix over treated and untreated cells matches the indicators", {
  design <- cc_design(draws = toy_draws, unit = "county", period = "year", treatment = "hit")
  D <- t(sapply(split(toy_draws$hit, toy_draws$draw), identity))
  Z <- cbind(D, 1 - D)
  expect_equal(design$prepared$joint_probabilities, crossprod(Z) / nrow(Z), ignore_attr = TRUE)
})

test_that("exact permutation probabilities match simulated storm shuffles", {
  set.seed(3)
  panel <- simulate_storms(n_counties = 15, n_years = 4, storms_per_year = 2)
  counts <- .permutation_counts(panel, "county", "year", "hit", "storm")

  hits <- panel[panel$hit == 1, ]
  labels <- strsplit(hits$storm, ";")
  pairs <- data.frame(storm = unlist(labels), county = rep(hits$county, lengths(labels)),
                      year = rep(hits$year, lengths(labels)))
  storm_year <- tapply(pairs$year, pairs$storm, unique)
  footprints <- split(pairs$county, pairs$storm)
  D <- replicate(20000, {
    new_year <- stats::setNames(sample(storm_year), names(storm_year))
    hit <- integer(nrow(panel))
    for (s in names(storm_year)) {
      hit[panel$year == new_year[[s]] & panel$county %in% footprints[[s]]] <- 1L
    }
    hit
  })
  P_sim <- tcrossprod(D) / ncol(D)

  expect_true(any(grepl(";", panel$storm)))
  expect_lt(max(abs(unname(counts$counts) - P_sim)), 0.02)
})

test_that("unit-periods treated with probability 0 or 1 are dropped", {
  panel <- toy_panel()
  panel <- rbind(panel, data.frame(county = 7, year = 1:2, storm = NA, hit = 0))
  expect_warning(
    design <- cc_design(panel, hit ~ year | storm, unit = "county"),
    "probability 0 or 1"
  )
  expect_equal(design$dropped, c("7:1", "7:2"))
  expect_length(design$keys, 12)
})

test_that("probs is a matrix of joint treatment probabilities between units", {
  P <- matrix(c(0.30, 0.15, 0.15, 0.20), 2, dimnames = list(c("A", "B"), c("A", "B")))
  des <- cc_design(probs = P, unit = "county", treatment = "hit")
  expect_equal(des$keys, c("A", "B"))
  expect_null(des$period)
  data <- data.frame(county = c("B", "A"), year = 2001, hit = c(0, 1), y = c(1, 3))
  expect_equal(cc_propensity(des, data), c(0.2, 0.3))
  expect_error(cc_design(probs = P, unit = "county", period = "year"), "`period` is not used")
  panel <- rbind(data, transform(data, year = 2002))
  expect_error(vcovCC(lm(y ~ hit, panel), des), "one row per `county`")
})

test_that("probs accepts a sparse Matrix and print reports the design", {
  skip_if_not_installed("Matrix")
  design <- cc_design(toy_panel(), hit ~ year | storm, unit = "county")
  P <- design$prepared$joint_probabilities[1:12, 1:12]
  dimnames(P) <- list(design$keys, design$keys)
  sparse <- cc_design(probs = Matrix::Matrix(P, sparse = TRUE), unit = "cell")
  expect_equal(sparse$prepared$joint_probabilities, design$prepared$joint_probabilities)
  expect_output(print(design), "CC components: 4")
})

test_that("simulate_storms returns a consistent storm panel", {
  set.seed(4)
  panel <- simulate_storms(n_counties = 20, n_years = 5, storms_per_year = 2)
  expect_named(panel, c("county", "year", "storm", "hit", "attendance"))
  expect_equal(nrow(panel), 100)
  expect_equal(panel$hit == 1, !is.na(panel$storm))
  storms <- tapply(panel$storm, panel$year, function(s) unique(unlist(strsplit(na.omit(s), ";"))))
  expect_true(all(lengths(storms) == 2))
  expect_length(unique(unlist(storms)), 10)
})

test_that("cc_design rejects malformed inputs", {
  panel <- toy_panel()

  # Missing or ambiguous inputs
  expect_error(cc_design(panel, hit ~ year | storm), "unit")
  expect_error(cc_design(panel, unit = "county"), "exactly one")
  expect_error(
    cc_design(panel, hit ~ year | storm, probs = diag(2), unit = "county"),
    "exactly one"
  )

  # Malformed formulas and columns
  expect_error(cc_design(panel, hit ~ year, unit = "county"), "treatment ~ period \\| group")
  expect_error(cc_design(panel, hit ~ year | hurricane, unit = "county"), "hurricane")
  expect_error(cc_design(panel, hit ~ year | storm, unit = "fips"), "fips")

  # Treatment must be binary
  bad <- panel
  bad$hit[1] <- 2
  expect_error(cc_design(bad, hit ~ year | storm, unit = "county"), "binary")

  # Every treated row names its storm, and each storm has one year
  bad <- panel
  bad$storm[bad$hit == 1][1] <- NA
  expect_error(cc_design(bad, hit ~ year | storm, unit = "county"), "label")
  bad <- panel
  bad$storm[bad$hit == 1] <- "s1"
  expect_error(cc_design(bad, hit ~ year | storm, unit = "county"), "single `year`")

  # One row per unit-period
  expect_error(cc_design(rbind(panel, panel[1, ]), hit ~ year | storm, unit = "county"), "one row")

  # A design with one connected component cannot support CC
  one <- data.frame(county = c(1, 2, 1, 2), year = c(1, 1, 2, 2),
                    storm = c("a", NA, NA, "b"), hit = c(1, 0, 0, 1))
  expect_error(cc_design(one, hit ~ year | storm, unit = "county"), "single connected component")

  # Probabilities
  expect_error(cc_design(probs = matrix(0.5, 2, 2), unit = "county"), "names")
  P <- matrix(c(0.5, 0.1, 0.2, 0.5), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(cc_design(probs = P, unit = "county"), "symmetric")
  P[] <- 1.5
  expect_error(cc_design(probs = P, unit = "county"), "\\[0, 1\\]")

  # Draws
  expect_error(cc_design(draws = toy_draws, unit = "county", period = "year"), "treatment")
  expect_error(
    cc_design(draws = toy_draws[-1], unit = "county", period = "year", treatment = "hit"),
    "draw"
  )
  expect_error(
    cc_design(draws = rbind(toy_draws, toy_draws[1, ]), unit = "county",
              period = "year", treatment = "hit"),
    "at most one row"
  )
})

test_that("permutation probabilities handle overlapping footprints and unequal period slots", {
  # Five storms: two in year 1, one in year 2, two in year 3. Storms
  # overlap across years and year 4 has no slots. Enumerate all 120 shuffles.
  footprint <- list(c(1, 2), c(3, 4), c(1, 3), c(1, 4), c(2, 3))
  slots <- c(1, 1, 2, 3, 3)
  panel_for <- function(permutation) {
    data <- expand.grid(id = 1:4, year = 1:4)
    data$hit <- 0L
    data$storm <- NA_character_
    for (s in 1:5) {
      on <- data$id %in% footprint[[s]] & data$year == slots[permutation[s]]
      data$hit[on] <- 1L
      data$storm[on] <- paste0("s", s)
    }
    data
  }
  permutations <- as.matrix(expand.grid(rep(list(1:5), 5)))
  permutations <- permutations[apply(permutations, 1, function(x) length(unique(x)) == 5), ]
  data <- panel_for(1:5)
  expect_warning(design <- cc_design(data, hit ~ year | storm, unit = "id"), "dropped")
  D <- t(apply(permutations, 1, function(p) panel_for(p)$hit))
  kept <- match(design$keys, paste(data$id, data$year, sep = ":"))
  Z <- cbind(D[, kept], 1 - D[, kept])
  expected <- crossprod(Z) / nrow(Z)
  expect_equal(design$prepared$joint_probabilities, expected)
  expect_identical(design$prepared$joint_probabilities == 0, expected == 0)
})

test_that("omitted untreated draw rows and reordered draws give the same design", {
  full <- cc_design(draws = toy_draws, unit = "county", period = "year", treatment = "hit")
  sparse <- toy_draws[toy_draws$hit == 1, ]
  sparse <- sparse[nrow(sparse):1, ]
  design <- cc_design(draws = sparse, unit = "county", period = "year", treatment = "hit")
  order <- match(full$keys, design$keys)
  order <- c(order, length(order) + order)
  expect_equal(design$prepared$joint_probabilities[order, order], full$prepared$joint_probabilities)
})

test_that("large permutation counts avoid combinatorial overflow", {
  # choose(1040, 520) is infinite in double precision. Each storm has a
  # distinct one-unit footprint, so the exact probabilities are simple.
  data <- data.frame(id = seq_len(1040), year = rep(1:2, each = 520),
                     hit = 1L, storm = paste0("s", seq_len(1040)))
  counts <- ccvariance:::.permutation_counts(data, "id", "year", "hit", "storm")
  expect_true(all(is.finite(counts$counts)))
  expect_equal(unname(diag(counts$counts)), rep(.5, 1040))
  expect_equal(unname(counts$counts[1, 2]), 520 * 519 / (1040 * 1039))
  expect_equal(unname(counts$counts[1, 521]), 520^2 / (1040 * 1039))
})

test_that("storms overlapping in the observed period keep both footprints", {
  # Storms a and b share county 2 in year 1. Enumerate all 6 shuffles.
  footprint <- list(a = 1:2, b = 2:3, c = 4)
  slots <- c(1, 1, 2)
  panel_for <- function(permutation) {
    data <- expand.grid(county = 1:4, year = 1:2)
    data$storm <- NA_character_
    for (s in 1:3) {
      on <- data$county %in% footprint[[s]] & data$year == slots[permutation[s]]
      data$storm[on] <- ifelse(is.na(data$storm[on]), names(footprint)[s],
                               paste(data$storm[on], names(footprint)[s], sep = ";"))
    }
    data$hit <- as.integer(!is.na(data$storm))
    data
  }
  data <- panel_for(1:3)
  expect_equal(data$storm[2], "a;b")

  permutations <- as.matrix(expand.grid(1:3, 1:3, 1:3))
  permutations <- permutations[apply(permutations, 1, function(x) length(unique(x)) == 3), ]
  D <- t(apply(permutations, 1, function(p) panel_for(p)$hit))
  counts <- .permutation_counts(data, "county", "year", "hit", "storm")
  expect_equal(unname(counts$counts), crossprod(D) / nrow(D))
  Z <- cbind(D, 1 - D)
  expect_identical(unname(counts$zeros), unname(crossprod(Z) == 0))

  # A single label drops county 2 from storm b's footprint.
  single <- data
  single$storm[2] <- "a"
  expect_false(isTRUE(all.equal(
    unname(.permutation_counts(single, "county", "year", "hit", "storm")$counts),
    crossprod(D) / nrow(D)
  )))
})

# Enumerate a label-permutation design and build the same design from draws.
enumerated_trial <- function(data, cluster = NULL, within = NULL) {
  cl <- if (is.null(cluster)) seq_len(nrow(data)) else match(data[[cluster]], unique(data[[cluster]]))
  st <- if (is.null(within)) rep(1L, nrow(data)) else match(data[[within]], unique(data[[within]]))
  first <- !duplicated(cl)
  per_stratum <- lapply(split(seq_len(sum(first)), st[first]), function(g) {
    combn(length(g), sum(data$d[first][g]), function(on) replace(integer(length(g)), on, 1L),
          simplify = FALSE)
  })
  grid <- expand.grid(lapply(per_stratum, seq_along))
  order_in_strata <- unlist(split(seq_len(sum(first)), st[first]))
  do.call(rbind, lapply(seq_len(nrow(grid)), function(r) {
    hit <- integer(sum(first))
    hit[order_in_strata] <- unlist(Map(function(s, k) s[[k]], per_stratum, grid[r, ]))
    data.frame(draw = r, id = data$id, d = hit[cl])
  }))
}

expect_same_design <- function(formula_design, draws) {
  ref <- cc_design(draws = draws, unit = "id", treatment = "d")
  expect_equal(formula_design$keys, ref$keys)
  expect_equal(formula_design$probability, ref$probability)
  expect_equal(formula_design$prepared$joint_probabilities, ref$prepared$joint_probabilities)
  expect_identical(formula_design$prepared$joint_probabilities == 0,
                   ref$prepared$joint_probabilities == 0)
  expect_equal(formula_design$prepared$n_components, ref$prepared$n_components)
  support <- unique(apply(ref$redraw(NULL), 1, paste, collapse = ""))
  set.seed(4)
  draws <- formula_design$redraw(400)
  expect_setequal(unique(apply(draws, 1, paste, collapse = "")), support)
}

test_that("label permutation designs match enumeration", {
  trial <- data.frame(id = letters[1:7], d = c(1, 1, 0, 0, 0, 1, 0),
                      block = c(1, 1, 1, 1, 2, 2, 2), school = c(1, 1, 2, 2, 3, 3, 4))
  # Complete randomisation: 3 of 7.
  expect_same_design(cc_design(trial, d ~ 1, unit = "id"), enumerated_trial(trial))
  # Stratified: 2 of 4 and 1 of 3.
  expect_same_design(cc_design(trial, d ~ 1, unit = "id", within = "block"),
                     enumerated_trial(trial, within = "block"))
  # Cluster: schools treated together.
  clustered <- transform(trial, d = c(1, 1, 0, 0, 1, 1, 0))
  expect_same_design(cc_design(clustered, d ~ 1 | school, unit = "id"),
                     enumerated_trial(clustered, cluster = "school"))
  # Matched pairs: each pair is a component.
  pairs <- data.frame(id = letters[1:6], d = c(1, 0, 0, 1, 1, 0), pair = c(1, 1, 2, 2, 3, 3))
  design <- cc_design(pairs, d ~ 1, unit = "id", within = "pair")
  expect_same_design(design, enumerated_trial(pairs, within = "pair"))
  expect_equal(design$prepared$n_components, 3L)
})

test_that("label permutation inputs are checked", {
  trial <- data.frame(id = letters[1:6], d = c(1, 0, 1, 0, 1, 0), school = c(1, 1, 2, 2, 3, 3),
                      block = c(1, 1, 1, 2, 2, 2))
  expect_error(cc_design(trial, d ~ 1 | school, unit = "id"), "same treatment")
  whole <- transform(trial, d = c(1, 1, 0, 0, 1, 1))
  expect_error(cc_design(whole, d ~ 1 | school, unit = "id", within = "block"), "single")
  expect_error(cc_design(trial, d ~ block, unit = "id"), "must look like")
  expect_error(cc_design(toy_panel(), hit ~ year | storm, unit = "county", within = "year"),
               "only for")
})
