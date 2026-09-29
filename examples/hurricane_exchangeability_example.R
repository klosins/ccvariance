# Hurricane timing under exchangeability: construct EZZ from storm permutations
#
# The randomized objects are complete storm paths, not county-level treatment
# histories. A draw assigns the observed storms to calendar years; each storm
# carries its entire footprint with it. Treatment is then derived: county i is
# treated in year t when a storm assigned to year t hits county i.
#
# This is a small, transparent template. Replace `storm_hits`,
# `storm_year_slots`, and `outcome_year_2` with the application inputs. In a
# longer window, simulate permutations rather than enumerating them.

library(ccvariance)

# Rows are storms and columns are counties. A 1 means that the storm's path
# hits the county.
storm_hits <- rbind(
  storm_1 = c(1, 0, 0, 0, 1, 0),
  storm_2 = c(0, 0, 1, 0, 0, 1),
  storm_3 = c(0, 1, 0, 0, 0, 0),
  storm_4 = c(0, 0, 0, 1, 0, 0)
)

# There are two storm slots in each year. The design permutes complete storm
# paths across these four slots, preserving both the annual storm counts and
# every storm's footprint. A county is treated in a year if any storm assigned
# to that year hits it.
storm_year_slots <- c(1, 1, 2, 2)
outcome_year_2 <- c(12.1, 11.8, 10.2, 10.5, 11.2, 10.7)

permutations <- function(x) {
  if (length(x) == 1L) {
    return(matrix(x, nrow = 1L))
  }
  do.call(rbind, lapply(seq_along(x), function(i) {
    cbind(x[i], permutations(x[-i]))
  }))
}

storm_permutations <- permutations(seq_len(nrow(storm_hits)))

county_path <- function(storms_by_slot) {
  do.call(rbind, lapply(sort(unique(storm_year_slots)), function(year) {
    slots <- which(storm_year_slots == year)
    colSums(storm_hits[storms_by_slot[slots], , drop = FALSE]) > 0
  }))
}

has_path <- function(path_by_year, target_path) {
  vapply(
    seq_len(ncol(path_by_year)),
    function(i) all(path_by_year[, i] == target_path),
    logical(1)
  )
}

# Compare the year-2 outcome under a year-1 hit and no year-2 hit (path 10),
# versus no year-1 hit and a year-2 hit (path 01).
path_a <- c(1, 0)
path_b <- c(0, 1)
N <- ncol(storm_hits)

# One row per storm-permutation draw and one column per county-path cell.
# Cells 1:N are county i under path A; cells N+1:2N are county i under path B.
W <- t(vapply(
  seq_len(nrow(storm_permutations)),
  function(draw) {
    D <- county_path(storm_permutations[draw, ])
    c(has_path(D, path_a), has_path(D, path_b))
  },
  numeric(2 * N)
))

# EZZ[k, l] = Pr(cell k and cell l are both observed). With simulations rather
# than enumeration, this is the corresponding Monte Carlo frequency matrix.
EZZ <- crossprod(W) / nrow(W)

# Construct W_k Y_k for a realized storm-slot assignment. Positive and
# negative signs encode the A-minus-B contrast. This toy imposes the sharp
# null: `outcome_year_2` is the same under every hurricane path. That lets us
# verify the CC estimator's sharp-null exactness by enumerating the design.
observed_vector <- function(D) {
  c(
    ifelse(has_path(D, path_a), outcome_year_2, 0),
    ifelse(has_path(D, path_b), -outcome_year_2, 0)
  )
}

D_observed <- county_path(seq_len(nrow(storm_hits)))
y_obs <- observed_vector(D_observed)
observed_a <- has_path(D_observed, path_a)
observed_b <- has_path(D_observed, path_b)
observed_exposure <- ifelse(observed_a, "year_1_hit", ifelse(observed_b, "year_2_hit", "other"))

# The connected components are a consequence of the storm footprints and the
# assignment rule. Never impose them by hand. CC is available only when this
# calculation yields more than one component.
components <- joint_unobservability_components(EZZ)
print(table(components))

if (attr(components, "count") > 1L) {
  probability_a <- diag(EZZ)[seq_len(N)]
  probability_b <- diag(EZZ)[N + seq_len(N)]
  tau_hat <- ht_ate(
    outcome_year_2, observed_exposure, probability_a, probability_b,
    exposure_a = "year_1_hit", exposure_b = "year_2_hit"
  )
  tau_hajek <- hajek_ate(
    outcome_year_2, observed_exposure, probability_a, probability_b,
    exposure_a = "year_1_hit", exposure_b = "year_2_hit"
  )
  prepared <- prepare_cc_estimator(EZZ)
  vhat_cc <- cc_variance_one_draw(y_obs, prepared, denom = N)
  print(c(
    estimate = tau_hat,
    hajek_estimate = tau_hajek,
    cc_variance = vhat_cc,
    cc_standard_error = sqrt(max(vhat_cc, 0)),
    connected_components = attr(components, "count")
  ))

  # Verify the finite-design result under the sharp null. These 24 draws are
  # the full assignment distribution, so `mean(vhat_draws)` is the exact
  # expectation of the CC estimator for this toy design.
  draw_results <- t(vapply(seq_len(nrow(storm_permutations)), function(draw) {
    D_draw <- county_path(storm_permutations[draw, ])
    y_draw <- observed_vector(D_draw)
    draw_a <- has_path(D_draw, path_a)
    draw_b <- has_path(D_draw, path_b)
    draw_exposure <- ifelse(draw_a, "year_1_hit", ifelse(draw_b, "year_2_hit", "other"))
    c(
      estimate = ht_ate(
        outcome_year_2, draw_exposure, probability_a, probability_b,
        exposure_a = "year_1_hit", exposure_b = "year_2_hit"
      ),
      cc_variance = cc_variance_one_draw(y_draw, prepared, denom = N)
    )
  }, numeric(2)))
  true_design_variance <- mean((draw_results[, "estimate"] - mean(draw_results[, "estimate"]))^2)
  mean_cc_variance <- mean(draw_results[, "cc_variance"])
  print(c(
    true_design_variance = true_design_variance,
    expected_cc_variance = mean_cc_variance,
    difference = mean_cc_variance - true_design_variance
  ))
} else {
  message(
    "The joint-unobservability graph has one component for this toy design. ",
    "That is a design diagnostic: use CC only for a contrast/design whose EZZ ",
    "has more than one component."
  )
}
