# Park and Wager (2026), arXiv:2604.24017v1, Section 7.1 / Table 1.
# Source this file for reusable DGP functions, or run it with Rscript.
# Only treatment assignments vary within a Monte Carlo experiment.
# The authors' X/epsilon realizations and RNG seed are not supplied in the
# paper, so this reproduces their setting, not their exact Table 1 numbers.

cycle_integer <- function(x, name, minimum = 1L) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x != floor(x) || x < minimum || x > .Machine$integer.max) {
    stop(name, " must be an integer >= ", minimum, call. = FALSE)
  }
  as.integer(x)
}

make_cycle_population <- function(n = 100L, seed = 12345L,
                                  x = NULL, epsilon = NULL) {
  n <- cycle_integer(n, "n", 3L)
  seed <- cycle_integer(seed, "seed", 0L)
  set.seed(seed)
  if (is.null(x)) x <- rnorm(n)
  if (is.null(epsilon)) epsilon <- 0.3 * rnorm(n)
  if (!is.numeric(x) || length(x) != n || any(!is.finite(x)) ||
      !is.numeric(epsilon) || length(epsilon) != n || any(!is.finite(epsilon))) {
    stop("x and epsilon must be finite numeric vectors of length n.", call. = FALSE)
  }
  baseline <- 0.5 + cos(x)
  effect <- 1 + x
  list(n = n, seed = seed, x = x, epsilon = epsilon,
       baseline = baseline, effect = effect,
       y0 = baseline + epsilon, y1 = baseline + effect + epsilon,
       true_tau = mean(effect), treatment_probability = 0.5,
       left = c(n, seq_len(n - 1L)), right = c(seq.int(2L, n), 1L))
}

cycle_exposure <- function(w) {
  if (!is.numeric(w) && !is.logical(w)) stop("w must be binary.", call. = FALSE)
  n <- length(w)
  if (n < 3L || anyNA(w) || any(!w %in% c(0, 1))) {
    stop("w must contain at least three binary assignments.", call. = FALSE)
  }
  # Own treatment does not enter the exposure.
  as.integer(w[c(n, seq_len(n - 1L))] * w[c(seq.int(2L, n), 1L)])
}

draw_cycle_data <- function(population, w = NULL) {
  if (is.null(w)) w <- rbinom(population$n, 1L, 0.5)
  if (length(w) != population$n) stop("w has the wrong length.", call. = FALSE)
  exposure <- cycle_exposure(w)
  outcome <- population$y0 + population$effect * exposure
  list(w = w, exposure = exposure, outcome = outcome,
       # Cell ordering: all T=1 outcomes, then all T=0 outcomes.
       y_obs = c(exposure * outcome, -(1 - exposure) * outcome),
       ht = mean(exposure * outcome / 0.25 - (1 - exposure) * outcome / 0.75))
}

cycle_joint_probabilities <- function(n) {
  n <- cycle_integer(n, "n", 3L)
  neighbors <- matrix(0, n, n)
  neighbors[cbind(seq_len(n), c(n, seq_len(n - 1L)))] <- 1
  neighbors[cbind(seq_len(n), c(seq.int(2L, n), 1L))] <- 1
  # P(T_i=T_j=1) = 0.5 ^ |N_i union N_j|. Inclusion-exclusion
  # gives all remaining blocks, including exact structural zeros.
  both <- 0.5 ^ (4 - tcrossprod(neighbors))
  mixed <- 0.25 - both
  rbind(cbind(both, mixed), cbind(t(mixed), 0.5 + both))
}

run_cycle_cc <- function(population, draws = 5000L, assignment_seed = 54321L,
                         chunk_size = 100L, keep_draws = FALSE) {
  draws <- cycle_integer(draws, "draws", 2L)
  chunk_size <- cycle_integer(chunk_size, "chunk_size")
  assignment_seed <- cycle_integer(assignment_seed, "assignment_seed", 0L)
  n <- population$n
  ezz <- cycle_joint_probabilities(n)
  prepared <- prepare_cc_estimator(ezz)
  weights <- cc_observable_pair_weights(prepared)
  potential <- c(population$y1, -population$y0)
  # Exact randomization variance for this fixed finite population.
  true_variance <- as.numeric(crossprod(
    potential, prepared$ht_covariance_weights %*% potential
  )) / n^2
  expected_cc <- as.numeric(crossprod(
    potential, prepared$cc_weight_matrix %*% potential
  )) / n^2
  set.seed(assignment_seed)
  estimates <- variances <- numeric(draws)
  for (start in seq.int(1L, draws, by = chunk_size)) {
    indices <- seq.int(start, min(draws, start + chunk_size - 1L))
    # Each column is a full assignment: batching preserves the RNG sequence.
    w <- matrix(rbinom(n * length(indices), 1L, 0.5), nrow = n)
    exposure <- w[population$left, , drop = FALSE] *
      w[population$right, , drop = FALSE]
    outcome <- population$y0 + population$effect * exposure
    observed <- rbind(exposure * outcome, -(1 - exposure) * outcome)
    estimates[indices] <- colSums(observed / diag(ezz)) / n
    variances[indices] <- cc_variance_chunked(observed, weights, denom = n)
  }
  summary <- data.frame(
    n = n, draws = draws, population_seed = population$seed,
    assignment_seed = assignment_seed, n_components = prepared$n_components,
    true_tau = population$true_tau, mean_ht = mean(estimates),
    ht_bias = mean(estimates) - population$true_tau,
    true_variance = true_variance, simulated_variance = var(estimates),
    expected_cc = expected_cc, mean_cc = mean(variances),
    cc_mean_mcse = sd(variances) / sqrt(draws),
    cc_ratio = mean(variances) / true_variance,
    expected_cc_ratio = expected_cc / true_variance,
    coverage_95 = mean(abs(estimates - population$true_tau) <=
                         qnorm(0.975) * sqrt(pmax(variances, 0))),
    negative_variance_share = mean(variances < 0)
  )
  list(summary = summary, population = population,
       draws = if (keep_draws) data.frame(ht = estimates, cc = variances) else NULL)
}

if (sys.nframe() == 0L) {
  script_arg <- commandArgs(FALSE)
  script_path <- sub("^--file=", "", script_arg[startsWith(script_arg, "--file=")][1L])
  root <- normalizePath(file.path(dirname(script_path), ".."))
  invisible(lapply(sort(list.files(file.path(root, "R"), full.names = TRUE)), source))
  opts <- list(n = "100,500,1000", draws = "5000", population_seed = "12345",
               assignment_seed = "54321", chunk_size = "100",
               output_file = file.path(root, "neyman-jackknife-cycle-cc.csv"),
               population_file = file.path(root, "neyman-jackknife-cycle-populations.rds"))
  args <- commandArgs(TRUE)
  if (length(args) %% 2L) stop("Use --name value pairs.", call. = FALSE)
  if (length(args)) for (i in seq.int(1L, length(args), by = 2L)) {
    key <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || !key %in% names(opts)) {
      stop("Unknown option: ", args[i], call. = FALSE)
    }
    opts[[key]] <- args[i + 1L]
  }
  sizes <- as.numeric(strsplit(opts$n, ",", fixed = TRUE)[[1L]])
  results <- lapply(sizes, function(n) {
    message("Running cycle CC: n=", n, ", draws=", opts$draws)
    population <- make_cycle_population(n, as.numeric(opts$population_seed))
    run_cycle_cc(population, as.numeric(opts$draws), as.numeric(opts$assignment_seed),
                 as.numeric(opts$chunk_size))
  })
  summary <- do.call(rbind, lapply(results, `[[`, "summary"))
  write.csv(summary, opts$output_file, row.names = FALSE)
  # Preserve the actual populations for future estimator comparisons.
  saveRDS(lapply(results, `[[`, "population"), opts$population_file)
  print(summary, row.names = FALSE)
  message("Saved summary: ", opts$output_file)
  message("Saved fixed populations: ", opts$population_file)
}
