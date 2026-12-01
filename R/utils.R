# Check joint observation probabilities for symmetry, positive marginals,
# and pairwise probability bounds.
.validate_ezz <- function(EZZ) {
  if (!is.matrix(EZZ)) {
    stop("`EZZ` must be a matrix.", call. = FALSE)
  }

  if (!is.numeric(EZZ)) {
    stop("`EZZ` must be numeric.", call. = FALSE)
  }

  if (nrow(EZZ) != ncol(EZZ)) {
    stop("`EZZ` must be square.", call. = FALSE)
  }

  if (any(!is.finite(EZZ))) {
    stop("`EZZ` must not contain missing or non-finite values.", call. = FALSE)
  }

  if (!isTRUE(all.equal(EZZ, t(EZZ), tolerance = 0))) {
    stop("`EZZ` must be symmetric.", call. = FALSE)
  }

  if (any(diag(EZZ) <= 0)) {
    stop("All diagonal entries of `EZZ` must be strictly positive.", call. = FALSE)
  }

  if (nrow(EZZ) == 0L || any(EZZ < 0 | EZZ > 1)) {
    stop("`EZZ` must be non-empty and contain probabilities in [0, 1].", call. = FALSE)
  }
  pi <- diag(EZZ)
  if (any(EZZ > outer(pi, pi, pmin) + 1e-14) ||
      any(EZZ < pmax(outer(pi, pi, "+") - 1, 0) - 1e-14)) {
    stop("`EZZ` joint probabilities violate the marginal probability bounds.", call. = FALSE)
  }

  invisible(EZZ)
}

# Require a finite, nonnegative scalar threshold for joint unobservability.
.validate_tol <- function(tol) {
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    stop("`tol` must be one nonnegative number.", call. = FALSE)
  }

  invisible(tol)
}

# Validate K positive integer component labels and return integer storage.
.normalize_components <- function(components, K) {
  if (!is.numeric(components) || length(components) != K || anyNA(components)) {
    stop("`components` must be a length-K numeric vector with no missing values.", call. = FALSE)
  }

  if (any(!is.finite(components)) || any(components != floor(components)) ||
      any(components > .Machine$integer.max)) {
    stop("`components` must contain finite positive integer labels.", call. = FALSE)
  }
  components <- as.integer(components)
  if (any(components <= 0L)) {
    stop("`components` must contain positive component labels.", call. = FALSE)
  }

  components
}

# Count members of each component, ordered by increasing component label.
.component_sizes <- function(components) {
  tab <- table(components)
  as.integer(tab[match(sort(unique(components)), as.integer(names(tab)))])
}

# Count distinct component labels.
.component_count <- function(components) {
  length(unique(components))
}

# Validate outcomes, exposure labels, and probabilities for a two-exposure
# contrast; return the inputs with exposure labels stored as character values.
.validate_ate_inputs <- function(outcome, exposure, probability_a, probability_b, exposure_a, exposure_b) {
  N <- length(outcome)
  if (!is.numeric(outcome) || N == 0L || any(!is.finite(outcome))) {
    stop("`outcome` must be a non-empty numeric vector with no missing values.", call. = FALSE)
  }
  if (length(exposure) != N || anyNA(exposure)) {
    stop("`exposure` must have one non-missing label per outcome.", call. = FALSE)
  }
  if (!is.numeric(probability_a) || !is.numeric(probability_b) ||
      length(probability_a) != N || length(probability_b) != N ||
      anyNA(probability_a) || anyNA(probability_b) ||
      any(probability_a <= 0 | probability_a > 1) ||
      any(probability_b <= 0 | probability_b > 1)) {
    stop("`probability_a` and `probability_b` must be length-N probabilities in (0, 1].", call. = FALSE)
  }
  if (length(exposure_a) != 1L || length(exposure_b) != 1L ||
      is.na(exposure_a) || is.na(exposure_b) || identical(as.character(exposure_a), as.character(exposure_b))) {
    stop("`exposure_a` and `exposure_b` must be distinct, non-missing exposure labels.", call. = FALSE)
  }

  if (any(probability_a + probability_b > 1 + 1e-14)) {
    stop("Probabilities of distinct exposures must sum to at most one.", call. = FALSE)
  }

  list(
    outcome = outcome,
    exposure = as.character(exposure),
    probability_a = probability_a,
    probability_b = probability_b,
    exposure_a = as.character(exposure_a),
    exposure_b = as.character(exposure_b)
  )
}
