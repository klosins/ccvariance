#' Describe a treatment assignment design
#'
#' `cc_design()` turns a description of how treatment was assigned into the
#' objects the connected-components (CC) estimator needs. There are three ways
#' to describe the design. All three reduce to the same object: `P`, the matrix
#' of joint treatment probabilities over unit-periods, with marginal
#' probabilities on the diagonal.
#'
#' 1. **Permutation formula**, `treatment ~ period | group`. Each `group` (for
#'    example a storm) has a fixed footprint: the units it treats in `data`.
#'    The design shuffles the observed periods across groups, so every period
#'    keeps its number of groups. A unit-period is treated when any group
#'    assigned to that period covers the unit. A unit-period covered by
#'    several groups lists them separated by `;`, e.g. `"storm_3;storm_5"`.
#'    `P` is computed exactly over all shuffles, with no simulation error.
#' 2. **Simulated draws**, `draws`. A long data frame with one row per
#'    unit-period per draw and columns `draw`, `unit`, `period`, and
#'    `treatment`. Unit-periods absent from a draw count as untreated in it.
#' 3. **Probabilities**, `probs`. The matrix `P` itself, dense or a `Matrix`
#'    object, with dimnames `paste(unit, period, sep = ":")` (or just the unit
#'    when there is no period).
#'
#' From `P` the design builds the 2N-by-2N joint probability matrix over
#' treated and untreated cells, e.g. `Pr(D_i = 1, D_j = 0) = P_ii - P_ij`, and
#' prepares the CC estimator with [prepare_cc_estimator()]. Unit-periods that
#' are treated with probability 0 or 1 lack overlap and are dropped with a
#' warning. The target population is the retained unit-periods.
#'
#' @param data Panel data frame. Required for the permutation formula.
#' @param formula Permutation formula `treatment ~ period | group`.
#' @param draws Long data frame of simulated assignments (see Details).
#' @param probs Matrix of joint treatment probabilities `P`.
#' @param unit Name of the unit column.
#' @param period Name of the period column. Taken from `formula` when given.
#' @param treatment Name of the treatment column in `draws`. Taken from
#'   `formula` when given.
#' @param tol Nonnegative threshold for declaring a pair jointly unobservable.
#'
#' @return A `cc_design` object.
#' @export
cc_design <- function(
  data = NULL,
  formula = NULL,
  draws = NULL,
  probs = NULL,
  unit,
  period = NULL,
  treatment = NULL,
  tol = 0
) {
  if (missing(unit) || !is.character(unit) || length(unit) != 1L || is.na(unit) || !nzchar(unit)) {
    stop("`unit` must be the name of the unit column.", call. = FALSE)
  }
  .validate_tol(tol)
  for (name in c("period", "treatment")) {
    value <- get(name)
    if (!is.null(value) && (!is.character(value) || length(value) != 1L ||
                            is.na(value) || !nzchar(value))) {
      stop("`", name, "` must be a column name.", call. = FALSE)
    }
  }
  if (sum(!is.null(formula), !is.null(draws), !is.null(probs)) != 1L) {
    stop("Supply exactly one of `formula`, `draws`, or `probs`.", call. = FALSE)
  }

  if (!is.null(formula)) {
    f <- .parse_design_formula(formula)
    treatment <- f$treatment
    period <- f$period
    counts <- .permutation_counts(data, unit, period, treatment, f$group)
    type <- "permutation"
  } else if (!is.null(draws)) {
    counts <- .draws_counts(draws, unit, period, treatment)
    type <- "draws"
  } else {
    counts <- .probs_counts(probs)
    type <- "probs"
  }

  .build_design(counts, unit, period, treatment, type, tol)
}

#' @export
print.cc_design <- function(x, ...) {
  cat("CC treatment design\n\n")
  cat("Input:       ", x$type,
      if (x$type == "draws") paste0(" (", x$n_draws, " draws)"), "\n", sep = "")
  cat("Unit-periods: ", length(x$keys), " used, ", length(x$dropped),
      " dropped (treated with probability 0 or 1)\n", sep = "")
  cat("CC components:", x$prepared$n_components, "\n")
  invisible(x)
}

.parse_design_formula <- function(formula) {
  rhs <- if (inherits(formula, "formula") && length(formula) == 3L) formula[[3L]]
  if (is.null(rhs) || !is.call(rhs) || !identical(rhs[[1L]], as.name("|")) ||
      !is.name(formula[[2L]]) || !is.name(rhs[[2L]]) || !is.name(rhs[[3L]])) {
    stop("`formula` must look like `treatment ~ period | group`.", call. = FALSE)
  }
  list(
    treatment = as.character(formula[[2L]]),
    period = as.character(rhs[[2L]]),
    group = as.character(rhs[[3L]])
  )
}

.check_columns <- function(data, columns, what = "data") {
  if (!is.data.frame(data)) {
    stop("`", what, "` must be a data frame.", call. = FALSE)
  }
  missing_cols <- setdiff(columns, names(data))
  if (length(missing_cols) > 0L) {
    stop("Column(s) not found in `", what, "`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
}

.as_binary <- function(x, name) {
  if (is.logical(x)) x <- as.integer(x)
  if (!is.numeric(x) || anyNA(x) || !all(x %in% c(0, 1))) {
    stop("`", name, "` must be binary (0/1 or TRUE/FALSE) with no missing values.",
         call. = FALSE)
  }
  x
}

.make_keys <- function(data, unit, period) {
  if (anyNA(data[[unit]]) || (!is.null(period) && anyNA(data[[period]]))) {
    stop("Unit and period identifiers must not be missing.", call. = FALSE)
  }
  if (!is.null(period) &&
      (any(grepl(":", data[[unit]], fixed = TRUE)) ||
       any(grepl(":", data[[period]], fixed = TRUE)))) {
    stop("Unit and period identifiers must not contain `:`.", call. = FALSE)
  }
  if (is.null(period)) as.character(data[[unit]])
  else paste(data[[unit]], data[[period]], sep = ":")
}

# Joint treatment counts: `counts[i, j]` = number of draws in which cells i and
# j are both treated; `R` = number of draws (1 for exact probabilities).
#
# Shuffling groups across period slots makes the groups in period t a uniform
# random subset of size n_t, so every joint probability is a hypergeometric
# count. With A_i the groups covering unit i:
#   Pr(cell (i,t) untreated) = choose(S - |A_i|, n_t) / choose(S, n_t)
#   Pr((i,t) and (j,t) untreated) = choose(S - |A_i u A_j|, n_t) / choose(S, n_t)
# and for t != s, period t avoids A_i and period s avoids A_j (sum over x =
# groups period t takes from A_j minus A_i). P follows by inclusion-exclusion.
.permutation_counts <- function(data, unit, period, treatment, group) {
  .check_columns(data, c(unit, period, treatment, group))
  hit <- .as_binary(data[[treatment]], treatment)
  keys <- .make_keys(data, unit, period)
  if (anyDuplicated(keys)) {
    stop("`data` must have one row per unit-period.", call. = FALSE)
  }
  if (any(hit == 1 & is.na(data[[group]]))) {
    stop("Every treated row needs a `", group, "` label.", call. = FALSE)
  }

  # One (row, group) pair per label; a row covered by several groups lists
  # them separated by `;`.
  treated <- which(hit == 1)
  labels <- strsplit(as.character(data[[group]][treated]), ";", fixed = TRUE)
  labels <- lapply(labels, trimws)
  if (any(vapply(labels, function(l) length(l) == 0L || any(!nzchar(l)), logical(1)))) {
    stop("Every treated row needs a `", group, "` label.", call. = FALSE)
  }
  pair_row <- rep(treated, lengths(labels))
  pair_group <- unlist(labels)
  groups <- unique(pair_group)
  group_period <- tapply(as.character(data[[period]][pair_row]), pair_group, unique)[groups]
  if (any(lengths(group_period) != 1L)) {
    stop("Each `", group, "` must occur in a single `", period, "`.", call. = FALSE)
  }

  units <- unique(as.character(data[[unit]]))
  periods <- unique(as.character(data[[period]]))
  footprint <- matrix(0, length(groups), length(units))
  footprint[cbind(match(pair_group, groups),
                  match(as.character(data[[unit]][pair_row]), units))] <- 1

  S <- length(groups)
  slots <- tabulate(match(unlist(group_period), periods), length(periods))
  cell_unit <- match(as.character(data[[unit]]), units)
  cell_period <- match(as.character(data[[period]]), periods)
  N <- length(keys)

  shared <- crossprod(footprint)[cell_unit, cell_unit]
  m <- diag(shared)
  only_i <- m - shared
  only_j <- t(only_i)
  rest <- S - m - only_j
  n_i <- matrix(slots[cell_period], N, N)
  n_j <- t(n_i)
  same <- outer(cell_period, cell_period, "==")

  # Log counts keep large designs finite. Impossible combinations contribute
  # probability zero.
  log_choose <- function(n, k) {
    valid <- n >= 0 & k >= 0 & k <= n
    out <- n + k
    out[] <- -Inf
    out[valid] <- lchoose(n[valid], k[valid])
    out
  }
  untreated <- exp(log_choose(S - m, slots[cell_period]) -
                     lchoose(S, slots[cell_period]))
  both_untreated <- exp(log_choose(rest, n_i) - lchoose(S, n_i))
  cross <- !same
  ways <- numeric(sum(cross))
  for (x in 0:min(max(slots), max(only_j))) {
    ways <- ways + exp(log_choose(only_j[cross], rep(x, sum(cross))) +
      log_choose(rest[cross], n_i[cross] - x) - lchoose(S, n_i[cross]) +
      log_choose((only_i + rest - n_i)[cross] + x, n_j[cross]) -
      lchoose(S - n_i[cross], n_j[cross]))
  }
  both_untreated[cross] <- ways

  P <- 1 - outer(untreated, rep(1, N)) - outer(rep(1, N), untreated) + both_untreated
  P <- (P + t(P)) / 2
  # Diagonal treatment events are complements of the no-hit events.
  diag(P) <- 1 - untreated
  P[P < 0 & P > -1e-14] <- 0
  dimnames(P) <- list(keys, keys)
  # Impossible events follow exactly from integer set sizes.
  mi <- matrix(m, N, N)
  mj <- t(mi)
  zero11 <- mi == 0 | mj == 0 | n_i == 0 | n_j == 0 |
    (same & n_i == 1 & shared == 0) |
    (!same & mi + mj - shared < 2)
  zero10 <- mi == 0 | n_i == 0 | n_j > S - mj |
    (same & only_i == 0) |
    (!same & shared == 0 & n_j >= S - mj)
  zero00 <- (same & n_i > rest) |
    (!same & (n_i > S - mi | n_j > S - mj | n_i + n_j > S - shared))
  zeros <- rbind(cbind(zero11, zero10), cbind(t(zero10), zero00))
  list(counts = P, R = 1, zeros = zeros)
}

.draws_counts <- function(draws, unit, period, treatment) {
  if (is.null(treatment)) {
    stop("`treatment` must name the treatment column in `draws`.", call. = FALSE)
  }
  .check_columns(draws, c("draw", unit, period, treatment), "draws")
  hit <- .as_binary(draws[[treatment]], treatment)
  keys_all <- .make_keys(draws, unit, period)
  if (nrow(draws) == 0L || anyNA(draws$draw)) {
    stop("`draws` must be non-empty with non-missing draw identifiers.", call. = FALSE)
  }
  keys <- unique(keys_all)
  draw_ids <- unique(draws$draw)
  if (anyDuplicated(paste(draws$draw, keys_all))) {
    stop("`draws` must have at most one row per draw and unit-period.", call. = FALSE)
  }
  D <- matrix(0, length(draw_ids), length(keys), dimnames = list(NULL, keys))
  on <- hit == 1
  D[cbind(match(draws$draw[on], draw_ids), match(keys_all[on], keys))] <- 1
  list(counts = crossprod(D), R = length(draw_ids))
}

.probs_counts <- function(probs) {
  P <- as.matrix(probs)
  if (!is.numeric(P) || nrow(P) != ncol(P) || any(!is.finite(P)) || is.null(rownames(P)) ||
      !identical(rownames(P), colnames(P))) {
    stop("`probs` must be a square numeric matrix with matching row and column names.",
         call. = FALSE)
  }
  if (nrow(P) == 0L || anyNA(rownames(P)) || anyDuplicated(rownames(P)) ||
      any(!nzchar(rownames(P)))) {
    stop("`probs` needs non-empty, unique, non-missing names.", call. = FALSE)
  }
  if (!isSymmetric(unname(P))) {
    stop("`probs` must be symmetric.", call. = FALSE)
  }
  if (any(P < 0 | P > 1)) {
    stop("`probs` must contain probabilities in [0, 1].", call. = FALSE)
  }
  p <- diag(P)
  if (any(P > outer(p, p, pmin) + 1e-14) ||
      any(P < pmax(outer(p, p, "+") - 1, 0) - 1e-14)) {
    stop("`probs` joint probabilities violate the marginal probability bounds.", call. = FALSE)
  }
  list(counts = (P + t(P)) / 2, R = 1)
}

.build_design <- function(counts, unit, period, treatment, type, tol) {
  C <- counts$counts
  R <- counts$R
  n <- diag(C)
  keep <- n > 0 & n < R
  dropped <- rownames(C)[!keep]
  if (length(dropped) > 0L) {
    warning(length(dropped), " unit-period(s) are treated with probability 0 or 1 ",
            "and are dropped.", call. = FALSE)
  }
  if (!any(keep)) {
    stop("The design has no unit-periods with treatment probability strictly between 0 and 1.",
         call. = FALSE)
  }
  C <- C[keep, keep, drop = FALSE]
  n <- n[keep]

  # Joint observation counts over (treated, untreated) cells, built in count
  # space so structural zeros stay exactly zero.
  AB <- outer(n, rep(1, length(n))) - C
  EZZ <- rbind(cbind(C, AB), cbind(t(AB), R - outer(n, n, "+") + C)) / R
  # Negative roundoff is set to zero.
  EZZ[EZZ < 0 & EZZ > -1e-14] <- 0
  if (!is.null(counts$zeros)) {
    retained <- c(which(keep), length(keep) + which(keep))
    EZZ[counts$zeros[retained, retained, drop = FALSE]] <- 0
  }
  dimnames(EZZ) <- NULL

  components <- joint_unobservability_components(EZZ, tol = tol)
  if (attr(components, "count") < 2L) {
    stop("The design has a single connected component, so the CC variance is ",
         "undefined. CC needs a design with more than one component.", call. = FALSE)
  }

  structure(
    list(
      keys = rownames(C),
      dropped = dropped,
      probability = n / R,
      prepared = prepare_cc_estimator(EZZ, tol = tol),
      unit = unit,
      period = period,
      treatment = treatment,
      type = type,
      n_draws = if (type == "draws") as.integer(R) else NA_integer_
    ),
    class = "cc_design"
  )
}
