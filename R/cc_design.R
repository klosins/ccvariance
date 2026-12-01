#' Describe a treatment assignment design
#'
#' `cc_design()` turns a description of how treatment was assigned into the
#' objects the connected-components (CC) estimator needs. There are three ways
#' to describe the design. All three reduce to the same object: `P`, the matrix
#' of joint treatment probabilities over unit-periods (over units, for `probs`),
#' with marginal probabilities on the diagonal.
#'
#' 1. **Permutation formula**, `treatment ~ across | together`. The right-hand
#'    side names the variable whose labels are shuffled, or `1` to shuffle
#'    treatment labels. The part after `|` identifies groups whose rows move
#'    together. `P` is computed over all shuffles, with no simulation error.
#'    * `treatment ~ period | group`: each `group` (for example a storm) has a
#'      fixed footprint, the units it treats in `data`. The observed periods
#'      are shuffled across groups, so every period keeps its number of
#'      groups. A unit-period is treated when any group assigned to that
#'      period covers the unit. A unit-period covered by several groups lists
#'      them separated by `;`, e.g. `"storm_3;storm_5"`.
#'    * `treatment ~ 1`: the observed treatment labels are shuffled across
#'      rows, as in a completely randomised trial. The number treated is held
#'      at its observed value.
#'    * `treatment ~ 1 | cluster`: labels are shuffled across clusters, and a
#'      cluster's rows are treated together.
#'    * `within` restricts the last two to shuffles inside each stratum, as in
#'      a stratified or matched-pair trial.
#' 2. **Simulated draws**, `draws`. A long data frame with one row per
#'    unit-period per draw and columns `draw`, `unit`, `period`, and
#'    `treatment`. Unit-periods absent from a draw count as untreated in it.
#' 3. **Probabilities**, `probs`. The matrix `P` itself, dense or a `Matrix`
#'    object, over units: `P[i, j]` is the probability that units `i` and `j`
#'    are both treated. Row and column names are the units. There is one
#'    treatment per unit, so the regression must have one row per unit.
#'
#' From `P` the design builds the 2N-by-2N joint probability matrix over
#' treated and untreated cells, e.g. `Pr(D_i = 1, D_j = 0) = P_ii - P_ij`, and
#' prepares the CC estimator with [prepare_cc_estimator()]. Unit-periods that
#' are treated with probability 0 or 1 have no assignment variation. They are
#' dropped from the design with a warning. Regressions may still include
#' them: [vcovCC()] trims rows with probability 0 by default and holds the
#' treatment of the rest fixed.
#'
#' @param data Panel data frame. Required for the permutation formula.
#' @param formula Permutation formula (see Details).
#' @param within Name of a stratum column. Labels are shuffled only within
#'   strata. For `treatment ~ 1` and `treatment ~ 1 | cluster`.
#' @param draws Long data frame of simulated assignments (see Details).
#' @param probs Matrix of joint treatment probabilities between units (see
#'   Details).
#' @param unit Name of the unit column.
#' @param period Name of the period column. Taken from `formula` when given.
#'   Not used with `probs`.
#' @param treatment Name of the treatment column in `draws`. Taken from
#'   `formula` when given.
#' @param tol Nonnegative threshold for declaring a pair jointly unobservable.
#' @param x A `cc_design` object to print.
#' @param ... Unused.
#'
#' @return `cc_design()` returns a `cc_design` object. The print method
#'   returns its input invisibly.
#' @export
cc_design <- function(
  data = NULL,
  formula = NULL,
  draws = NULL,
  probs = NULL,
  unit,
  period = NULL,
  treatment = NULL,
  within = NULL,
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
    if (is.null(f$period)) {
      counts <- .label_counts(data, unit, period, treatment, f$group, within)
    } else {
      if (!is.null(within)) {
        stop("`within` is only for `treatment ~ 1` and `treatment ~ 1 | cluster`.", call. = FALSE)
      }
      period <- f$period
      counts <- .permutation_counts(data, unit, period, treatment, f$group)
    }
    type <- "permutation"
  } else if (!is.null(draws)) {
    counts <- .draws_counts(draws, unit, period, treatment)
    type <- "draws"
  } else {
    if (!is.null(period)) {
      stop("`period` is not used with `probs`, which gives joint treatment ",
           "probabilities between units.", call. = FALSE)
    }
    counts <- .probs_counts(probs)
    type <- "probs"
  }

  .build_design(counts, unit, period, treatment, type, tol)
}

#' @rdname cc_design
#' @export
print.cc_design <- function(x, ...) {
  cat("CC treatment design\n\n")
  cat("Input:       ", x$type,
      if (x$type == "draws") paste0(" (", x$n_draws, " draws)"), "\n", sep = "")
  cat("Unit-periods: ", length(x$keys), " used, ", length(x$dropped),
      " held fixed (treated with probability 0 or 1)\n", sep = "")
  cat("CC components:", x$prepared$n_components, "\n")
  invisible(x)
}

# Extract treatment, period, and group column names from a permutation formula.
.parse_design_formula <- function(formula) {
  ok <- inherits(formula, "formula") && length(formula) == 3L && is.name(formula[[2L]])
  rhs <- if (ok) formula[[3L]]
  group <- NULL
  if (is.call(rhs) && identical(rhs[[1L]], as.name("|"))) {
    group <- rhs[[3L]]
    rhs <- rhs[[2L]]
  }
  one <- identical(rhs, 1)
  if (!ok || !(one || is.name(rhs)) || !(is.null(group) || is.name(group)) ||
      (!one && is.null(group))) {
    stop("`formula` must look like `treatment ~ period | group`, `treatment ~ 1`, ",
         "or `treatment ~ 1 | cluster`.", call. = FALSE)
  }
  list(
    treatment = as.character(formula[[2L]]),
    period = if (!one) as.character(rhs),
    group = if (!is.null(group)) as.character(group)
  )
}

# Label permutation: within each stratum, the observed number of treated
# clusters is reassigned uniformly at random among its clusters. A cluster is
# a single row unless `cluster` is given. With G clusters and m treated in a
# stratum, a cluster is treated with probability m / G and two clusters both
# with m (m - 1) / (G (G - 1)); strata are independent.
.label_counts <- function(data, unit, period, treatment, cluster, within) {
  .check_columns(data, c(unit, period, treatment, cluster, within))
  hit <- .as_binary(data[[treatment]], treatment)
  keys <- .make_keys(data, unit, period)
  if (anyDuplicated(keys)) {
    stop("`data` must have one row per unit-period.", call. = FALSE)
  }
  N <- length(keys)
  cl <- if (is.null(cluster)) seq_len(N) else match(data[[cluster]], unique(data[[cluster]]))
  st <- if (is.null(within)) rep(1L, N) else match(data[[within]], unique(data[[within]]))
  if (anyNA(cl) || anyNA(st)) {
    stop("Cluster and stratum identifiers must not be missing.", call. = FALSE)
  }
  first <- !duplicated(cl)
  if (any(hit != hit[first][cl])) {
    stop("Every row of a `", cluster, "` must have the same treatment.", call. = FALSE)
  }
  if (any(st != st[first][cl])) {
    stop("Each `", cluster, "` must sit in a single `", within, "`.", call. = FALSE)
  }
  cl_stratum <- st[first]
  cl_hit <- hit[first]
  G <- tabulate(cl_stratum)[st]
  m <- as.integer(tapply(cl_hit, cl_stratum, sum))[st]

  same_cluster <- outer(cl, cl, "==")
  same_stratum <- outer(st, st, "==")
  Gi <- matrix(G, N, N)
  mi <- matrix(m, N, N)
  Gj <- t(Gi)
  mj <- t(mi)
  P <- (mi / Gi) * (mj / Gj)
  pair <- same_stratum & !same_cluster
  P[pair] <- (mi * (mi - 1) / (Gi * (Gi - 1)))[pair]
  P[same_cluster] <- (mi / Gi)[same_cluster]
  dimnames(P) <- list(keys, keys)

  # Impossible events from the integer counts.
  zero11 <- ifelse(same_cluster, mi == 0, ifelse(same_stratum, mi < 2, mi == 0 | mj == 0))
  zero10 <- ifelse(same_cluster, TRUE,
                   ifelse(same_stratum, mi == 0 | mi == Gi, mi == 0 | mj == Gj))
  zero00 <- ifelse(same_cluster, mi == Gi,
                   ifelse(same_stratum, Gi - mi < 2, mi == Gi | mj == Gj))
  zeros <- rbind(cbind(zero11, zero10), cbind(t(zero10), zero00))

  members <- split(seq_along(cl_stratum), cl_stratum)
  sampler <- function(B) {
    t(replicate(B, {
      new <- cl_hit
      # Index into the stratum so a one-cluster stratum is not read as 1:n.
      for (g in members) new[g] <- cl_hit[g][sample.int(length(g))]
      as.integer(new[cl])
    }))
  }
  list(counts = P, R = 1, zeros = zeros, sampler = sampler)
}

# Check that a data frame contains the required columns.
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

# Validate binary values, converting logical inputs to integers.
.as_binary <- function(x, name) {
  if (is.logical(x)) x <- as.integer(x)
  if (!is.numeric(x) || anyNA(x) || !all(x %in% c(0, 1))) {
    stop("`", name, "` must be binary (0/1 or TRUE/FALSE) with no missing values.",
         call. = FALSE)
  }
  x
}

# Build unit or unit-period identifiers, using ':' as the separator.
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

  # One assignment: shuffle groups across the period slots, then a cell is
  # treated when a group landing in its period covers its unit.
  slot_period <- rep(seq_along(periods), slots)
  sampler <- function(B) {
    t(replicate(B, {
      landed <- slot_period[sample.int(S)]
      covered <- matrix(0, length(periods), length(units))
      covered[sort(unique(landed)), ] <- rowsum(footprint, landed)
      as.integer(covered[cbind(cell_period, cell_unit)] > 0)
    }))
  }
  list(counts = P, R = 1, zeros = zeros, sampler = sampler)
}

# Count joint treatments across supplied draws and provide a sampler of draws.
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
  # With supplied draws, the draws themselves are the assignment distribution.
  sampler <- function(B) {
    if (is.null(B) || B >= nrow(D)) return(structure(D, exhaustive = TRUE))
    D[sample.int(nrow(D), B), , drop = FALSE]
  }
  list(counts = crossprod(D), R = length(draw_ids), sampler = sampler)
}

# Validate named joint treatment probabilities and store them as counts with R = 1.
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

# Build a cc_design from joint treatment counts, excluding cells without
# assignment variation and preparing the CC matrices for the remaining cells.
.build_design <- function(counts, unit, period, treatment, type, tol) {
  C <- counts$counts
  R <- counts$R
  n <- diag(C)
  keep <- n > 0 & n < R
  dropped <- rownames(C)[!keep]
  dropped_probability <- stats::setNames(n[!keep] / R, dropped)
  if (length(dropped) > 0L) {
    warning(length(dropped), " unit-period(s) are treated with probability 0 or 1. ",
            "They are dropped from the design and held fixed in regressions.", call. = FALSE)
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
      dropped_probability = dropped_probability,
      probability = n / R,
      # B-by-N matrix of assignments drawn from the design; NULL when the
      # design is only a probability matrix.
      redraw = if (!is.null(counts$sampler)) function(B) {
        draws <- counts$sampler(B)
        structure(draws[, keep, drop = FALSE], exhaustive = attr(draws, "exhaustive"))
      },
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

#' Treatment probabilities from a design
#'
#' Returns each row's probability of treatment under the design, for adding to
#' a regression as a control. With the propensity among the controls, the
#' treatment coefficient is a weighted average of unit-level effects and is
#' zero when no unit has an effect.
#'
#' @param design A [cc_design()] object.
#' @param data Data frame with the design's unit and period columns.
#'
#' @return A numeric vector with one entry per row of `data`; `NA` for rows
#'   the design was not built from.
#' @export
cc_propensity <- function(design, data) {
  if (!inherits(design, "cc_design")) {
    stop("`design` must be created by `cc_design()`.", call. = FALSE)
  }
  .check_columns(data, c(design$unit, design$period))
  keys <- .make_keys(data, design$unit, design$period)
  unname(c(design$probability, design$dropped_probability)[keys])
}
