#' CC inference for a fitted regression
#'
#' Connected-components (CC) standard errors for a regression you have already
#' fitted with [stats::lm()] or `fixest::feols()`. The point estimates are the
#' fit's own, refitted without low-probability rows (see Trimming). The design
#' from [cc_design()] supplies the assignment probabilities that weight the
#' variance.
#'
#' * `cc_summary()` is the main entry point. It prints a coefficient table and
#'   can be passed straight to `modelsummary::modelsummary()`.
#' * `vcovCC()` returns the variance matrix, for `lmtest::coeftest()` or
#'   `summary(fit, vcov = )`.
#' * `cc_confint()` returns confidence sets.
#'
#' The variance is the sandwich `L' A L`, where row i of `L` holds observation
#' i's contribution to each coefficient (a residual times a row of the bread)
#' and `A[i, j] = 1 + (s_ij - 1) p_i p_j / p_ij` comes from the design: `p_i`
#' is the probability of i's observed treatment state, `p_ij` the probability
#' of both observed states, and `s_ij` is 1 within a connected component and
#' `-1 / (C - 1)` across.
#'
#' `residual` and `bread` choose how the contributions are built:
#'
#' * `residual = "restricted"`: for each coefficient, residuals from the fit
#'   that imposes that coefficient equal to zero. Standard errors and p-values
#'   are then tests of zero, coefficient by coefficient, and confidence sets
#'   come from inverting the test, so they are not `estimate +/- 1.96 SE`.
#'   Off-diagonal entries of the matrix combine residuals restricted under
#'   two different nulls; use `"plugin"` for joint tests.
#' * `residual = "plugin"`: the fit's own residuals.
#' * `residual = "leaveout"`: prediction errors from the fit that omits the
#'   observation's whole connected component.
#' * `bread = "design"`: the regressors are partialled out using their
#'   expectation under the design, `E[X'X]`, which depends only on the
#'   treatment probabilities and the fixed controls.
#' * `bread = "sample"`: the usual `(X'X)^-1`.
#'
#' @param fit An `lm` or `feols` fit. `vcovCC()` and `cc_summary()` also accept
#'   a [cc_estimate()] fit on its own, with its variance, design, and trimming
#'   already set.
#' @param design A [cc_design()] object whose treatment is a regressor in
#'   `fit`. Every row of the regression must be a unit-period the design was
#'   built from. Rows treated with probability 0 or 1 are allowed; their
#'   treatment is held fixed.
#' @param residual `"restricted"` (default), `"plugin"`, or `"leaveout"`.
#' @param bread `"design"` (default) or `"sample"`.
#' @param data The data the model was fitted on, one row per observation used.
#'   Only needed when it cannot be recovered from the fit.
#' @param level Confidence level.
#' @param trim Rows with treatment probability below `trim` are dropped. The
#'   default is 0.05. `0` drops nothing.
#' @param x A `cc_summary` object to print.
#' @param digits Number of significant digits used when printing.
#' @param ... Additional arguments passed to [stats::printCoefmat()].
#'
#' @section Trimming:
#' Rows whose treatment probability under the design is below `trim` are
#' dropped, including rows that are never treated. There is no upper cutoff.
#' The regression is refitted on the remaining rows, and the connected
#' components are recomputed on the remaining unit-periods. The assignment
#' process is unchanged. Estimates and standard errors are for the remaining
#' rows, so they differ from `fit` when any row is dropped. `vcovCC()` returns
#' the variance of the refitted coefficients: pair it with the `$fit` element
#' of `cc_summary()`, or set `trim = 0` to get the variance for `fit` as
#' supplied.
#'
#' @return `vcovCC()`: a variance matrix for the fit's coefficients (absorbed
#'   fixed effects excluded). `cc_confint()`: a data frame with `term`,
#'   `lower`, `upper`, and `type` (`"interval"`, `"unbounded"`, or `"empty"`).
#'   `cc_summary()`: a `cc_summary` object holding the coefficient table
#'   (`$tidy`), the fit's statistics (`$glance`), the matrix (`$vcov`), the
#'   regression after trimming (`$fit`), and the number of rows dropped
#'   (`$n_trimmed`). The print method returns its input invisibly.
#' @export
vcovCC <- function(
  fit,
  design,
  residual = c("restricted", "plugin", "leaveout"),
  bread = c("design", "sample"),
  data = NULL,
  trim = 0.05
) {
  if (inherits(fit, "cc_fit")) {
    return(fit$vcov)
  }
  kept <- .cc_trim(fit, design, data, trim)
  .message_trimmed(kept$n_trimmed, trim)
  core <- .cc_core(
    kept$fit,
    kept$design,
    match.arg(residual),
    match.arg(bread),
    kept$data
  )
  if (any(diag(core$vcov) <= 0)) {
    warning(
      "The CC variance estimate is not positive for: ",
      paste(names(core$coef)[diag(core$vcov) <= 0], collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  core$vcov
}

#' @rdname vcovCC
#' @export
cc_confint <- function(
  fit,
  design,
  residual = c("restricted", "plugin", "leaveout"),
  bread = c("design", "sample"),
  level = 0.95,
  data = NULL,
  trim = 0.05
) {
  kept <- .cc_trim(fit, design, data, trim)
  .message_trimmed(kept$n_trimmed, trim)
  .cc_confint(
    .cc_core(
      kept$fit,
      kept$design,
      match.arg(residual),
      match.arg(bread),
      kept$data
    ),
    level
  )
}

#' @rdname vcovCC
#' @export
cc_summary <- function(
  fit,
  design,
  residual = c("restricted", "plugin", "leaveout"),
  bread = c("design", "sample"),
  level = 0.95,
  data = NULL,
  trim = 0.05
) {
  if (inherits(fit, "cc_fit")) {
    if (!missing(residual) || !missing(bread) || !missing(trim)) {
      stop(
        "`residual`, `bread` and `trim` do not apply to a `cc_estimate()` fit. ",
        "Set `trim` in `cc_estimate()`.",
        call. = FALSE
      )
    }
    return(.cc_fit_summary(fit, level))
  }
  residual <- match.arg(residual)
  bread <- match.arg(bread)
  kept <- .cc_trim(fit, design, data, trim)
  fit <- kept$fit
  design <- kept$design
  core <- .cc_core(fit, design, residual, bread, kept$data)
  ci <- .cc_confint(core, level, warn = FALSE)
  variance <- diag(core$vcov)
  se <- sqrt(ifelse(variance > 0, variance, NA_real_))
  z <- core$coef / se
  tidy <- data.frame(
    term = names(core$coef),
    estimate = unname(core$coef),
    std.error = unname(se),
    statistic = unname(z),
    p.value = unname(2 * stats::pnorm(-abs(z))),
    conf.low = ci$lower,
    conf.high = ci$upper
  )
  label <- paste0("CC (", residual, " residuals, ", bread, " bread)")
  glance <- if (requireNamespace("modelsummary", quietly = TRUE)) {
    modelsummary::get_gof(fit)
  } else {
    data.frame(nobs = stats::nobs(fit))
  }
  glance$vcov.type <- label
  glance$cc.components <- design$prepared$n_components
  glance$cc.trimmed <- kept$n_trimmed
  structure(
    list(
      tidy = tidy,
      glance = glance,
      vcov = core$vcov,
      fit = fit,
      trim = trim,
      n_trimmed = kept$n_trimmed,
      ci_type = ci$type,
      title = paste("Regression coefficients with", label, "standard errors"),
      label = label,
      level = level,
      nobs = length(core$p),
      n_components = design$prepared$n_components
    ),
    class = c("cc_summary", "modelsummary_list")
  )
}

# The cc_summary of a cc_estimate() fit: estimate +/- normal intervals.
.cc_fit_summary <- function(fit, level) {
  label <- paste0("CC (", .estimator_label[[fit$estimator]], ")")
  structure(
    list(
      tidy = tidy.cc_fit(fit, conf.int = TRUE, conf.level = level),
      glance = data.frame(
        nobs = fit$nobs,
        vcov.type = label,
        cc.components = fit$n_components,
        cc.trimmed = fit$n_trimmed
      ),
      vcov = fit$vcov,
      fit = fit,
      trim = fit$trim,
      n_trimmed = fit$n_trimmed,
      ci_type = "interval",
      title = paste(
        .estimator_label[[fit$estimator]],
        "treatment effect with CC standard errors"
      ),
      label = label,
      level = level,
      nobs = fit$nobs,
      n_components = fit$n_components
    ),
    class = c("cc_summary", "modelsummary_list")
  )
}

#' @rdname vcovCC
#' @export
print.cc_summary <- function(x, digits = 4, ...) {
  cat(x$title, "\n\n", sep = "")
  tab <- as.matrix(x$tidy[c(
    "estimate",
    "std.error",
    "conf.low",
    "conf.high",
    "statistic",
    "p.value"
  )])
  pct <- paste0(format(100 * x$level, trim = TRUE), "%")
  dimnames(tab) <- list(
    x$tidy$term,
    c(
      "Estimate",
      "Std. Error",
      paste(pct, "low"),
      paste(pct, "high"),
      "z value",
      "Pr(>|z|)"
    )
  )
  stats::printCoefmat(
    tab,
    digits = digits,
    has.Pvalue = TRUE,
    cs.ind = 1:4,
    tst.ind = 5L,
    na.print = "NA",
    ...
  )
  cat("\nN =", x$nobs, " CC components =", x$n_components, "\n")
  .cat_trimmed(x$n_trimmed, x$trim)
  if (grepl("restricted", x$label, fixed = TRUE)) {
    cat(
      "Std. errors, z-stats and p-values test against the null of zero. Confidence intervals are from test inversion.\n"
    )
  }
  odd <- x$ci_type != "interval"
  if (any(odd)) {
    cat(
      "Confidence set is not a bounded interval for:",
      paste0(x$tidy$term[odd], " (", x$ci_type[odd], ")", collapse = ", "),
      "\n"
    )
  }
  invisible(x)
}

# Drop rows with treatment probability below `trim`: refit the regression on
# the rest and restrict the design to the remaining unit-periods.
.cc_trim <- function(fit, design, data, trim) {
  .validate_trim(trim)
  m <- .cc_model(fit, design, data)
  low <- .below_trim(m$p, trim)
  trimmed <- .trim_design(design, trim)
  if (any(low)) {
    data <- m$data[!low, , drop = FALSE]
    how <- paste0(
      "Fit the regression on rows with `cc_propensity(design, data) >= ",
      trim,
      "` yourself, or set `trim = 0`."
    )
    fit <- tryCatch(.cc_refit(fit, data), error = function(e) {
      stop(
        "Could not refit the regression after trimming: ",
        conditionMessage(e),
        "\n",
        how,
        call. = FALSE
      )
    })
    if (stats::nobs(fit) != nrow(data)) {
      stop(
        "The regression refitted after trimming did not use every remaining row. ",
        how,
        call. = FALSE
      )
    }
  }
  list(fit = fit, design = trimmed, data = data, n_trimmed = sum(low))
}

# The design over the unit-periods with treatment probability of at least
# `trim`. Joint probabilities are unchanged; components are recomputed.
.trim_design <- function(design, trim) {
  gone <- .below_trim(design$dropped_probability, trim)
  design$dropped <- design$dropped[!gone]
  design$dropped_probability <- design$dropped_probability[!gone]
  keep <- which(!.below_trim(design$probability, trim))
  N <- length(design$keys)
  if (length(keep) == N) {
    return(design)
  }
  if (length(keep) == 0L) {
    stop(
      "Every unit-period has treatment probability below `trim` (",
      trim,
      ") or equal to 1.",
      call. = FALSE
    )
  }
  cells <- c(keep, N + keep)
  EZZ <- design$prepared$joint_probabilities[cells, cells]
  tol <- design$prepared$tol
  if (attr(joint_unobservability_components(EZZ, tol), "count") < 2L) {
    stop(
      "A single connected component is left after trimming, so the CC variance ",
      "is undefined. Lower `trim`.",
      call. = FALSE
    )
  }
  redraw <- design$redraw
  if (!is.null(redraw)) {
    design$redraw <- function(B) {
      draws <- redraw(B)
      structure(
        draws[, keep, drop = FALSE],
        exhaustive = attr(draws, "exhaustive")
      )
    }
  }
  design$keys <- design$keys[keep]
  design$probability <- design$probability[keep]
  design$prepared <- prepare_cc_estimator(EZZ, tol = tol)
  design
}

# Tolerance keeps probabilities equal to `trim` up to roundoff, e.g. 1/20.
.below_trim <- function(p, trim) p < trim - 1e-9

# Require a scalar trimming threshold in [0, 1).
.validate_trim <- function(trim) {
  if (
    !is.numeric(trim) ||
      length(trim) != 1L ||
      !is.finite(trim) ||
      trim < 0 ||
      trim >= 1
  ) {
    stop("`trim` must be one number in [0, 1).", call. = FALSE)
  }
}

# Report the number of rows dropped before refitting, when any were dropped.
.message_trimmed <- function(n, trim) {
  if (n > 0L) {
    message(
      "Dropped ",
      n,
      " row(s) with treatment probability below ",
      trim,
      ". Results are for the regression refitted on the rest."
    )
  }
}

# Add the trimming count and threshold to printed summaries.
.cat_trimmed <- function(n, trim) {
  if (n > 0L) {
    cat(n, "row(s) with treatment probability below", trim, "dropped.\n")
  }
}

# Compute coefficients, score contributions, and CC quadratic forms shared by
# vcovCC(), cc_confint(), and cc_summary().
#
# For coefficient j at null b, observation i contributes
#   La[i, j] + (coef_j - b) * Lu[i, j].
# Lu is zero unless residuals are restricted, so the variance at null b is
#   v0 + 2 v1 (coef_j - b) + v2 (coef_j - b)^2.
.cc_core <- function(fit, design, residual, bread, data) {
  m <- .cc_model(fit, design, data)
  w <- m$w
  b <- m$coef

  # Sample bread: Hs[i, j] = (FWL residual of regressor j)_i / (its sum of squares).
  Xt <- m$demean(m$X)
  Bs <- solve(crossprod(sqrt(w) * Xt))
  Hs <- Xt %*% Bs

  if (bread == "design") {
    # Population Gram matrix with fixed effects swept out: demeaned expected
    # regressors, plus the variance of the regressors that move with treatment.
    EX <- m$p * m$X1 + (1 - m$p) * m$X0
    EXt <- m$demean(EX)
    G <- crossprod(sqrt(w) * EXt) +
      crossprod(sqrt(w * m$p * (1 - m$p)) * (m$X1 - m$X0))
    Gi <- solve(G)
    # Realised regressors minus the fixed-effect projection of their
    # expectation, then rescaled by the ratio of sample to design inverse
    # Gram matrix diagonal entries.
    H <- sweep((m$X - (EX - EXt)) %*% Gi, 2L, diag(Bs) / diag(Gi), "*")
  } else {
    H <- Hs
  }

  e <- if (residual == "leaveout") .cc_leaveout_residuals(m, design) else m$e
  La <- w * H * e
  # Restricted residual at null b: e + (coef_j - b) * (FWL residual of regressor j).
  Lu <- if (residual == "restricted") {
    w * H * sweep(Hs, 2L, diag(Bs), "/")
  } else {
    0 * La
  }

  A <- .cc_pair_weights(m, design)
  ALa <- A %*% La
  ALu <- A %*% Lu
  L <- La + sweep(Lu, 2L, b, "*")
  V <- crossprod(L, A %*% L)
  V <- (V + t(V)) / 2
  dimnames(V) <- list(names(b), names(b))

  list(
    coef = b,
    vcov = V,
    p = m$p,
    model = m,
    v0 = colSums(La * ALa),
    v1 = colSums(La * ALu),
    v2 = colSums(Lu * ALu)
  )
}

# A[i, j] = 1 + (s_ij - 1) p_i p_j / p_ij at the observed treatment states.
# Rows treated with probability 0 or 1 have p_i = 1 for their observed state
# and p_ij = p_j, so their weight with any other row is s_ij.
.cc_pair_weights <- function(m, design) {
  n <- length(m$D)
  inside <- which(!m$fixed)
  cells <- .cc_cells(m, design)
  pk <- rep(1, n)
  pk[inside] <- diag(design$prepared$joint_probabilities)[cells]
  J <- tcrossprod(pk)
  J[inside, inside] <- design$prepared$joint_probabilities[
    cells,
    cells,
    drop = FALSE
  ]
  component <- .cc_components(m, design)
  # Each regression row with probability 0 or 1 is a component of its own.
  C <- design$prepared$n_components + sum(m$fixed)
  s <- ifelse(outer(component, component, "=="), 1, -1 / (C - 1))
  1 + (s - 1) * tcrossprod(pk) / J
}

# Component of each row. A unit's treated and untreated cells are jointly
# unobservable, so they always share a component: components partition units.
.cc_components <- function(m, design) {
  component <- design$prepared$components[m$row]
  component[m$fixed] <- design$prepared$n_components + seq_len(sum(m$fixed))
  component
}

# Index of each varying row's observed cell among the design's 2N cells.
.cc_cells <- function(m, design) {
  row <- m$row[!m$fixed]
  cells <- ifelse(m$D[!m$fixed] == 1, row, length(design$keys) + row)
  if (any(!design$prepared$observable_pairs[cells, cells])) {
    stop(
      "Observed treatment assignment contains a pair that is impossible under the design.",
      call. = FALSE
    )
  }
  cells
}

# Prediction error for each observation from the fit that omits its whole
# connected component: (I - P_cc)^-1 e_c, with P the hat matrix.
# The dense hat matrix includes fixed-effect dummies and uses O(N^2) memory.
.cc_leaveout_residuals <- function(m, design) {
  dummies <- lapply(m$fe, function(id) outer(id, sort(unique(id)), "==") + 0)
  R <- sqrt(m$w) * do.call(cbind, c(list(m$X), dummies))
  qrR <- qr(R)
  Q <- qr.Q(qrR)[, seq_len(qrR$rank), drop = FALSE]
  e <- sqrt(m$w) * m$e
  component <- .cc_components(m, design)
  out <- e
  for (rows in split(seq_along(e), component)) {
    M <- diag(length(rows)) - tcrossprod(Q[rows, , drop = FALSE])
    if (rcond(M) < 1e-10) {
      stop(
        "Leave-out residuals are not identified: without the component containing ",
        design$keys[m$row[rows[1L]]],
        " (",
        length(rows),
        " observation(s)), a coefficient ",
        "or fixed effect cannot be estimated.",
        call. = FALSE
      )
    }
    out[rows] <- solve(M, e[rows])
  }
  out / sqrt(m$w)
}

# Solve (coef - b)^2 <= crit^2 * V(b) for b, with V quadratic in (coef - b).
# Values of b with V(b) < 0 fail the inequality, so they are excluded.
.cc_confint <- function(core, level, warn = TRUE) {
  .validate_conf_level(level)
  crit2 <- stats::qnorm(1 - (1 - level) / 2)^2
  q2 <- 1 - crit2 * core$v2
  q1 <- -2 * crit2 * core$v1
  q0 <- -crit2 * core$v0
  disc <- q1^2 - 4 * q2 * q0
  root <- sqrt(pmax(disc, 0))
  # delta = coef - b lies between the roots when q2 > 0.
  lower <- core$coef - (-q1 + root) / (2 * q2)
  upper <- core$coef - (-q1 - root) / (2 * q2)
  type <- ifelse(q2 > 0, ifelse(disc >= 0, "interval", "empty"), "unbounded")
  gap <- data.frame(term = names(core$coef), lower = upper, upper = lower)[
    q2 < 0 & disc > 0,
  ]
  lower[type == "empty"] <- upper[type == "empty"] <- NA_real_
  lower[type == "unbounded"] <- -Inf
  upper[type == "unbounded"] <- Inf
  out <- data.frame(
    term = names(core$coef),
    lower = unname(lower),
    upper = unname(upper),
    type = unname(type)
  )
  if (warn && any(type != "interval")) {
    warning(
      "Confidence set is not a bounded interval for: ",
      paste(out$term[type != "interval"], collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  # Unbounded sets that still exclude a finite interval record it here.
  if (nrow(gap) > 0L) {
    attr(out, "excluded") <- gap
  }
  out
}

# Pull the regression's pieces out of the fit and line its rows up with the
# design. X1 and X0 are the regressors with treatment switched on and off.
.cc_model <- function(fit, design, data) {
  if (!inherits(design, "cc_design")) {
    stop("`design` must be created by `cc_design()`.", call. = FALSE)
  }
  treatment <- design$treatment
  if (is.null(treatment)) {
    stop(
      "The design does not name its treatment column; pass `treatment` to `cc_design()`.",
      call. = FALSE
    )
  }

  if (inherits(fit, "fixest")) {
    if (
      !identical(fit$method, "feols") ||
        isTRUE(fit$iv) ||
        !is.null(fit$slope_flag)
    ) {
      stop(
        "`fit` must be a `feols` fit without instruments or varying slopes.",
        call. = FALSE
      )
    }
    if (is.null(data)) {
      data <- fixest::fixest_data(fit, sample = "estimation")
    }
    regressors <- function(d) stats::model.matrix(fit, data = d, type = "rhs")
    fe <- fit$fixef_id
    w <- fit$weights
  } else if (inherits(fit, "lm") && !inherits(fit, "glm")) {
    if (is.null(data)) {
      call <- stats::getCall(fit)
      if (!is.null(call$subset)) {
        stop(
          "Fits using `subset` are not supported; subset the data first or pass `data`.",
          call. = FALSE
        )
      }
      data <- eval(call$data, environment(stats::formula(fit)))
      if (!is.null(fit$na.action)) data <- data[-fit$na.action, , drop = FALSE]
    }
    rhs <- stats::delete.response(stats::terms(fit))
    regressors <- function(d) {
      stats::model.matrix(
        rhs,
        stats::model.frame(rhs, d, xlev = fit$xlevels),
        contrasts.arg = fit$contrasts
      )
    }
    fe <- NULL
    w <- fit$weights
  } else {
    stop("`fit` must be an `lm` or `feols` fit.", call. = FALSE)
  }

  if (!is.data.frame(data) || nrow(data) != stats::nobs(fit)) {
    stop(
      "Could not recover the estimation sample; pass it as `data`, one row per ",
      "observation used in the fit.",
      call. = FALSE
    )
  }
  .check_columns(data, c(treatment, design$unit, design$period))
  keys <- .make_keys(data, design$unit, design$period)
  if (anyDuplicated(keys)) {
    stop(
      if (is.null(design$period)) {
        paste0(
          "The design has one treatment per `",
          design$unit,
          "`, so the regression must have one row per `",
          design$unit,
          "`."
        )
      } else {
        "The regression must have one row per unit-period."
      },
      call. = FALSE
    )
  }
  row <- match(keys, design$keys)
  fixed <- is.na(row) & keys %in% design$dropped
  if (any(is.na(row) & !fixed)) {
    stop(
      sum(is.na(row) & !fixed),
      " regression row(s) are not unit-periods of the design, e.g. ",
      keys[is.na(row) & !fixed][1L],
      ".",
      call. = FALSE
    )
  }

  D <- .as_binary(data[[treatment]], treatment)
  on <- off <- data
  on[[treatment]][] <- TRUE
  off[[treatment]][] <- FALSE
  # Check how treatment enters on every regressor, then keep the estimated ones.
  all_terms <- names(stats::coef(fit))
  X <- regressors(data)[, all_terms, drop = FALSE]
  X1 <- regressors(on)[, all_terms, drop = FALSE]
  X0 <- regressors(off)[, all_terms, drop = FALSE]
  if (
    !isTRUE(all.equal(unname(X), unname(D * X1 + (1 - D) * X0))) ||
      all(X1 == X0)
  ) {
    stop(
      "`",
      treatment,
      "` must enter the regression directly as a 0/1 regressor ",
      "(interactions with controls are fine).",
      call. = FALSE
    )
  }
  b <- stats::coef(fit)
  b <- b[!is.na(b)]
  X <- X[, names(b), drop = FALSE]
  X1 <- X1[, names(b), drop = FALSE]
  X0 <- X0[, names(b), drop = FALSE]

  if (is.null(w)) {
    w <- rep(1, length(D))
  }
  # Rows the design treats with probability 0 or 1 never change treatment.
  p <- unname(c(design$probability, design$dropped_probability)[keys])
  if (any(D[fixed] != p[fixed])) {
    stop(
      "A row the design treats with probability 0 or 1 has the other treatment status, e.g. ",
      keys[fixed][D[fixed] != p[fixed]][1L],
      ".",
      call. = FALSE
    )
  }
  list(
    coef = b,
    X = X,
    X1 = X1,
    X0 = X0,
    D = D,
    w = w,
    fe = fe,
    row = row,
    data = data,
    treatment = treatment,
    e = unname(fit$residuals),
    p = p,
    fixed = fixed,
    demean = function(M) {
      if (length(fe) == 0L) {
        return(M)
      }
      fixest::demean(
        M,
        fe,
        weights = w,
        tol = 1e-12,
        iter = 10000L,
        as.matrix = TRUE
      )
    }
  )
}
