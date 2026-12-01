#' Sharp-null calibration check
#'
#' Holds outcomes fixed, redraws treatment from the design, and refits the
#' regression on each draw. Under the sharp null that treatment affects no
#' one, these draws sample the randomisation distribution of the estimate.
#' They show how the CC standard errors behave for this regression, data,
#' and design.
#'
#' For each coefficient that moves with treatment it reports: `null_mean`,
#' the coefficient's value under the sharp null. It is zero when the controls
#' span the treatment probability ([cc_propensity()]); a value far from zero
#' says the specification picks up assignment imbalance. `sd`, the spread of
#' the estimate across draws. `bias`, the mean variance estimate over the
#' variance of the estimate across draws, minus one. `coverage`, the share of
#' draws whose confidence set contains `null_mean`. `reject_zero`, the share
#' of draws rejecting a zero coefficient.
#'
#' The check covers the zero-effect case only; it does not assess calibration
#' when treatment effects are nonzero.
#'
#' @inheritParams vcovCC
#' @param B Number of redraws. With a design built from supplied draws, `NULL`
#'   uses every draw once.
#' @param compare A function taking a fit and returning a variance matrix, used
#'   as a comparison row and labelled by its code, e.g.
#'   `\(f) vcov(f, vcov = ~county)` is labelled `vcov(f, vcov = ~county)`. A
#'   named list of functions gives one row each, labelled by the names, e.g.
#'   `list("Clustered by county" = \(f) vcov(f, vcov = ~county))`. Defaults to
#'   the fit's own standard errors. `NULL` skips it.
#' @param x A `cc_sharp_null` object to print.
#' @param digits Number of significant digits used when printing.
#' @param ... Unused.
#'
#' @return A `cc_sharp_null` object with the data frame `calibration`, the
#'   matrix of redrawn estimates `estimates`, and the number of draws where
#'   the regression could not be computed, `undefined`. Those draws are left
#'   out of the calibration. The print method returns its input invisibly.
#' @export
cc_sharp_null <- function(fit, design, B = 999, residual = c("restricted", "plugin", "leaveout"),
                          bread = c("design", "sample"), level = 0.95,
                          compare = stats::vcov, data = NULL, trim = 0.05) {
  compare <- .comparisons(compare, substitute(compare))
  residual <- match.arg(residual)
  bread <- match.arg(bread)
  .validate_conf_level(level)
  kept <- .cc_trim(fit, design, data, trim)
  fit <- kept$fit
  design <- kept$design
  data <- kept$data
  observed <- .cc_core(fit, design, residual, bread, data)
  if (is.null(design$redraw)) {
    stop("This design cannot generate assignments. Build it from the permutation formula ",
         "or from `draws` to run the sharp-null check.", call. = FALSE)
  }
  m <- observed$model
  terms <- colnames(m$X)[colSums(m$X1 != m$X0) > 0]
  draws <- design$redraw(B)
  exhaustive <- isTRUE(attr(draws, "exhaustive"))
  # Rows with treatment probability 0 or 1 keep their observed treatment.
  redrawn <- matrix(m$D, nrow(draws), length(m$D), byrow = TRUE)
  redrawn[, !m$fixed] <- draws[, m$row[!m$fixed]]
  draws <- redrawn
  storage.mode(draws) <- storage.mode(m$data[[m$treatment]])

  # Per draw and term: estimate, the three variance coefficients, and one row
  # per comparison variance.
  one <- function(fit_b, data_b) {
    core <- .cc_core(fit_b, design, residual, bread, data_b)
    others <- do.call(rbind, lapply(compare, function(variance) diag(variance(fit_b))[terms]))
    rbind(est = core$coef[terms], v0 = core$v0[terms], v1 = core$v1[terms],
          v2 = core$v2[terms], others)
  }
  blank <- matrix(NA_real_, 4L + length(compare), length(terms))
  # Refit the regression after replacing treatment with each assignment.
  sims <- vapply(seq_len(nrow(draws)), function(b) {
    data_b <- m$data
    data_b[[m$treatment]] <- draws[b, ]
    tryCatch(suppressWarnings(one(.cc_refit(fit, data_b), data_b)), error = function(e) blank)
  }, blank)
  other_rows <- sprintf("other%d", seq_along(compare))
  dimnames(sims) <- list(c("est", "v0", "v1", "v2", other_rows), terms, NULL)

  crit <- stats::qnorm(1 - (1 - level) / 2)
  rows <- lapply(terms, function(term) {
    s <- sims[, term, ]
    ok <- !is.na(s["est", ])
    target <- mean(s["est", ok])
    spread <- stats::var(s["est", ok])
    delta <- s["est", ok] - target
    summarise <- function(method, v_target, v_zero) {
      data.frame(term = term, method = method, null_mean = target, sd = sqrt(spread),
                 bias = mean(v_target) / spread - 1,
                 coverage = mean(delta^2 <= crit^2 * v_target),
                 reject_zero = mean(s["est", ok]^2 > crit^2 * v_zero))
    }
    at <- function(d) s["v0", ok] + 2 * s["v1", ok] * d + s["v2", ok] * d^2
    out <- summarise("CC", at(delta), at(s["est", ok]))
    others <- Map(function(label, row) summarise(label, s[row, ok], s[row, ok]),
                  names(compare), other_rows)
    do.call(rbind, unname(c(list(out), others)))
  })

  structure(
    list(
      calibration = do.call(rbind, rows),
      estimates = t(matrix(sims["est", , ], length(terms), dimnames = list(terms, NULL))),
      undefined = sum(is.na(sims["est", 1L, ])),
      B = nrow(draws), exhaustive = exhaustive, level = level,
      trim = trim, n_trimmed = kept$n_trimmed,
      label = paste0(residual, " residuals, ", bread, " bread")
    ),
    class = "cc_sharp_null"
  )
}

#' @rdname cc_sharp_null
#' @export
print.cc_sharp_null <- function(x, digits = 3, ...) {
  cat("Sharp-null check: outcomes fixed, treatment redrawn from the design\n")
  cat(if (x$exhaustive) "All " else "", x$B, " assignments, CC with ", x$label, "\n\n", sep = "")
  cat("Calibration (nominal coverage ", format(100 * x$level), "%)\n", sep = "")
  print(format(x$calibration, digits = digits), row.names = FALSE)
  .cat_trimmed(x$n_trimmed, x$trim)
  if (x$undefined > 0L) {
    cat("\n", x$undefined, " draw(s) could not be computed and are left out.\n", sep = "")
  }
  invisible(x)
}

# The comparison functions as a named list. A single function is labelled by
# the code the user wrote, or "comparison" when that is too long to print.
.comparisons <- function(compare, code) {
  if (is.null(compare)) return(list())
  if (is.function(compare)) {
    inline <- is.function(code) || (is.call(code) && identical(code[[1L]], quote(`function`)))
    label <- paste(deparse(if (inline) body(compare) else code), collapse = " ")
    compare <- stats::setNames(list(compare), if (nchar(label) > 40L) "comparison" else label)
  }
  labels <- names(compare)
  if (!is.list(compare) || !all(vapply(compare, is.function, logical(1))) ||
      length(labels) != length(compare) || anyNA(labels) || any(!nzchar(labels)) ||
      anyDuplicated(c("CC", labels))) {
    stop("`compare` must be a function, a list of functions with unique names other than ",
         "\"CC\", or NULL.", call. = FALSE)
  }
  compare
}

# Refit the user's model on new data, in the environment it was fitted in.
.cc_refit <- function(fit, data) {
  call <- stats::getCall(fit)
  call$data <- data
  env <- if (inherits(fit, "fixest")) fit$call_env else environment(stats::formula(fit))
  if (inherits(fit, "fixest")) call$notes <- FALSE
  eval(call, env)
}
