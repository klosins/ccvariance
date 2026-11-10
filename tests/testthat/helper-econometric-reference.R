# Independent references: enumerate finite assignment distributions, and sum
# the scalar CC equation rather than comparing public wrappers to each other.
bernoulli_reference <- function(p) {
  D <- as.matrix(expand.grid(rep(list(0:1), length(p))))
  mass <- apply(D, 1, function(d) prod(ifelse(d == 1, p, 1 - p)))
  P <- outer(p, p)
  diag(P) <- p
  dimnames(P) <- list(letters[seq_along(p)], letters[seq_along(p)])
  list(D = D, mass = mass, design = cc_design(probs = P, unit = "id"))
}

scalar_cc_reference <- function(y, d, p, estimator, pi_joint, membership) {
  n <- length(y)
  mu1 <- if (estimator == "hajek") weighted.mean(y[d == 1], 1 / p[d == 1]) else mean(y[d == 1])
  mu0 <- if (estimator == "hajek") weighted.mean(y[d == 0], 1 / (1 - p[d == 0])) else mean(y[d == 0])
  cells <- c(which(d == 1), n + which(d == 0))
  outcomes <- switch(estimator,
    ht = c(y, -y),
    hajek = c(y - mu1, -(y - mu0)),
    ols = c(n * p * (y - mu1) / sum(p), -n * (1 - p) * (y - mu0) / sum(1 - p)))
  marginals <- c(p, 1 - p)
  C <- length(unique(membership))
  total <- 0
  for (k in cells) for (l in cells) {
    v <- pi_joint[k, l] / (marginals[k] * marginals[l]) - 1
    s <- if (membership[k] == membership[l]) 1 else -1 / (C - 1)
    total <- total + (v + s) * outcomes[k] * outcomes[l] / pi_joint[k, l]
  }
  unname(total / n^2)
}

