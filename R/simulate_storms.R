#' Simulate a county-year panel of storm hits
#'
#' Counties sit along a coastline, numbered from the coast inland. Each year
#' has `storms_per_year` storms. A storm hits a contiguous stretch of
#' counties, centred closer to the coast more often. A county hit by several
#' storms in one year lists them in `storm` separated by `;`. The rally attendance index is
#'
#' `attendance_it = alpha_i + gamma_t + tau * hit_it + e_it`,
#'
#' with `alpha_i` rising inland. Coastal counties are hit more often and have
#' lower attendance, so the unweighted difference in means is biased for
#' `tau` while inverse-probability estimators are not.
#'
#' @param n_counties Number of counties.
#' @param n_years Number of years.
#' @param storms_per_year Number of storms each year.
#' @param tau Effect of a storm hit on rally attendance in index points.
#' @param max_radius Largest storm radius, in counties.
#' @param sd Standard deviation of the idiosyncratic error.
#'
#' @return A data frame with columns `county`, `year`, `storm` (`NA` when the
#'   county is not hit, `;`-separated when several storms hit it), `hit`, and
#'   `attendance`.
#' @export
simulate_storms <- function(
  n_counties = 40L,
  n_years = 12L,
  storms_per_year = 5L,
  tau = -2,
  max_radius = 3L,
  sd = 1
) {
  for (name in c("n_counties", "n_years", "storms_per_year", "max_radius")) {
    value <- get(name)
    minimum <- if (name == "max_radius") 0 else 1
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < minimum || value != floor(value)) {
      stop("`", name, "` must be an integer >= ", minimum, ".", call. = FALSE)
    }
  }
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) ||
      !is.numeric(sd) || length(sd) != 1L || !is.finite(sd) || sd < 0) {
    stop("`tau` must be finite and `sd` must be finite and nonnegative.", call. = FALSE)
  }
  panel <- expand.grid(county = seq_len(n_counties), year = seq_len(n_years))
  panel$storm <- NA_character_

  for (id in seq_len(n_years * storms_per_year)) {
    t <- (id - 1L) %/% storms_per_year + 1L
    centre <- sample(n_counties, 1L, prob = exp(-seq_len(n_counties) / (n_counties / 3)))
    radius <- sample(0:max_radius, 1L)
    rows <- panel$year == t & abs(panel$county - centre) <= radius
    label <- paste0("storm_", id)
    panel$storm[rows] <- ifelse(is.na(panel$storm[rows]), label,
                                paste(panel$storm[rows], label, sep = ";"))
  }

  panel$hit <- as.integer(!is.na(panel$storm))
  alpha <- 50 + 20 * seq_len(n_counties) / n_counties
  gamma <- stats::rnorm(n_years)
  panel$attendance <- alpha[panel$county] + gamma[panel$year] +
    tau * panel$hit + stats::rnorm(nrow(panel), sd = sd)
  panel
}
