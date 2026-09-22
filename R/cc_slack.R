#' Connected-components slack matrix
#'
#' @param components Integer vector of connected-component memberships.
#'
#' @return The paper's slack matrix `S`, with 1 within components and
#'   `-1 / (C - 1)` across components.
#' @export
cc_slack_matrix <- function(components) {
  components <- .normalize_components(components, length(components))
  C <- .component_count(components)

  if (C <= 1L) {
    stop("The CC slack matrix is undefined when there is only one component.", call. = FALSE)
  }

  same_component <- outer(components, components, FUN = "==")
  slack <- matrix(-1 / (C - 1), nrow = length(components), ncol = length(components))
  slack[same_component] <- 1
  slack
}
