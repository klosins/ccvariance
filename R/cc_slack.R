#' Connected-components slack matrix
#'
#' Assigns weight 1 to pairs in the same component and `-1 / (C - 1)` to
#' pairs in different components, where `C` is the number of components.
#' At least two components are required.
#'
#' @param components Integer vector of connected-component memberships.
#'
#' @return The slack matrix `S`, with 1 within components and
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
