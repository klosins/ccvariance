# Toy storm design small enough to enumerate: 4 storms with fixed footprints
# over 6 counties, two storms in each of 2 years. All 24 storm-to-slot
# permutations are the full assignment distribution.
toy_footprint <- rbind(
  c(1, 0, 0, 0, 1, 0),
  c(0, 0, 1, 0, 0, 1),
  c(0, 1, 0, 0, 0, 0),
  c(0, 0, 0, 1, 0, 0)
)
toy_slot_year <- c(1, 1, 2, 2)

toy_panel <- function(slots = 1:4) {
  panel <- expand.grid(county = 1:6, year = 1:2)
  panel$storm <- NA_character_
  for (s in 1:4) {
    rows <- panel$year == toy_slot_year[slots[s]] & panel$county %in% which(toy_footprint[s, ] == 1)
    panel$storm[rows] <- paste0("s", s)
  }
  panel$hit <- as.integer(!is.na(panel$storm))
  panel
}

toy_perms <- local({
  p <- as.matrix(expand.grid(1:4, 1:4, 1:4, 1:4))
  p[apply(p, 1, function(x) length(unique(x)) == 4L), ]
})

toy_draws <- do.call(rbind, lapply(seq_len(nrow(toy_perms)), function(d) {
  cbind(draw = d, toy_panel(toy_perms[d, ])[c("county", "year", "hit")])
}))
