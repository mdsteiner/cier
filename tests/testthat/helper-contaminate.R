# Whether `target` is reachable from anywhere inside `x`, by identity rather than by value:
# two masks that happen to agree are not the same object, and what the firewall claims is
# that the scoring handoff holds no REFERENCE to a truth object. Recursion is bounded by
# depth because a cier object can hold a matrix millions of cells wide and none of those
# cells is a container.
reaches_object <- function(x, target, depth = 6L) {
  if (identical(x, target)) {
    return(TRUE)
  }
  if (depth == 0L || !is.list(x)) {
    return(FALSE)
  }
  for (element in x) {
    if (reaches_object(element, target, depth - 1L)) {
      return(TRUE)
    }
  }
  FALSE
}

# The presented positions an arm's mechanism ran on, per respondent, as one sorted set per
# affected row. The layout contrast claims this set is identical arm to arm; only which
# COLUMNS hold those positions moves.
corrupted_positions <- function(arm) {
  position <- arm$order$position
  applied <- arm$applied
  lapply(seq_len(nrow(applied)), function(i) {
    if (is.null(position)) {
      return(sort(which(applied[i, ])))
    }
    row <- if (is.matrix(position)) position[i, ] else position
    sort(row[applied[i, ]])
  })
}
