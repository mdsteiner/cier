# The `mixture` argument a sweep over every registered mechanism has to supply. The caller's
# own slot names no members of its own, so a loop that plants each id in turn would stop at
# the one id that cannot stand alone; every other id takes NULL and the call is unchanged.
sweep_mixture <- function(mechanism) {
  if (identical(mechanism, "mixture")) {
    list(members = c("random", "staircase"))
  }
}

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

# An order's presented positions as one n x k matrix, whichever of the three shapes the arm
# carries: no order at all (stored column order), one sequence for the sample, or one per
# respondent. Both readers below need it, and a second copy of the branch would let them
# broadcast a shared sequence differently.
arm_positions <- function(arm, n, k) {
  position <- arm$order$position
  if (is.null(position)) {
    return(matrix(seq_len(k), n, k, byrow = TRUE))
  }
  if (is.matrix(position)) {
    return(position)
  }
  matrix(position, n, k, byrow = TRUE)
}

# The presented positions an arm's mechanism ran on, per respondent, as one sorted set per
# affected row. The layout contrast claims this set is identical arm to arm; only which
# COLUMNS hold those positions moves.
corrupted_positions <- function(arm) {
  applied <- arm$applied
  position <- arm_positions(arm, nrow(applied), ncol(applied))
  lapply(seq_len(nrow(applied)), function(i) sort(position[i, applied[i, ]]))
}

# The value each careless respondent's run OPENS on: the cell at the earliest presented
# position the arm's mechanism ran on. It is the per-respondent replacement parameter made
# visible on the planted data -- the category a straightliner holds, the phase an
# alternation starts its seesaw on -- so the pairing claim is checked on what was planted
# rather than on an internal vector nobody reads. NA where the run opens nowhere nameable:
# nobody was planted, or no cell it ran on carries a recorded position.
run_opening <- function(out, arm) {
  responses <- out$arms[[arm]]$responses
  applied <- contamination_truth(out)$arms[[arm]]$applied
  position <- arm_positions(out$arms[[arm]], nrow(responses), ncol(responses))
  opening <- rep(NA_integer_, nrow(responses))
  for (i in which(rowSums(applied) > 0L)) {
    cols <- which(applied[i, ])
    first <- which.min(position[i, cols])
    if (length(first) == 1L) {
      opening[[i]] <- as.integer(responses[i, cols[[first]]])
    }
  }
  opening
}
