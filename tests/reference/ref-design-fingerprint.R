# Independent reference for the cier_audit() design fingerprint -- what cier ships as
# R/design-fingerprint.R.
#
# The fingerprint is arithmetic on the design, not a statistic, so what an oracle can add
# is a SECOND WAY OF COUNTING. Every quantity here is derived the other way round from the
# production one: the missing-data counts are taken from the present cells rather than the
# absent ones, the declared lattice is assembled per item in a loop rather than vectorised,
# and the smallest resolvable budget is found by SEARCHING the shares rather than by the
# closed form `1 / n` the production code uses. Agreement between a closed form and a
# search is a result; agreement between two spellings of the same closed form is not.

# The declared option count per item, item by item. `min` defaults to 1, exactly as every
# items validator defaults it.
ref_categories <- function(items, k) {
  if (is.null(items[["max"]])) {
    return(NULL)
  }
  maxs <- rep_len(items[["max"]], k)
  mins <- if (is.null(items[["min"]])) rep(1L, k) else rep_len(items[["min"]], k)
  out <- integer(k)
  for (j in seq_len(k)) {
    out[[j]] <- as.integer(maxs[[j]]) - as.integer(mins[[j]]) + 1L
  }
  out
}

ref_mixed_lattice <- function(items, k) {
  categories <- ref_categories(items, k)
  if (is.null(categories)) NA else length(unique(categories)) > 1L
}

# Missing data counted from the PRESENT cells. A row is complete when it holds k present
# cells and empty when it holds none, so both come off the same tally rather than off a
# second pass over is.na().
ref_missing <- function(responses) {
  present <- !is.na(as.matrix(responses))
  per_row <- apply(present, 1L, sum)
  per_col <- apply(present, 2L, sum)
  k <- ncol(present)
  list(n_cells = nrow(present) * k,
       n_missing = nrow(present) * k - sum(present),
       rows_complete = sum(per_row == k),
       rows_empty = sum(per_row == 0L),
       max_row_missing = k - min(per_row),
       items_empty = sum(per_col == 0L))
}

# Whether a `share` resolves at this n, from the DEFINITION rather than from a count: a
# percentile at `share` needs an order statistic carrying a tail of mass `share`, which a
# sample of n has only when n * share >= 1. The production code counts instead --
# `n >= ceiling(1 / share)` -- so the two agree only if that count is the right one.
ref_budget_resolvable <- function(n, share) {
  n * share >= 1 - 1e-9
}

# The smallest review budget an empirical percentile can cut at this n, found by SEARCH
# over a fine grid rather than by the closed form `1 / n` the production code reports.
# Accurate to the grid step, so a comparison against it carries that tolerance.
ref_min_share <- function(n, grid = seq(1e-5, 1, by = 1e-5)) {
  for (share in grid) {
    if (ref_budget_resolvable(n, share)) {
      return(share)
    }
  }
  NA_real_
}
