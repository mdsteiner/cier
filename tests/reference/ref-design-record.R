# Independent reference for what cier_prepare() derives -- the design record, the data half
# and the administration order, shipped as R/prepare-design.R, R/prepare-data.R and
# R/prepare-order.R.
#
# Most of it is arithmetic on the data, not statistics, so what an oracle can add is a
# SECOND WAY OF COUNTING. Every quantity here is derived the other way round from the
# production one: the missing-data counts are taken from the present cells rather than the
# absent ones, the declared lattice is assembled per item in a loop rather than vectorised,
# the keyed matrix is reflected cell by cell rather than column-block at a time, the
# presented matrix is found by SEARCHING each slot for the item that claimed it rather than
# by scattering each item into its slot, the scale runs are counted with `rle()` on the
# sorted labels rather than by walking the slots, E[e_s] is averaged over EVERY onset
# rather than taken in closed form, and the smallest resolvable budget is found by
# SEARCHING the shares rather than by the closed form `1 / n`. Agreement between a closed
# form and a search is a result; agreement between two spellings of the same closed form is
# not.
#
# TWO ORACLES HERE WERE RE-DERIVED RATHER THAN KEPT, under the definitional-change exception
# and neither because it disagreed with the implementation.
#
# `ref_e_share()` averaged over every onset in 1..L, the whole administered sequence. The
# onset is conditioned on a scored item remaining -- one landing past the last scored
# position corrupts nothing at all, so it is not a contamination that a detector could miss
# but one that never happened -- so the support is t_max, that respondent's last scored
# position. The definition moved first, on its own grounds; the oracle followed.
#
# `ref_presentation()` transcribed a
# SINGLE COLUMN PERMUTATION for the whole data set -- `order(items$order)`, the inverse
# orientation of the column it read. Presentation is randomised per person on most real
# instruments and recorded per person wherever it is recorded at all, so one order for the
# whole data set cannot represent it, and scoring the stored column order there counts runs
# nobody experienced. The definition changed first, on its own grounds; the oracle followed
# it. What replaces it is `ref_presented()`, which reads the mask in the orientation the
# definition now fixes -- each entry is the POSITION its item was shown at.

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

# The keyed matrix, cell by cell: a reverse-keyed item's response reflects onto
# (min + max) - x and a forward one is left alone. Written as a double loop rather than as
# a block operation on the reverse columns, so it agrees with the production version only
# if the reflection itself is right.
ref_keyed <- function(responses, items) {
  m <- as.matrix(responses)
  k <- ncol(m)
  rk <- if (is.null(items[["reverse_keyed"]])) rep(FALSE, k) else items[["reverse_keyed"]]
  mins <- if (is.null(items[["min"]])) rep(1L, k) else rep_len(items[["min"]], k)
  maxs <- if (is.null(items[["max"]])) rep(NA_real_, k) else rep_len(items[["max"]], k)
  for (j in seq_len(k)) {
    if (!rk[[j]]) {
      next
    }
    for (i in seq_len(nrow(m))) {
      m[i, j] <- (mins[[j]] + maxs[[j]]) - m[i, j]
    }
  }
  m
}

# Which columns each scale label owns, accumulated label by label in first-appearance
# order rather than by split().
ref_scale_map <- function(items, k) {
  if (is.null(items[["scale"]])) {
    return(NULL)
  }
  labels <- as.character(rep_len(items[["scale"]], k))
  out <- list()
  for (j in seq_len(k)) {
    out[[labels[[j]]]] <- c(out[[labels[[j]]]], j)
  }
  out
}

# The responses in the order they were shown, found by SEARCHING each slot for the item
# that claimed it, respondent by respondent and slot by slot. The production derivation runs
# the other way round -- one linear-index scatter putting each item into its slot -- so
# agreement is evidence rather than a restatement. A slot no column claims stays NA.
ref_presented <- function(responses, position, len) {
  out <- matrix(NA_real_, nrow(responses), len)
  for (i in seq_len(nrow(responses))) {
    row <- if (is.matrix(position)) position[i, ] else position
    for (slot in seq_len(len)) {
      claim <- which(!is.na(row) & row == slot)
      if (length(claim) == 1L) {
        out[i, slot] <- responses[i, claim]
      }
    }
  }
  out
}

# Interleaving, counted with rle() on each respondent's presented scale labels rather than
# by walking the slots and comparing with the last label seen. `labels` is one scale label
# per column; only the columns this respondent records a position for take part.
ref_interleaving <- function(position, labels, len) {
  p <- if (is.matrix(position)) position else matrix(position, nrow = 1L)
  n_scales <- length(unique(labels[!is.na(p[1L, ])]))
  mean(vapply(seq_len(nrow(p)), function(i) {
    kept <- !is.na(p[i, ])
    presented <- labels[kept][order(p[i, kept])]
    (length(rle(presented)$lengths) - n_scales) / (sum(kept) - n_scales)
  }, numeric(1L)))
}

# E[e_s] by averaging over EVERY onset the draw can take -- 1..t_max, respondent by
# respondent -- rather than by the closed form `mean(position) / t_max` the production code
# uses. Exact agreement is the evidence that the closed form's uniform-onset assumption is
# the one it claims to be exact under.
ref_e_share <- function(position, cols) {
  p <- if (is.matrix(position)) position else matrix(position, nrow = 1L)
  mean(vapply(seq_len(nrow(p)), function(i) {
    t_max <- max(p[i, ], na.rm = TRUE)
    mean(vapply(seq_len(t_max), function(onset) mean(p[i, cols] >= onset), numeric(1L)))
  }, numeric(1L)))
}

# The interleaving figure a uniformly random presentation expects, by DRAWING permutations
# and counting their runs rather than by the closed form 1 - (S/J - 1)/(J - K). A simulated
# expectation against an exact one is evidence; two spellings of the same closed form are
# not. `sizes` is one item count per scale, `blocks` one block label per scale -- scales in
# different blocks are never adjacent, so each block is permuted within itself.
ref_randomisation_reference <- function(sizes, blocks = rep(1L, length(sizes)),
                                        draws = 4000L) {
  labels <- rep(seq_along(sizes), sizes)
  n_items <- sum(sizes)
  n_scales <- length(sizes)
  runs <- vapply(seq_len(draws), function(i) {
    presented <- unlist(lapply(unique(blocks), function(b) {
      inside <- labels[blocks[labels] == b]
      inside[sample.int(length(inside))]
    }), use.names = FALSE)
    length(rle(presented)$lengths)
  }, numeric(1L))
  (mean(runs) - n_scales) / (n_items - n_scales)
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
