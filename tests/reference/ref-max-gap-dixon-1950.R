# Independent reference for the widest-spacing break cier ships as
# `cier_cutoff("max_gap")`.
#
# Attribution, stated plainly because the file is a transcription and the reader is
# entitled to know of what: Dixon, W. J. (1950), "Analysis of extreme values", Ann
# Math Stat 21(4):488-506, supplies the IDEA -- that a detached group announces
# itself as a conspicuous spacing between adjacent order statistics -- and gives
# gap statistics with tabulated critical values for it. It does not give this
# procedure. Restricting the search to the upper `region`, cutting at the midpoint,
# and declining when the widest spacing is not unique are cier's specification, and
# what this oracle transcribes is that specification.
#
# It never calls the production kernel (max_gap_break / resolve_max_gap_cutoff in
# R/cutoff-max-gap.R): the spacings are formed by an explicit loop over adjacent
# pairs and scanned for the maximum by hand, where the kernel uses `diff()`,
# `max()` and `which.max()`. The window arithmetic is written out rather than
# derived from a span, so a one-sided boundary error in the kernel shows up here as
# a disagreement rather than being mirrored.
#
# Definition:
#   1. Drop the non-finite scores and sort. Fewer than four cannot hold a spacing
#      that stands out from its neighbours.
#   2. The search window is the `region` fraction of the sorted scores at the
#      suspicious end, PLUS the rank at which that fraction begins -- so a spacing
#      straddling the boundary is still catchable. Going up it is the top
#      n - ceiling(round((1 - region) * n)) + 1 ranks; going down, the mirror image.
#      The product is rounded before the ceiling because (1 - 0.7) * 10 evaluates to
#      3.0000000000000004: a bare ceiling() starts the window one rank too high and
#      drops the very boundary element the definition exists to include. Noted here
#      rather than left to the kernel because it IS the definition -- the oracle and
#      the kernel had originally transcribed the same unrounded form, so parity could
#      not see the slip.
#   3. Take the widest spacing between adjacent scores inside the window. A window
#      with no spacing at all, or with only zero spacings, has no break.
#   4. If more than one spacing attains that width, decline: which of the tied
#      breaks would be cut at is an accident of ordering. This is the ordinary case
#      on a score living on a lattice.
#   5. Otherwise the cutoff is the midpoint of that spacing, so a respondent on
#      either of its lips is treated the same way whichever tail is being cut.

ref_max_gap_break <- function(values, direction = c("upper", "lower"),
                              region = 0.5) {
  direction <- match.arg(direction)
  x <- sort(values[is.finite(values)])
  n <- length(x)
  out <- function(status, value = NA_real_, gap = NA_real_, n_widest = NA_integer_) {
    list(value = value, gap = gap, n_widest = n_widest, status = status)
  }
  if (n < 4L) {
    return(out("too_few_scores"))
  }
  if (x[[1L]] == x[[n]]) {
    return(out("constant_scores"))
  }
  start <- max(1L, ceiling(round((1 - region) * n, 9L)))
  window <- if (identical(direction, "upper")) {
    seq.int(start, n)
  } else {
    seq.int(1L, n - start + 1L)
  }
  # Spacings by hand: pair i of the window against its successor.
  spacings <- numeric(0)
  if (length(window) > 1L) {
    spacings <- vapply(seq_len(length(window) - 1L), function(i) {
      x[[window[[i]] + 1L]] - x[[window[[i]]]]
    }, numeric(1L))
  }
  if (length(spacings) == 0L) {
    return(out("no_gap", n_widest = 0L))
  }
  widest <- spacings[[1L]]
  for (s in spacings) {
    if (s > widest) widest <- s
  }
  if (widest == 0) {
    return(out("no_gap", n_widest = 0L))
  }
  at <- which(spacings == widest)
  if (length(at) > 1L) {
    return(out("tied_gap", gap = widest, n_widest = length(at)))
  }
  low <- x[[window[[at[[1L]]]]]]
  high <- x[[window[[at[[1L]]]] + 1L]]
  out("ok", value = (low + high) / 2, gap = widest, n_widest = 1L)
}
