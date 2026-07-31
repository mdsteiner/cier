# Independent reference for the maximum-distance-to-chord knee of Biemann, Koch-
# Bayram, Meier-Barthold & Aguinis (2025, *Organizational Research Methods*,
# 28(4), 543-568, <doi:10.1177/10944281251334778>) -- the sample-specific Laz.R
# cutoff their companion ShinyCR app deploys, in the `dist2d` / `kneedle` pair of
# its downloadCode handler. cier exposes it as `cier_lazr(cutoff_method =
# "chord")`.
#
# ATTRIBUTION. Biemann et al. name this rule after Satopaa, Albrecht, Irwin &
# Raghavan (2011), and cier followed them: this oracle and the production kernel
# were both filed under "Kneedle" until the port survey compared them against a
# re-implementation of Satopaa's actual Section 3.1. They are different
# procedures. Satopaa smooths, walks the LOCAL MAXIMA of the difference curve in
# order, and declares a knee only when the curve falls a sensitivity margin below
# one of them -- so it can return the first of several candidates, or none at
# all. The rule deployed here takes the GLOBAL maximum distance to the chord and
# always returns a point. ref-kneedle-satopaa-2011.R implements the real
# algorithm; test-cutoff.R asserts the two disagree.
#
# EQUIVALENCE, MEASURED. Biemann's determinant form of the point-to-line distance
# was re-implemented and compared against cier's chord_knee() on 200 random
# right-skewed samples: 200/200 identical at `sign = -1` (the tail-side knee cier
# uses), 0/200 at `sign = +1`. The construction below is the normalised-axes form
# of the same rule.
#
# This oracle re-derives the knee from scratch and NEVER calls the production
# kernel (chord_knee / resolve_chord_cutoff in R/cutoff.R), so any divergence is
# attributable to the kernel, not a shared helper. There is no CRAN parity
# partner -- ShinyCR is an app, not a package -- so this oracle is the sole
# parity check, oracle-only trust like PR / RPR.
#
# Definition:
#   1. Sort the n finite input values v_(1) <= ... <= v_(n) ascending.
#   2. Build the normalised curve (x_i, y_i) where x_i = (i - 1) / (n - 1) and
#      y_i = (v_(i) - min(v)) / (max(v) - min(v)). The chord joining the
#      endpoints is then the diagonal y = x.
#   3. The knee is the point of greatest distance from that chord. For a convex +
#      increasing curve -- the right-skewed C/IER index distribution, where a
#      moderate bulk gives way to a high-scoring careless tail -- that is the
#      point furthest BELOW it, argmin(y_i - x_i); for a concave + increasing
#      curve it is the point furthest above, argmax(y_i - x_i). A decreasing
#      curve is mapped onto its increasing counterpart by reversing the
#      normalised y vector, with the index mapped back to the original sort order.
#   4. Return the value at the chosen sorted-vector index.
#
# cier_lazr only ever uses the convex + increasing case (high Laz.R = careless =
# upper tail), but the oracle carries the curve / direction arguments so it is a
# faithful, fully independent re-derivation of the deployed rule.

ref_chord <- function(values,
                      curve     = c("convex", "concave"),
                      direction = c("increasing", "decreasing")) {
  curve     <- match.arg(curve)
  direction <- match.arg(direction)
  values <- values[is.finite(values)]
  n <- length(values)
  if (n < 3L) {
    return(list(value = NA_real_, knee_index = NA_integer_,
                status = "insufficient_items"))
  }
  if (length(unique(values)) == 1L) {
    return(list(value = as.numeric(values[[1L]]), knee_index = 1L,
                status = "all_equal"))
  }
  sorted_values <- sort(values)
  x_norm <- (seq_len(n) - 1L) / (n - 1L)
  y_min  <- min(sorted_values)
  y_max  <- max(sorted_values)
  y_norm <- (sorted_values - y_min) / (y_max - y_min)
  if (identical(direction, "decreasing")) {
    y_norm <- rev(y_norm)
  }
  diff_yx <- y_norm - x_norm
  knee_idx_increasing <- if (identical(curve, "convex")) {
    which.min(diff_yx)
  } else {
    which.max(diff_yx)
  }
  knee_idx <- if (identical(direction, "decreasing")) {
    n - knee_idx_increasing + 1L
  } else {
    knee_idx_increasing
  }
  list(value = as.numeric(sorted_values[[knee_idx]]),
       knee_index = as.integer(knee_idx), status = "ok")
}
