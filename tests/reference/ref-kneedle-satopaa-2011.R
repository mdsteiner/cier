# Independent reference for the Kneedle knee detector of Satopaa, Albrecht,
# Irwin & Raghavan (2011, *2011 31st International Conference on Distributed
# Computing Systems Workshops*, 166-171, <doi:10.1109/ICDCSW.2011.20>),
# Section 3.1.
#
# WHAT THIS PINS. `kneedle_knee()`, the kernel behind the `"kneedle"` selector,
# is asserted equal to this transcription at a pinned `spar` on four sample
# shapes under both curve readings -- the cutoff, the knee index and the status
# -- so the shipped selector is checked against the paper rather than against
# itself. Do not confuse it with `"chord"`: that is the maximum-distance-to-chord
# rule Biemann et al. (2025) deploy and name after this paper (see
# ref-chord-biemann-2025.R). The two are different procedures and test-cutoff.R
# asserts they disagree.
#
# There is no CRAN parity partner: the only R implementation (etam4260/kneedle)
# is GitHub-only and cannot be a CRAN Suggests, so this oracle is the sole parity
# check -- oracle-only trust like PR / RPR.
#
# Definition (Satopaa et al. 2011, pp. 168-169, Section 3.1). What separates it
# from a chord rule is steps 4-6: the knee is the FIRST local maximum of the
# difference curve that the curve subsequently drops a sensitivity margin below,
# not the global extremum -- and when no local maximum clears its margin there is
# no knee at all.
#   1. Sort the n finite input values ascending and smooth them against their
#      ranks with a spline (D_s), preserving the shape while removing the noise
#      that would otherwise scatter spurious local maxima across the curve.
#   2. Normalise both axes to the unit square (D_n): x_i = (i - 1) / (n - 1),
#      y_i = (s_i - min s) / (max s - min s) over the smoothed values s.
#   3. Form the difference curve y_d = y_n - x_n (D_d).
#   4. Take the interior local maxima of y_d in ascending order.
#   5. Each local maximum i carries the threshold
#      T_i = y_d[i] - S * mean(diff(x_n)), where the sensitivity S >= 0 is the
#      one tuning knob: larger S demands a bigger drop before a local maximum
#      counts as a knee (S = 1 in the paper's examples). On the uniform rank grid
#      mean(diff(x_n)) = 1 / (n - 1).
#   6. Walk y_d forward from i. If it falls below T_i before the next local
#      maximum, declare the knee at i and stop; if the next local maximum
#      arrives first, reset to that one and continue. Reaching the end of the
#      curve with no local maximum cleared means there is no knee.
#   7. Return the observed (unsmoothed) value at the knee's sorted-vector index,
#      so the result is directly comparable with ref_chord().
#
# `spar` IS LOAD-BEARING, so pin it in any comparison. `spar = NULL` hands the
# smoothing bandwidth to smooth.spline()'s GCV search, whose optimum is not
# reproducible across BLAS/LAPACK builds -- and the knee moves a long way with
# it. Measured on the 90-bulk + 10-spike fixture in test-cutoff-kneedle.R: spar
# 0.05 -> 0.956, 0.15 -> 0.933, 0.20 -> 0.497, 1.00 -> 0.406, i.e. the knee
# crosses from inside the careless spike to inside the careful bulk between 0.15
# and 0.20, and GCV lands at 0.105. A test that leaves `spar` unset is pinning a
# number it does not control. The oracle keeps NULL as its default because that
# is smooth.spline()'s own contract and this file transcribes the algorithm; the
# shipped selector fixes a number instead, for the reproducibility reason above,
# so a comparison passes `spar` to both rather than relying on either default.
#
# `curve` names the shape of the sorted curve. The paper works in the concave
# reference case; a convex curve -- the right-skewed C/IER distribution cier
# actually cuts -- is reflected through the centre of the unit square, which
# reverses the point order, so the knee index is mapped back through `reversed`.
# There is no `direction` argument: the input is always sorted ascending, so the
# curve is always increasing and a decreasing reading would describe nothing.

ref_kneedle <- function(values,
                        S     = 1,
                        spar  = NULL,
                        curve = c("concave", "convex")) {
  curve <- match.arg(curve)
  values <- values[is.finite(values)]
  n <- length(values)
  # smooth.spline() needs more than three distinct x, so the spline step -- not
  # the difference curve -- sets the floor.
  if (n < 4L) {
    return(list(value = NA_real_, knee_index = NA_integer_,
                status = "insufficient_items"))
  }
  no_knee <- list(value = NA_real_, knee_index = NA_integer_, status = "no_knee")
  # A flat curve has no local maxima, so the walk below would reach "no knee" on
  # its own; the guard exists only to keep the normalisation off 0 / 0.
  if (min(values) == max(values)) {
    return(no_knee)
  }
  sorted_values <- sort(values)
  # Steps 1-2: smooth against the ranks, then normalise both axes.
  smoothed <- stats::smooth.spline(seq_len(n), sorted_values, spar = spar)$y
  x_norm <- (seq_len(n) - 1L) / (n - 1L)
  y_norm <- (smoothed - min(smoothed)) / (max(smoothed) - min(smoothed))
  reversed <- identical(curve, "convex")
  if (reversed) {
    y_norm <- rev(1 - y_norm)
  }
  # Steps 3-4: the difference curve and its interior local maxima, in order.
  y_diff <- y_norm - x_norm
  interior <- seq.int(2L, n - 1L)
  local_maxima <- interior[y_diff[interior] > y_diff[interior - 1L] &
                             y_diff[interior] > y_diff[interior + 1L]]
  if (length(local_maxima) == 0L) {
    return(no_knee)
  }
  # Steps 5-6: the first local maximum the curve drops S * mean(diff(x_n)) below
  # before the next one arrives. The window is written as a length so it is empty
  # rather than descending should two maxima ever land adjacent.
  margin <- S * mean(diff(x_norm))
  for (k in seq_along(local_maxima)) {
    i <- local_maxima[[k]]
    last <- if (k < length(local_maxima)) local_maxima[[k + 1L]] - 1L else n
    if (any(y_diff[i + seq_len(last - i)] < y_diff[[i]] - margin)) {
      knee_idx <- if (reversed) n - i + 1L else i
      return(list(value = as.numeric(sorted_values[[knee_idx]]),
                  knee_index = as.integer(knee_idx), status = "ok"))
    }
  }
  no_knee
}
