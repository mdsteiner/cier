# Independent reference for the triangle threshold of Zack, G. W., Rogers, W. E. &
# Latt, S. A. (1977), "Automatic measurement of sister chromatid exchange
# frequency", J Histochem Cytochem 25(7):741-753 -- the rule cier ships as
# `cier_cutoff("triangle")`.
#
# This oracle never calls the production kernel (triangle_elbow /
# resolve_triangle_cutoff in R/cutoff-triangle.R). It differs from it in the two
# places the method actually lives:
#
#   * it bins with `cut()` + `table()` where the kernel uses `findInterval()` +
#     `tabulate()`, so the two reach the same left-closed convention by different
#     routes;
#   * it measures the perpendicular distance by PROJECTION -- subtract from each
#     point the component of its offset along the unit chord direction and take the
#     length of what is left -- where the kernel uses the cross-product form. Two
#     arithmetics for one quantity.
#
# It also works in RAW histogram coordinates (bin midpoint on x, bin count on y),
# the paper's own space, where the kernel rescales both axes to [0, 1]. That is not
# a divergence: the perpendicular distance to a fixed chord picks up a constant
# factor under an affine change of either axis, so the argmax -- and with it the
# elbow bin and the threshold -- is identical. Agreement here is what pins that.
#
# Definition:
#   1. Drop the non-finite scores. Fewer than eight cannot shape a peak-plus-tail
#      histogram at any resolution.
#   2. Bin the scores into `nbins` equal-width bins spanning [min, max], each
#      left-closed, the topmost closed so the maximum is counted. `nbins` defaults
#      to Sturges' count, `grDevices::nclass.Sturges` = ceiling(log2(n) + 1),
#      floored at eight and capped at n.
#   3. P1 = (midpoint, count) of the busiest bin -- the first of them on a tie.
#      P2 = the same of the far end of the suspicious tail: the last occupied bin
#      going up, the first going down.
#   4. Over the bins strictly between P1 and P2, take the one whose top lies
#      furthest from the line P1-P2. The first of them on a tie.
#   5. The threshold is that bin's edge on the suspicious side: its upper break
#      going up, its lower break going down. It is an edge, not an observed score.
#
# The method presupposes one dominant peak with a descending tail; where the
# histogram is flat the busiest bin is arbitrary and so is everything that follows.
# It declines only when the peak sits at the tail end itself, leaving no bin
# between the two to bend at.

# Perpendicular distance from each point to the line through a and b, by projection
# rather than by determinant: remove from each offset the part running along the
# line and measure what is left.
ref_point_line_distance <- function(px, py, a, b) {
  dir <- c(b[[1L]] - a[[1L]], b[[2L]] - a[[2L]])
  unit <- dir / sqrt(sum(dir * dir))
  vapply(seq_along(px), function(i) {
    off <- c(px[[i]] - a[[1L]], py[[i]] - a[[2L]])
    perp <- off - sum(off * unit) * unit
    sqrt(sum(perp * perp))
  }, numeric(1L))
}

ref_triangle_elbow <- function(values, direction = c("upper", "lower"),
                               nbins = NULL) {
  direction <- match.arg(direction)
  upper <- identical(direction, "upper")
  x <- sort(values[is.finite(values)])
  n <- length(x)
  if (n < 8L) {
    return(list(value = NA_real_, nbins = NA_integer_, peak_bin = NA_integer_,
                tail_end_bin = NA_integer_, max_dist = NA_real_,
                status = "too_few_scores"))
  }
  if (x[[1L]] == x[[n]]) {
    return(list(value = NA_real_, nbins = NA_integer_, peak_bin = NA_integer_,
                tail_end_bin = NA_integer_, max_dist = NA_real_,
                status = "constant_scores"))
  }
  # Sturges' rule from the base implementation, where the kernel writes the formula out
  # (cier ships no grDevices dependency for a one-line count). Reaching for the library
  # version here is what pins that the kernel asks for Sturges and not some near neighbour.
  bins <- if (is.null(nbins)) max(grDevices::nclass.Sturges(x), 8L) else nbins
  bins <- as.integer(min(bins, n))

  breaks <- seq(x[[1L]], x[[n]], length.out = bins + 1L)
  # right = FALSE with include.lowest = TRUE puts the maximum in the top bin and
  # leaves every other bin left-closed -- the same convention the kernel reaches
  # through findInterval(rightmost.closed = TRUE, all.inside = TRUE).
  counts <- as.integer(table(cut(x, breaks = breaks, right = FALSE,
                                 include.lowest = TRUE)))
  mids <- (breaks[-1L] + breaks[-(bins + 1L)]) / 2

  peak <- which.max(counts)
  occupied <- which(counts > 0L)
  far <- if (upper) max(occupied) else min(occupied)
  if (abs(far - peak) < 2L) {
    return(list(value = NA_real_, nbins = bins, peak_bin = peak,
                tail_end_bin = far, max_dist = NA_real_, status = "no_tail"))
  }
  inner <- seq.int(min(peak, far) + 1L, max(peak, far) - 1L)
  dist <- ref_point_line_distance(mids[inner], as.numeric(counts[inner]),
                                  c(mids[[peak]], counts[[peak]]),
                                  c(mids[[far]], counts[[far]]))
  elbow <- inner[[which.max(dist)]]
  value <- if (upper) breaks[[elbow + 1L]] else breaks[[elbow]]
  list(value = as.numeric(value), nbins = bins, peak_bin = peak,
       tail_end_bin = far, max_dist = max(dist), status = "ok")
}
