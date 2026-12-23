# Independent reference for the Kneedle knee detector of Satopaa, Albrecht, Irwin & Raghavan
# (2011, 31st International Conference on Distributed Computing Systems Workshops, 166-171,
# <doi:10.1109/ICDCSW.2011.20>), Section 3.1. Needs ref_quantile7() of ref-chord-biemann-2025.R.
#
# 1. Sort the scores ascending and smooth them against their ranks with a spline. The paper
#    names no smoothing parameter; `spar` is therefore part of any comparison. With a knot at
#    every score, the direction of sorting does not matter; here it is descending, so that a
#    comparison with an ascending fit shows if knots are left out.
# 2. Standardise both axes to the unit square.
# 3. Difference curve y_d = y - x. The paper describes concave increasing curves; the scores
#    are convex (many low, few high), so the curve is first turned by 180 degrees.
# 4. Interior local maxima of y_d, each with the threshold y_d - S * mean(diff(x)).
# 5. The first local maximum below whose threshold the curve falls before the next one is the
#    knee. If there is none, there is no knee.
# 6. As for the elbow: position from the top / n = share, cut-off = type-7 quantile.

ref_kneedle <- function(x, S = 1, spar = .1) {
  s <- sort(x[!is.na(x)])
  n <- length(s)
  smoothed <- rev(stats::smooth.spline(seq_len(n), rev(s), spar = spar, all.knots = TRUE)$y)
  x_norm <- (seq_len(n) - 1) / (n - 1)
  y_norm <- rev(1 - (smoothed - min(smoothed)) / (max(smoothed) - min(smoothed)))
  y_diff <- y_norm - x_norm
  interior <- 2:(n - 1)
  maxima <- interior[y_diff[interior] > y_diff[interior - 1] &
                       y_diff[interior] > y_diff[interior + 1]]
  candidate <- NA
  for (i in 2:n) {
    if (i %in% maxima) {
      candidate <- i
    } else if (!is.na(candidate) && y_diff[i] < y_diff[candidate] - S * mean(diff(x_norm))) {
      return(list(position = candidate, share = candidate / n,
                  cutoff = ref_quantile7(s, 1 - candidate / n)))
    }
  }
  list(position = NA, share = NA, cutoff = Inf)
}
