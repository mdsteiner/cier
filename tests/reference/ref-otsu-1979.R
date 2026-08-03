# Independent reference for the between-class-variance threshold of Otsu, N. (1979),
# "A threshold selection method from gray-level histograms", IEEE Trans Syst Man
# Cybern 9(1):62-66 -- the rule cier ships as `cier_cutoff("otsu")`.
#
# This oracle never calls the production kernel (otsu_split / resolve_otsu_cutoff in
# R/cutoff-otsu.R). It recomputes the criterion from scratch at every candidate
# split -- two calls to `mean()` and two class sizes per split -- where the kernel
# reads the whole sequence off two cumulative sums in one pass. That is the whole
# of the kernel's cleverness, so an oracle sharing it would check nothing.
# O(levels x n), which is why it runs on small samples only.
#
# It also settles ties by plain `which.max()`. Recomputed directly, two
# mathematically equal criterion values come out exactly equal, so `which.max()` IS
# Otsu's first-maximum rule; the kernel's cumulative-sum form rounds them apart by a
# few ulps and needs an explicit tolerance band to reproduce it. Pinning that is
# half the point of this file.
#
# Definition:
#   1. Drop the non-finite scores. Fewer than two leaves no split with a score on
#      each side.
#   2. For each candidate threshold -- each distinct score but the largest -- split
#      into class 0 (scores at or below it) and class 1 (above it), and compute
#      sigma_B^2 = w0 * w1 * (mu0 - mu1)^2, with w the class proportions and mu the
#      class means.
#   3. Take the LOWEST split attaining the maximum.
#   4. The cutoff is the class boundary: the smallest score of class 1 on an upper
#      tail (so `>=` reproduces class 1 exactly), the largest score of class 0 on a
#      lower one. Either way it is an observed score.
#
# The criterion always has a maximum, so the rule always returns a boundary. Whether
# there were two classes to find is a separate question it does not ask.

ref_otsu_split <- function(values, direction = c("upper", "lower")) {
  direction <- match.arg(direction)
  x <- values[is.finite(values)]
  n <- length(x)
  if (n < 2L) {
    return(list(value = NA_real_, n_levels = n, between_var = NA_real_,
                status = "too_few_scores"))
  }
  levels <- sort(unique(as.numeric(x)))
  if (length(levels) < 2L) {
    return(list(value = NA_real_, n_levels = length(levels),
                between_var = NA_real_, status = "constant_scores"))
  }
  candidates <- levels[-length(levels)]
  between <- vapply(candidates, function(cut) {
    low <- x[x <= cut]
    high <- x[x > cut]
    w0 <- length(low) / n
    w0 * (1 - w0) * (mean(low) - mean(high))^2
  }, numeric(1L))
  best <- max(between)
  if (!is.finite(best)) {
    return(list(value = NA_real_, n_levels = length(levels),
                between_var = NA_real_, status = "non_finite_variance"))
  }
  # The first maximum: Otsu's own tie rule, and here an exact comparison because
  # each value was computed independently rather than by differencing running sums.
  boundary <- candidates[[which.max(between)]]
  value <- if (identical(direction, "upper")) {
    min(levels[levels > boundary])
  } else {
    boundary
  }
  list(value = as.numeric(value), n_levels = length(levels), between_var = best,
       status = "ok")
}
