# Independent reference for the modified-Z (robust-z) fence of Iglewicz, B. &
# Hoaglin, D. C. (1993), *How to Detect and Handle Outliers*, ASQC Quality Press --
# the rule cier ships as `cier_cutoff("mad")`.
#
# This oracle re-derives the fence from the order statistics and NEVER calls
# `stats::mad()` or the production kernel (mad_fence / resolve_mad_cutoff in
# R/cutoff-mad.R), so a divergence is attributable to the kernel rather than to a
# shared helper. `stats::mad()` IS base R, but it is precisely the thing under
# test: the kernel's whole content is which centre, which scaling constant and
# which even-n convention it asks for, and a call to the same function cannot
# check any of those. There is no CRAN parity partner in the usual sense --
# oracle-only trust, like PR / RPR.
#
# Definition:
#   1. Drop the non-finite scores. Fewer than two leaves nothing to centre on.
#   2. m = median of the remaining scores. At even n that is the mean of the two
#      middle order statistics, which is the convention `stats::mad()` inherits
#      from `stats::median()` (its `low` / `high` arguments both default FALSE)
#      and the one reproduced here.
#   3. MAD = 1.4826 x median(|x - m|). The constant scales the median absolute
#      deviation to a consistent estimator of sigma under normality, which is what
#      makes `z` readable as a standard-deviation multiple rather than a raw MAD
#      multiple. A MAD of zero -- more than half the scores tied at one value --
#      leaves the fence undefined.
#   4. The cutoff is m + z x MAD on an upper tail and m - z x MAD on a lower one.
#      z = 3.5 is the paper's default.
#
# `z` is neither a review budget nor a calibrated level: the share of the sample
# beyond the fence is whatever the tail holds, and the rule controls no error rate.

# Median from the sorted order statistics. Written as `mean()` of the two middle
# values rather than `(a + b) / 2` so the even-n case is bit-identical to
# `stats::median()`, which is what the kernel's MAD is built on.
ref_median <- function(x) {
  sorted <- sort(x)
  n <- length(sorted)
  if (n %% 2L == 1L) {
    sorted[[(n + 1L) %/% 2L]]
  } else {
    mean(sorted[n %/% 2L + 0L:1L])
  }
}

ref_mad_fence <- function(values, direction = c("upper", "lower"), z = 3.5) {
  direction <- match.arg(direction)
  values <- values[is.finite(values)]
  n <- length(values)
  if (n < 2L) {
    return(list(value = NA_real_, median = NA_real_, mad = NA_real_,
                status = "insufficient_items"))
  }
  centre <- ref_median(values)
  scale <- 1.4826 * ref_median(abs(values - centre))
  if (scale == 0) {
    return(list(value = NA_real_, median = centre, mad = scale,
                status = "zero_scale"))
  }
  value <- if (identical(direction, "upper")) {
    centre + z * scale
  } else {
    centre - z * scale
  }
  list(value = as.numeric(value), median = centre, mad = scale, status = "ok")
}
