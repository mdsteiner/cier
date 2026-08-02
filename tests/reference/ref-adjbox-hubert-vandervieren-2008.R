# Independent reference for the skew-adjusted boxplot fence of Hubert, M. &
# Vandervieren, E. (2008), *An adjusted boxplot for skewed distributions*,
# Comput. Statist. Data Anal. 52(12):5186-5201 -- the rule cier ships as
# `cier_cutoff("adjbox")`.
#
# This oracle calls NEITHER `robustbase::mc()` (the production medcouple) nor
# `stats::fivenum()` (the production quartiles): it computes the medcouple from
# its definition over all eligible pairs, and the hinges from the order
# statistics. Both are what the kernel actually decides -- which skewness
# measure, which quartile convention -- and calling the same functions could not
# check either. The naive pair enumeration is O(n^2), which is why production
# uses robustbase's O(n log n) algorithm and this oracle is used only on samples
# small enough to afford it.
#
# Definition:
#   1. Drop the non-finite scores; fewer than five leaves nothing to fence.
#   2. Q1, Q3 = the Tukey HINGES (the `stats::fivenum()` convention, reproduced
#      here from the order statistics), IQR = Q3 - Q1.
#   3. MC = med{ h(x_i, x_j) : x_i <= m <= x_j }, m the median, with
#      h(x_i, x_j) = ((x_j - m) - (m - x_i)) / (x_j - x_i). MC lies in [-1, 1]
#      and is 0 for a symmetric sample.
#   4. Fence: MC >= 0 -> [Q1 - k e^{-4 MC} IQR, Q3 + k e^{ 3 MC} IQR]
#             MC <  0 -> [Q1 - k e^{-3 MC} IQR, Q3 + k e^{ 4 MC} IQR].
#      The exponents are asymmetric and are not interchangeable. k = 1.5 is the
#      standard whisker.
#
# Two conventions the definition alone does not fix, both taken from the
# deployed rule (`robustbase::adjboxStats()`, which the fence is defined by):
#   * TIES AT THE MEDIAN. The kernel is 0/0 for a pair with x_i = x_j = m, and
#     the paper replaces it by a signed index rule over the k tied points. This
#     oracle appends the resulting VALUES directly -- k(k-1)/2 of -1, k of 0,
#     k(k-1)/2 of +1 -- which is what any 1..k x 1..k indexing of that rule
#     produces, so the oracle does not have to commit to one labelling.
#   * REFLECTION. At n <= 100 the medcouple is averaged with the one computed on
#     the reflected sample, (MC(x) - MC(-x)) / 2. That is `robustbase::mc()`'s
#     own length-based default and therefore part of the fence being reproduced.
#
# DOMAIN. Use this oracle at n <= 100, where it reproduces the deployed medcouple
# EXACTLY. Above that, reflection is off and a plain median over the kernels lands
# ~1e-3 away from the fast algorithm's: selecting an order statistic and averaging
# the two central kernels are different answers at an even kernel count, and
# reflection is what cancels the difference -- which is why it is the small-sample
# default in the first place. The n > 100 path is cross-checked in the test file
# against `robustbase::adjboxStats()`, the fence's own reference assembly,
# instead.

# Tukey hinges from the order statistics -- the `stats::fivenum()` rule, written
# out rather than called.
ref_hinges <- function(x) {
  sorted <- sort(x)
  n <- length(sorted)
  n4 <- floor((n + 3) / 2) / 2
  d <- c(n4, n + 1 - n4)
  0.5 * (sorted[floor(d)] + sorted[ceiling(d)])
}

# The medcouple over all pairs straddling the median, without reflection.
ref_medcouple_raw <- function(x) {
  m <- stats::median(x)
  z <- x - m
  left <- z[z <= 0]
  right <- z[z >= 0]
  n_tied <- sum(z == 0)
  # Every pair but the doubly-tied ones; the tied block is appended as values.
  kernels <- unlist(lapply(left, function(a) {
    b <- right[!(a == 0 & right == 0)]
    (b + a) / (b - a)
  }), use.names = FALSE)
  tied <- c(rep(-1, n_tied * (n_tied - 1) / 2), rep(0, n_tied),
            rep(1, n_tied * (n_tied - 1) / 2))
  stats::median(c(kernels, tied))
}

ref_medcouple <- function(x) {
  if (length(x) <= 100L) {
    (ref_medcouple_raw(x) - ref_medcouple_raw(-x)) / 2
  } else {
    ref_medcouple_raw(x)
  }
}

ref_adjbox_fence <- function(values, direction = c("upper", "lower"), k = 1.5) {
  direction <- match.arg(direction)
  values <- values[is.finite(values)]
  n <- length(values)
  if (n < 5L) {
    return(list(value = NA_real_, mc = NA_real_, iqr = NA_real_,
                status = "insufficient_items"))
  }
  if (min(values) == max(values)) {
    return(list(value = NA_real_, mc = NA_real_, iqr = 0, status = "all_equal"))
  }
  hinges <- ref_hinges(values)
  q1 <- hinges[[1L]]
  q3 <- hinges[[2L]]
  iqr <- q3 - q1
  if (iqr == 0) {
    return(list(value = NA_real_, mc = NA_real_, iqr = 0,
                status = "insufficient_variability"))
  }
  mc <- ref_medcouple(values)
  value <- if (identical(direction, "upper")) {
    q3 + k * exp(if (mc >= 0) 3 * mc else 4 * mc) * iqr
  } else {
    q1 - k * exp(if (mc >= 0) -4 * mc else -3 * mc) * iqr
  }
  list(value = as.numeric(value), mc = mc, iqr = iqr, status = "ok")
}
