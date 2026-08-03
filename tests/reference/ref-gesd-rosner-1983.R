# Independent reference for the generalised extreme studentised deviate test of
# Rosner, B. (1983), "Percentage points for a generalized ESD many-outlier
# procedure", Technometrics 25(2):165-172 -- the rule cier ships as
# `cier_cutoff("gesd")`. The critical-value form is Rosner's, as tabulated in the
# NIST/SEMATECH e-Handbook of Statistical Methods sec. 1.3.5.17.3.
#
# This oracle never calls the production kernel (gesd_peel / resolve_gesd_cutoff in
# R/cutoff-gesd.R). It peels naively: at every step it recomputes the mean and the
# standard deviation of what is left with `mean()` and `stats::sd()`, scans the
# whole remaining vector for the largest deviate, and drops that element. The kernel
# instead exploits that the peel always removes from the tested end -- so each step's
# window is a prefix or a suffix of the sorted sample -- and reads every mean and
# variance off two cumulative sums with no loop at all. Two completely different
# routes to the same sequence, which is the point.
#
# The two therefore differ in the last bits: `sd()` is a two-pass computation and
# the kernel's is a one-pass form on mean-centred values. That can only flip a
# decision where a deviate sits within ~1e-15 of its critical value, so the counts
# and the threshold compare exactly and the deviates compare to tolerance.
#
# ONE-SIDED, matching what cier ships. Every cier index declares the tail
# carelessness sits in, so the two-sided form -- which spends half the Bonferroni
# budget on the other one -- would test a hypothesis nobody asked about.
#
# Definition, for a sample of n scores and a search cap r:
#   1. Drop the non-finite scores. Below fifteen the Bonferroni-corrected critical
#      values leave the test under-powered.
#   2. For i = 1..r: over the n - i + 1 scores still in play, form
#      R_i = (max - mean) / sd going up, or (mean - min) / sd going down; then
#      remove that extreme.
#   3. Its critical value, with nn = n - i + 1 and p = 1 - alpha / nn:
#        lambda_i = (nn - 1) * t(p, nn - 2) /
#                   sqrt((nn - 2 + t(p, nn - 2)^2) * nn)
#   4. The number of outliers is the LARGEST i with R_i > lambda_i -- not the first,
#      which is what makes it a many-outlier procedure rather than r single tests.
#      Zero is a legitimate answer.
#   5. The cutoff is the innermost of those i removed scores, so that comparing
#      against it reproduces them. Being a threshold rather than a list, it also
#      takes in any score tied with it.
#
# r defaults to a tenth of n (Rosner's suggestion) and is clamped to n - 2 so the t
# degrees of freedom stay at least one. It is a hard cap on how many respondents the
# test may return, and nothing about it is calibrated.

ref_gesd_peel <- function(values, direction = c("upper", "lower"), alpha = 0.05,
                          max_out = NULL) {
  direction <- match.arg(direction)
  upper <- identical(direction, "upper")
  x <- as.double(values[is.finite(values)])
  n <- length(x)
  out <- function(status, value = NA_real_, max_out = NA_integer_,
                  n_out = NA_integer_, R = numeric(0), lambda = numeric(0)) {
    list(value = value, max_out = max_out, n_out = n_out, R = R, lambda = lambda,
         status = status)
  }
  if (n < 15L) {
    return(out("too_few_scores"))
  }
  if (min(x) == max(x)) {
    return(out("constant_scores"))
  }
  r <- if (is.null(max_out)) max(1L, as.integer(floor(0.1 * n))) else
    as.integer(min(max_out, n))
  r <- max(1L, min(r, n - 2L))

  rest <- x
  removed <- numeric(0)
  deviates <- numeric(0)
  critical <- numeric(0)
  for (i in seq_len(r)) {
    nn <- length(rest)
    scale <- stats::sd(rest)
    if (!is.finite(scale) || scale == 0) {
      break
    }
    centre <- mean(rest)
    # Scan for the extreme on the tested side rather than sorting: the naive form.
    at <- if (upper) which.max(rest) else which.min(rest)
    deviates <- c(deviates,
                  if (upper) (rest[[at]] - centre) / scale else
                    (centre - rest[[at]]) / scale)
    tcrit <- stats::qt(1 - alpha / nn, df = nn - 2L)
    critical <- c(critical,
                  (nn - 1) * tcrit / sqrt((nn - 2 + tcrit^2) * nn))
    removed <- c(removed, rest[[at]])
    rest <- rest[-at]
  }
  exceeded <- which(deviates > critical)
  if (length(exceeded) == 0L) {
    return(out("no_outlier", max_out = r, n_out = 0L, R = deviates,
               lambda = critical))
  }
  n_out <- max(exceeded)
  # The peel takes the extremes in order, so the innermost is the last one removed
  # among those the test kept.
  out("ok", value = removed[[n_out]], max_out = r, n_out = n_out, R = deviates,
      lambda = critical)
}
