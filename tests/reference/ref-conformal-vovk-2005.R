# Independent reference for split (inductive) conformal prediction -- Vovk, V.,
# Gammerman, A. & Shafer, G. (2005), *Algorithmic Learning in a Random World*,
# Springer; see also Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J. &
# Wasserman, L. (2018), JASA 113(523), 1094-1111 -- the rule cier ships as
# `cier_cutoff("conformal")`.
#
# This oracle derives the SAME decisions from the OTHER end of the theory. The
# production kernel (conformal_threshold in R/cutoff-conformal.R) computes one rank,
# rank_k = ceiling((1 - alpha)(m + 1)), and reads the cutoff off the sorted
# calibration scores. This file never computes a rank. It computes the conformal
# p-value of each test score directly from the definition,
#
#     p(s) = (1 + #{calibration scores at least as suspicious as s}) / (m + 1),
#
# flags exactly where p(s) <= alpha, and finds the threshold by SEARCHING the
# distinct calibration values for the smallest one whose own realised tail mass,
# (1 + #{calib strictly beyond it}) / (m + 1), is at most alpha. A divergence is
# therefore attributable to the kernel's rank arithmetic rather than to a shared
# helper, and the two halves cross-check each other: the p-value rule and the
# threshold-plus-strict-comparator rule must select the same respondents.
#
# Definition, for an oriented suspicion score (the score IS the nonconformity score):
#   1. Drop the non-finite calibration scores; m is what remains. With m = 0 there is
#      nothing to calibrate against.
#   2. "At least as suspicious as s" is `calib >= s` on an upper-tail index and
#      `calib <= s` on a lower-tail one.
#   3. The +1 in numerator and denominator is the finite-sample correction. It is
#      what makes P(flag a point exchangeable with the calibration sample) <= alpha
#      EXACT rather than asymptotic, and it is why the plain (1 - alpha) empirical
#      quantile of `calib` is not the same estimator.
#   4. The comparator is strict by construction, not by choice: a test score EQUAL to
#      a calibration value inherits that value's tie mass in the numerator, so its
#      p-value exceeds alpha and it is not flagged.
#   5. When no distinct calibration value attains a tail of mass <= alpha -- alpha is
#      too strict for a sample this small -- the only threshold honouring the
#      guarantee is +Inf (upper) / -Inf (lower). That flags nobody, and it is a
#      threshold, not a refusal to produce one.

# Conformal p-value of each element of `values` against `calib`, straight from the
# definition. Only a missing test score gets NA -- it is compared against nothing. An
# INFINITE one is not missing: its p-value is perfectly well defined (nothing in a finite
# calibration sample is at least as suspicious as +Inf), which is why cier flags it.
ref_conformal_pvalues <- function(values, calib, direction = c("upper", "lower")) {
  direction <- match.arg(direction)
  calib <- calib[is.finite(calib)]
  m <- length(calib)
  vapply(values, function(s) {
    if (is.na(s)) {
      return(NA_real_)
    }
    n_beyond <- if (identical(direction, "upper")) sum(calib >= s) else sum(calib <= s)
    (1 + n_beyond) / (m + 1)
  }, numeric(1))
}

# The threshold, found by searching the distinct calibration values rather than by
# indexing a rank. On an upper tail: the SMALLEST distinct calibration value whose
# strict upper tail carries mass <= alpha. On a lower tail, the mirror -- the largest
# distinct value whose strict lower tail does.
ref_conformal_threshold <- function(calib, direction = c("upper", "lower"),
                                    alpha = 0.05) {
  direction <- match.arg(direction)
  calib <- calib[is.finite(calib)]
  m <- length(calib)
  if (m < 1L) {
    return(list(value = NA_real_, m_calib = 0L, status = "no_calibration"))
  }
  upper <- identical(direction, "upper")
  # Ascending for an upper tail, descending for a lower one, so "the first candidate
  # that works" is the least extreme one in both cases.
  candidates <- sort(unique(calib), decreasing = !upper)
  for (t in candidates) {
    n_beyond <- if (upper) sum(calib > t) else sum(calib < t)
    if ((1 + n_beyond) / (m + 1) <= alpha) {
      return(list(value = as.numeric(t), m_calib = m, status = "ok"))
    }
  }
  list(value = if (upper) Inf else -Inf, m_calib = m,
       status = "alpha_unattainable")
}

# The flag set the p-value rule produces. Kept separate from the threshold so a test
# can assert the two agree -- that agreement IS the strict comparator's warrant.
# Models the conformal definition only: with no calibration scores every p-value is 1
# and nobody is flagged, where cier abstains and flags NA. Compare flag sets only
# where a threshold exists.
ref_conformal_flagged <- function(values, calib, direction = c("upper", "lower"),
                                  alpha = 0.05) {
  direction <- match.arg(direction)
  p <- ref_conformal_pvalues(values, calib, direction)
  !is.na(p) & p <= alpha
}
