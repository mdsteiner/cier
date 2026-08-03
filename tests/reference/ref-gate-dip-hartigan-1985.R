# Independent reference for the dip-test gate cier ships as
# `cier_gate(stages = "dip")` -- Hartigan, J. A. & Hartigan, P. M. (1985), *The
# dip test of unimodality*, Ann. Statist. 13(1):70-84; P. M. Hartigan (1985),
# Appl. Statist. 34(3):320-325 for the algorithm.
#
# TRUST MODEL, TWO LAYERS -- the same shape as ref-locfdr-efron-2004.R, and for
# the same reason: one half of this gate is cier's and one half is the engine's.
#
#   * `ref_dip_gate()` is the half cier owns, and it is ALL of what cier owns:
#     which scores are dropped, the n >= 4 floor (diptest's tabulated null
#     starts there), the constant-score guard, that BOTH of those run before the
#     engine is asked for, the `p < alpha` comparison, and the FALSE-vs-NA
#     distinction between "no licence" and "not evaluated". It shares no code
#     with the kernel and takes the statistic from a `dip_fn` the caller
#     supplies, so the test drives it with the engine's own dip and p-value and
#     pins the kernel at tolerance 0.
#
#   * The dip STATISTIC is not re-derived here, deliberately. It is the infimum
#     over unimodal G of sup|F_n - G|, computed by Hartigan's greatest-convex-
#     minorant / least-concave-majorant recursion, and the p-value interpolates
#     a tabulated null. A hand transcription of that would be a second
#     implementation to distrust rather than an independent check of the first,
#     and cier's kernel contains none of it -- it calls `diptest::dip.test()`
#     and reads two numbers off the result. What the test checks instead is
#     behaviour: a clearly bimodal sample licenses a cut and a clean unimodal
#     one does not, which is what rules out the ways the gate could be wrong
#     without being obviously wrong (the comparison inverted, the p-value read
#     as the statistic, the guards run after the engine).
#
# The verdict direction is worth restating because it is easy to invert: the
# test's null is UNIMODALITY, so a SMALL p-value rejects one mode and LICENSES a
# cut. Failing to reject is a licence withheld, never evidence of one mode.

# `dip_fn(x)` returns list(dip, p) for a finite, non-constant score vector; it is
# the engine seam, and it is never called on a path the guards below settle.
ref_dip_gate <- function(values, alpha = 0.05, dip_fn = NULL) {
  x <- values[is.finite(values)]
  n <- length(x)
  out <- function(proceed, status, dip = NA_real_, p = NA_real_) {
    list(proceed = proceed, n_used = n, dip = dip, p_value = p, status = status)
  }
  # Both guards precede the engine seam: a gate must reach a real verdict on the
  # cases that never needed one.
  if (n < 4L) {
    return(out(FALSE, "too_few_scores"))
  }
  if (min(x) == max(x)) {
    return(out(FALSE, "constant_scores"))
  }
  if (is.null(dip_fn)) {
    return(out(NA, "engine_unavailable"))
  }
  test <- dip_fn(x)
  out(test$p < alpha, "ok", dip = test$dip, p = test$p)
}
