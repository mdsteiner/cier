# The skew-adjusted boxplot fence of Hubert & Vandervieren (2008) -- selector id "adjbox".
# Same shape as R/cutoff-mad.R: the pure kernel, then the resolver that turns its status
# into the package's abstention warning.
#
# `k` is a whisker multiplier, not a review budget and not a calibrated level: like mad's
# `z` it flags whatever the tail holds. What it adds over a symmetric robust fence is that
# the two whisker LENGTHS scale with the medcouple -- a robust skewness in [-1, 1] -- so
# the fence tracks the skew of the bulk instead of assuming there is none.
#
# THE FIRST SELECTOR BACKED BY A Suggests ENGINE, and the pattern for the ones that follow.
# robustbase supplies the medcouple; the naive definition is O(n^2), which is 1.6e9 pairs at
# n = 40,000, so it is not reimplemented here (tests/reference/ has the naive form as an
# oracle, on samples small enough to afford it). Two rules follow from that:
#   * the degenerate-data abstentions run BEFORE the engine guard, so a too-short, constant
#     or tied score vector resolves without robustbase and only a genuinely fitted fence
#     needs the engine at all;
#   * a missing engine is an abstention (`engine_unavailable`), never an error -- the same
#     NA cutoff and NA flags as any other cause a selector cannot cut through.

# Skew-adjusted fence, or a status saying why there is none. Pure -- it validates nothing
# (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path.
adjbox_fence <- function(values, direction = cier_flag_directions()[[1L]], k = 1.5) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(status, cutoff = NA_real_, mc = NA_real_, q1 = NA_real_,
                     q3 = NA_real_, iqr = NA_real_, lower = NA_real_,
                     upper = NA_real_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, k = k, mc = mc, q1 = q1, q3 = q3,
                            iqr = iqr, fence_lower = lower, fence_upper = upper))
  }
  # A populated five-number summary and a defined medcouple both need five points; below
  # that the fence has no content to adjust.
  if (n_used < 5L) {
    return(result("too_few_scores"))
  }
  if (min(finite) == max(finite)) {
    constant <- as.numeric(finite[[1L]])
    return(result("constant_scores", q1 = constant, q3 = constant, iqr = 0))
  }
  # Tukey hinges, NOT quantile(type = 7): the hinge is the quartile convention the fence is
  # defined on, and the two disagree at most n.
  hinges <- stats::fivenum(finite)
  q1 <- hinges[[2L]]
  q3 <- hinges[[4L]]
  iqr <- q3 - q1
  # R-SCALE, the same rule and the same arithmetic mad_fence() abstains on. It subsumes the
  # zero-IQR case this guard used to test -- both hinges on the median puts more than half
  # the mass there, so the MAD is zero too -- and closes the corner the hinge test missed:
  # with the MAD at zero but the hinges apart the medcouple SATURATES at |mc| = 1, and
  # exp(3) then throws the whisker far past any observed score. On
  # c(rep(3, 12), 4, 4, 5, 6, 7, 8, 9, 12) the fence lands at 80.8 where the maximum is 12.
  #
  # IT CATCHES THAT CORNER AND NOT SATURATION ITSELF: a saturated medcouple with a non-zero
  # MAD passes here and still inflates the whisker by exp(3), which is 20-fold at mc = 1.
  # The cut is withdrawn one layer up instead, where the score's attainable range is known.
  if (!isTRUE(scale_nondegeneracy(finite)$eligible)) {
    return(result("zero_scale", q1 = q1, q3 = q3, iqr = iqr))
  }
  if (!has_engine("robustbase")) {
    return(result("engine_unavailable", q1 = q1, q3 = q3, iqr = iqr))
  }
  # doScale = FALSE is robustbase's own current default, so it changes no number; passing it
  # explicitly silences mc()'s one-time start-up message, which a pure kernel must not emit.
  # doReflect stays at its native length-based default.
  mc <- suppressWarnings(robustbase::mc(finite, doScale = FALSE))
  # BOTH FENCES FROM ONE CALL, so a cut at either end reports the one it did not take --
  # which is what tells a reader whether the pair is symmetric or whether the skew
  # correction moved one end a long way. The cutting verb still resolves once per tail, so
  # a two-sided column pays for two medcouples; taking that saving means hoisting the
  # resolution out of the per-tail loop, which the kernel is shaped for and the verb is not.
  #
  # The exponents are asymmetric in the paper and are not interchangeable: on a
  # right-skewed sample (mc > 0) the upper whisker lengthens by exp(3 mc) while the lower
  # shortens by exp(-4 mc), and the pairing swaps below zero.
  upper <- q3 + k * exp(if (mc >= 0) 3 * mc else 4 * mc) * iqr
  lower <- q1 - k * exp(if (mc >= 0) -4 * mc else -3 * mc) * iqr
  result("ok", cutoff = if (identical(direction, "upper")) upper else lower,
         mc = mc, q1 = q1, q3 = q3, iqr = iqr, lower = lower, upper = upper)
}

# Why an abstaining fence gave up; warn_selector_abstention() turns it into the warning.
adjbox_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than five finite scores",
      hint = "A five-number summary and a medcouple both need five scores.",
      count = list(n_used = diagnostics$n_used, n_required = 5L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "A box with no width has no whisker to adjust.",
      count = list(n_used = diagnostics$n_used)
    ),
    zero_scale = list(
      reason = "the median absolute deviation is zero",
      hint = "More than half the scores share one value. The box collapses onto it, or
              the medcouple saturates at its bound and the whisker it scales runs past
              every observed score.",
      count = list(n_used = diagnostics$n_used)
    ),
    # Not a property of the data, so no count belongs beside it.
    engine_unavailable = list(
      reason = "the robustbase package is not installed",
      hint = "The adjusted fence scales its whiskers by the medcouple, which cier reads
              from robustbase: install it, or cut with `mad`, whose fence needs no
              engine."
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for adjusted-boxplot status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Skew-adjusted fence for either tail (cutoff_method = "adjbox"). Walks no curve, so the
# record's grid pair is empty; the medcouple and the hinges the whisker was scaled from
# travel with it as diagnostics.
resolve_adjbox_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                  k = NULL, call = rlang::caller_env()) {
  if (is_unset(k)) k <- 1.5
  kernel_cutoff_record(adjbox_fence(value, direction, k), "skew-adjusted boxplot",
                       adjbox_abstention_cause, call)
}
