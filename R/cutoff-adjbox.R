# The skew-adjusted boxplot fence of Hubert & Vandervieren (2008) -- selector id "adjbox".
# Same shape as R/cutoff-mad.R: the pure kernel, then the resolver that turns its status
# into the package's abstention warning.
#
# `k` is a whisker multiplier, not a review budget and not a calibrated level: like mad's
# `z` it flags whatever the tail holds. What it adds over a symmetric robust fence is that
# the two whisker LENGTHS scale with the medcouple -- a robust skewness in [-1, 1] -- so
# the fence tracks the skew of the bulk instead of assuming there is none.
#
# THE EXPONENTIAL IS A FIT, SO HOW FAR OUT IT IS READ IS PART OF THE ANSWER. The paper
# chose the exponents on samples whose medcouple stayed near the middle of [-1, 1]; past
# |mc| = 0.6 the whisker is an extrapolation of that fit, and at |mc| = 1 the medcouple has
# hit its bound rather than measured anything, while still stretching one whisker 20-fold
# and collapsing the other to a fiftieth. `mc_regime` names both on the record, because
# neither shows in a resolved cutoff, a healthy status and a burden.
#
# THE FIRST SELECTOR BACKED BY A Suggests ENGINE, and the pattern for the ones that follow.
# robustbase supplies the medcouple; the naive definition is O(n^2), which is 1.6e9 pairs at
# n = 40,000, so it is not reimplemented here (tests/reference/ has the naive form as an
# oracle, on samples small enough to afford it). Three rules follow from that:
#   * the degenerate-data abstentions run BEFORE the engine guard, so a too-short, constant
#     or tied score vector resolves without robustbase and only a genuinely fitted fence
#     needs the engine at all;
#   * a missing engine is an abstention (`engine_unavailable`), never an error -- the same
#     NA cutoff and NA flags as any other cause a selector cannot cut through;
#   * an engine that RUNS AND FAILS is an abstention too (`engine_failed`). The guards above
#     it test exact degeneracy, and mc() is iterative, so a near-constant score vector
#     passes them and then fails to converge. An engine is third-party code raising untyped
#     conditions: a selector that reaches for one owns that failure, because `method = NULL`
#     resolves every admissible selector and one column's numerical corner must not abort a
#     whole battery with a message naming robustbase instead of the column.

# The header's two thresholds, derived where the diagnostics are assembled so the regime
# and the `mc` beside it cannot disagree. NA where no medcouple was reached, which is an
# abstention rather than a third regime.
medcouple_regime <- function(mc) {
  if (!is.finite(mc)) {
    return(NA_character_)
  }
  # `>=` rather than `==` so the bound is reported as reached however the estimate rounds.
  if (abs(mc) >= 1) {
    return("saturated")
  }
  if (abs(mc) > cier_medcouple_fitted_to()) "extrapolated" else "fitted"
}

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
         diagnostics = list(n_used = n_used, k = k, mc = mc,
                            mc_regime = medcouple_regime(mc), q1 = q1, q3 = q3,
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
  # R-SCALE, the same rule and the same arithmetic mad_fence() abstains on, and STRICTLY
  # WIDER THAN A ZERO-IQR TEST: both hinges on the median puts more than half the mass
  # there, so a zero interquartile range implies a zero MAD, while the converse fails.
  # c(rep(3, 12), 4, 4, 5, 6, 7, 8, 9, 12) is the gap -- the hinges are apart, the MAD is
  # zero, and the medcouple saturates.
  #
  # THE WIDER SET IS KEPT, AND NOT BECAUSE IT CATCHES SATURATION -- it barely does. In a
  # sweep of 192 realistic max-LongString samples every one of the six cells it withdrew
  # was saturated, but so were 77 of the 186 it passed: as a saturation guard it would be
  # wrong thirteen times out of fourteen, and `mc_regime` is what names that condition
  # wherever it arises. What this rule tests is whether there is a robust SCALE to build a
  # fence in, and R/eligibility.R enforces it inside the kernel precisely so cier_prepare()
  # can predict the abstention before anything is scored. A second, weaker arithmetic here
  # would leave the feasibility report announcing a withdrawal the cut no longer makes.
  #
  # THE TWO DEGENERACIES ARE STILL DIFFERENT FINDINGS and the cause below tells them
  # apart, so an abstention table does not pool a box with no width at all with a live box
  # whose middle is a spike.
  if (!isTRUE(scale_nondegeneracy(finite)$eligible)) {
    return(result("zero_scale", q1 = q1, q3 = q3, iqr = iqr))
  }
  if (!has_engine("robustbase")) {
    return(result("engine_unavailable", q1 = q1, q3 = q3, iqr = iqr))
  }
  # BOTH ENGINE ARGUMENTS ARE PASSED, AND ONLY ONE OF THEM IS COSMETIC. doScale = FALSE is
  # robustbase's own current default, so it changes no number; passing it silences mc()'s
  # one-time start-up message, which a pure kernel must not emit.
  #
  # doReflect = TRUE IS A NUMBER. robustbase reflects only at n <= 100, so above that it
  # runs a different branch, and the difference is measurable as a broken antisymmetry:
  # max |mc(x) + mc(-x)| over 200 samples each of chi-square(3), lognormal and normal was
  # exactly 0 under reflection at every n tried, against 4.5e-04 at n = 300 and 2.7e-05 at
  # n = 1000 without it. That identity is what makes the two fences below ONE RULE READ AT
  # BOTH ENDS: negating the scores swaps the hinges and the exponents, so the lower fence
  # equals minus the upper fence of the negated sample only while mc(-x) = -mc(x). Every
  # survey cier cuts is past n = 100, so the native default never ran the rule the paper
  # states. On a 0-20 LongString lattice the two calls moved the upper fence by up to 1.8
  # score units over 400 samples.
  #
  # THE ENGINE'S OWN ERROR IS CAUGHT AND BECOMES AN ABSTENTION. mc() is an iterative
  # algorithm and gives up on scores that are near-constant without being constant --
  # "not 'converged' in 100 iterations" -- which the guards above cannot catch, because they
  # test exact degeneracy while this is a numerical one. Left uncaught it aborts the whole
  # cutting call with a foreign message naming robustbase rather than the column, and it is
  # reachable from the documented default (`method = NULL` resolves every admissible
  # selector, so adjbox runs unasked on every score). Classical Mahalanobis at n close to
  # J + 1 is the observed case: distances spanning ~1e-12 pass min != max and a non-zero MAD.
  mc <- tryCatch(
    suppressWarnings(robustbase::mc(finite, doScale = FALSE, doReflect = TRUE)),
    error = function(e) NULL
  )
  if (is.null(mc) || !is.finite(mc)) {
    return(result("engine_failed", q1 = q1, q3 = q3, iqr = iqr))
  }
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
    # ONE STATUS, TWO CAUSES, because the reason is what an abstention table groups on and
    # these are different findings: a box with no width at all, against a live box whose
    # middle is a spike -- where the fence is defined but the medcouple that scales its
    # whisker is pinned at its bound by the tie mass rather than by any skew.
    # ... and BOTH NAME THE MEDIAN ABSOLUTE DEVIATION, because that is the quantity
    # R-SCALE tests and the word mad_fence() reports the same status under. What each adds
    # is the shape behind it, which is what the two are told apart by.
    zero_scale = if (isTRUE(diagnostics$iqr > 0)) {
      list(
        reason = "the median absolute deviation is zero with the hinges apart",
        hint = "More than half the scores share one value, so the box has width but no
                robust scale. The medcouple is pinned at its bound by that tie mass
                rather than by the shape of the tail, and the whisker it scales by then
                runs past every observed score.",
        count = list(n_used = diagnostics$n_used)
      )
    } else {
      list(
        reason = "the median absolute deviation is zero and the box has no width",
        hint = "Both hinges sit on the median, so there is no whisker to adjust and no
                robust scale to adjust it in.",
        count = list(n_used = diagnostics$n_used)
      )
    },
    # Not a property of the data, so no count belongs beside it.
    engine_unavailable = list(
      reason = "the robustbase package is not installed",
      hint = "The adjusted fence scales its whiskers by the medcouple, which cier reads
              from robustbase: install it, or cut with `mad`, whose fence needs no
              engine."
    ),
    engine_failed = list(
      reason = "the medcouple did not converge on these scores",
      hint = "The scores vary too little for the iterative medcouple to settle, without
              being equal enough for the degenerate checks to catch. Cut with `mad`, whose
              fence needs no medcouple, or look at whether the index itself is saturating.",
      count = list(n_used = diagnostics$n_used)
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
