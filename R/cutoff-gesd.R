# Rosner's (1983) generalised extreme studentised deviate test -- selector id "gesd". Same
# shape as R/cutoff-mad.R: the pure kernel, then the resolver that turns its status into
# the package's abstention warning.
#
# `alpha` IS A CALIBRATED LEVEL, `max_out` IS A REVIEW BUDGET IN DISGUISE, and the pair is
# the thing to understand about this rule. The test peels the most extreme scores one at a
# time and keeps the largest number of them whose studentised deviates all clear a t-based
# critical value; those critical values carry a family-wise false-positive rate of `alpha`,
# which is why the level is spelled `alpha` and not `share`. But the peel stops after
# `max_out` candidates whatever the data says, so the rule can never flag more than
# `max_out` respondents -- and its default, a tenth of the sample, is a review budget with
# no calibration behind it wearing the clothes of one. Set it deliberately.
#
# ONE-SIDED, deliberately: every cier index declares the tail carelessness sits in, so
# spending half the Bonferroni budget on the other one buys nothing and costs power.

# The GESD tail cut, or a status saying why there is none. Pure -- it validates nothing
# (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path.
#
# `R` and `lambda` are the deviate and its critical value at each peel step, in order, so
# the decision can be read back rather than taken on trust.
gesd_peel <- function(values, direction = cier_flag_directions()[[1L]],
                      alpha = 0.05, max_out = NULL) {
  finite <- as.double(values[is.finite(values)])
  n_used <- length(finite)
  upper <- identical(direction, "upper")
  result <- function(status, cutoff = NA_real_, searched = NA_integer_, n_out = NA_integer_,
                     deviates = numeric(0), critical = numeric(0)) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, alpha = alpha, max_out = searched,
                            n_out = n_out, R = deviates, lambda = critical))
  }
  # Rosner's critical values are Bonferroni-corrected across the peel, so below about
  # fifteen scores the test is under-powered and its t degrees of freedom unreliable.
  if (n_used < 15L) {
    return(result("too_few_scores"))
  }
  span <- range(finite)
  if (span[[1L]] == span[[2L]]) {
    return(result("constant_scores"))
  }
  # The search cap: Rosner's suggested tenth of the sample by default. Clamped to
  # n_used - 2 so the t degrees of freedom at the last step stay at least one, and reported
  # as the search actually permitted rather than the one requested.
  searched <- if (is.null(max_out)) {
    max(1L, as.integer(floor(0.1 * n_used)))
  } else {
    as.integer(min(max_out, n_used))
  }
  searched <- max(1L, min(searched, n_used - 2L))

  sorted <- sort(finite)
  # Centre once. Variance is shift-invariant, and the one-pass form below loses
  # log10(|mean| / sd) digits to cancellation without it -- enough to mis-count the peel on
  # an index whose scores sit far from zero.
  centred <- sorted - mean(sorted)
  cum1 <- cumsum(centred)
  cum2 <- cumsum(centred * centred)
  step <- seq_len(searched)
  # One value leaves the window per step, always from the tested end, so the window at step
  # i is a prefix (upper) or a suffix (lower) of the sorted sample. Both are read straight
  # off the cumulative sums: no loop, and no O(max_out * n) rescan.
  window_n <- n_used - step + 1L
  if (upper) {
    s1 <- cum1[window_n]
    s2 <- cum2[window_n]
    extreme <- centred[window_n]
  } else {
    # The suffix sums, as total minus the prefix ENDING one before each step. Sized to the
    # peel rather than to the sample: `c(0, cum1)[step]` would copy all n running sums to
    # read the first `searched` of them, which at n = 40k is two 320 KB allocations a call.
    before <- seq_len(searched - 1L)
    s1 <- cum1[[n_used]] - c(0, cum1[before])
    s2 <- cum2[[n_used]] - c(0, cum2[before])
    extreme <- centred[step]
  }
  centre <- s1 / window_n
  variance <- (s2 - s1 * s1 / window_n) / (window_n - 1)
  # The peel ends where the window runs out of scale: everything left is tied, so no
  # further deviate is defined and neither are the steps after it.
  spent <- which(!(variance > 0))
  taken <- if (length(spent) > 0L) spent[[1L]] - 1L else searched
  if (taken < 1L) {
    return(result("no_outlier", searched = searched, n_out = 0L))
  }
  keep <- seq_len(taken)
  deviate <- if (upper) extreme[keep] - centre[keep] else centre[keep] - extreme[keep]
  deviates <- deviate / sqrt(variance[keep])

  # Rosner's critical values depend on (n_used, step, alpha) alone -- never on the data --
  # so the whole sequence comes out of one vectorised qt() call.
  nn <- window_n[keep]
  tcrit <- stats::qt(1 - alpha / nn, df = nn - 2L)
  critical <- (nn - 1) * tcrit / sqrt((nn - 2 + tcrit^2) * nn)
  # Rosner's rule: the LARGEST step whose deviate beats its critical value, not the first.
  exceeded <- which(deviates > critical)
  n_out <- if (length(exceeded) > 0L) max(exceeded) else 0L
  if (n_out == 0L) {
    return(result("no_outlier", searched = searched, n_out = 0L,
                  deviates = deviates, critical = critical))
  }
  # The cutoff sits at the innermost score the test called an outlier, read off the
  # original sorted values so it is exact. It is a threshold rather than a list, so a tie
  # block resting on it is flagged whole and the realised count can exceed `n_out`.
  cutoff <- if (upper) sorted[[n_used - n_out + 1L]] else sorted[[n_out]]
  result("ok", cutoff = cutoff, searched = searched, n_out = n_out,
         deviates = deviates, critical = critical)
}

# Why an abstaining GESD gave up; warn_selector_abstention() turns it into the warning.
gesd_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than fifteen finite scores",
      hint = "The test corrects its critical values across the whole peel, which leaves \\
              it under-powered on a smaller sample.",
      count = list(n_used = diagnostics$n_used, n_required = 15L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "A studentised deviate needs a scale to divide by.",
      count = list(n_used = diagnostics$n_used)
    ),
    no_outlier = list(
      reason = "no score's deviate clears its critical value",
      hint = "The test found no extreme it is willing to call an outlier at this alpha. \\
              That is a finding about the sample rather than a failure to compute: a \\
              larger `alpha`, or a rule that always resolves, is the choice to make next.",
      count = list(n_used = diagnostics$n_used)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for GESD status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# GESD cutoff for either tail (cutoff_method = "gesd"). Walks no curve, so it returns the
# cutoff alone. `tie` is read for the saturation diagnostic only: the test names a set of
# respondents but the cutoff is a threshold, so a tie mass on it is exactly where the two
# part company.
resolve_gesd_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                alpha = NULL, max_out = NULL, tie = NULL,
                                call = rlang::caller_env()) {
  # `max_out = NULL` IS the documented default (a tenth of the sample), so it passes
  # straight through rather than being defaulted to anything here.
  if (is_unset(alpha)) alpha <- 0.05
  if (is_unset(tie)) tie <- cier_flag_ties()[[1L]]
  result <- gesd_peel(value, direction, alpha = alpha, max_out = max_out)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "GESD", gesd_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "GESD tail cut", tie, call)
  result$cutoff
}
