# The modified-Z fence of Iglewicz & Hoaglin (1993) -- selector id "mad". Same shape as
# R/cutoff-kneedle.R: the pure kernel, then the resolver that turns its status into the
# package's abstention warning.
#
# `z` is neither a review budget nor a calibrated level: it is a distance in robust
# standard deviations, so the share of the sample it flags is whatever the tail happens
# to hold -- often nobody at all on a clean sample. It carries no error rate, which is
# why it arrives as a hyperparameter rather than under a rate argument.

# Robust-z fence: median +/- z scaled MADs, or a status saying why there is none. Pure --
# it validates nothing (cier_cutoff() did) and raises no condition -- and returns
# list(cutoff, status, diagnostics) with the same diagnostic keys on every path.
mad_fence <- function(values, direction = cier_flag_directions()[[1L]], z = 3.5) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(status, cutoff = NA_real_, centre = NA_real_, scale = NA_real_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, z = z, median = centre, mad = scale))
  }
  if (n_used < 2L) {
    return(result("too_few_scores"))
  }
  centre <- stats::median(finite)
  # R-SCALE, and the scale itself comes back with the verdict rather than being computed a
  # second time. 1.4826 is what makes `z` a modified-Z rather than a raw MAD multiple: it
  # scales the median absolute deviation to a consistent estimator of sigma under
  # normality. When it collapses -- more than half the scores share one value -- the fence
  # degenerates to the median itself, a cutoff that would flag the entire tied mass and
  # read as a finding, so abstain instead.
  verdict <- scale_nondegeneracy(finite)
  scale <- verdict$diagnostics$mad
  if (!isTRUE(verdict$eligible)) {
    return(result("zero_scale", centre = centre, scale = scale))
  }
  cutoff <- if (identical(direction, "upper")) {
    centre + z * scale
  } else {
    centre - z * scale
  }
  result("ok", cutoff = cutoff, centre = centre, scale = scale)
}

# Why an abstaining fence gave up; warn_selector_abstention() turns it into the warning.
mad_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than two finite scores",
      hint = "A median and a deviation from it need two scores.",
      count = list(n_used = diagnostics$n_used, n_required = 2L)
    ),
    zero_scale = list(
      reason = "the median absolute deviation is zero",
      hint = "More than half the scores share one value, so the robust scale
              collapses and the fence degenerates to the median itself.",
      count = list(n_used = diagnostics$n_used)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for MAD status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Modified-Z cutoff for either tail (cutoff_method = "mad"). Walks no curve, so it
# returns the cutoff alone.
resolve_mad_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                               z = NULL, call = rlang::caller_env()) {
  if (is_unset(z)) z <- 3.5
  result <- mad_fence(value, direction, z)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "MAD", mad_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  result$cutoff
}
