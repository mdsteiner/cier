# Efron's (2004) empirical-null local false-discovery rate -- selector id "locfdr". Same
# shape as R/cutoff-adjbox.R: the pure kernel, then the resolver that turns its status into
# the package's abstention warning. The scores are robust-z transformed, a null density is
# estimated from the BULK of them rather than assumed, and the cut is the innermost score
# on the suspicious side whose local fdr is at or below `alpha`.
#
# WHAT `alpha` CONTROLS IS NOT A FALSE-POSITIVE RATE: the local fdr is the posterior
# probability that a respondent scoring there is a CAREFUL one, so the level bounds the
# careful share of the FLAGGED set and not the flagged share of the careful population
# (?cier_cutoff spells the difference out). It is a calibrated level all the same, which is
# why it is spelled `alpha` and not `share`.
#
# IT IS SELF-CALIBRATING, and that is the reason to run it: the null is estimated from the
# same scores, so on a sample holding no separable careless group the local fdr never falls
# to `alpha` and the rule resolves nothing -- the informative outcome, not a failure.
#
# `min_n` is exposed rather than hard-coded because 200 is a judgement about when Efron's
# large-N estimator becomes trustworthy, not a property of the mathematics; a researcher
# with 150 respondents is entitled to lower it and see what the fit does.

# The local-fdr tail cut, or a status saying why there is none. Pure -- it validates
# nothing (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path.
#
# `n_selected` counts the scores the fdr rule itself picked out. The cutoff is a THRESHOLD
# rather than that set, so the two differ whenever the low-fdr region is not contiguous:
# a threshold sweeps in everything past it.
locfdr_tail <- function(values, direction = cier_flag_directions()[[1L]],
                        alpha = 0.2, min_n = 200L) {
  finite <- as.numeric(values[is.finite(values)])
  n_used <- length(finite)
  upper <- identical(direction, "upper")
  result <- function(status, cutoff = NA_real_, null_mean = NA_real_,
                     null_sd = NA_real_, p0 = NA_real_, n_selected = NA_integer_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, alpha = alpha, min_n = min_n,
                            null_mean = null_mean, null_sd = null_sd, p0 = p0,
                            n_selected = n_selected))
  }
  if (n_used < min_n) {
    return(result("too_few_scores"))
  }
  if (min(finite) == max(finite)) {
    return(result("constant_scores"))
  }
  # Robust-z first, so a skewed index does not drag the null estimation off centre before
  # it starts. The map is monotone increasing, so it moves no respondent past any other and
  # the flag set is the same one the raw scores would have produced; the empirical null then
  # re-estimates its own centre and spread on top of it.
  centre <- stats::median(finite)
  # R-SCALE, through the module, so this abstention and the eligibility verdict predicting
  # it are one arithmetic -- and the scale the rescaling needs comes back with the verdict
  # rather than being computed a second time.
  verdict <- scale_nondegeneracy(finite)
  scale <- verdict$diagnostics$mad
  if (!isTRUE(verdict$eligible)) {
    return(result("zero_scale"))
  }
  z <- (finite - centre) / scale

  if (!has_engine("locfdr")) {
    return(result("engine_unavailable"))
  }
  fit <- locfdr_fit(z, length(z))
  # Without a fitted null centre there is no suspicious side to restrict to, so there is
  # nothing to split the sample around.
  if (!is.finite(fit$null_mean)) {
    return(result("fit_failed", null_mean = fit$null_mean, null_sd = fit$null_sd,
                  p0 = fit$p0))
  }

  # The local fdr is small in BOTH tails of a two-sided null; restricting to the side the
  # index declares suspicious is what keeps the rule one-sided. An NA fdr is never picked.
  side <- if (upper) z > fit$null_mean else z < fit$null_mean
  selected <- side & is.finite(fit$fdr) & fit$fdr <= alpha
  if (!any(selected)) {
    return(result("no_separation", null_mean = fit$null_mean, null_sd = fit$null_sd,
                  p0 = fit$p0, n_selected = 0L))
  }
  # The inner edge of the low-fdr region, in ORIGINAL score units, so the cutoff means
  # something on the index's own scale.
  cutoff <- if (upper) min(finite[selected]) else max(finite[selected])
  result("ok", cutoff = cutoff, null_mean = fit$null_mean, null_sd = fit$null_sd,
         p0 = fit$p0, n_selected = sum(selected))
}

# The empirical-null fit of the rescaled scores: the per-score local fdr, and the fitted
# null's centre, spread and mixing weight. `null_mean` is NA where the fit did not produce
# a usable null -- the engine errored, returned no fdr at all, or returned one that is not
# per-score -- which a sample the spline density cannot be fitted to really does cause, so
# the kernel abstains on it rather than letting the engine's condition out.
#
# `n` is the score count the fdr must line up with. Without that check a differently
# shaped return would be RECYCLED against the side mask rather than rejected, which pairs
# every local fdr with the wrong respondent instead of declining.
#
# nulltype = 1 is the empirical-null MLE, the estimator the method is named for; plot = 0
# keeps a pure kernel from opening a device.
locfdr_fit <- function(z, n) {
  no_fit <- list(fdr = NULL, null_mean = NA_real_, null_sd = NA_real_, p0 = NA_real_)
  fit <- tryCatch(
    suppressWarnings(locfdr::locfdr(z, nulltype = 1, plot = 0)),
    error = function(e) NULL
  )
  fdr <- fit$fdr
  if (is.null(fdr) || length(fdr) != n || all(is.na(fdr))) {
    return(no_fit)
  }
  # The null summary rides on a named matrix, so an unexpected shape is a failed fit too
  # rather than an out-of-bounds error escaping the kernel.
  mlest <- tryCatch(as.numeric(fit$fp0["mlest", c("delta", "sigma", "p0")]),
                    error = function(e) NULL)
  if (length(mlest) != 3L) {
    return(no_fit)
  }
  list(fdr = fdr, null_mean = mlest[[1L]], null_sd = mlest[[2L]], p0 = mlest[[3L]])
}

# Why an abstaining local-fdr cut gave up; warn_selector_abstention() turns it into the
# warning.
locfdr_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = paste0("fewer than ", diagnostics$min_n, " finite scores"),
      hint = "The null density is estimated from the bulk of the scores themselves,
              which needs many of them. Lower `min_n` to try anyway -- the fit is then
              the thing to distrust, not the floor.",
      count = list(n_used = diagnostics$n_used,
                   n_required = as.integer(diagnostics$min_n))
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "There is no distribution to separate a null from.",
      count = list(n_used = diagnostics$n_used)
    ),
    zero_scale = list(
      reason = "the median absolute deviation is zero",
      hint = "More than half the scores share one value, so the robust rescaling the
              null is estimated on is undefined.",
      count = list(n_used = diagnostics$n_used)
    ),
    fit_failed = list(
      reason = "the empirical null could not be estimated",
      hint = "The density fit errored, or returned no usable null centre. This is the
              usual outcome well below the default `min_n`.",
      count = list(n_used = diagnostics$n_used)
    ),
    no_separation = list(
      reason = "no score reaches the requested local false-discovery rate",
      hint = "The tail never becomes distinguishable enough from the estimated null,
              which is what this rule reports on a sample holding no separable careless
              group. That is a finding rather than a failure: a larger `alpha` accepts a
              weaker separation, and a rule that always resolves does not ask the
              question at all.",
      count = list(n_used = diagnostics$n_used)
    ),
    # Not a property of the data, so no count belongs beside it.
    engine_unavailable = list(
      reason = "the locfdr package is not installed",
      hint = "The empirical-null fit is the estimator cier reads from locfdr: install
              it, or cut with `mixture`, which asks the two-component question in pure R."
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for local-fdr status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Local-fdr cutoff for either tail (cutoff_method = "locfdr"). Walks no curve, so it
# returns the cutoff alone. `tie` is read for the saturation diagnostic only.
resolve_locfdr_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                  alpha = NULL, min_n = NULL, tie = NULL,
                                  call = rlang::caller_env()) {
  if (is_unset(alpha)) alpha <- 0.2
  if (is_unset(min_n)) min_n <- 200L
  if (is_unset(tie)) tie <- cier_flag_ties()[[1L]]
  result <- locfdr_tail(value, direction, alpha = alpha, min_n = min_n)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "local false-discovery rate",
      locfdr_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "local-fdr cut", tie, call)
  result$cutoff
}
