# The PELT changepoint cut of Killick, Fearnhead & Eckley (2012) -- selector id "pelt".
# Same shape as R/cutoff-max-gap.R: the pure kernel, then the resolver that turns its
# status into the package's abstention warning and record. The scores are sorted, the
# sorted curve is segmented into runs of constant mean, and the cut is placed at the last
# mean shift -- the first score of the highest segment.
#
# ON A SORTED SCORE VECTOR THIS IS A KNEE DETECTOR WITH EXTRA STEPS. The input is not a
# time series; sorting has already thrown away every ordering the changepoint model was
# written for, and what is left is the same monotone curve `chord`, `kneedle` and
# `triangle` read. What the segmentation adds is a penalised model-selection criterion in
# place of a geometric rule, so it is allowed to answer "one segment, no shift" -- and what
# it costs is that the answer is now a function of the penalty as well as of the scores.
# Running it beside the other three is a sensitivity to how the same bend is scored, not a
# fourth line of evidence.
#
# THE CURVE IS STANDARDISED BEFORE IT IS SEGMENTED, and it has to be: the engine's normal
# cost is a residual sum of squares against a UNIT variance, so on raw scores the penalty
# is compared with a quantity carrying the index's units and the segmentation becomes a
# function of those units (?cier_cutoff has the measurements). The cut is read back off the
# UNSTANDARDISED curve, so it is still an observed score. Two details that are not obvious:
# the centring is load-bearing numerically rather than cosmetically, since the cost is
# shift-invariant but a curve far from zero loses digits to cancellation in the engine's
# running sums; and the scale is the sample sd rather than a robust one on purpose,
# because a careless tail inflates it and so errs toward finding fewer shifts.
#
# The default penalty is MBIC (Zhang & Siegmund 2007). Its log(segment length) term breaks
# the inequality PELT's pruning step relies on, so the search is a heuristic under it and
# exact under "SIC" / "BIC" -- the test file pins that asymmetry and ?cier_cutoff reports
# how far it costs.

# The last (or first) mean shift in the sorted score curve, or a status saying why there is
# none. Pure -- it validates nothing (cier_cutoff() did) and raises no condition -- and
# returns list(cutoff, status, diagnostics) with the same diagnostic keys on every path.
#
# `grid` picks the curve that is segmented: "unique" segments the SUPPORT, which re-spaces
# the curve by distinct value and changes both where the shifts are and how many there are.
pelt_break <- function(values, direction = cier_flag_directions()[[1L]],
                       penalty = cier_cutoff_penalties()[[1L]], minseglen = 5L,
                       grid = cier_cutoff_grids()[[1L]],
                       n_grid = cier_cutoff_grid_points()) {
  sorted <- sort(as.numeric(values[is.finite(values)]))
  n_used <- length(sorted)
  result <- function(status, cutoff = NA_real_, n_cpts = NA_integer_,
                     cpt = NA_integer_, realised = no_grid()) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, penalty = penalty,
                            minseglen = minseglen, n_cpts = n_cpts, cpt = cpt,
                            grid = realised$grid, n_grid = realised$n_grid))
  }
  # Room for two segments of `minseglen`: below that there is no split point the model is
  # allowed to place. Kept in double so a pathological `minseglen` cannot overflow the
  # product to NA and turn the comparison into an error.
  if (n_used < 2 * minseglen) {
    return(result("too_few_scores"))
  }
  if (sorted[[1L]] == sorted[[n_used]]) {
    return(result("constant_scores"))
  }
  points <- curve_grid(sorted, grid, n_grid)
  n <- length(points)
  realised <- list(grid = grid, n_grid = n)
  if (n < 2 * minseglen) {
    return(result("too_few_grid_points", realised = realised))
  }
  # The endpoints are always on the grid, so a non-constant sample gives a positive
  # spread; only an overflowing sum of squares (scores at the edge of double precision)
  # leaves nothing to standardise by.
  spread <- stats::sd(points)
  if (!is.finite(spread) || spread <= 0) {
    return(result("non_finite_variance", realised = realised))
  }

  if (!has_engine("changepoint")) {
    return(result("engine_unavailable", realised = realised))
  }
  fit <- suppressWarnings(
    changepoint::cpt.mean((points - mean(points)) / spread, method = "PELT",
                          penalty = penalty, minseglen = minseglen)
  )
  # The interior changepoints: the last index of each segment before a mean shift. The
  # sample endpoint is not among them, so `cpt + 1L` below is always a point that exists.
  locs <- changepoint::cpts(fit)
  # One homogeneous segment. The rule was able to ask whether the sorted scores hold a
  # break and answered no, which is a finding about the sample rather than a failure.
  if (length(locs) == 0L) {
    return(result("no_changepoint", n_cpts = 0L, realised = realised))
  }

  # The careless-side boundary: cutting up, the LAST shift isolates the highest-mean
  # segment and the cut is its first point; cutting down, the FIRST shift isolates the
  # lowest-mean segment and the cut is its last point. Either way the cut is an observed
  # score on the grid that was walked.
  if (identical(direction, "upper")) {
    cpt <- max(locs)
    cutoff <- points[[cpt + 1L]]
  } else {
    cpt <- min(locs)
    cutoff <- points[[cpt]]
  }
  result("ok", cutoff = cutoff, n_cpts = length(locs), cpt = as.integer(cpt),
         realised = realised)
}

# Why an abstaining segmentation gave up; warn_selector_abstention() turns it into the
# warning.
pelt_abstention_cause <- function(status, diagnostics) {
  # `2 *` and not `2L *`: the same overflow the kernel's own floor avoids, since an
  # integer product goes NA at a large `minseglen` and would report "fewer than NA".
  two_segments <- 2 * diagnostics$minseglen
  switch(
    status,
    too_few_scores = list(
      reason = paste0("fewer than ", two_segments, " finite scores"),
      hint = "A mean shift needs a segment of `minseglen` scores on each side of it.",
      count = list(n_used = diagnostics$n_used, n_required = two_segments)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "The sorted curve is flat, so there is no mean to shift.",
      count = list(n_used = diagnostics$n_used)
    ),
    too_few_grid_points = grid_abstention_cause(diagnostics, two_segments,
                                                paste(two_segments),
                                                verb = "segments"),
    non_finite_variance = list(
      reason = "the scores have no finite spread to standardise by",
      hint = "Their sum of squares overflows, which needs scores at the edge of double
              precision. The segmentation is run on the standardised curve, so there is
              nothing to run it on.",
      count = list(n_used = diagnostics$n_used)
    ),
    no_changepoint = list(
      reason = "the sorted scores segment into one run",
      hint = "No mean shift paid for itself at this penalty, so the rule found no break
              between a careful bulk and a careless tail. That is a finding about the
              sample rather than a failure to compute: a lighter `penalty` (\"AIC\")
              splits more readily, and a rule that always resolves does not ask the
              question at all.",
      count = list(n_used = diagnostics$n_used)
    ),
    # Not a property of the data, so no count belongs beside it.
    engine_unavailable = list(
      reason = "the changepoint package is not installed",
      hint = "The segmentation is the PELT recursion cier reads from changepoint:
              install it, or read the same bend with `chord`, which needs no engine."
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for PELT status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Changepoint cutoff for either tail (cutoff_method = "pelt"). Returns the RECORD form
# list(cutoff, grid, n_grid): the segmentation is of the curve the grid picked, so the
# realised grid travels with the number it produced.
resolve_pelt_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                penalty = NULL, minseglen = NULL, grid = NULL,
                                n_grid = NULL, tie = NULL,
                                call = rlang::caller_env()) {
  if (is_unset(penalty)) penalty <- cier_cutoff_penalties()[[1L]]
  if (is_unset(minseglen)) minseglen <- 5L
  knobs <- curve_selector_knobs(grid, n_grid, tie)
  result <- pelt_break(value, direction, penalty = penalty, minseglen = minseglen,
                       grid = knobs$grid, n_grid = knobs$n_grid)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "PELT changepoint", pelt_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(abstain_record())
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "PELT changepoint cut", knobs$tie, call)
  kernel_record(result)
}
