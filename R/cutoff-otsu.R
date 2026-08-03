# Otsu's (1979) between-class-variance threshold -- selector id "otsu". Same shape as
# R/cutoff-mad.R: the pure kernel, then the resolver that turns its status into the
# package's abstention warning.
#
# IT PRESUPPOSES TWO CLASSES AND ALWAYS FINDS A BOUNDARY BETWEEN THEM. The rule returns
# the single split that separates the scores best, whether or not there is anything to
# separate: on a clean unimodal sample it cuts near the middle and flags roughly half. So
# a resolved Otsu cutoff answers "if these scores are two groups, the boundary is here",
# never "these scores are two groups" -- the second question is what a shape gate would
# ask, and there is none yet.
#
# NO GRID. The criterion is evaluated exactly, on the distinct scores and their counts, so
# there is no coarser or finer curve to walk and no grid choice to declare.

# The between-class-variance split, or a status saying why there is none. Pure -- it
# validates nothing (cier_cutoff() did) and raises no condition -- and returns
# list(cutoff, status, diagnostics) with the same diagnostic keys on every path.
otsu_split <- function(values, direction = cier_flag_directions()[[1L]]) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(status, cutoff = NA_real_, levels = NA_integer_,
                     between = NA_real_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, n_levels = levels,
                            between_var = between))
  }
  # Two scores are the fewest that can fall either side of a split.
  if (n_used < 2L) {
    return(result("too_few_scores", levels = n_used))
  }
  # rle() on the sorted scores gives the distinct levels and their counts in one pass --
  # exact and tie-safe, with none of the binning artefact a histogram would add.
  # as.numeric() keeps the cutoff numeric on a logical-typed score vector.
  runs <- rle(sort(finite))
  u <- as.numeric(runs$values)
  w <- runs$lengths
  n_levels <- length(u)
  if (n_levels < 2L) {
    return(result("constant_scores", levels = n_levels))
  }

  # Between-class variance at every interior split, read off the cumulative count and
  # weighted-value sums: class 0 is u[1:t], class 1 the rest, and cum_w[t] stays strictly
  # inside (0, n_used) so neither class weight nor mean divides by zero.
  cum_w <- cumsum(w)
  cum_uw <- cumsum(u * w)
  t <- seq_len(n_levels - 1L)
  w0 <- cum_w[t] / n_used
  mu0 <- cum_uw[t] / cum_w[t]
  mu1 <- (cum_uw[[n_levels]] - cum_uw[t]) / (n_used - cum_w[t])
  between <- w0 * (1 - w0) * (mu0 - mu1)^2
  best <- max(between)
  # A backstop, not an expected path: scores of magnitude ~1e154 overflow the weighted sums
  # and leave the criterion with no argmax. Abstaining keeps the never-error contract
  # rather than indexing into an empty which().
  if (!is.finite(best)) {
    return(result("non_finite_variance", levels = n_levels))
  }
  # Resolve a plateau (two splits with mathematically equal variance) to the LOWEST split,
  # Otsu's own first-maximum rule. The cumulative-sum form can round two equal values apart
  # by a few ulps, so a bare which.max would break the tie upward; take the first inside a
  # relative band scaled by the level count, the depth of that rounding.
  first_max <- which(between >= best - 8 * n_levels * .Machine$double.eps * best)[[1L]]
  # The threshold IS the class boundary: upward the smallest score of the upper class, so
  # the inclusive `>=` reproduces Otsu's class 1 exactly; downward the largest score of the
  # lower class. Either way it is an observed score.
  cutoff <- if (identical(direction, "upper")) u[[first_max + 1L]] else u[[first_max]]
  result("ok", cutoff = cutoff, levels = n_levels, between = best)
}

# Why an abstaining split gave up; warn_selector_abstention() turns it into the warning.
otsu_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than two finite scores",
      hint = "A split needs a score on each side of it.",
      count = list(n_used = diagnostics$n_used, n_required = 2L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "One distinct score offers no boundary to place.",
      count = list(n_used = diagnostics$n_used)
    ),
    non_finite_variance = list(
      reason = "the between-class variance overflows",
      hint = "The scores are large enough that the criterion is no longer finite and \\
              has no best split. Rescale the index, or cut with a rule that reads order \\
              statistics rather than sums.",
      count = list(n_used = diagnostics$n_used)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for Otsu status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Otsu cutoff for either tail (cutoff_method = "otsu"). Walks no curve, so it returns the
# cutoff alone. `tie` is read for the saturation diagnostic only; it does not move the
# split -- but it does decide whether the boundary level itself is flagged, which is what
# makes the tie mass worth counting through the comparator actually in force.
resolve_otsu_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                tie = NULL, call = rlang::caller_env()) {
  if (is_unset(tie)) tie <- cier_flag_ties()[[1L]]
  result <- otsu_split(value, direction)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "Otsu", otsu_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "Otsu split", tie, call)
  result$cutoff
}
