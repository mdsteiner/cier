# The widest-spacing break -- selector id "max_gap". Same shape as R/cutoff-kneedle.R:
# the pure kernel, then the resolver that turns its status into the package's abstention
# warning and record. Dixon (1950) supplies the idea that a detached group separates from
# the bulk by a conspicuous spacing in the order statistics; the rule cier ships -- widest
# spacing inside the upper `region`, cut at its midpoint -- is a specification on top of
# it rather than a procedure from the paper.
#
# IT IS ARBITRARY ON DISCRETE SUPPORT, AND ABSTAINS THERE. On a score that lives on a
# lattice -- a longest string, a run count, whole seconds -- every spacing is a multiple of
# the lattice step, so "the widest" is routinely a many-way tie and which of the tied
# breaks gets cut at is an accident of ordering, not a property of the sample. The kernel
# resolves only when the widest spacing is unique (`tied_gap` otherwise), because the
# alternative is a cutoff that looks measured and is not.

# The widest-spacing break, or a status saying why there is none. Pure -- it validates
# nothing (cier_cutoff() did) and raises no condition -- and returns
# list(cutoff, status, diagnostics) with the same diagnostic keys on every path.
#
# `region` is the fraction of the sorted scores searched, taken from the suspicious end and
# including the rank the fraction starts at, so a spacing straddling that boundary is still
# catchable. `grid` picks the curve the spacings are taken on: "unique" measures the
# spacings of the SUPPORT (every tie collapsed), which is a different question from the
# spacings of the sample.
max_gap_break <- function(values, direction = cier_flag_directions()[[1L]],
                          region = 0.5, grid = cier_cutoff_grids()[[1L]],
                          n_grid = cier_cutoff_grid_points()) {
  sorted <- sort(values[is.finite(values)])
  n_used <- length(sorted)
  result <- function(status, cutoff = NA_real_, gap = NA_real_, gap_lower = NA_real_,
                     gap_upper = NA_real_, n_widest = NA_integer_,
                     realised = no_grid()) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, region = region, gap = gap,
                            gap_lower = gap_lower, gap_upper = gap_upper,
                            n_widest = n_widest, grid = realised$grid,
                            n_grid = realised$n_grid))
  }
  # Four order statistics: fewer cannot hold a spacing that stands out from its neighbours.
  if (n_used < 4L) {
    return(result("too_few_scores"))
  }
  if (sorted[[1L]] == sorted[[n_used]]) {
    return(result("constant_scores"))
  }
  points <- curve_grid(sorted, grid, n_grid)
  n <- length(points)
  realised <- list(grid = grid, n_grid = n)
  if (n < 4L) {
    return(result("too_few_grid_points", realised = realised))
  }

  # The search window is the `region` fraction at the suspicious end PLUS the rank it
  # begins at. Its SIZE is derived once so the two directions are provably mirror images
  # of each other -- a one-sided boundary tweak cannot skew them.
  #
  # round() before ceiling(), the package's convention wherever a fraction meets a count:
  # (1 - 0.7) * 10 is 3.0000000000000004, so a bare ceiling() starts the window one rank
  # too high and drops the boundary element this line exists to include.
  span <- n - max(1L, ceiling(round((1 - region) * n, 9L))) + 1L
  window <- if (identical(direction, "upper")) (n - span + 1L):n else seq_len(span)
  gaps <- diff(points[window])
  widest <- if (length(gaps) > 0L) max(gaps) else 0
  # A one-point window (a tiny `region`) has no spacing at all, and an entirely tied one
  # has only zero spacings. Neither offers a break to cut at.
  if (widest == 0) {
    return(result("no_gap", n_widest = 0L, realised = realised))
  }
  n_widest <- sum(gaps == widest)
  if (n_widest > 1L) {
    return(result("tied_gap", gap = widest, n_widest = n_widest,
                  realised = realised))
  }
  k <- which.max(gaps)
  lower <- points[[window[[k]]]]
  # `window` is a contiguous run of ranks, so the spacing's far end is the next point.
  upper_end <- points[[window[[k]] + 1L]]
  # The midpoint, not the far end: a respondent sitting on either lip of the spacing is
  # then treated the same way whichever direction is being cut.
  result("ok", cutoff = (lower + upper_end) / 2, gap = widest, gap_lower = lower,
         gap_upper = upper_end, n_widest = 1L, realised = realised)
}

# Why an abstaining break gave up; warn_selector_abstention() turns it into the warning.
max_gap_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than four finite scores",
      hint = "A spacing that stands out from its neighbours needs four scores.",
      count = list(n_used = diagnostics$n_used, n_required = 4L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "Every spacing is zero, so there is no break.",
      count = list(n_used = diagnostics$n_used)
    ),
    too_few_grid_points = grid_abstention_cause(diagnostics, 4L, "four"),
    no_gap = list(
      reason = "the searched region holds no spacing",
      hint = "Its scores are all tied, or `region` is small enough to leave a single \\
              score in it. A wider `region` searches more of the distribution.",
      count = list(n_used = diagnostics$n_used)
    ),
    tied_gap = list(
      reason = "the widest spacing is not unique",
      hint = "Several breaks are equally wide, so which one gets cut at would be an \\
              accident of ordering rather than a property of the sample -- the usual \\
              case on a score that lives on a lattice (a longest string, a run count, \\
              whole seconds). Cut a discrete index with `conformal`, which is defined on \\
              one.",
      count = list(n_used = diagnostics$n_used)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for maximum-gap status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Widest-spacing cutoff for either tail (cutoff_method = "max_gap"). Returns the RECORD
# form list(cutoff, grid, n_grid): the spacings are those of the curve the grid picked, so
# the realised grid travels with the number it produced.
resolve_max_gap_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                   region = NULL, grid = NULL, n_grid = NULL,
                                   tie = NULL, call = rlang::caller_env()) {
  if (is_unset(region)) region <- 0.5
  knobs <- curve_selector_knobs(grid, n_grid, tie)
  result <- max_gap_break(value, direction, region = region, grid = knobs$grid,
                          n_grid = knobs$n_grid)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "maximum-gap", max_gap_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(abstain_record())
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "widest-spacing break", knobs$tie, call)
  kernel_record(result)
}
