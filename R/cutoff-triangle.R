# The triangle threshold of Zack, Rogers & Latt (1977) -- selector id "triangle". Same
# shape as R/cutoff-kneedle.R: the pure kernel, then the resolver that turns its status
# into the package's abstention warning and record.
#
# THE VALUE-DOMAIN SIBLING OF `chord`, not a second opinion on it. Both cut where a curve
# bends furthest from the straight line joining its ends; chord reads the sorted-score
# curve (rank on the x axis), triangle reads the binned histogram (score on the x axis).
# Two readings of one principle in two domains, so agreement between them measures how
# little the domain choice mattered on this sample rather than corroborating either.
#
# The distance is measured with both axes rescaled to [0, 1]. That does NOT move the cut:
# the perpendicular distance to a fixed chord scales by a constant factor under an affine
# change of either axis, so the argmax -- and with it the elbow bin -- is the same in raw
# histogram coordinates (verified against the oracle, which uses them). It makes
# `max_dist` a dimensionless number comparable across indices instead of one carrying
# mixed score-and-count units.

# The histogram elbow of a score distribution, or a status saying why there is none. Pure:
# it validates nothing (cier_cutoff() did) and raises no condition, returning
# list(cutoff, status, diagnostics) with the same diagnostic keys on every path.
#
# `nbins` is the resolution the rule reads the distribution at, and it is the rule's one
# real degree of freedom; NULL takes Sturges' count with a floor of eight, since a triangle
# needs a peak, an interior and a tail end. `grid` picks which scores the histogram counts
# -- the same three curves every curve selector chooses between.
#
# `cutoff` is a bin EDGE, so unlike chord's it is not an observed score.
triangle_elbow <- function(values, direction = cier_flag_directions()[[1L]],
                           nbins = NULL, grid = cier_cutoff_grids()[[1L]],
                           n_grid = cier_cutoff_grid_points()) {
  sorted <- sort(values[is.finite(values)])
  n_used <- length(sorted)
  upper <- identical(direction, "upper")
  result <- function(status, cutoff = NA_real_, bins = NA_integer_,
                     peak = NA_integer_, tail_end = NA_integer_,
                     max_dist = NA_real_, realised = no_grid()) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, nbins = bins, peak_bin = peak,
                            tail_end_bin = tail_end, max_dist = max_dist,
                            grid = realised$grid, n_grid = realised$n_grid))
  }
  # Eight, the same floor the default bin count carries: fewer scores than bins cannot
  # shape a peak-plus-tail histogram at any resolution.
  if (n_used < 8L) {
    return(result("too_few_scores"))
  }
  if (sorted[[1L]] == sorted[[n_used]]) {
    return(result("constant_scores"))
  }
  points <- curve_grid(sorted, grid, n_grid)
  n <- length(points)
  realised <- list(grid = grid, n_grid = n)
  if (n < 8L) {
    return(result("too_few_grid_points", realised = realised))
  }
  # Sturges' count, written out rather than taken from grDevices::nclass.Sturges -- whose
  # whole body this is -- so the rule costs no dependency; the oracle calls the base
  # function instead, which is the direction that keeps the check independent. It reaches 8
  # only from n = 128 and 31 at n = 1e9, so the floor is the only clamp that ever binds and
  # no upper one is needed. A request is capped at the point count: more bins than scores is
  # a lattice, not a histogram.
  bins <- if (is.null(nbins)) max(ceiling(log2(n) + 1), 8L) else nbins
  bins <- as.integer(min(bins, n))
  breaks <- seq(points[[1L]], points[[n]], length.out = bins + 1L)
  # Left-closed bins [b_i, b_i+1), the topmost closed so the maximum is counted. Left-
  # closed rather than hist()'s right-closed because the upper cut is the elbow bin's
  # upper edge, which is then the first score the inclusive `>=` flags.
  counts <- tabulate(findInterval(points, breaks, rightmost.closed = TRUE,
                                  all.inside = TRUE),
                     nbins = bins)

  peak <- which.max(counts)
  # The chord runs from the dominant peak to the far end of the SUSPICIOUS tail -- the
  # top bin upward, the bottom bin downward. Both are occupied by construction, since
  # `breaks` spans exactly [min(points), max(points)] and the extremes land in them, so
  # there is no occupied-bin search to do (the study kernel needs one only because
  # hist()'s pretty() breaks overhang the data). An elbow needs a bin strictly between the
  # two, so a peak sitting at or beside the tail end leaves nothing to find.
  far <- if (upper) bins else 1L
  first <- min(peak, far)
  last <- max(peak, far)
  if (last - first < 2L) {
    return(result("no_tail", bins = bins, peak = peak, tail_end = far,
                  realised = realised))
  }

  x_norm <- (seq_len(bins) - 1L) / (bins - 1L)
  # Counts have a true zero, so the peak scales to 1 and an empty bin to 0.
  y_norm <- counts / counts[[peak]]
  # Perpendicular distance from each interior bin top to the peak-to-tail line. The two
  # endpoints lie on it, so the argmax is taken over the strictly interior bins;
  # `denom` > 0 because the two are at least two bins apart.
  dx <- x_norm[[far]] - x_norm[[peak]]
  dy <- y_norm[[far]] - y_norm[[peak]]
  denom <- sqrt(dx * dx + dy * dy)
  inner <- (first + 1L):(last - 1L)
  dist <- abs(dx * (y_norm[[peak]] - y_norm[inner]) -
                (x_norm[[peak]] - x_norm[inner]) * dy) / denom
  # which.max takes the first maximum: the bin nearest the peak on a tie, so the cut is
  # the conservative one of two equally deep elbows.
  elbow <- inner[[which.max(dist)]]
  # The edge on the suspicious side of the elbow bin: upward its upper break, so `>=`
  # flags the bins beyond the elbow and not the elbow itself; downward its lower break.
  cutoff <- if (upper) breaks[[elbow + 1L]] else breaks[[elbow]]
  result("ok", cutoff = as.numeric(cutoff), bins = bins, peak = peak, tail_end = far,
         max_dist = max(dist), realised = realised)
}

# Why an abstaining triangle gave up; warn_selector_abstention() turns it into the warning.
triangle_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than eight finite scores",
      hint = "A histogram with a peak, an interior and a tail end needs eight scores.",
      count = list(n_used = diagnostics$n_used, n_required = 8L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "A single occupied bin has no tail to bend away from.",
      count = list(n_used = diagnostics$n_used)
    ),
    too_few_grid_points = grid_abstention_cause(diagnostics, 8L, "eight",
                                                verb = "counts"),
    no_tail = list(
      reason = "no bin lies between the peak and the end of the tail",
      hint = "The busiest bin is at or beside the far end of the distribution, so there \\
              is no descending tail to find an elbow on. More bins (`nbins`) resolve a \\
              short tail; a rule that does not need one does not have this problem.",
      count = list(n_used = diagnostics$n_used)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for triangle status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Triangle cutoff for either tail (cutoff_method = "triangle"). Returns the RECORD form
# list(cutoff, grid, n_grid): the histogram is built on the curve the grid picked, so the
# realised grid travels with the number it produced.
resolve_triangle_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                    nbins = NULL, grid = NULL, n_grid = NULL,
                                    tie = NULL, call = rlang::caller_env()) {
  # `nbins = NULL` IS the documented default (Sturges' count), so it passes straight
  # through rather than being defaulted to anything here.
  knobs <- curve_selector_knobs(grid, n_grid, tie)
  result <- triangle_elbow(value, direction, nbins = nbins, grid = knobs$grid,
                           n_grid = knobs$n_grid)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "triangle", triangle_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(abstain_record())
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "triangle elbow", knobs$tie, call)
  kernel_record(result)
}
