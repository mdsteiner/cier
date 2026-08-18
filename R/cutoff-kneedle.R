# The Kneedle knee detector of Satopaa, Albrecht, Irwin & Raghavan (2011), Section 3.1 --
# selector id "kneedle". One selector per file: the pure kernel, then the thin resolver
# that turns the kernel's status into the package's abstention warning and record.
#
# What separates it from `chord` (R/cutoff.R) is that it smooths the curve, walks the
# LOCAL MAXIMA of the difference curve in order, and takes the first one the curve then
# drops a sensitivity margin below -- so it can stop early, and when nothing clears its
# margin there is no knee at all. The chord rule takes a global argmin and therefore
# always returns a point, whatever the shape of the curve. Biemann et al. (2025) name
# their chord rule after this paper; the two are different procedures, which is why cier
# ships both under their own names.
#
# THE SMOOTHING BANDWIDTH IS A FIXED NUMBER AND NOT A SEARCH. `spar` moves the knee a long
# way -- on the bulk-plus-spike fixture in the tests it crosses from inside the careless
# spike to inside the careful bulk between 0.15 and 0.20 -- so whatever picks it decides
# the burden. smooth.spline()'s GCV search picks it from the data, and its optimum is not
# reproducible across BLAS/LAPACK builds, which would make two runs of one dataset on two
# machines disagree about who is careless. The default is therefore a number, and the GCV
# search stays reachable as `spar = "gcv"` for anyone who wants it.
#
# 0.1 IS MEASURED, NOT CHOSEN. The GCV optimum was swept over 720 real score curves -- the
# default battery's columns at n = 150 to 1000, prevalence 0 to .35, 20 and 40 items, three
# seeds. It centres on 0.10 for the four sequence and consistency indices (median 0.1009)
# and on 0.09 across every column at the n = 250 and n = 500 a survey actually runs at, and
# GCV lands at 0.105 on the test fixture. Fixing it there costs nothing in burden: over 144
# curves the median difference from the GCV cut was 0.0 percentage points of the sample, no
# curve lost its knee, and the worst case fell from 22.4% of respondents to 15.6%.
#
# NO `concavity` ARGUMENT, deliberately, although the reference `kneed` port has one. cier
# always sorts ascending, so the transform's "decreasing" readings describe a curve that
# never arrives: both make the difference curve monotone by construction, and any local
# maximum left in them is spline wiggle. Measured over 400 samples, they declared a knee
# in 33% of them (against 100% / 99.5% for the increasing readings) and landed it
# anywhere from the 2nd to the 99.7th percentile of the sorted scores. An argument whose
# second setting produces a knee that erratic, or none at all, is a number that misleads.

# The knee of a sorted score curve, or a status saying why there is none. Pure: it
# validates nothing (cier_cutoff() did) and raises no condition, returning
# list(cutoff, status, diagnostics) with the same diagnostic keys on every path -- NA
# where a path did not reach them.
#
# `S` is the sensitivity: the margin a local maximum must be undercut by before it counts
# as a knee, in units of one grid step, so a larger S demands a bigger drop and skips
# candidates a smaller one accepts. `spar` is smooth.spline()'s bandwidth (NULL hands it
# to the GCV search). `curve` is the shape the curve is read as: the convex reading
# reflects it through the centre of the unit square, which reverses the point order and
# lands the knee near the top -- the right-skewed C/IER bulk -> careless-tail break --
# while the concave reading is the paper's own orientation and lands it near the bottom.
#
# `knee_index` and the realised grid in `diagnostics` are positions on the GRID that was
# walked, not on the input vector; `cutoff` is the raw (unsmoothed) score at that
# position, so it is always an observed score.
kneedle_knee <- function(values, S = 1, spar = NULL,
                         curve = cier_cutoff_curves()[[1L]],
                         grid = cier_cutoff_grids()[[1L]],
                         n_grid = cier_cutoff_grid_points()) {
  sorted <- sort(values[is.finite(values)])
  n_used <- length(sorted)
  result <- function(status, cutoff = NA_real_, spar_used = NA_real_,
                     knee_index = NA_integer_, n_maxima = NA_integer_,
                     realised = no_grid()) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, S = S, spar = spar_used, curve = curve,
                            knee_index = knee_index, n_local_maxima = n_maxima,
                            grid = realised$grid, n_grid = realised$n_grid))
  }
  # Four, not chord's three: the smoothing spline needs four distinct x, and smoothing is
  # step 1 of the algorithm rather than an option, so the spline sets the floor.
  if (n_used < 4L) {
    return(result("too_few_scores"))
  }
  if (sorted[[1L]] == sorted[[n_used]]) {
    return(result("constant_scores"))
  }
  points <- curve_grid(sorted, grid, n_grid)
  n <- length(points)
  # The realised grid is recorded even on the abstention below: the point count IS the
  # cause there, and the resolver has no other way to report how many points it got.
  # It reaches the diagnostics only -- abstain_record() still leaves the recorded grid
  # pair empty, because no cutoff was read off that curve.
  realised <- list(grid = grid, n_grid = n)
  if (n < 4L) {
    return(result("too_few_grid_points", realised = realised))
  }
  # smooth.spline()'s GCV search warns on some curves. The kernel is pure, so the warning
  # is swallowed here rather than escaping to a caller that could not act on it; the
  # bandwidth it settled on is reported as a diagnostic instead.
  fit <- suppressWarnings(stats::smooth.spline(seq_len(n), points, spar = spar))
  span <- range(fit$y)
  # A heavy `spar` can flatten the spline to a constant (measured: spar = 5 on an
  # exponential sample). A flat curve has no knee -- the honest answer, and what keeps
  # the normalisation off 0 / 0. It reports zero local maxima rather than NA, which is
  # both true and what tells this cause apart from a walk that found candidates and
  # rejected them: the advice for the two differs (lower `spar` against lower `S`).
  if (span[[1L]] == span[[2L]]) {
    return(result("no_knee", spar_used = fit$spar, n_maxima = 0L,
                  realised = realised))
  }
  x_norm <- (seq_len(n) - 1L) / (n - 1L)
  y_norm <- (fit$y - span[[1L]]) / (span[[2L]] - span[[1L]])
  reversed <- identical(curve, "convex")
  if (reversed) {
    y_norm <- rev(1 - y_norm)
  }
  y_diff <- y_norm - x_norm
  interior <- seq.int(2L, n - 1L)
  maxima <- interior[y_diff[interior] > y_diff[interior - 1L] &
                       y_diff[interior] > y_diff[interior + 1L]]
  # The drop a local maximum must take before it counts, S * mean(diff(x_norm)) on the
  # uniform rank grid. Floored far above the ~1e-16 noise of y_diff on a numerically
  # straight curve, so S = 0 cannot invent a knee on a straight line; at the S = 1 of the
  # paper's examples the floor sits orders below S / (n - 1) and never binds.
  margin <- max(S / (n - 1L), 1e-9)
  for (k in seq_along(maxima)) {
    i <- maxima[[k]]
    # Walk to the next candidate, or to the end of the curve. Written as a length so the
    # window is empty rather than descending should two maxima land adjacent.
    last <- if (k < length(maxima)) maxima[[k + 1L]] - 1L else n
    if (any(y_diff[i + seq_len(last - i)] < y_diff[[i]] - margin)) {
      knee <- if (reversed) n - i + 1L else i
      return(result("ok", cutoff = as.numeric(points[[knee]]), spar_used = fit$spar,
                    knee_index = knee, n_maxima = length(maxima),
                    realised = realised))
    }
  }
  result("no_knee", spar_used = fit$spar, n_maxima = length(maxima),
         realised = realised)
}

# Why an abstaining Kneedle gave up, in the words the user reads. The counts are the ones
# the cause is ABOUT: a score floor counts scores, a grid floor counts the points that
# grid realised. Reporting the score count beside a required point count would render as
# "(60 available, 4 needed)" -- two different quantities in one clause.
kneedle_abstention_cause <- function(status, diagnostics) {
  scores <- list(n_used = diagnostics$n_used, n_required = 4L)
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than four finite scores",
      hint = "The smoothing spline the rule reads the curve through needs four
              distinct points.",
      count = scores
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "A flat curve has no knee.",
      count = list(n_used = diagnostics$n_used)
    ),
    too_few_grid_points = grid_abstention_cause(diagnostics, 4L, "four"),
    # Two causes share this status, and the fix for one is not the fix for the other:
    # a flattened spline has no candidates at all to clear any margin.
    no_knee = if (identical(diagnostics$n_local_maxima, 0L)) {
      list(
        reason = "the smoothed curve has no bend left to read",
        hint = "The smoothing flattened the sorted scores, so there is no local
                maximum at any sensitivity. A smaller `spar` keeps more of the
                curve's shape.",
        count = list(n_used = diagnostics$n_used)
      )
    } else {
      list(
        reason = "no knee clears the sensitivity margin",
        hint = "The sorted scores show no break the rule is willing to call one.
                That is a finding about the sample, not a failure to compute: a
                lower `S`, or a cutoff rule that always resolves, is the choice to
                make next.",
        count = list(n_used = diagnostics$n_used)
      )
    },
    # switch must stay exhaustive over the statuses the kernel can return; an unhandled
    # one would fall through to a NULL cause and warn about nothing.
    cier_abort(
      "cier_error_state",
      "No abstention message for Kneedle status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Kneedle cutoff for an upper-tail index (cutoff_method = "kneedle"). Returns the RECORD
# form list(cutoff, grid, n_grid): a knee is only defined relative to the curve it was
# read off, so the realised grid travels with the number it produced. `tie` is read for
# the saturation diagnostic only; it does not move the knee.
resolve_kneedle_cutoff <- function(value, S = NULL, spar = NULL, curve = NULL,
                                   grid = NULL, n_grid = NULL, tie = NULL,
                                   call = rlang::caller_env()) {
  # The kernel keeps smooth.spline()'s own contract, where NULL asks for the GCV search --
  # it is the published algorithm and the oracle pins it that way. Naming that search is
  # this layer's job, because here NULL means "unset" and the default is a number.
  spar <- if (is_unset(spar)) {
    cier_kneedle_spar()
  } else if (identical(spar, cier_kneedle_gcv())) {
    NULL
  } else {
    spar
  }
  if (is_unset(S)) S <- 1
  if (is_unset(curve)) curve <- cier_cutoff_curves()[[1L]]
  knobs <- curve_selector_knobs(grid, n_grid, tie)
  result <- kneedle_knee(value, S = S, spar = spar, curve = curve,
                         grid = knobs$grid, n_grid = knobs$n_grid)
  if (!identical(result$status, "ok")) {
    return(kernel_cutoff_record(result, "Kneedle", kneedle_abstention_cause, call))
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], "upper",
                        "Kneedle knee", knobs$tie, call)
  kernel_record(result)
}
