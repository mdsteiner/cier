# The Monte-Carlo-null selector -- selector id "mc_null". Same shape as R/cutoff-mad.R:
# the pure kernel, then the resolver that turns its status into the package's abstention
# warning. Two things set it apart from the selectors that read the scores they cut.
#
# THE NULL IS HANDED IN, NOT GENERATED HERE. The cutoff is a tail quantile of the same
# index scored on SIMULATED careful respondents, and simulating them needs a model of the
# data that only the owning index has. So the rule is general -- any index that can
# simulate a null can be cut against one -- while the generator stays with the index
# (R/index-kernels-personfit.R for Gnormed and Ht), and the registry records the input
# kind as `calibration`: a reference sample the index produces, not one the user supplies.
# The scores being cut never enter the cutoff, which is what makes the realised flag rate
# a finding about the sample rather than a budget.
#
# THE TAIL IS A BAGGED QUANTILE, NOT A SINGLE ONE. An extreme order statistic of one
# finite null is the most variable quantity in the procedure, so the cutoff is the median
# of `breps` bootstrap tail quantiles of the null instead of the tail quantile itself.
# That takes some of the simulation's own noise out of the number, at the cost of a second
# layer of resampling -- which is why a seeded index has to wrap this call, not just its
# generator, in with_local_seed().

# Bootstrap tail-quantile cutoff over a null score vector `pfs`. For `breps` resamples of
# `pfs`, take the directional quantile at `level` (upper tail: 1 - level; lower tail:
# level) and return the median of those bootstrap quantiles (quantile type 7, R's default).
# `level` is neutral on purpose: it is Gnormed's `alpha` nominal and Ht's `share`.
#
# Resamples are processed in column chunks to keep the fast matrixStats::colQuantiles path
# without materialising the full n x breps matrix on large nulls. Indexing through sample.int
# (first arg n >= 1) sidesteps sample()'s length-1 convenience trap, so a heavily-pruned null
# leaving a single score still resamples it. `chunk_cells` is internal, so tests can force
# the chunked path on tiny fixtures.
bootstrap_tail_cutoff <- function(pfs, tail = "upper", level = 0.05, breps = 1000L,
                                  chunk_cells = 5e6) {
  blvl_use <- if (identical(tail, "upper")) 1 - level else level
  n <- length(pfs)
  chunk_cols <- max(1L, min(breps, floor(chunk_cells / n)))
  qs <- numeric(breps)
  start <- 1L
  while (start <= breps) {
    end <- min(breps, start + chunk_cols - 1L)
    cols <- end - start + 1L
    resamples <- matrix(pfs[sample.int(n, n * cols, replace = TRUE)], nrow = n)
    qs[start:end] <- as.numeric(
      matrixStats::colQuantiles(resamples, probs = blvl_use, type = 7L)
    )
    start <- end + 1L
  }
  stats::median(qs)
}

# The Monte-Carlo-null cutoff, or a status saying why there is none. Pure -- it validates
# nothing (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path. It DOES draw random numbers
# (the bootstrap above), so the caller owns the seed.
#
# `null_scores` are the owning index's scores on its own simulated null; only their finite
# entries count. No test score enters the cutoff, so unlike the other kernels there is no
# `n_used` to report -- what the rule used is the null.
mc_null_threshold <- function(null_scores, direction = cier_flag_directions()[[1L]],
                              alpha = 0.05, breps = 1000L) {
  finite <- null_scores[is.finite(null_scores)]
  m_null <- length(finite)
  result <- function(status, cutoff = NA_real_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(m_null = m_null, alpha = alpha, breps = breps))
  }
  if (m_null < 1L) {
    return(result("no_null"))
  }
  # Named, not positional: the summary's own arguments are (tail, level), and a silent
  # transposition of those two would cut the wrong tail without erroring.
  result("ok", cutoff = bootstrap_tail_cutoff(finite, tail = direction, level = alpha,
                                              breps = breps))
}

# Why an abstaining Monte-Carlo null gave up; warn_selector_abstention() turns it into the
# warning. An index whose generator can fail for a reason of its own (Ht's null degenerates
# when perfect-vector exclusion empties it) names that itself, in its own vocabulary, and
# never reaches this.
mc_null_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    no_null = list(
      reason = "the simulated null holds no finite score",
      hint = "The cutoff is a tail quantile of the null, and this null has no tail
              to take one from.",
      count = list(n_used = diagnostics$m_null, n_required = 1L)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for Monte-Carlo null status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Monte-Carlo-null cutoff for either tail (cutoff_method = "mc_null"). Walks no curve, so
# it returns the cutoff alone. The RNG is the caller's responsibility: an index offering a
# reproducible `seed` wraps its generator AND this call in one with_local_seed().
resolve_mc_null_cutoff <- function(null_scores,
                                   direction = cier_flag_directions()[[1L]],
                                   alpha = NULL, breps = 1000L,
                                   call = rlang::caller_env()) {
  if (is_unset(alpha)) alpha <- 0.05
  result <- mc_null_threshold(null_scores, direction, alpha, breps)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "Monte-Carlo null",
      mc_null_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  result$cutoff
}
