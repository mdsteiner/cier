# The peaks-over-threshold cut of extreme-value theory -- selector id "gpd". Same shape as
# R/cutoff-adjbox.R: the pure kernel, then the resolver that turns its status into the
# package's abstention warning. A generalised Pareto distribution is fitted to the scores
# exceeding a high quantile `u` (Pickands 1975; Balkema & de Haan 1974 make it the limiting
# law of such exceedances) and the cut is the level that tail exceeds with probability
# `share` (Coles 2001, eq. 4.12-4.13).
#
# IT NEEDS A THRESHOLD IN ORDER TO FIT THE TAIL THAT IS SUPPOSED TO GIVE YOU A THRESHOLD:
# every quantity here is conditional on a `u_prob` chosen before anything is estimated, so
# cier ships the rule as a demonstration rather than a recommendation (?cier_cutoff has the
# measurement).
#
# `share` IS A REVIEW BUDGET, not a calibrated level, which is why it is spelled `share`.
# The tail is fitted to the OBSERVED scores, careless respondents included, so the level it
# is read at estimates the (1 - share) quantile of this sample -- a model-smoothed
# percentile, controlling no false-positive rate.

# The level whose OVERALL exceedance probability is `share`, given a threshold, the
# empirical rate of exceeding it and a fitted pair (Coles 2001, eq. 4.12). The second
# branch is the shape -> 0 (exponential) limit, taken near zero because the first divides
# by the shape. Named because it is the one piece of arithmetic the rule owns outright --
# everything else is a quantile, a count or the engine's likelihood.
gpd_level <- function(u, zeta_u, shape, scale, share) {
  ratio <- share / zeta_u
  if (abs(shape) > 1e-6) {
    u + (scale / shape) * (ratio^(-shape) - 1)
  } else {
    u - scale * log(ratio)
  }
}

# The GPD return level, or a status saying why there is none. Pure -- it validates nothing
# (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path.
#
# On a lower-tail index the scores are reflected through zero, so the same upper-tail
# machinery fits the low tail; `u` and the cutoff come back in original units, while
# `shape` / `scale` describe the GPD of the suspicious tail as fitted.
gpd_return_level <- function(values, direction = cier_flag_directions()[[1L]],
                             share = 0.01, u_prob = 0.90) {
  finite <- as.numeric(values[is.finite(values)])
  n_used <- length(finite)
  result <- function(status, cutoff = NA_real_, u = NA_real_, n_exc = NA_integer_,
                     zeta_u = NA_real_, shape = NA_real_, scale = NA_real_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, share = share, u_prob = u_prob, u = u,
                            n_exc = n_exc, zeta_u = zeta_u, shape = shape,
                            scale = scale))
  }
  # The asymptotics are in the exceedances, and at fewer than fifty scores a 10% tail
  # holds a handful of points at most -- too few for the limit the method rests on to have
  # anything to say.
  if (n_used < 50L) {
    return(result("too_few_scores"))
  }
  if (min(finite) == max(finite)) {
    return(result("constant_scores"))
  }

  upper <- identical(direction, "upper")
  sgn <- if (upper) 1 else -1
  x <- sgn * finite
  u_x <- as.numeric(stats::quantile(x, probs = u_prob, names = FALSE, type = 7L))
  # Strictly above, which is the exceedance set the likelihood is written on. A tie mass
  # sitting exactly on `u` therefore shrinks the fitted tail rather than joining it.
  n_exc <- sum(x > u_x)
  u <- sgn * u_x
  # Two free parameters from a dozen points is a fit in name only; the shape parameter in
  # particular is what the return level is most sensitive to.
  if (n_exc < 15L) {
    return(result("too_few_exceedances", u = u, n_exc = n_exc))
  }

  # zeta_u = P(X > u), the empirical exceedance rate, is what converts a tail probability
  # measured INSIDE the fitted region into one measured over the whole sample -- without it
  # `share` would not be comparable with any other selector's.
  zeta_u <- n_exc / n_used
  # A budget at least as wide as the modelled region asks for a level at or below `u`, where
  # no GPD was fitted and the answer would just be the `u_prob` quantile wearing the tail
  # model's name. Declining says which of the two knobs to move; returning `u` would not.
  if (share >= zeta_u) {
    return(result("share_above_threshold", u = u, n_exc = n_exc, zeta_u = zeta_u))
  }

  if (!has_engine("evd")) {
    return(result("engine_unavailable", u = u, n_exc = n_exc, zeta_u = zeta_u))
  }
  fit <- gpd_fit(x, u_x)
  # `share` < zeta_u here -- the >= case returned above -- so a usable fit puts the level
  # strictly above the threshold. NA parameters (the fit failed), a collapsed scale, and an
  # overflowing level (a large positive shape sends ratio^(-shape) to Inf) all leave no
  # level to report, and reporting one anyway would credit the tail model with placing it.
  level <- if (is.finite(fit$scale) && fit$scale > 0 && is.finite(fit$shape)) {
    gpd_level(u_x, zeta_u, fit$shape, fit$scale, share)
  } else {
    NA_real_
  }
  if (!is.finite(level)) {
    return(result("fit_failed", u = u, n_exc = n_exc, zeta_u = zeta_u,
                  shape = fit$shape, scale = fit$scale))
  }
  result("ok", cutoff = sgn * level, u = u, n_exc = n_exc, zeta_u = zeta_u,
         shape = fit$shape, scale = fit$scale)
}

# The GP maximum likelihood of the exceedances over `u_x`, as a shape / scale pair. NA
# where the optimiser errored: a degenerate tail really can break it, and that is a
# property of the sample rather than of the call, so the kernel abstains on it rather than
# letting the engine's condition out. std.err = FALSE skips the observed-information
# inversion, which a point estimate does not need.
gpd_fit <- function(x, u_x) {
  fit <- tryCatch(
    suppressWarnings(evd::fpot(x, threshold = u_x, std.err = FALSE)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(shape = NA_real_, scale = NA_real_))
  }
  list(shape = as.numeric(fit$estimate[["shape"]]),
       scale = as.numeric(fit$estimate[["scale"]]))
}

# Why an abstaining tail fit gave up; warn_selector_abstention() turns it into the warning.
gpd_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than fifty finite scores",
      hint = "An extreme-value fit reads only the scores past a high quantile, and a
              smaller sample leaves too few of them for the limiting law to apply.",
      count = list(n_used = diagnostics$n_used, n_required = 50L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "There is no tail to model.",
      count = list(n_used = diagnostics$n_used)
    ),
    too_few_exceedances = list(
      reason = "fewer than fifteen scores lie past the threshold",
      hint = "The tail fit estimates a shape and a scale from the exceedances alone. A
              lower `u_prob` puts more of the sample past the threshold; a tie mass
              sitting exactly on it is excluded, which a discrete score can do.",
      count = list(n_used = diagnostics$n_exc, n_required = 15L)
    ),
    share_above_threshold = list(
      reason = "the requested share is wider than the modelled tail",
      hint = "The cut would land at or below the threshold, where no tail was fitted --
              so it would be the `u_prob` quantile under another name. Ask for a smaller
              `share`, or lower `u_prob` to model more of the distribution.",
      count = list(n_used = diagnostics$n_exc)
    ),
    fit_failed = list(
      reason = "the tail fit did not produce usable parameters",
      hint = "The maximum-likelihood fit errored, or returned a shape or scale no return
              level can be computed from. A different `u_prob` gives the optimiser a
              different tail to work on.",
      count = list(n_used = diagnostics$n_exc)
    ),
    # Not a property of the data, so no count belongs beside it.
    engine_unavailable = list(
      reason = "the evd package is not installed",
      hint = "The generalised-Pareto fit is the maximum likelihood cier reads from evd:
              install it, or cut with `percentile`, which asks for the same share of the
              sample without a tail model."
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for generalised-Pareto status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Extreme-value tail cutoff for either tail (cutoff_method = "gpd"). Walks no curve, so it
# returns the cutoff alone. `tie` is read for the saturation diagnostic only.
resolve_gpd_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                               share = NULL, u_prob = NULL, tie = NULL,
                               call = rlang::caller_env()) {
  if (is_unset(share)) share <- 0.01
  if (is_unset(u_prob)) u_prob <- 0.90
  if (is_unset(tie)) tie <- cier_flag_ties()[[1L]]
  result <- gpd_return_level(value, direction, share = share, u_prob = u_prob)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "generalised-Pareto tail",
      gpd_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "generalised-Pareto return level", tie, call)
  result$cutoff
}
