# The two-component Gaussian mixture crossover -- selector id "mixture". Fit two normals to
# the scores by EM, cut where the posteriors cross. Same shape as R/cutoff-mad.R: the pure
# kernel (here with its EM and crossover helpers), then the resolver.
#
# `pi_low` is the EM's INITIAL mixing weight, not a contamination prior the cutoff inherits
# -- every sweep updates it. It is an argument rather than a buried constant because it is
# not inert: where the scores hold two separable components it changes nothing (measured
# over pi_low 0.5 ... 0.99 on lognormal and on 5%- and 20%-contaminated normal samples, the
# crossover moves by at most 2e-5 relative), but on a clean normal bulk it moves the
# ABSTENTION rate from 73% at 0.5 to 62% at 0.99 (n = 1000, 200 replicates). How often a
# rule declines must not be a property of a constant nobody can see.
#
# TWO PLACES cier RETURNS NA WHERE THE STUDY-SIDE ORIGINAL RETURNS A NUMBER:
#   * the EM exhausting `max_iter` -- the cutoff would be wherever the last sweep landed, a
#     function of the iteration budget rather than of the sample;
#   * no posterior crossover between the two fitted means -- the original substitutes the
#     inter-mean midpoint, which is not the crossover and carries none of its meaning.
# Both concentrate on samples with nothing to separate: over 200 replicates at n = 1000 they
# fired on 21% / 69% of clean normal samples and on 0% / 0% of samples carrying 5% or 20%
# contamination.

# EM for a two-component univariate normal mixture. `values` finite and non-constant,
# `pi_low` the initial weight on the low component. Sigmas are floored at
# sqrt(.Machine$double.eps): the mixture likelihood is unbounded as a component variance
# goes to zero, and the floor keeps the densities finite.
#
# Convergence is tested on the RELATIVE log-likelihood change. The log-likelihood is a sum
# over n, so the same progress in parameter space produces a change that grows with n and an
# absolute tolerance silently tightens with sample size -- measured study-side, 15 of 48
# columns then exited on the iteration budget rather than on the data.
mixture_em <- function(values, pi_low, max_iter, rel_tol) {
  n <- length(values)
  sd_floor <- sqrt(.Machine$double.eps)
  init_sd <- max(stats::sd(values) / 2, sd_floor)
  params <- list(pi_low = pi_low, mu_low = stats::median(values),
                 mu_high = max(values), sigma_low = init_sd, sigma_high = init_sd)
  loglik_prev <- -Inf
  converged <- FALSE
  iter <- 0L
  loglik <- NA_real_
  for (it in seq_len(max_iter)) {
    iter <- it
    dens_low <- stats::dnorm(values, params$mu_low, max(params$sigma_low, sd_floor))
    dens_high <- stats::dnorm(values, params$mu_high, max(params$sigma_high, sd_floor))
    mix <- params$pi_low * dens_low + (1 - params$pi_low) * dens_high
    mix[mix <= 0] <- .Machine$double.xmin
    loglik <- sum(log(mix))
    # The floor above rescues an underflowed density but not a NaN one (`NaN <= 0` is NA
    # and an NA index is skipped), and a NaN log-likelihood would reach the convergence
    # test as NA. Unreachable while `values` is finite and both sigmas are floored -- treat
    # it as the degeneracy it would be rather than lean on that.
    if (!is.finite(loglik)) break
    tau_low <- params$pi_low * dens_low / mix
    tau_high <- 1 - tau_low
    sum_low <- sum(tau_low)
    sum_high <- sum(tau_high)
    if (sum_low <= 0 || sum_high <= 0) break
    params$pi_low <- sum_low / n
    params$mu_low <- sum(tau_low * values) / sum_low
    params$mu_high <- sum(tau_high * values) / sum_high
    params$sigma_low <- sqrt(sum(tau_low * (values - params$mu_low)^2) / sum_low)
    params$sigma_high <- sqrt(sum(tau_high * (values - params$mu_high)^2) / sum_high)
    # `loglik_prev` is -Inf on the first sweep, where there is no increment yet.
    if (is.finite(loglik_prev) &&
          abs(loglik - loglik_prev) <= rel_tol * (abs(loglik_prev) + rel_tol)) {
      converged <- TRUE
      break
    }
    loglik_prev <- loglik
  }
  list(params = params, converged = converged, iter = iter, loglik = loglik)
}

# Both roots of the quadratic whose solutions are where the two weighted densities cross --
# the posterior-0.5 boundary. `c(NA, NA)` when the discriminant is negative, or when equal
# variances and equal means leave no boundary at all.
mixture_crossover_roots <- function(mu_low, mu_high, sigma_low, sigma_high, pi_low) {
  inv_var_low <- 1 / sigma_low^2
  inv_var_high <- 1 / sigma_high^2
  a <- inv_var_low - inv_var_high
  b <- -2 * (mu_low * inv_var_low - mu_high * inv_var_high)
  cc <- mu_low^2 * inv_var_low - mu_high^2 * inv_var_high +
    2 * (log(1 - pi_low) - log(pi_low)) - (log(sigma_high^2) - log(sigma_low^2))
  # Equal variances kill the quadratic term, leaving one linear root -- the midpoint rule
  # of two equal-variance normals.
  if (abs(a) < sqrt(.Machine$double.eps)) {
    if (abs(b) < sqrt(.Machine$double.eps)) {
      return(c(NA_real_, NA_real_))
    }
    root <- -cc / b
    return(c(root, root))
  }
  disc <- b^2 - 4 * a * cc
  if (disc < 0) {
    return(c(NA_real_, NA_real_))
  }
  sqrt_disc <- sqrt(disc)
  c((-b - sqrt_disc) / (2 * a), (-b + sqrt_disc) / (2 * a))
}

# The crossover lying between the two fitted means; with both roots in range, the one
# nearest the suspicious component. NA when neither is in range -- one fitted component
# then contains the other rather than sitting beside it, so there is no bulk-to-tail
# boundary to cut at.
mixture_pick_root <- function(roots, mu_low, mu_high, direction) {
  in_range <- !is.na(roots) & roots >= min(mu_low, mu_high) &
    roots <= max(mu_low, mu_high)
  if (!any(in_range)) {
    return(NA_real_)
  }
  candidates <- roots[in_range]
  target <- if (identical(direction, "upper")) mu_high else mu_low
  as.numeric(candidates[[which.min(abs(candidates - target))]])
}

# The mixture crossover, or a status saying why there is none. Pure -- it validates nothing
# (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path, NA where a path did not reach
# them. `pi_init` is the initial mixing weight the fit started from, `pi_low` the one it
# ended at; every other fitted quantity describes the FIT SAMPLE, which is smaller than
# `n_used` only when `max_n` capped it.
#
# `max_n` caps the fit sample at a seeded simple random subsample and applies the resulting
# cutoff to every score. It is Inf (no cap) by default and should stay there unless a run
# is declared as a sensitivity variant: the crossover sits inside the dense middle of the
# score distribution, so a subsample's fit moves it across many respondents -- measured
# study-side, capped-against-uncapped flag sets disagreed on 2.99% of respondents at
# max_n = 5000, 1.66% at 10,000 and 0.78% at 20,000.
mixture_crossover <- function(values, direction = cier_flag_directions()[[1L]],
                              pi_low = 0.8, max_iter = 1000L, rel_tol = 1e-10,
                              seed = NULL, max_n = Inf) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(status, cutoff = NA_real_, n_fit = NA_integer_,
                     pi_fitted = NA_real_, mu_low = NA_real_, mu_high = NA_real_,
                     sigma_low = NA_real_, sigma_high = NA_real_,
                     iter = NA_integer_, loglik = NA_real_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, n_fit = n_fit, pi_init = pi_low,
                            pi_low = pi_fitted, mu_low = mu_low, mu_high = mu_high,
                            sigma_low = sigma_low, sigma_high = sigma_high,
                            iter = iter, loglik = loglik))
  }
  if (n_used < 10L) {
    return(result("too_few_scores"))
  }
  if (min(finite) == max(finite)) {
    constant <- as.numeric(finite[[1L]])
    return(result("constant_scores", mu_low = constant, mu_high = constant))
  }
  fit_values <- finite
  if (is.finite(max_n) && n_used > max_n) {
    # The kernel's only RNG use: with_local_seed() leaves the caller's `.Random.seed`
    # byte-identical when a seed is given, and passes through to the ambient stream when
    # none is. Nothing below the cap touches the RNG at all.
    draw <- with_local_seed(seed, function() {
      sort(sample.int(n_used, as.integer(max_n)))
    })
    fit_values <- finite[draw]
    # Only reachable when more than `max_n` scores tie at one value: the column has two
    # components, the capped slice of it does not.
    if (min(fit_values) == max(fit_values)) {
      constant <- as.numeric(fit_values[[1L]])
      return(result("constant_subsample", n_fit = length(fit_values),
                    mu_low = constant, mu_high = constant))
    }
  }
  n_fit <- length(fit_values)
  fit <- mixture_em(fit_values, pi_low, max_iter, rel_tol)
  params <- fit$params
  # EM component labels are arbitrary; order them so `low` holds the smaller mean.
  if (params$mu_low > params$mu_high) {
    params <- list(pi_low = 1 - params$pi_low,
                   mu_low = params$mu_high, mu_high = params$mu_low,
                   sigma_low = params$sigma_high, sigma_high = params$sigma_low)
  }
  # Report the FLOORED sigmas: they describe the model that produced the cutoff, where a
  # raw fitted sigma can be exactly zero and the cutoff is not reconstructible from it.
  sigma_low <- max(params$sigma_low, sqrt(.Machine$double.eps))
  sigma_high <- max(params$sigma_high, sqrt(.Machine$double.eps))
  fitted <- function(status, cutoff = NA_real_) {
    result(status, cutoff = cutoff, n_fit = n_fit, pi_fitted = params$pi_low,
           mu_low = params$mu_low, mu_high = params$mu_high,
           sigma_low = sigma_low, sigma_high = sigma_high,
           iter = fit$iter, loglik = fit$loglik)
  }
  if (!fit$converged) {
    return(fitted("not_converged"))
  }
  roots <- mixture_crossover_roots(params$mu_low, params$mu_high, sigma_low,
                                   sigma_high, params$pi_low)
  cutoff <- mixture_pick_root(roots, params$mu_low, params$mu_high, direction)
  if (is.na(cutoff)) {
    return(fitted("no_crossover"))
  }
  fitted("ok", cutoff = cutoff)
}

# Why an abstaining mixture gave up; warn_selector_abstention() turns it into the warning.
mixture_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    too_few_scores = list(
      reason = "fewer than ten finite scores",
      hint = "Two components fitted by EM need a usable sample.",
      count = list(n_used = diagnostics$n_used, n_required = 10L)
    ),
    constant_scores = list(
      reason = "the scores are all equal",
      hint = "There are no two components to separate.",
      count = list(n_used = diagnostics$n_used)
    ),
    # The count is `n_used`, not `n_fit`: the payload's `n_used` is the finite scores SEEN
    # (that is what cier_screen() renders as "(N available)"), and reporting the capped fit
    # size there would contradict every other count the same index carries. The cap is
    # named in the hint instead.
    constant_subsample = list(
      reason = "the capped fit sample came out constant",
      hint = "`max_n` drew a slice on which every score is the same, although the full \\
              column varies. Raise the cap, or drop it -- it is off by default.",
      count = list(n_used = diagnostics$n_used)
    ),
    not_converged = list(
      reason = paste0("the EM did not converge in ", diagnostics$iter, " sweeps"),
      hint = "The crossover would be wherever the last sweep landed rather than a \\
              property of the sample. A larger `max_iter` gives the fit room to settle, \\
              a looser `rel_tol` lets it stop sooner.",
      count = list(n_used = diagnostics$n_used)
    ),
    no_crossover = list(
      reason = "the two fitted components have no crossover between their means",
      hint = "One component contains the other rather than sitting beside it, so there \\
              is no bulk-to-tail boundary to cut at. That is a finding about the sample, \\
              not a failure to compute: these scores hold no separable careless group.",
      count = list(n_used = diagnostics$n_used)
    ),
    # switch must stay exhaustive over the statuses the kernel can return.
    cier_abort(
      "cier_error_state",
      "No abstention message for mixture status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# Mixture-crossover cutoff for either tail (cutoff_method = "mixture"). Walks no curve, so
# it returns the cutoff alone. `tie` is read for the saturation diagnostic only; it does not
# move the crossover.
resolve_mixture_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                   pi_low = NULL, max_iter = NULL, rel_tol = NULL,
                                   seed = NULL, max_n = NULL, tie = NULL,
                                   call = rlang::caller_env()) {
  if (is_unset(pi_low)) pi_low <- 0.8
  if (is_unset(max_iter)) max_iter <- 1000L
  if (is_unset(rel_tol)) rel_tol <- 1e-10
  # `seed = NULL` IS the documented default (draw from the ambient stream), so it passes
  # straight through; `max_n = NULL` is the absent cap, which is Inf to the kernel.
  if (is_unset(max_n)) max_n <- Inf
  if (is_unset(tie)) tie <- cier_flag_ties()[[1L]]
  result <- mixture_crossover(value, direction, pi_low = pi_low, max_iter = max_iter,
                              rel_tol = rel_tol, seed = seed, max_n = max_n)
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(
      "mixture", mixture_abstention_cause(result$status, result$diagnostics),
      result$status, call
    )
    return(NA_real_)
  }
  warn_saturated_cutoff(result$cutoff, value[is.finite(value)], direction,
                        "mixture crossover", tie, call)
  result$cutoff
}
