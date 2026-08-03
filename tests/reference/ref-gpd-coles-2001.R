# Independent reference for the peaks-over-threshold return level of Coles, S.
# (2001), *An Introduction to Statistical Modeling of Extreme Values*, Springer,
# ch. 4 -- the rule cier ships as `cier_cutoff("gpd")`. The generalised Pareto is
# the limiting law of threshold exceedances (Pickands 1975; Balkema & de Haan
# 1974), which is what licenses fitting it to the tail alone.
#
# This oracle calls NEITHER `evd::fpot()` (the production maximum likelihood) nor
# any extreme-value package: it writes the GP log-likelihood out from the density
# and maximises it with `stats::optim`, and it evaluates the return level from
# the formula rather than from a fitted object.
#
# Definition:
#   1. Drop the non-finite scores. On a lower-tail index negate them, so the
#      suspicious tail is always the upper one, and negate the answer back.
#   2. u = the `u_prob` quantile (type 7); y = the exceedances x - u for x > u;
#      zeta_u = length(y) / n, the empirical rate of exceeding u.
#   3. Fit GP(shape k, scale s) to y by maximum likelihood. For k != 0 the
#      density is s^-1 (1 + k y / s)^(-1/k - 1) on 1 + k y / s > 0, and the
#      k -> 0 limit is the exponential s^-1 exp(-y / s), so the negative
#      log-likelihood is
#        m log s + (1 + 1/k) sum log(1 + k y / s)      (k != 0)
#        m log s + sum(y) / s                          (k  = 0).
#   4. Return level at overall exceedance probability p (Coles eq. 4.12-4.13):
#        u + (s / k) ((p / zeta_u)^-k - 1)             (k != 0)
#        u - s log(p / zeta_u)                         (k  = 0).
#
# TRUST MODEL, TWO LAYERS -- the same shape as
# ref-adjbox-hubert-vandervieren-2008.R.
#   * `ref_gpd_level()` is the return-level map at GIVEN (u, zeta_u, shape,
#     scale). It shares no code with the kernel and is exact, so the test pins
#     step 4 -- the algebra cier owns -- at tolerance 0.
#   * `ref_gpd_fit()` is an independent maximiser of the same likelihood. Two
#     optimisers started from different places agree to optimiser tolerance and
#     no better, so the fitted shape and scale are checked approximately. That is
#     the part cier delegates, and what the check establishes is that the
#     delegated quantity is the GP maximum likelihood of the exceedances and not
#     something else (a method of moments, a two-parameter Weibull, a fit to the
#     whole sample rather than to the tail).
#
# DOMAIN. Use the fitted half of this oracle only where the MLE is REGULAR, i.e.
# where the fitted shape is above -0.5. At or below it the usual regularity
# conditions fail (Smith 1985), and as the shape approaches -1 the likelihood is
# unbounded: the fit runs toward putting the tail's upper endpoint exactly on the
# sample maximum. Two optimisers then stop in genuinely different places -- on
# the lower tail of an exponential sample of n = 400 this oracle reaches shape
# -1.05 at a log-likelihood 7.4 better than the deployed fit's shape of -0.63,
# and the two return levels differ by a factor of 2.6. Neither is wrong; the
# likelihood has no interior maximum to agree on. The test file therefore
# compares fits, and the levels read off them, on the regular samples, and checks
# the status contract on all of them.

# Negative GP log-likelihood of the exceedances `y` at (shape, scale). Inf where
# the parameters put an observation outside the support, which is what keeps the
# optimiser inside it.
ref_gpd_nll <- function(par, y) {
  shape <- par[[1L]]
  scale <- exp(par[[2L]])          # optimise log-scale, so scale stays positive
  m <- length(y)
  if (abs(shape) < 1e-8) {
    return(m * log(scale) + sum(y) / scale)
  }
  arg <- 1 + shape * y / scale
  if (any(arg <= 0)) {
    return(Inf)
  }
  m * log(scale) + (1 + 1 / shape) * sum(log(arg))
}

# Maximum likelihood shape and scale for the exceedances over `u`. Started from
# the exponential fit (shape 0, scale = mean exceedance), which is a different
# starting point from the deployed engine's.
ref_gpd_fit <- function(x, u) {
  y <- x[x > u] - u
  start <- c(0.1, log(mean(y)))
  opt <- stats::optim(start, ref_gpd_nll, y = y, method = "Nelder-Mead",
                      control = list(reltol = 1e-12, maxit = 5000L))
  opt <- stats::optim(opt$par, ref_gpd_nll, y = y, method = "Nelder-Mead",
                      control = list(reltol = 1e-14, maxit = 5000L))
  list(shape = opt$par[[1L]], scale = exp(opt$par[[2L]]), n_exc = length(y))
}

# Coles eq. 4.12 / 4.13: the level whose OVERALL exceedance probability is `p`.
ref_gpd_level <- function(u, zeta_u, shape, scale, p) {
  ratio <- p / zeta_u
  if (abs(shape) < 1e-6) {
    u - scale * log(ratio)
  } else {
    u + (scale / shape) * (ratio^(-shape) - 1)
  }
}

# The whole rule, end to end, in the study contract (value / status).
ref_gpd_cutoff <- function(values, direction = c("upper", "lower"), share = 0.01,
                           u_prob = 0.90) {
  direction <- match.arg(direction)
  values <- as.numeric(values[is.finite(values)])
  n <- length(values)
  out <- function(value, status) list(value = value, status = status)
  if (n < 50L) {
    return(out(NA_real_, "too_few_scores"))
  }
  if (min(values) == max(values)) {
    return(out(NA_real_, "constant_scores"))
  }
  sgn <- if (identical(direction, "upper")) 1 else -1
  x <- sgn * values
  u <- as.numeric(stats::quantile(x, probs = u_prob, names = FALSE, type = 7L))
  n_exc <- sum(x > u)
  if (n_exc < 15L) {
    return(out(NA_real_, "too_few_exceedances"))
  }
  zeta_u <- n_exc / n
  if (share >= zeta_u) {
    return(out(NA_real_, "share_above_threshold"))
  }
  fit <- ref_gpd_fit(x, u)
  level <- ref_gpd_level(u, zeta_u, fit$shape, fit$scale, share)
  out(sgn * level, "ok")
}
