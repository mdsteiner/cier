# Independent reference for the two-component normal-mixture crossover -- the rule
# cier ships as `cier_cutoff("mixture")`. Sources: Dempster, Laird & Rubin (1977)
# for the EM recursion; McLachlan & Peel (2000), *Finite Mixture Models*, for the
# Bayes boundary of a two-component univariate normal mixture.
#
# Independence, in the two places the kernel can be wrong:
#   * THE FIT. `ref_mixture_em()` runs the same recursion through a responsibility
#     MATRIX and stops on the largest relative parameter change rather than on the
#     log-likelihood, so it reaches the fixed point by a different numerical path.
#     A fixed point is a fixed point, so the two agree to tolerance, not to the bit.
#   * THE CUT. `ref_mixture_crossover()` never forms the quadratic the production
#     kernel solves in closed form. It bisects for the point where the posterior of
#     the high component is exactly 0.5, which is the DEFINITION of the crossover,
#     so an algebra slip in the quadratic (a dropped log-variance term, a swapped
#     mixing weight) shows up here and nowhere else.
#
# `ref_posterior_high()` is the property the cut has to satisfy and is worth
# asserting on its own: whatever the production kernel returns, the posterior of
# the suspicious component there must be 0.5.

# Posterior probability that x came from the high component.
ref_posterior_high <- function(x, mu_low, mu_high, sigma_low, sigma_high, pi_low) {
  d_low <- pi_low * stats::dnorm(x, mu_low, sigma_low)
  d_high <- (1 - pi_low) * stats::dnorm(x, mu_high, sigma_high)
  d_high / (d_low + d_high)
}

# EM through a responsibility matrix; stops on the relative parameter change.
# `pi_low` is the initial weight on the low component, matching the kernel's
# median / maximum / half-sd start.
ref_mixture_em <- function(x, pi_low = 0.8, max_iter = 5000L, tol = 1e-12) {
  sd_floor <- sqrt(.Machine$double.eps)
  p <- c(pi_low, stats::median(x), max(x), max(stats::sd(x) / 2, sd_floor),
         max(stats::sd(x) / 2, sd_floor))
  names(p) <- c("pi_low", "mu_low", "mu_high", "sigma_low", "sigma_high")
  for (it in seq_len(max_iter)) {
    dens <- cbind(p[["pi_low"]] * stats::dnorm(x, p[["mu_low"]],
                                               max(p[["sigma_low"]], sd_floor)),
                  (1 - p[["pi_low"]]) * stats::dnorm(x, p[["mu_high"]],
                                                     max(p[["sigma_high"]], sd_floor)))
    total <- rowSums(dens)
    total[total <= 0] <- .Machine$double.xmin
    tau <- dens / total
    w <- colSums(tau)
    if (any(w <= 0)) break
    new <- c(w[[1L]] / length(x),
             sum(tau[, 1L] * x) / w[[1L]], sum(tau[, 2L] * x) / w[[2L]], NA, NA)
    new[[4L]] <- sqrt(sum(tau[, 1L] * (x - new[[2L]])^2) / w[[1L]])
    new[[5L]] <- sqrt(sum(tau[, 2L] * (x - new[[3L]])^2) / w[[2L]])
    names(new) <- names(p)
    step <- max(abs(new - p) / pmax(abs(p), 1e-8))
    p <- new
    if (step <= tol) break
  }
  # Component labels are arbitrary; order so `low` holds the smaller mean.
  if (p[["mu_low"]] > p[["mu_high"]]) {
    p <- c(pi_low = 1 - p[["pi_low"]], mu_low = p[["mu_high"]],
           mu_high = p[["mu_low"]], sigma_low = p[["sigma_high"]],
           sigma_high = p[["sigma_low"]])
  }
  p[["sigma_low"]] <- max(p[["sigma_low"]], sd_floor)
  p[["sigma_high"]] <- max(p[["sigma_high"]], sd_floor)
  as.list(p)
}

# The posterior-0.5 crossover between the two fitted means, found by bisection.
# NA when the posterior does not cross 0.5 anywhere between them -- one component
# contains the other, so there is no bulk-to-tail boundary.
ref_mixture_crossover <- function(fit, direction = c("upper", "lower"),
                                  n_scan = 20001L) {
  direction <- match.arg(direction)
  lo <- min(fit$mu_low, fit$mu_high)
  hi <- max(fit$mu_low, fit$mu_high)
  if (!is.finite(lo) || !is.finite(hi) || lo == hi) {
    return(NA_real_)
  }
  grid <- seq(lo, hi, length.out = n_scan)
  f <- function(x) {
    ref_posterior_high(x, fit$mu_low, fit$mu_high, fit$sigma_low, fit$sigma_high,
                       fit$pi_low) - 0.5
  }
  y <- f(grid)
  # Every sign change on the scan is a crossover; with two, keep the one nearest
  # the component the direction points at.
  at <- which(y[-n_scan] * y[-1L] <= 0 & y[-n_scan] != y[-1L])
  if (length(at) == 0L) {
    return(NA_real_)
  }
  roots <- vapply(at, function(i) {
    stats::uniroot(f, c(grid[[i]], grid[[i + 1L]]), tol = .Machine$double.eps)$root
  }, numeric(1L))
  target <- if (identical(direction, "upper")) fit$mu_high else fit$mu_low
  roots[[which.min(abs(roots - target))]]
}
