# Independent reference for the two-against-one-component BIC gate cier ships as
# `cier_gate(stages = "bic")` -- Schwarz, G. (1978), *Estimating the dimension of
# a model*, Ann. Statist. 6(2):461-464, applied to the univariate Gaussian
# mixture of Fraley & Raftery (2002) as implemented by mclust (Scrucca et al.
# 2016).
#
# TRUST MODEL, TWO LAYERS -- the same shape as ref-gpd-coles-2001.R.
#
#   * `ref_bic_gate()` is the half cier owns: which scores are dropped, the
#     n >= 10 floor, the constant-score and constant-subsample guards, that they
#     all run BEFORE the engine is asked for, the "best BIC within each
#     component count" reduction, `proceed = bic2 > bic1`, and the FALSE-vs-NA
#     distinction between "no licence" and "not evaluated". It shares no code
#     with the kernel and takes the BIC pair from a `fit_fn` the caller
#     supplies, so the test drives it with the engine's own BIC matrix and pins
#     the kernel at tolerance 0. Like the gate, it reads only how many
#     components win -- never which tail the second one is on, which is a
#     question for the selector the gate licenses.
#
#   * `ref_mixture_bic()` is an independent fit of the same two models, by EM
#     written out from the density here, scored with Schwarz's criterion in
#     mclust's sign convention (higher is better):
#
#         BIC = 2 loglik - npar log(n)
#
#     with npar = 2 for one component (mean, variance) and 4 or 5 for two (two
#     means, one or two variances, one mixing weight). Two EM runs from
#     different starts agree on a verdict, not to the digit -- a mixture
#     likelihood is multimodal and both optimisers stop where they stop -- so
#     the test asserts the two reach the SAME licence on constructed samples,
#     which is what rules out a gate comparing the wrong pair or reading BIC
#     with the sign flipped.

# One EM sweep set for a `g`-component univariate normal mixture, from a
# deterministic quantile-based start (so the oracle needs no RNG at all, unlike
# mclust's own subsample initialisation). Returns the maximised log-likelihood.
ref_mixture_loglik <- function(x, g, equal_variance, max_iter = 500L,
                               tol = 1e-10) {
  n <- length(x)
  floor_sd <- sqrt(.Machine$double.eps)
  if (g == 1L) {
    sd_hat <- max(sqrt(sum((x - mean(x))^2) / n), floor_sd)
    return(sum(stats::dnorm(x, mean(x), sd_hat, log = TRUE)))
  }
  mu <- as.numeric(stats::quantile(x, c(0.25, 0.75), names = FALSE))
  sigma <- rep(max(stats::sd(x) / 2, floor_sd), 2L)
  weight <- c(0.5, 0.5)
  loglik <- -Inf
  for (i in seq_len(max_iter)) {
    dens <- cbind(weight[[1L]] * stats::dnorm(x, mu[[1L]], sigma[[1L]]),
                  weight[[2L]] * stats::dnorm(x, mu[[2L]], sigma[[2L]]))
    total <- rowSums(dens)
    total[total <= 0] <- .Machine$double.xmin
    new_loglik <- sum(log(total))
    if (!is.finite(new_loglik)) break
    tau <- dens / total
    mass <- colSums(tau)
    if (any(mass <= 0)) break
    weight <- mass / n
    mu <- colSums(tau * x) / mass
    resid <- cbind((x - mu[[1L]])^2, (x - mu[[2L]])^2)
    sigma <- if (equal_variance) {
      rep(max(sqrt(sum(tau * resid) / n), floor_sd), 2L)
    } else {
      pmax(sqrt(colSums(tau * resid) / mass), floor_sd)
    }
    if (is.finite(loglik) && abs(new_loglik - loglik) <= tol * (abs(loglik) + tol)) {
      loglik <- new_loglik
      break
    }
    loglik <- new_loglik
  }
  loglik
}

# Best BIC at one and at two components, in mclust's "higher is better" sign.
ref_mixture_bic <- function(x) {
  n <- length(x)
  bic <- function(loglik, npar) 2 * loglik - npar * log(n)
  list(one = bic(ref_mixture_loglik(x, 1L, TRUE), 2L),
       two = max(bic(ref_mixture_loglik(x, 2L, TRUE), 4L),
                 bic(ref_mixture_loglik(x, 2L, FALSE), 5L)))
}

# `fit_fn(x)` returns list(one, two) -- the best BIC at each component count --
# and is the engine seam, never called on a path the guards settle.
ref_bic_gate <- function(values, seed = NULL, max_n = Inf, fit_fn = NULL) {
  x <- values[is.finite(values)]
  n <- length(x)
  out <- function(proceed, status, one = NA_real_, two = NA_real_) {
    list(proceed = proceed, n_used = n, bic1 = one, bic2 = two, status = status)
  }
  if (n < 10L) {
    return(out(FALSE, "too_few_scores"))
  }
  if (min(x) == max(x)) {
    return(out(FALSE, "constant_scores"))
  }
  fit_values <- x
  if (is.finite(max_n) && n > max_n) {
    if (!is.null(seed)) set.seed(seed)
    fit_values <- x[sort(sample.int(n, as.integer(max_n)))]
    if (min(fit_values) == max(fit_values)) {
      return(out(FALSE, "constant_subsample"))
    }
  }
  if (is.null(fit_fn)) {
    return(out(NA, "engine_unavailable"))
  }
  fit <- fit_fn(fit_values)
  if (!is.finite(fit$one) || !is.finite(fit$two)) {
    return(out(FALSE, "no_two_component_fit", one = fit$one, two = fit$two))
  }
  out(fit$two > fit$one, if (fit$two > fit$one) "ok" else "no_separation",
      one = fit$one, two = fit$two)
}
