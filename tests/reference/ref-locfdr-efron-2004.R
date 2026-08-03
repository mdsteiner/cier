# Independent reference for the local false-discovery rate of Efron, B. (2004),
# *Large-scale simultaneous hypothesis testing: The choice of a null hypothesis*,
# JASA 99(465):96-104 -- the rule cier ships as `cier_cutoff("locfdr")`.
#
# This oracle calls NOTHING from the locfdr package. It builds the local fdr from
# the definition:
#
#     fdr(z) = p0 * f0(z) / f(z)
#
# with f the marginal density of the z scores, estimated by Efron's own device --
# bin the z's, regress the bin counts on a natural-spline basis by Poisson
# regression, read the fitted counts back as a density -- and f0 the null
# density. It then applies the cier selection rule on top: restrict to the
# suspicious side of the null centre, keep the scores whose fdr is at or below
# the level, and take the innermost of them in ORIGINAL score units.
#
# TRUST MODEL, TWO LAYERS -- the same shape as
# ref-adjbox-hubert-vandervieren-2008.R, and for the same reason: one half of
# this rule is cier's and one half is the engine's.
#
#   * `ref_locfdr_select()` is the half cier owns -- the robust-z map, the
#     one-sided restriction, the fdr threshold, and the map back to original
#     units. It shares no code with the kernel, so the test drives it with the
#     ENGINE's own fdr vector and pins the kernel's cutoff at tolerance 0. Every
#     decision cier makes is in there.
#   * `ref_locfdr_cutoff()` is the whole rule under the THEORETICAL null
#     (f0 = the standard normal density, p0 = 1), which is Efron's other
#     documented choice and needs no null estimation. The deployed rule uses the
#     EMPIRICAL null (nulltype = 1), whose maximum-likelihood fit over the
#     central portion of the z's this oracle deliberately does not reproduce --
#     re-deriving an engine's internal discretisation is not an independent
#     check of it. The two therefore agree in behaviour rather than to the digit:
#     the test asserts they cut the same tail and pick out largely the same
#     respondents, which is what rules out the ways the kernel could be wrong
#     without being obviously wrong (a tail-area FDR instead of a local one, the
#     wrong side of the null, a threshold read in z units instead of score
#     units). The two do not order: the empirical null estimates p0 < 1 on a
#     contaminated sample, which scales every local fdr down and can put its cut
#     BELOW the theoretical-null one even though its fitted null is wider. The
#     check is therefore the overlap of the two flag sets, not their order.

# Efron's marginal density: bin the z's, Poisson-regress the counts on a natural
# spline in the bin midpoints, and read the fitted counts back as a density.
# `df = 7` and 120 bins are Efron's defaults.
ref_locfdr_marginal <- function(z, nbins = 120L, df = 7L) {
  breaks <- seq(min(z), max(z), length.out = nbins + 1L)
  mids <- (breaks[-1L] + breaks[-(nbins + 1L)]) / 2
  width <- breaks[[2L]] - breaks[[1L]]
  counts <- tabulate(findInterval(z, breaks, rightmost.closed = TRUE,
                                  all.inside = TRUE), nbins = nbins)
  basis <- splines::ns(mids, df = df)
  fit <- stats::glm(counts ~ basis, family = stats::poisson())
  dens <- stats::fitted(fit) / (length(z) * width)
  # The density at each observation is the density of the bin it falls in.
  bin <- findInterval(z, breaks, rightmost.closed = TRUE, all.inside = TRUE)
  dens[bin]
}

# fdr(z) = p0 f0(z) / f(z) under the theoretical null, capped at 1.
ref_locfdr_fdr <- function(z, p0 = 1) {
  pmin(1, p0 * stats::dnorm(z) / ref_locfdr_marginal(z))
}

# The half cier owns: given the scores, their fdr and the estimated null centre
# in z units, the cutoff in ORIGINAL score units. `z` is passed in so the caller
# can hand over the same transform the kernel used.
ref_locfdr_select <- function(values, z, fdr, null_mean, alpha,
                              direction = c("upper", "lower")) {
  direction <- match.arg(direction)
  upper <- identical(direction, "upper")
  side <- if (upper) z > null_mean else z < null_mean
  selected <- side & is.finite(fdr) & fdr <= alpha
  if (!any(selected)) {
    return(list(value = NA_real_, status = "no_separation", n_selected = 0L))
  }
  value <- if (upper) min(values[selected]) else max(values[selected])
  list(value = value, status = "ok", n_selected = sum(selected))
}

# The robust-z map the rule is run on: median centre, 1.4826-scaled MAD spread.
# Monotone increasing, so it reorders nobody.
ref_locfdr_z <- function(values) {
  centre <- stats::median(values)
  (values - centre) / stats::mad(values, center = centre, constant = 1.4826)
}

# The whole rule end to end under the THEORETICAL null (see the trust model).
ref_locfdr_cutoff <- function(values, direction = c("upper", "lower"),
                              alpha = 0.2, min_n = 200L) {
  direction <- match.arg(direction)
  values <- as.numeric(values[is.finite(values)])
  n <- length(values)
  if (n < min_n) {
    return(list(value = NA_real_, status = "too_few_scores", n_selected = 0L))
  }
  if (min(values) == max(values)) {
    return(list(value = NA_real_, status = "constant_scores", n_selected = 0L))
  }
  z <- ref_locfdr_z(values)
  if (!all(is.finite(z))) {
    return(list(value = NA_real_, status = "zero_scale", n_selected = 0L))
  }
  # The theoretical null is centred at 0 by construction.
  ref_locfdr_select(values, z, ref_locfdr_fdr(z), 0, alpha, direction)
}
