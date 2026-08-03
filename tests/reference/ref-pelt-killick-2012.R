# Independent reference for the changepoint cut of Killick, R., Fearnhead, P. &
# Eckley, I. A. (2012), *Optimal detection of changepoints with a linear
# computational cost*, JASA 107(500):1590-1598 -- the rule cier ships as
# `cier_cutoff("pelt")`.
#
# This oracle calls NOTHING from the changepoint package. It solves the paper's
# own objective (eq. 1),
#
#     min over segmentations of   sum_i C(y_{tau_i + 1 : tau_i+1})  +  beta * m
#
# by plain OPTIMAL PARTITIONING -- the unpruned O(n^2) dynamic program PELT is a
# pruned version of. PELT is exact whenever its pruning inequality holds, so on
# those penalties the two must agree exactly; where they do not, the unpruned
# program is the one that is right, because it searches everything.
#
# The cost is the normal mean-change cost at unit variance, C(seg) = sum of
# squared deviations from the segment mean, and the penalties are the standard
# information criteria for a one-parameter mean change:
#
#     "SIC" / "BIC"  beta = 2 log(n),  plain cost
#     "MBIC"         beta = 3 log(n),  cost + log(segment length)
#
# The MBIC segment-length term is Zhang & Siegmund (2007).
#
# DOMAIN, and a finding worth recording. Under SIC / BIC this oracle reproduces
# the deployed segmentation EXACTLY (checked on 20 of 20 random samples in the
# test file). Under MBIC it does not, and the disagreement is not the oracle's:
# the log(segment length) term breaks the inequality PELT's pruning step relies
# on, so the pruned search is no longer guaranteed to find the minimum. On 2 of
# 20 right-skewed samples of n = 220 the deployed segmentation scores STRICTLY
# WORSE on its own objective than this oracle's. The MBIC check is therefore an
# inequality (the engine can never beat the exact optimum) rather than an
# identity, and the exact-identity check runs at SIC.
#
# Use at n <= ~600: the dynamic program is O(n^2) in segment-cost evaluations.

# Cost of y[i:j]: squared deviations from the segment mean, from the cumulative
# sums, plus the MBIC segment-length term when asked for.
ref_pelt_cost <- function(cs, cs2, i, j, mbic) {
  m <- j - i + 1
  s1 <- cs[[j + 1L]] - cs[[i]]
  s2 <- cs2[[j + 1L]] - cs2[[i]]
  value <- s2 - s1 * s1 / m
  if (mbic) value + log(m) else value
}

# The penalised objective of one segmentation, for the inequality check.
ref_pelt_objective <- function(y, cpts, beta, mbic) {
  bounds <- c(0L, cpts, length(y))
  total <- beta * (length(bounds) - 1L)
  for (i in seq_len(length(bounds) - 1L)) {
    seg <- y[(bounds[[i]] + 1L):bounds[[i + 1L]]]
    total <- total + sum((seg - mean(seg))^2)
    if (mbic) total <- total + log(length(seg))
  }
  total
}

# beta and the MBIC flag for a penalty name, at sample size n.
# The criteria all carry the same one-parameter mean change, so they differ only in what
# one changepoint costs: 2 log(n) for SIC / BIC, 3 log(n) plus the segment-length term for
# MBIC, 2 x 2 for AIC and 2 log(log(n)) x 2 for Hannan-Quinn. Kept exhaustive over
# cier_cutoff_penalties() so the oracle covers everything the package offers.
ref_pelt_penalty <- function(penalty, n) {
  switch(
    penalty,
    SIC = list(beta = 2 * log(n), mbic = FALSE),
    BIC = list(beta = 2 * log(n), mbic = FALSE),
    MBIC = list(beta = 3 * log(n), mbic = TRUE),
    AIC = list(beta = 2 * 2, mbic = FALSE),
    `Hannan-Quinn` = list(beta = 2 * 2 * log(log(n)), mbic = FALSE),
    stop("ref_pelt: no penalty rule for ", penalty)
  )
}

# Optimal partitioning: the exact minimiser of the objective above, subject to
# every segment holding at least `minseglen` points. Returns the interior
# changepoints (the last index of each segment but the final one).
ref_pelt_partition <- function(y, beta, minseglen = 5L, mbic = FALSE) {
  n <- length(y)
  cs <- c(0, cumsum(y))
  cs2 <- c(0, cumsum(y * y))
  best <- rep(Inf, n + 1L)
  best[[1L]] <- -beta                    # F(0) = -beta, the paper's convention
  path <- vector("list", n + 1L)
  path[[1L]] <- integer(0)
  for (j in seq(minseglen, n)) {
    lowest <- Inf
    taken <- NA_integer_
    # Candidate last changepoints: 0 (one segment so far), or any t leaving both
    # a feasible prefix and a final segment of at least `minseglen`.
    for (t in c(0L, seq_len(max(0L, j - minseglen)))) {
      if (t > 0L && t < minseglen) next
      if (!is.finite(best[[t + 1L]])) next
      value <- best[[t + 1L]] + ref_pelt_cost(cs, cs2, t + 1L, j, mbic) + beta
      if (value < lowest) {
        lowest <- value
        taken <- t
      }
    }
    best[[j + 1L]] <- lowest
    if (!is.na(taken)) path[[j + 1L]] <- c(path[[taken + 1L]], taken)
  }
  list(cpts = setdiff(path[[n + 1L]], 0L), objective = best[[n + 1L]])
}

# The whole rule, end to end, in the study contract (value / status). The scores
# are standardised before segmenting -- the cost above is written at unit
# variance -- and the cut is read back off the unstandardised curve.
ref_pelt_cutoff <- function(values, direction = c("upper", "lower"),
                            penalty = "MBIC", minseglen = 5L) {
  direction <- match.arg(direction)
  sorted <- sort(as.numeric(values[is.finite(values)]))
  n <- length(sorted)
  out <- function(value, status) list(value = value, status = status)
  if (n < 2L * minseglen) {
    return(out(NA_real_, "too_few_scores"))
  }
  if (sorted[[1L]] == sorted[[n]]) {
    return(out(NA_real_, "constant_scores"))
  }
  spread <- stats::sd(sorted)
  rule <- ref_pelt_penalty(penalty, n)
  fit <- ref_pelt_partition((sorted - mean(sorted)) / spread, rule$beta,
                            minseglen = minseglen, mbic = rule$mbic)
  if (length(fit$cpts) == 0L) {
    return(out(NA_real_, "no_changepoint"))
  }
  value <- if (identical(direction, "upper")) {
    sorted[[max(fit$cpts) + 1L]]
  } else {
    sorted[[min(fit$cpts)]]
  }
  out(value, "ok")
}
