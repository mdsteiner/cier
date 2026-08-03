# Independent reference for the minimum-tail veto -- the gate cier ships as
# `cier_gate(stages = "min_tail")`.
#
# This gate has NO published source and the oracle says so rather than dressing
# one up: `min_count`, `min_prop` and `min_sep` are heuristics carried over from
# the study repo, whose own file header calls them "study heuristics layered on
# top of the selector". What IS citable is the scale they are measured in --
# Iglewicz & Hoaglin's (1993) modified Z, median absolute deviation scaled by
# 1.4826 -- and that is re-derived here from the order statistics rather than
# taken from `stats::mad()` or from the production kernel (min_tail_veto in
# R/gate-min-tail.R).
#
# Definition:
#   1. Drop the non-finite scores. A missing candidate cutoff (the selector
#      abstained) leaves nothing to judge.
#   2. Flag set: scores at or beyond the candidate cutoff, on the index's tail.
#      The INCLUSIVE comparator, deliberately -- the veto asks whether a tail
#      exists at all, and reading it strictly would veto on the comparator
#      rather than on the shape of the data.
#   3. size_ok: at least `min_count` flagged OR at least a `min_prop` share of
#      them. Count OR share, so the rule bites at both n = 200 and n = 40,000.
#   4. m = median; MAD = 1.4826 x median(|x - m|). A zero MAD leaves separation
#      undefined.
#   5. sep = |edge - m| / MAD, where `edge` is the flagged score NEAREST the
#      median -- the weakest link of the tail, so `sep` is a lower bound.
#      sep_ok: sep >= min_sep.
#   6. proceed = size_ok AND sep_ok.
#
# `proceed = FALSE` is a verdict on the data, never an abstention: this gate
# needs no engine, so it always reaches one.

# Median from the sorted order statistics, matching stats::median()'s even-n
# convention (the mean of the two middle values), which is what the kernel's MAD
# is built on.
ref_gate_median <- function(x) {
  sorted <- sort(x)
  n <- length(sorted)
  if (n %% 2L == 1L) {
    sorted[[(n + 1L) %/% 2L]]
  } else {
    mean(sorted[n %/% 2L + 0L:1L])
  }
}

ref_min_tail <- function(values, cutoff, direction = c("upper", "lower"),
                         min_count = 5L, min_prop = 0.005, min_sep = 3) {
  direction <- match.arg(direction)
  x <- values[is.finite(values)]
  n <- length(x)
  out <- function(proceed, status, n_flag = NA_integer_, sep = NA_real_,
                  size_ok = NA, sep_ok = NA) {
    list(proceed = proceed, n_used = n, n_flag = n_flag, sep = sep,
         size_ok = size_ok, sep_ok = sep_ok, status = status)
  }
  if (is.na(cutoff)) {
    return(out(FALSE, "no_candidate"))
  }
  flagged <- if (identical(direction, "upper")) x >= cutoff else x <= cutoff
  n_flag <- sum(flagged)
  size_ok <- n_flag >= min_count ||
    (n > 0L && n_flag / n >= min_prop)
  if (n == 0L) {
    return(out(FALSE, "degenerate_scale", n_flag = n_flag, size_ok = size_ok,
               sep_ok = FALSE))
  }
  centre <- ref_gate_median(x)
  scale <- 1.4826 * ref_gate_median(abs(x - centre))
  if (scale == 0) {
    return(out(FALSE, "degenerate_scale", n_flag = n_flag, size_ok = size_ok,
               sep_ok = FALSE))
  }
  edge <- if (n_flag == 0L) {
    NA_real_
  } else if (identical(direction, "upper")) {
    min(x[flagged])
  } else {
    max(x[flagged])
  }
  sep <- abs(edge - centre) / scale
  sep_ok <- is.finite(sep) && sep >= min_sep
  out(size_ok && sep_ok, "ok", n_flag = n_flag, sep = sep, size_ok = size_ok,
      sep_ok = sep_ok)
}
