# Independent reference for the subsampling-stability gate cier ships as
# `cier_gate(stages = "stability")` -- Hennig, C. (2007), *Cluster-wise
# assessment of cluster stability*, CSDA 52(1):258-271, whose Jaccard criterion
# this applies to a threshold's flag set instead of to a cluster; draws are
# subsamples without replacement (Politis, Romano & Wolf 1999, *Subsampling*).
#
# This oracle re-derives the Jaccard from SET ALGEBRA on respondent indices --
# `length(intersect(a, b)) / length(union(a, b))` -- rather than from the
# kernel's counting identity |A n B| / (|A| + |B| - |A n B|), which is the whole
# of the arithmetic the kernel owns and the one place an off-by-one hides. It
# calls nothing from R/gate-stability.R.
#
# Definition:
#   1. Drop the non-finite scores. Fewer than 20 leaves subsamples most
#      selectors cannot fit, so the Jaccards would measure their abstention rate
#      rather than the cut's stability.
#   2. A = the respondents the full-sample cutoff flags. No cutoff, or an empty
#      A, leaves nothing to reproduce.
#   3. For each of B draws: take m = floor(frac * n) respondents without
#      replacement, re-cut on them, map the resulting threshold back onto the
#      FULL sample to get B_b, and score |A n B_b| / |A u B_b|. A draw that
#      abstains, or whose threshold flags nobody, scores 0.
#   4. proceed = mean Jaccard >= min_jaccard.
#
# THE DRAWS ARE REPRODUCED, NOT RE-INVENTED. Determinism is the one thing an
# oracle cannot check independently: it seeds the same way and draws in the same
# order (draw, then cut), so `cutoff_fun` must not itself use the RNG for the
# two to line up. What the oracle checks is the arithmetic downstream of the
# draws, which is where the kernel's content is.

ref_stability <- function(values, cutoff_fun, direction = c("upper", "lower"),
                          tie = c("inclusive", "strict"), B = 200L, frac = 0.5,
                          min_jaccard = 0.7, seed = NULL) {
  direction <- match.arg(direction)
  tie <- match.arg(tie)
  x <- values[is.finite(values)]
  n <- length(x)
  out <- function(proceed, status, mean_jaccard = NA_real_, n_flag = NA_integer_) {
    list(proceed = proceed, n_used = n, mean_jaccard = mean_jaccard,
         n_flag = n_flag, status = status)
  }
  if (n < 20L) {
    return(out(FALSE, "too_few_scores"))
  }
  beyond <- function(v, thr) {
    if (identical(direction, "upper")) {
      if (identical(tie, "strict")) v > thr else v >= thr
    } else {
      if (identical(tie, "strict")) v < thr else v <= thr
    }
  }
  full <- cutoff_fun(x, direction)
  if (is.na(full)) {
    return(out(FALSE, "no_cutoff"))
  }
  a <- which(beyond(x, full))
  if (length(a) == 0L) {
    return(out(FALSE, "no_flags", n_flag = 0L))
  }
  m <- floor(frac * n)
  if (m < 1L) {
    return(out(FALSE, "degenerate_subsample", n_flag = length(a)))
  }
  jaccards <- numeric(B)
  if (!is.null(seed)) set.seed(seed)
  for (b in seq_len(B)) {
    idx <- sample.int(n, size = m, replace = FALSE)
    thr <- cutoff_fun(x[idx], direction)
    bset <- if (is.na(thr)) integer(0) else which(beyond(x, thr))
    jaccards[[b]] <- if (length(bset) == 0L) {
      0
    } else {
      length(intersect(a, bset)) / length(union(a, bset))
    }
  }
  mean_jaccard <- mean(jaccards)
  out(mean_jaccard >= min_jaccard, "ok", mean_jaccard = mean_jaccard,
      n_flag = length(a))
}
