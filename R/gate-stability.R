# Subsampling stability of a cutoff -- gate id "stability". Same shape as R/gate-dip.R:
# the pure kernel, and nothing else. See R/gate.R for the gate contract.
#
# The question is not "is a careless mode present" but "would this cut survive a different
# draw of the same respondents". Re-cut `B` subsamples of `frac` of the scores, map each
# subsample's threshold back onto the full sample, and compare its flag set with the
# full-sample one by the Jaccard coefficient (Hennig 2007, whose cluster-stability rule of
# thumb the 0.7 default follows). A high mean Jaccard means the same people are flagged
# however the sample is resampled; a low one means the flag set is an artefact of this
# particular sample, and the gated path cuts the percentile fallback instead.
#
# SUBSAMPLING, NOT BOOTSTRAPPING, which is why cier does not carry the study-side name.
# The draws are WITHOUT replacement (Politis, Romano & Wolf 1999). A bootstrap's duplicated
# points pile tie mass onto a threshold rule and would be read as stability that is really
# resampling artefact.
#
# GENERIC IN THE SELECTOR, and deliberately so: it takes `cutoff_fun(values, direction)`
# returning a THRESHOLD -- not a flag set, because only apply_flag() produces flags in this
# package, and a gate that produced its own would put a second copy of the abstention
# doctrine somewhere nobody looks. It is also the one gate with no shape assumption at all,
# so it wraps any selector cier can resolve from a score vector.
#
# It is OPT-IN (not in cier_gate()'s default stages): it refits the selector B times, so it
# costs B times the selector. `min_jaccard` has no literature behind it beyond Hennig's
# rule of thumb for a different object, and controls no error rate.

# Whether a cutoff reproduces under resampling, or a status saying why the question cannot
# be put. Pure -- it validates nothing and raises no condition -- and returns
# list(proceed, diagnostics) with the same diagnostic keys on every path. `cutoff` is the
# full-sample threshold when the caller already has it (the gated path does); left NULL it
# is taken from `cutoff_fun`. `tie` is the comparator the flag sets are built with, so the
# sets compared here are the ones the index will actually report.
stability_jaccard <- function(values, cutoff_fun,
                              direction = cier_flag_directions()[[1L]],
                              tie = cier_flag_ties()[[1L]], cutoff = NULL,
                              B = 200L, frac = 0.5, min_jaccard = 0.7, seed = NULL) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(proceed, status, mean_jaccard = NA_real_, cutoff_sd = NA_real_,
                     abstain_rate = NA_real_, n_flag = NA_integer_) {
    list(proceed = proceed,
         diagnostics = list(n_used = n_used, B = B, frac = frac,
                            min_jaccard = min_jaccard, mean_jaccard = mean_jaccard,
                            cutoff_sd = cutoff_sd, abstain_rate = abstain_rate,
                            n_flag = n_flag, status = status))
  }
  # Below twenty scores a `frac` subsample is too small for most selectors to fit at all,
  # so the Jaccards would measure the selectors' abstention rate rather than the cut's
  # stability.
  if (n_used < 20L) {
    return(result(FALSE, "too_few_scores"))
  }
  full <- if (is.null(cutoff)) cutoff_fun(finite, direction) else cutoff
  if (is.na(full)) {
    return(result(FALSE, "no_cutoff"))
  }
  compare <- flag_comparator(direction, tie)$fn
  flagged <- compare(finite, full)
  n_flag <- sum(flagged)
  # An empty flag set has nothing to reproduce, and every subsample that also flagged
  # nobody would score as agreement -- `proceed = TRUE` would then license a do-nothing
  # cut on the strength of its own emptiness.
  if (n_flag == 0L) {
    return(result(FALSE, "no_flags", n_flag = n_flag))
  }
  m <- floor(frac * n_used)
  if (m < 1L) {
    return(result(FALSE, "degenerate_subsample", n_flag = n_flag))
  }
  draw <- with_local_seed(seed, function() {
    cutoffs <- rep(NA_real_, B)
    jaccards <- numeric(B)
    # The full-sample flag set's own scores: a subsample's flag set intersected with it is
    # just how many of THESE clear the subsample threshold, so each draw costs O(n) for
    # the union term and O(n_flag) for the intersection rather than a fresh length-n
    # logical.
    flagged_values <- finite[flagged]
    for (b in seq_len(B)) {
      cut_b <- cutoff_fun(finite[sample.int(n_used, size = m, replace = FALSE)],
                          direction)
      cutoffs[[b]] <- cut_b
      size_b <- if (is.na(cut_b)) 0L else sum(compare(finite, cut_b))
      jaccards[[b]] <- if (size_b == 0L) {
        # Exactly one of the two sets is empty (the full one is not, guarded above), so
        # they share nothing: Jaccard 0. An abstaining subsample is the same answer.
        0
      } else {
        shared <- sum(compare(flagged_values, cut_b))
        shared / (n_flag + size_b - shared)
      }
    }
    list(cutoffs = cutoffs, jaccards = jaccards)
  })
  mean_jaccard <- mean(draw$jaccards)
  result(mean_jaccard >= min_jaccard, "ok", mean_jaccard = mean_jaccard,
         # sd() is NA without warning below two non-NA thresholds, which is exactly the
         # near-all-abstaining case.
         cutoff_sd = stats::sd(draw$cutoffs, na.rm = TRUE),
         abstain_rate = mean(is.na(draw$cutoffs)), n_flag = n_flag)
}
