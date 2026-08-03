# The minimum-tail veto -- gate id "min_tail". Same shape as R/gate-dip.R: the pure
# kernel, and nothing else. See R/gate.R for the gate contract.
#
# Unlike the two shape gates this one reads a CANDIDATE CUTOFF as well as the scores, and
# asks whether the flag set that cutoff produces is worth acting on: is it big enough to
# be more than sampling noise, and does its innermost member stand clear of the bulk?
# Failing either is a veto -- `proceed = FALSE` -- and the gated path then cuts the
# percentile fallback instead.
#
# ITS THREE CONSTANTS HAVE NO LITERATURE BEHIND THEM. The study-side original says so in
# its own header ("study heuristics layered on top of the selector"), and cier neither
# hides them nor dresses them up: `min_count`, `min_prop` and `min_sep` are documented
# arguments of cier_gate(), the defaults below are the study's, and none of them controls
# an error rate. The robust-z scale they are measured in is Iglewicz & Hoaglin's (1993);
# the floors are not.
#
# `min_count` OR `min_prop`, never both: the count rule is what makes the gate sensible at
# n = 200 and the share rule what makes it sensible at n = 40,000, so a flag set clearing
# either is big enough.
#
# A cutoff that flags NOBODY therefore fails the size test -- the cost of gating, stated
# once in ?cier_gate. A cutoff that is non-finite by construction never reaches here;
# R/gate.R says why.

# Whether a candidate cutoff's flag set is large enough and separated enough to act on, or
# a status saying why the question cannot be put. Pure -- it validates nothing and raises
# no condition -- and returns list(proceed, diagnostics) with the same diagnostic keys on
# every path.
min_tail_veto <- function(values, cutoff, direction = cier_flag_directions()[[1L]],
                          min_count = 5L, min_prop = 0.005, min_sep = 3) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(proceed, status, n_flag = NA_integer_, prop_flag = NA_real_,
                     centre = NA_real_, scale = NA_real_, sep = NA_real_,
                     size_ok = NA, sep_ok = NA) {
    list(proceed = proceed,
         diagnostics = list(n_used = n_used, n_flag = n_flag, prop_flag = prop_flag,
                            median = centre, mad = scale, sep = sep,
                            min_count = min_count, min_prop = min_prop,
                            min_sep = min_sep, size_ok = size_ok, sep_ok = sep_ok,
                            status = status))
  }
  # No threshold to judge -- the selector abstained. Nothing to license.
  if (is.na(cutoff)) {
    return(result(FALSE, "no_candidate"))
  }
  # Built on the finite scores only, through the package's one comparator, so a missing or
  # infinite score is never counted as a flag. The INCLUSIVE side is deliberate and not a
  # `tie` the caller sets: the veto asks whether a tail EXISTS, and the inclusive count is
  # the larger of the two, so reading it strictly would veto on the comparator rather than
  # on the shape of the data.
  flagged <- flag_comparator(direction, "inclusive")$fn(finite, cutoff)
  n_flag <- sum(flagged)
  prop_flag <- if (n_used > 0L) n_flag / n_used else NA_real_
  # isTRUE() on the share term so an NA proportion (empty input) cannot leak into the
  # decision as an NA `proceed`.
  size_ok <- (n_flag >= min_count) || isTRUE(prop_flag >= min_prop)
  centre <- stats::median(finite)
  scale <- stats::mad(finite, center = centre, constant = 1.4826)
  # More than half the scores tied at one value (or none at all): the robust scale
  # collapses and separation has no units to be measured in.
  if (!is.finite(scale) || scale == 0) {
    return(result(FALSE, "degenerate_scale", n_flag = n_flag, prop_flag = prop_flag,
                  centre = centre, scale = scale, size_ok = size_ok, sep_ok = FALSE))
  }
  # The flagged point NEAREST the bulk -- the weakest link of the tail -- so `sep` is a
  # conservative lower bound on how far the flag set stands clear of the median.
  edge <- if (n_flag == 0L) {
    NA_real_
  } else if (identical(direction, "upper")) {
    min(finite[flagged])
  } else {
    max(finite[flagged])
  }
  sep <- abs(edge - centre) / scale
  sep_ok <- is.finite(sep) && sep >= min_sep
  result(size_ok && sep_ok, "ok", n_flag = n_flag, prop_flag = prop_flag,
         centre = centre, scale = scale, sep = sep, size_ok = size_ok, sep_ok = sep_ok)
}
