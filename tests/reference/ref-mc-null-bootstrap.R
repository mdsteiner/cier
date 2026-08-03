# Reference oracle for the Monte-Carlo-null selector (selector id "mc_null"), consumed by
# tests/testthat/test-cutoff-mc-null.R.
#
# There is no paper to transcribe here: the rule is a bagged tail quantile of a simulated
# null (Davison & Hinkley 1997 for the bootstrap; Niessen, Meijer & Tendeiro 2016 for the
# simulated-null cutoff in C/IER screening). So the oracle is the DEFINITION written the
# slow, obvious way -- one resample at a time through sample(), quantile() on each, median
# of the lot -- against a production kernel that draws a whole chunk of resamples into one
# matrix and reads the quantiles off its columns.
#
# That makes it a real cross-check rather than a restatement: the chunked path has to
# reproduce this vector-at-a-time draw ORDER exactly, which is what pins the seeded cutoff
# reported in a paper. It never calls the production kernel.
#
# It has one half only: the cutoff. There is no flag-set oracle here because this selector
# introduces no comparator subtlety -- apply_flag() is pinned once, in test-cutoff.R.

# The bagged tail quantile of `null_scores`: for each of `breps` bootstrap resamples take
# the directional quantile (upper: 1 - alpha; lower: alpha), then their median. Type 7 is
# R's default quantile definition, which the production kernel also uses. Draws from the
# ambient RNG, so the caller seeds.
ref_mc_null_threshold <- function(null_scores, direction = "upper", alpha = 0.05,
                                  breps = 1000L) {
  finite <- null_scores[is.finite(null_scores)]
  m_null <- length(finite)
  if (m_null < 1L) {
    return(list(value = NA_real_, status = "no_null", m_null = m_null))
  }
  probs <- if (identical(direction, "upper")) 1 - alpha else alpha
  qs <- vapply(seq_len(breps), function(i) {
    # Resample by INDEX, not by value: sample(x, ...) on a length-1 numeric x >= 1 draws
    # from seq_len(x) instead of from x, so a pruned null leaving one score would silently
    # make the oracle sample an integer range. The production kernel documents sidestepping
    # the same trap; an oracle that walked into it would not be ground truth on that cell.
    resample <- finite[sample.int(m_null, m_null, replace = TRUE)]
    as.numeric(stats::quantile(resample, probs = probs, names = FALSE, type = 7L))
  }, numeric(1L))
  list(value = stats::median(qs), status = "ok", m_null = m_null)
}
