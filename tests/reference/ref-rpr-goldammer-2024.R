# Independent reference for resampled personal reliability (RPR), Goldammer et al. (2024,
# Behavior Research Methods, 56(8), 8831-8851), as computed in their simulation code: random
# halves balanced within each scale and shared by all persons, half means, correlation across
# scales, Spearman-Brown correction clipped to [-1, 1], mean over the splits. The value is not
# negated: low = inconsistent.
#
# Defined for cier: a scale counts in a split if both halves have an answer; a split with
# fewer than 3 such scales is dropped, because with two the correlation is always 1 or -1. A
# correlation of exactly -1 gives -1, the limit; the original code divides by zero there and
# drops the split.
#
# answers: reverse-scored answers of one person to the items of one block, NA if missing.
# scale: scale of each of these items. rank: items x splits; the ceiling(k / 2) items of a scale
# with the lowest ranks form its first half. Works person by person with mean() and cor().

ref_rpr_person <- function(answers, scale, rank) {
  per_split <- apply(rank, 2L, function(ranks) {
    halves <- vapply(unique(scale), function(s) {
      items <- which(scale == s)
      items <- items[order(ranks[items])]
      first <- items[seq_len(ceiling(length(items) / 2))]
      second <- setdiff(items, first)
      c(mean(answers[first], na.rm = TRUE), mean(answers[second], na.rm = TRUE))
    }, numeric(2L))
    halves <- halves[, colSums(is.nan(halves)) == 0L, drop = FALSE]
    # rounded, so that equal means of 2 and 3 items count as equal
    if (ncol(halves) < 3L || any(apply(round(halves, 10L), 1L, stats::sd) == 0)) {
      return(NA_real_)
    }
    r <- stats::cor(halves[1L, ], halves[2L, ])
    min(1, max(-1, 2 * r / (1 + r)))
  })
  if (all(is.na(per_split))) NA_real_ else mean(per_split, na.rm = TRUE)
}
