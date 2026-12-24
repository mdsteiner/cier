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
# answers: persons x items, reverse-scored, NA if missing. in_block: persons x items, whether an
# item belongs to the person's block. scale: scale of each item. rank: items x splits; the
# ceiling(k / 2) of a person's k items of a scale with the lowest ranks form its first half.
# All persons at once, with matrices of persons x scales instead of cor().

ref_rpr <- function(answers, in_block, scale, rank) {
  per_split <- apply(rank, 2L, function(ranks) {
    halves <- lapply(unique(scale), function(s) {
      items <- which(scale == s)
      member <- in_block[, items, drop = FALSE]
      # place of each item among the person's items of this scale
      place <- 1 + member %*% outer(ranks[items], ranks[items], `<`)
      in_first <- place <= ceiling(rowSums(member) / 2)
      half_mean <- function(use) {
        rowMeans(replace(answers[, items, drop = FALSE], !(member & use), NA), na.rm = TRUE)
      }
      list(half_mean(in_first), half_mean(!in_first))
    })
    first <- matrix(vapply(halves, `[[`, numeric(nrow(answers)), 1L), nrow(answers))
    second <- matrix(vapply(halves, `[[`, numeric(nrow(answers)), 2L), nrow(answers))
    unusable <- is.nan(first) | is.nan(second)
    first[unusable] <- second[unusable] <- NA
    # rounded, so that equal means of 2 and 3 items count as equal
    constant <- function(half) {
      half <- as.data.frame(round(half, 10L))
      do.call(pmax, c(half, na.rm = TRUE)) == do.call(pmin, c(half, na.rm = TRUE))
    }
    a <- first - rowMeans(first, na.rm = TRUE)
    b <- second - rowMeans(second, na.rm = TRUE)
    r <- rowSums(a * b, na.rm = TRUE) /
      sqrt(rowSums(a^2, na.rm = TRUE) * rowSums(b^2, na.rm = TRUE))
    # rounding errors beyond -1 would turn into 1
    r <- pmin(1, pmax(-1, r))
    corrected <- pmin(1, pmax(-1, 2 * r / (1 + r)))
    replace(corrected, rowSums(!unusable) < 3L | constant(first) | constant(second), NA)
  })
  value <- rowMeans(matrix(per_split, nrow(answers)), na.rm = TRUE)
  replace(value, is.nan(value), NA)
}
