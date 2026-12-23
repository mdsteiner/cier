# Independent reference for the comparison with random removal: the statistics computed one by
# one from the persons who are left, and the place of the observed change among those of the
# random removals (Hope, 1968, Journal of the Royal Statistical Society B, 30(3), 582-598: the
# outcome is the rank of the observed criterion in the set of it and the random ones).
#
# keyed: persons x items, reverse-scored. Missing answers: a scale score is the mean of the
# answers given; correlations and covariances from the persons with both values.

ref_statistics <- function(keyed, scales) {
  labels <- unique(scales)
  score <- sapply(labels, function(s) apply(keyed[, scales == s, drop = FALSE], 1, mean, na.rm = TRUE))
  out <- c(colMeans(score, na.rm = TRUE), apply(score, 2, stats::sd, na.rm = TRUE))
  for (b in seq_along(labels)[-1]) {
    for (a in seq_len(b - 1)) {
      out <- c(out, stats::cor(score[, a], score[, b], use = "pairwise.complete.obs"))
    }
  }
  for (s in labels[table(scales)[labels] > 1]) {
    covariances <- stats::cov(keyed[, scales == s], use = "pairwise.complete.obs")
    p <- ncol(covariances)
    out <- c(out, p / (p - 1) * (1 - sum(diag(covariances)) / sum(covariances)))
  }
  for (j in seq_along(scales)) {
    others <- setdiff(which(scales == scales[j]), j)
    if (length(others) == 0) next
    rest <- apply(keyed[, others, drop = FALSE], 1, mean, na.rm = TRUE)
    out <- c(out, stats::cor(keyed[, j], rest, use = "pairwise.complete.obs"))
  }
  unname(out)
}

# The 95% limit is the smallest random change that at least 95% of the random changes and the
# observed one together do not exceed, as if the observed one were the largest.
ref_rank <- function(change, random) {
  ranking <- rank(-c(abs(change), abs(random)), ties.method = "max")
  list(rank = ranking[1], random_95 = sort(abs(random))[.95 * (length(random) + 1)])
}
