# Independent reference for the parametric bootstrap: simulation of careful persons, and
# decisions person by person. At person level a plain quantile per index, with alpha divided by
# the number of scored indices (Hong et al., 2020, Educational and Psychological Measurement,
# 80(2), 312-345, use one quantile per index). For blocks, the largest z value over blocks and
# indices, z from the first half of the simulated persons and the critical value from the second,
# with a randomised decision for persons exactly at it.
#
# Loops only. high: per index, TRUE if high values are suspicious.

# Consumes random numbers in the order in which cier_null() draws them.
ref_simulate <- function(responses, order, cor, n_sets) {
  n <- nrow(responses)
  n_sim <- n * n_sets
  latent <- matrix(stats::rnorm(n_sim * ncol(responses)), n_sim) %*% chol(cor)
  from <- if (anyNA(responses) || is.matrix(order)) {
    # persons sorted by gaps, then order, so that their row does not matter
    key <- apply(is.na(responses) + 0, 1L, paste, collapse = "")
    if (is.matrix(order)) key <- paste(key, apply(order, 1L, function(o) toString(sprintf("%03d", o))))
    base::order(key, method = "radix")[sample.int(n, n_sim, replace = TRUE)]
  }
  out <- matrix(NA_integer_, n_sim, ncol(responses))
  for (j in seq_len(ncol(responses))) {
    given <- responses[!is.na(responses[, j]), j]
    for (i in seq_len(n_sim)) {
      if (!is.null(from) && is.na(responses[from[i], j])) next
      # the lowest answer whose cumulative frequency exceeds that of the latent value
      for (answer in sort(unique(given))) {
        if (stats::pnorm(latent[i, j]) < mean(given <= answer) || answer == max(given)) break
      }
      out[i, j] <- answer
    }
  }
  lapply(seq_len(n_sets), function(k) {
    rows <- (k - 1) * n + 1:n
    list(responses = out[rows, ], order = if (is.matrix(order)) order[from[rows], ] else order)
  })
}

# observed, null: persons x indices.
ref_bootstrap_persons <- function(observed, null, high, alpha) {
  apply(observed, 1L, function(own) {
    m <- sum(!is.na(own))
    if (m == 0) return(NA)
    flagged <- FALSE
    for (k in which(!is.na(own))) {
      simulated <- null[!is.na(null[, k]), k]
      if (high[k]) {
        flagged <- flagged || own[k] > stats::quantile(simulated, 1 - alpha / m) + 1e-9
      } else {
        flagged <- flagged || own[k] < stats::quantile(simulated, alpha / m) - 1e-9
      }
    }
    flagged
  })
}

# observed, null: persons x blocks x indices. chance: a uniform number per person. Returns the
# flagged blocks and the rate in the second half of the simulated persons.
ref_bootstrap_blocks <- function(observed, null, high, alpha, chance) {
  half <- floor(dim(null)[1L] / 2)
  largest_z <- function(x, i, b) {
    z <- -Inf
    for (k in seq_along(high)) {
      reference <- null[seq_len(half), b, k]
      reference <- reference[!is.na(reference)]
      if (is.na(x[i, b, k]) || length(reference) == 0L || stats::sd(reference) < 1e-9) next
      distance <- (x[i, b, k] - mean(reference)) / stats::sd(reference)
      z <- max(z, if (high[k]) distance else -distance)
    }
    if (z == -Inf) NA else z
  }
  block_z <- function(x, rows) {
    t(vapply(rows, function(i) {
      vapply(seq_len(dim(x)[2L]), function(b) largest_z(x, i, b), 0)
    }, numeric(dim(x)[2L])))
  }
  simulated <- apply(block_z(null, (half + 1):dim(null)[1L]), 1L, function(z) {
    if (all(is.na(z))) NA else max(z, na.rm = TRUE)
  })
  simulated <- simulated[!is.na(simulated)]
  for (critical in sort(unique(round(simulated, 8L)))) {
    beyond <- mean(simulated > critical + 1e-7)
    if (beyond <= alpha + 1e-12) break
  }
  at <- mean(abs(simulated - critical) <= 1e-7)
  probability <- (alpha - beyond) / at
  z <- block_z(observed, seq_len(dim(observed)[1L]))
  flags <- z > critical + 1e-7 | (abs(z - critical) <= 1e-7 & chance < probability)
  list(flags = flags, null_rate = beyond + probability * at)
}
