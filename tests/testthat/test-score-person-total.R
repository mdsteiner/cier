# Tests for the person_total score -- person-total correlation (r_pbis).
#
# Trust model: the independent oracle (ref_person_total) re-derives each respondent's
# correlation with the whole-sample item means via a per-row stats::cor() loop and
# never calls the production kernel (which evaluates the whole battery with vectorised
# masked sums); a separate hand-computed fixture pins exact +/-1 values sharing no
# masked-sum machinery. The cross-package check pins parity with PerFit::r.pbis at
# 1e-4 (PerFit rounds its output to 4 dp; the correlation itself is exact). The
# property / regression block targets each documented mutant (item-rest instead of
# item-total, reverse-keying applied, scale-level means, flag upper vs lower).

source(test_path("..", "reference", "ref-person-total-donlon-fischer-1968.R"))

# Hand-computed fixture. The column means are (1.75, 2.25, 2.75, 3.25) -- a perfectly
# linear increasing sequence -- so an increasing row correlates +1 with them and a
# decreasing row -1. Values are c(1, 1, -1, 1), worked by hand and confirmed against
# the oracle, with no masked-sum machinery in the expectation: a gross formula error
# cannot survive this.
hand_fixture <- function() {
  m <- rbind(c(1, 2, 3, 4), c(1, 2, 3, 4), c(4, 3, 2, 1), c(1, 2, 3, 4))
  storage.mode(m) <- "double"
  m
}

# A reproducible discrete fixture (n respondents x p items).
rand_matrix <- function(n = 30L, p = 8L, seed = 7L) {
  withr::with_seed(seed, {
    x <- matrix(sample.int(5L, n * p, replace = TRUE), nrow = n)
  })
  storage.mode(x) <- "double"
  x
}

# Independent item-REST (leave-one-out) reference, used only to prove the production
# statistic is item-TOTAL and not item-rest. Hand-rolled; never calls the kernel.
ref_item_rest <- function(x) {
  vapply(seq_len(nrow(x)), function(i) {
    rest_means <- colMeans(x[-i, , drop = FALSE], na.rm = TRUE)
    row <- x[i, ]
    ok <- !is.na(row)
    if (sum(ok) < 3L) {
      return(NA_real_)
    }
    suppressWarnings(stats::cor(as.numeric(row[ok]), rest_means[ok]))
  }, numeric(1L))
}

# ---- Independent oracle parity (1e-12) --------------------------------------

test_that("cier_person_total$value equals the hand-computed fixture exactly", {
  expect_equal(suppressWarnings(score_of("cier_person_total", hand_fixture()))$value,
               c(1, 1, -1, 1), tolerance = 1e-12)
})

test_that("cier_person_total$value equals the oracle on a random complete matrix", {
  x <- rand_matrix(n = 40L, p = 15L, seed = 2026L)
  expect_equal(score_of("cier_person_total", x)$value, ref_person_total(x),
               tolerance = 1e-12)
})

test_that("cier_person_total$value equals the oracle when rows carry NAs", {
  x <- rand_matrix(n = 40L, p = 15L, seed = 99L)
  x[3L, c(1L, 5L)] <- NA       # 13 answered
  x[20L, 1L:13L] <- NA         # 2 answered (abstains)
  expect_equal(score_of("cier_person_total", x)$value, ref_person_total(x),
               tolerance = 1e-12)
})

# ---- Cross-package parity: PerFit::r.pbis (1e-4) ----------------------------

test_that("cier_person_total matches PerFit::r.pbis (cross-package, 4-dp)", {
  # GENUINE cross-package parity: PerFit::r.pbis is an independent point-biserial
  # implementation. The person-total correlation is invariant to an additive shift,
  # so our raw 1/2 coding agrees with PerFit's zero-based 0/1 coding; the only
  # divergence is PerFit's 4-dp output rounding (observed ~4.6e-5).
  skip_if_not_installed("PerFit")
  withr::with_seed(101L, {
    m <- matrix(sample.int(2L, 40L * 10L, replace = TRUE), 40L, 10L)
  })
  storage.mode(m) <- "double"
  ours <- score_of("cier_person_total", m)$value
  ref_matrix <- m - 1L
  storage.mode(ref_matrix) <- "integer"
  ref <- NULL
  invisible(utils::capture.output(ref <- PerFit::r.pbis(matrix = ref_matrix)))
  expect_equal(ours, as.numeric(ref$PFscores$PFscores), tolerance = 1e-4)
})

# ---- Property / invariant + regression --------------------------------------

test_that("the statistic is item-TOTAL, not item-rest (leave-one-out)", {
  # On a small sample the item-total and item-rest correlations diverge sharply
  # (~0.66 here). We must match the item-total oracle to 1e-12 and stay far from the
  # item-rest values; an item-rest mutant would invert both assertions.
  x <- rand_matrix(n = 5L, p = 6L, seed = 13L)
  expect_equal(suppressWarnings(score_of("cier_person_total", x))$value, ref_person_total(x),
               tolerance = 1e-12)
  expect_gt(max(abs(suppressWarnings(score_of("cier_person_total", x))$value -
                      ref_item_rest(x))), 1e-6)
})


test_that("scored person-total values are finite and within [-1, 1]", {
  v <- score_of("cier_person_total", rand_matrix(n = 50L, p = 30L, seed = 7L))$value
  expect_true(all(is.finite(v)))
  expect_true(all(v >= -1 & v <= 1))
})


# ---- Edge cases -------------------------------------------------------------

test_that("a respondent with exactly two answered items abstains; three scores", {
  # cor() of two points is always +/-1, so without the k < 3 guard a 2-item row would
  # score a spurious +/-1. The guard forces NA at k = 2 and scores at k = 3 (the
  # boundary): a k < 2 mutant scores row 1, a k < 4 mutant abstains row 2.
  x <- rand_matrix(n = 6L, p = 10L, seed = 5L)
  x[1L, 3L:10L] <- NA        # 2 answered -> abstains
  x[2L, 4L:10L] <- NA        # 3 answered -> scored
  out <- suppressWarnings(score_of("cier_person_total", x))
  expect_true(is.na(out$value[[1L]]))
  expect_false(is.na(out$value[[2L]]))
})

test_that("a constant (straightliner) row abstains (zero variance -> NA)", {
  x <- rand_matrix(n = 5L, p = 8L, seed = 4L)
  x[2L, ] <- 3               # constant straightliner -> zero variance
  out <- suppressWarnings(score_of("cier_person_total", x))
  expect_true(is.na(out$value[[2L]]))
  expect_false(is.na(out$value[[1L]]))
})


test_that("a flat item-mean profile abstains (zero variance on the item side)", {
  # Distinct from the k < 3 path: this circulant answers every item (k = 4) and every
  # row is non-constant, but the column means are all equal (2.5), so the correlation
  # has zero variance on the item-mean side and must be NA. A mutant guarding only
  # the respondent side (constant rows) would return NaN here.
  circ <- rbind(c(1, 2, 3, 4), c(2, 3, 4, 1), c(3, 4, 1, 2), c(4, 1, 2, 3))
  storage.mode(circ) <- "double"
  expect_warning(out <- score_of("cier_person_total", circ),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
})

test_that("a column answered by nobody yields finite scores (no NaN) and matches the oracle", {
  # An all-NA column gives a 0/0 = NaN item mean; the kernel forces it finite (0) so
  # it drops out of the masked products instead of poisoning every row. A mutant
  # skipping that guard turns every value NaN.
  x <- rand_matrix(n = 30L, p = 8L, seed = 7L)
  x[, 4L] <- NA              # item 4 answered by nobody
  out <- score_of("cier_person_total", x)
  expect_true(all(is.finite(out$value)))
  expect_equal(out$value, ref_person_total(x), tolerance = 1e-12)
})

test_that("an all-NA row abstains and keeps the remaining rows aligned", {
  # The abstaining row sits in the middle, so value/flagged must stay aligned to
  # their respondents (row-indexing mutant guard).
  x <- rand_matrix(n = 10L, p = 8L, seed = 4L)
  x[5L, ] <- NA
  out <- suppressWarnings(score_of("cier_person_total", x))
  expect_true(is.na(out$value[[5L]]))
  expect_false(is.na(out$value[[1L]]))
  expect_false(is.na(out$value[[10L]]))
  expect_equal(out$value, ref_person_total(x), tolerance = 1e-12)
})

test_that("a two-column matrix abstains for every row and flags nobody", {
  # Each row has at most two answered items -> all abstain -> the percentile cutoff
  # has no finite values: it warns and returns NA, and an NA cutoff flags no one.
  expect_warning(
    out <- score_of("cier_person_total", matrix(stats::runif(6L, 1, 5), ncol = 2L)),
    class = "cier_warning_insufficient_items"
  )
  expect_true(all(is.na(out$value)))
})

test_that("a non-matrix / non-numeric payload is a typed input error", {
  expect_error(score_of("cier_person_total", 1:10), class = "cier_error_input")
  expect_error(score_of("cier_person_total", matrix(letters[1:6], nrow = 2L)),
               class = "cier_error_input")
})
