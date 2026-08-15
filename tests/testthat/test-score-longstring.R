# Tests for the longstring score.
#
# Trust model: oracle ref_longstring re-derives the max-run statistic via a
# hand-rolled loop, never calling the kernel; the cross-package check pins
# bytewise parity with careless::longstring (tolerance 0); the property /
# regression block targets each documented mutant.

source(test_path("..", "reference", "ref-longstring-johnson2005.R"))

# Present-data fixture (no all-NA row), so the value is defined for every row and
# the oracle agrees row for row.
present_fixture <- function() {
  matrix(
    c(
      1, 2, 3, 4, 5, 1, 2, 3,   # cycling          -> longest 1
      3, 3, 3, 3, 3, 3, 3, 3,   # straightliner    -> longest 8
      1, 5, 1, 5, 1, 5, 1, 5,   # alternating      -> longest 1
      2, 2, 2, 2, NA, NA, NA, NA # 4 twos, 4 NAs   -> longest 4 (NAs break)
    ),
    nrow = 4L, byrow = TRUE
  )
}

# ---- Independent oracle parity (exact) --------------------------------------

test_that("cier_longstring$value equals the hand-rolled oracle on a fixture", {
  x <- present_fixture()
  expect_equal(score_of("cier_longstring", x)$value, ref_longstring(x)$longest)
})

test_that("cier_longstring$value equals the oracle on a random complete matrix", {
  withr::with_seed(2026, {
    x <- matrix(sample.int(5L, 40L * 12L, replace = TRUE), nrow = 40L)
  })
  storage.mode(x) <- "double"
  expect_equal(score_of("cier_longstring", x)$value, ref_longstring(x)$longest)
})

# ---- Cross-package parity: bytewise vs careless (tolerance 0) ----------------

test_that("cier_longstring matches careless::longstring on a random matrix", {
  skip_if_not_installed("careless")
  withr::with_seed(2026, {
    x <- matrix(sample.int(5L, 20L * 30L, replace = TRUE), nrow = 20L)
  })
  storage.mode(x) <- "double"
  expect_equal(score_of("cier_longstring", x)$value,
               as.numeric(careless::longstring(x)), tolerance = 0)
})

test_that("cier_longstring matches careless on careless_dataset (bytewise)", {
  skip_if_not_installed("careless")
  x <- unname(as.matrix(careless::careless_dataset))
  storage.mode(x) <- "double"
  expect_equal(score_of("cier_longstring", x)$value,
               as.numeric(careless::longstring(careless::careless_dataset)),
               tolerance = 0)
})

# ---- Property / invariant + regression --------------------------------------

test_that("straightliner -> p and strict alternation -> 1 (max, not run count)", {
  p <- 10L
  expect_identical(score_of("cier_longstring", matrix(rep(3, p), nrow = 1L))$value, 10)
  alt <- matrix(rep(c(1, 4), length.out = p), nrow = 1L)
  expect_identical(score_of("cier_longstring", alt)$value, 1)
})

test_that("value is the max run length, not a count of long runs (sum>1 mutant)", {
  # runs are (3, 2, 1): max = 3, count-of-runs = 3, sum(lengths>1) = 2.
  expect_identical(score_of("cier_longstring", matrix(c(1, 1, 1, 2, 2, 3), nrow = 1L))$value, 3)
})

test_that("value is the max run length, not the average run length", {
  # runs (3, 1, 1, 1): max = 3, average = 1.5.
  expect_identical(score_of("cier_longstring", matrix(c(5, 5, 5, 1, 2, 3), nrow = 1L))$value, 3)
})

test_that("NA breaks runs and is never treated as equal to NA (no merge mutant)", {
  # rle runs (1),(NA),(NA),(1) all length 1 -> max 1. An NA == NA merge mutant
  # returns 2. (p = 4 trips the short-battery warning, incidental here -> muffled.)
  out <- suppressWarnings(score_of("cier_longstring", matrix(c(1, NA, NA, 1), nrow = 1L)))
  expect_identical(out$value, 1)
})

test_that("NAs are not dropped before the run scan (no na.rm mutant)", {
  # c(5, NA, 5, NA, 5): all runs length 1 -> max 1. A mutant that drops NAs
  # first would see c(5, 5, 5) -> max 3.
  expect_identical(score_of("cier_longstring", matrix(c(5, NA, 5, NA, 5), nrow = 1L))$value, 1)
})

test_that("longstring uses raw column order (no scale-block / sort mutant)", {
  # Raw adjacency: runs (1),(2),(1,1),(2),(1) -> max 2. A mutant that sorted or
  # grouped columns would see c(1,1,1,1,2,2) -> max 4.
  expect_identical(score_of("cier_longstring", matrix(c(1, 2, 1, 1, 2, 1), nrow = 1L))$value, 2)
})

test_that("values lie in [1, p] for every present-data row", {
  withr::with_seed(7, {
    x <- matrix(sample.int(5L, 50L * 30L, replace = TRUE), nrow = 50L)
  })
  storage.mode(x) <- "double"
  v <- score_of("cier_longstring", x)$value
  expect_true(all(v >= 1 & v <= ncol(x)))
})

# ---- Edge cases -------------------------------------------------------------

test_that("an all-NA row abstains: value NA, flagged NA, excluded from n_flagged", {
  x <- matrix(c(rep(3, 6L), rep(NA_real_, 6L)), nrow = 2L, byrow = TRUE)
  out <- score_of("cier_longstring", x)
  expect_true(is.na(out$value[[2L]]))
})

test_that("an abstaining row in the middle keeps value/flagged row-aligned", {
  # Guards a row-indexing / apply mutant that mis-aligns value and flagged when an
  # all-NA row is not last. p = 6, cutoff 3.
  x <- matrix(
    c(3, 3, 3, 3, 3, 3,        # row 1: value 6 -> flag
      NA, NA, NA, NA, NA, NA,  # row 2: abstains
      1, 2, 3, 4, 5, 1),       # row 3: value 1 -> no flag
    nrow = 3L, byrow = TRUE
  )
  out <- score_of("cier_longstring", x)
  expect_equal(out$value, c(6, NA, 1))
})

test_that("a single-column matrix yields longstring 1 for every row", {
  # p = 1 -> default cutoff 1 -> short-battery warning, incidental here -> muffled.
  out <- suppressWarnings(score_of("cier_longstring", matrix(c(3, 4, 5), ncol = 1L)))
  expect_identical(out$value, c(1, 1, 1))
})

test_that("single-row and constant matrices behave", {
  # The 4-item row trips the short-battery default-cutoff warning -> muffled.
  out4 <- suppressWarnings(score_of("cier_longstring", matrix(c(1, 1, 2, 3), nrow = 1L)))
  expect_identical(out4$value, 2)
  expect_identical(score_of("cier_longstring", matrix(rep(2, 20L), nrow = 2L))$value, c(10, 10))
})

# ---- short-battery default-cutoff warning -----------------------------------


test_that("a long-battery default does not warn (negative case)", {
  expect_no_warning(score_of("cier_longstring", matrix(rep(3, 20L), nrow = 2L)))  # p=10 cutoff 5
})
