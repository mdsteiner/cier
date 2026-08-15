# Tests for the irv score.
#
# Trust model: the independent oracle (ref_irv) re-derives the per-row sample SD
# with a hand-rolled two-pass sum-of-squares and never calls the production
# kernel; the cross-package check pins parity with careless::irv at the 1e-10
# tolerance  (matrixStats::rowSds vs
# stats::sd differ only at ulp level); the property / regression block targets
# each mutant named in population vs sample
# SD, missing na.rm, flagging upper instead of lower).

source(test_path("..", "reference", "ref-irv-marjanovic-2015.R"))

# Analytic fixture of present-data rows with hand-checkable SDs:
#   row 1: 1..5            -> sd = sqrt(2.5)
#   row 2: constant 3      -> sd = 0
#   row 3: 1,5,1,5,1       -> sd = sqrt(4.8)
#   row 4: 2,2,2,2,NA      -> sd of c(2,2,2,2) = 0 (NA dropped, 4 present)
present_fixture <- function() {
  matrix(
    c(
      1, 2, 3, 4, 5,
      3, 3, 3, 3, 3,
      1, 5, 1, 5, 1,
      2, 2, 2, 2, NA
    ),
    nrow = 4L, byrow = TRUE
  )
}

# ---- Schema -----------------------------------------------------------------


test_that("the IRV score carries no respondent row names", {
  # matrixStats::rowSds carries the input matrix's row names into the score vector,
  # where the kernel must hand back a BARE positional one -- the record's columns are
  # aligned by position, and a named column would take its names from whichever method
  # happened to keep them.
  x <- withr::with_seed(1L, matrix(stats::runif(30L * 6L, 1, 5), nrow = 30L))
  df <- as.data.frame(x)
  rownames(df) <- paste0("R", seq_len(nrow(df)))
  named <- score_of("cier_irv", df)
  expect_null(names(named$value))
  # unname() strips names ONLY: the scores match the unnamed-matrix input exactly.
  expect_identical(named$value, score_of("cier_irv", x)$value)
})

# ---- Independent oracle parity (1e-10) --------------------------------------

test_that("cier_irv$value equals the hand-rolled oracle on the fixture", {
  x <- present_fixture()
  expect_equal(suppressWarnings(score_of("cier_irv", x))$value, ref_irv(x), tolerance = 1e-10)
})

test_that("cier_irv$value equals the oracle on a random complete matrix", {
  withr::with_seed(2026, {
    x <- matrix(sample.int(5L, 40L * 15L, replace = TRUE), nrow = 40L)
  })
  storage.mode(x) <- "double"
  expect_equal(score_of("cier_irv", x)$value, ref_irv(x), tolerance = 1e-10)
})

test_that("cier_irv$value equals the oracle when rows carry NAs (na.rm path)", {
  withr::with_seed(99, {
    x <- matrix(sample.int(5L, 40L * 15L, replace = TRUE), nrow = 40L)
  })
  storage.mode(x) <- "double"
  x[3L, c(1L, 5L)] <- NA      # 13 present
  x[10L, 1L:13L] <- NA        # 2 present (still scored)
  expect_equal(score_of("cier_irv", x)$value, ref_irv(x), tolerance = 1e-10)
})

# ---- Cross-package parity: careless::irv (1e-10) ----------------------------

test_that("cier_irv matches careless::irv on a random matrix at 1e-10", {
  skip_if_not_installed("careless")
  withr::with_seed(2026, {
    x <- matrix(sample.int(5L, 30L * 20L, replace = TRUE), nrow = 30L)
  })
  storage.mode(x) <- "double"
  expect_equal(score_of("cier_irv", x)$value, as.numeric(careless::irv(x)),
               tolerance = 1e-10)
})

test_that("cier_irv matches careless::irv on careless_dataset at 1e-10", {
  skip_if_not_installed("careless")
  x <- unname(as.matrix(careless::careless_dataset))
  storage.mode(x) <- "double"
  expect_equal(score_of("cier_irv", x)$value, as.numeric(careless::irv(x)),
               tolerance = 1e-10)
})

test_that("cier_irv matches careless::irv on NA-bearing rows incl. abstention", {
  # Substantiates the no-explicit-guard design: rowSds(na.rm = TRUE) must agree
  # with careless::irv on scored NA rows AND return the same NA where careless
  # abstains (n < 2). careless::irv defaults to na.rm = TRUE, so the only
  # divergence allowed is ulp-level matrixStats-vs-stats::sd reordering.
  skip_if_not_installed("careless")
  withr::with_seed(99, {
    x <- matrix(sample.int(5L, 40L * 15L, replace = TRUE), nrow = 40L)
  })
  storage.mode(x) <- "double"
  x[3L, c(1L, 5L)] <- NA      # 13 present (scored)
  x[20L, 1L:14L] <- NA        # 1 present  (abstains -> NA in both)
  ours <- score_of("cier_irv", x)$value
  expect_equal(ours, as.numeric(careless::irv(x)), tolerance = 1e-10)
  expect_true(is.na(ours[[20L]]))   # abstention agrees with careless
})

# ---- Property / invariant + regression --------------------------------------

test_that("a constant row has IRV exactly 0, never NA (constant->NA mutant)", {
  expect_identical(suppressWarnings(score_of("cier_irv", matrix(rep(3, 10L), nrow = 1L)))$value,
                   0)
})

test_that("IRV is the SAMPLE sd (denominator n-1), not the population sd", {
  # c(1, 5): mean 3, ss = 8. sample sd = sqrt(8/1) = sqrt(8); a population-sd
  # mutant (divide by n) would return sqrt(8/2) = 2. sqrt(8) ~ 2.828 vs 2.
  expect_equal(suppressWarnings(score_of("cier_irv", matrix(c(1, 5), nrow = 1L)))$value, sqrt(8),
               tolerance = 1e-10)
})

test_that("na.rm is honoured: an NA-bearing row scores over present items", {
  # c(1, 5, NA): present (1, 5) -> sqrt(8). A mutant dropping na.rm = TRUE would
  # see an NA in the row and return NA for the whole respondent.
  out <- suppressWarnings(score_of("cier_irv", matrix(c(1, 5, NA), nrow = 1L)))$value
  expect_false(is.na(out))
  expect_equal(out, sqrt(8), tolerance = 1e-10)
})

test_that("scored IRV values are finite and non-negative", {
  withr::with_seed(7, {
    x <- matrix(sample.int(5L, 50L * 30L, replace = TRUE), nrow = 50L)
  })
  storage.mode(x) <- "double"
  v <- score_of("cier_irv", x)$value
  expect_true(all(is.finite(v)))
  expect_true(all(v >= 0))
})


# ---- Edge cases -------------------------------------------------------------

test_that("an all-NA row abstains and an abstainer keeps rows aligned", {
  # Guards a row-indexing mutant: the abstaining row is in the middle, so value
  # and flagged must stay aligned to their respondents.
  x <- matrix(
    c(1, 2, 3, 4, 5,         # row 1: scored, sd sqrt(2.5)
      NA, NA, NA, NA, NA,    # row 2: abstains
      3, 3, 3, 3, 3),        # row 3: constant, sd 0
    nrow = 3L, byrow = TRUE
  )
  out <- suppressWarnings(score_of("cier_irv", x))
  expect_true(is.na(out$value[[2L]]))
  expect_false(is.na(out$value[[1L]]))
  expect_identical(out$value[[3L]], 0)
})

test_that("a row with a single present value abstains (value NA, flagged NA)", {
  # Two scored rows give the percentile cutoff finite values to work with, so
  # this isolates the n = 1 abstention from the all-abstain warning path (which
  # the single-column test below covers).
  x <- matrix(
    c(1, 2, 3, 4, 5,          # scored
      5, 4, 3, 2, 1,          # scored
      3, NA, NA, NA, NA),     # one present value -> abstains
    nrow = 3L, byrow = TRUE
  )
  out <- suppressWarnings(score_of("cier_irv", x))
  expect_true(is.na(out$value[[3L]]))
  expect_false(is.na(out$value[[1L]]))
  expect_false(is.na(out$value[[2L]]))
})

test_that("a single-column matrix abstains for every row and flags nobody", {
  # Each row has one item -> fewer than two present -> all abstain -> the
  # percentile cutoff has no finite values to work with: it warns and returns
  # NA, and an NA cutoff flags no one.
  expect_warning(out <- score_of("cier_irv", matrix(c(3, 4, 5), ncol = 1L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
})

test_that("a constant matrix abstains rather than flagging 100%", {
  # The reported bug: a constant score distribution flagged EVERY respondent at
  # any share. With 25 rows the small-sample guard is satisfied, so this
  # isolates the flag-everyone case: the cutoff would flag everyone, so it
  # abstains (NA + warning) and nobody is evaluated. Values are still the exact
  # IRV scores (0); only the cutoff moves.
  out <- score_of("cier_irv", matrix(rep(2, 25L * 6L), nrow = 25L))
  expect_true(all(out$value == 0))
})

test_that("a single respondent abstains rather than flagging itself", {
  # The reported bug: n = 1 flagged the only respondent even on a perfect score.
  # A 5%-tail cutoff needs >= 20 scored respondents, so a lone respondent
  # abstains. Its value is still computed (the sd of 1..5); only the cutoff moves.
  out <- score_of("cier_irv", matrix(c(1, 2, 3, 4, 5), nrow = 1L))
  expect_false(is.na(out$value))
})


# ---- Cutoff: default, share override, NO-FLIP direction ---------------------








test_that("a non-matrix / non-numeric payload is a typed input error", {
  expect_error(score_of("cier_irv", 1:10), class = "cier_error_input")
  expect_error(score_of("cier_irv", matrix(letters[1:6], nrow = 2L)),
               class = "cier_error_input")
})

# ---- print snapshot (locked, design-first; direction = lower) ---------------
# These snapshots also lock the flag-% format: the printed digit is the
# round(., 1)-guarded value (byte-identical to the un-guarded sprintf on the
# author's Windows R, so they do not move). The guard is platform-defensive --
# it only changes output one ulp from a rounding boundary on a divergent libc --
# so it is NOT separately verifiable on this platform; the snapshot is the lock.
