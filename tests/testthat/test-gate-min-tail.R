# The minimum-tail veto, gate id "min_tail".
#
# Trust model: ref-gate-min-tail.R re-derives the robust scale from the order statistics
# (never stats::mad()) and scores the flag set from set sizes computed its own way, so it
# pins the whole rule at tolerance 0. Pure base R on both sides -- there is no engine here
# and so no second trust layer. Same file shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-gate-min-tail.R"))

expect_min_tail_agrees <- function(got, want, info = NULL) {
  expect_identical(got$proceed, want$proceed, info = info)
  expect_identical(got$diagnostics$status, want$status, info = info)
  expect_identical(got$diagnostics$n_flag, want$n_flag, info = info)
  expect_identical(got$diagnostics$size_ok, want$size_ok, info = info)
  expect_identical(got$diagnostics$sep_ok, want$sep_ok, info = info)
  expect_equal(got$diagnostics$sep, want$sep, info = info)
  invisible(got)
}

test_that("min_tail_veto reproduces a hand computation", {
  # x = 1:100. median 50.5; |x - 50.5| has median 25, so MAD = 25 * 1.4826 = 37.065.
  # A cutoff of 96 flags 5 respondents (96..100) -- exactly min_count -- whose innermost
  # member is 96, at |96 - 50.5| / 37.065 = 1.2276 MADs. Below min_sep = 3, so vetoed.
  x <- as.numeric(1:100)
  got <- min_tail_veto(x, 96)
  expect_identical(got$diagnostics$n_flag, 5L)
  expect_true(got$diagnostics$size_ok)
  expect_equal(got$diagnostics$sep, 45.5 / 37.065, tolerance = 1e-12)
  expect_false(got$diagnostics$sep_ok)
  expect_false(got$proceed)
  # Four flagged is below min_count, and 4 / 100 is above min_prop, so the OR still
  # carries the size test -- the half of the rule that keeps it sensible at both ends of
  # the sample-size range.
  expect_true(min_tail_veto(x, 97)$diagnostics$size_ok)
  expect_false(min_tail_veto(x, 97, min_prop = 0.5)$diagnostics$size_ok)
})

test_that("min_tail_veto matches the oracle across samples, tails and knobs", {
  set.seed(20260803L)
  cases <- list(
    list(x = c(rnorm(300L), rnorm(20L, 8)), cutoff = 5, direction = "upper"),
    list(x = c(rnorm(300L), rnorm(20L, 8)), cutoff = 1, direction = "upper"),
    list(x = c(rnorm(300L), rnorm(20L, -8)), cutoff = -5, direction = "lower"),
    list(x = rexp(200L, 2), cutoff = 3, direction = "upper"),
    list(x = as.numeric(rbinom(300L, 10L, 0.3)), cutoff = 8, direction = "upper"),
    list(x = c(rnorm(50L), NA_real_, Inf), cutoff = 2, direction = "upper"),
    # Nobody flagged, and a cutoff nobody was measured against.
    list(x = rnorm(100L), cutoff = 99, direction = "upper"),
    list(x = rnorm(100L), cutoff = NA_real_, direction = "upper")
  )
  knobs <- list(list(), list(min_count = 20L), list(min_sep = 0),
                list(min_prop = 0.2), list(min_count = 1L, min_sep = 10))
  for (i in seq_along(cases)) {
    case <- cases[[i]]
    for (j in seq_along(knobs)) {
      args <- c(list(case$x, case$cutoff, case$direction), knobs[[j]])
      info <- paste("case", i, "knobs", j)
      expect_min_tail_agrees(do.call(min_tail_veto, args),
                             do.call(ref_min_tail, args), info = info)
    }
  }
})

test_that("a collapsed robust scale leaves separation undefined", {
  # More than half the scores tied at one value: the MAD is zero and there are no units
  # to measure separation in, so the veto fires rather than dividing by zero.
  x <- c(rep(3, 60L), 4, 5, 9, 9, 9, 9, 9)
  got <- min_tail_veto(x, 9)
  expect_identical(got$diagnostics$status, "degenerate_scale")
  expect_false(got$proceed)
  expect_true(got$diagnostics$size_ok)          # five flagged is a real tail
  expect_identical(got$diagnostics$mad, 0)
})

test_that("an empty flag set is vetoed, which is what gating costs", {
  # Documented behaviour rather than an accident: a robust fence that flags nobody on a
  # clean sample fails the size test, so gating replaces its honest empty answer with the
  # percentile fallback. ?cier_gate says so.
  x <- withr::with_seed(3L, rnorm(500L))
  got <- min_tail_veto(x, max(x) + 1)
  expect_identical(got$diagnostics$n_flag, 0L)
  expect_false(got$proceed)
  expect_identical(got$diagnostics$status, "ok")   # a verdict, not a failure to reach one
})

test_that("no candidate cutoff means nothing to license", {
  got <- min_tail_veto(withr::with_seed(3L, rnorm(100L)), NA_real_)
  expect_false(got$proceed)
  expect_identical(got$diagnostics$status, "no_candidate")
  expect_identical(got$diagnostics$n_flag, NA_integer_)
})

test_that("the kernel is pure: no condition, and the same diagnostic keys everywhere", {
  keys <- c("n_used", "n_flag", "prop_flag", "median", "mad", "sep", "min_count",
            "min_prop", "min_sep", "size_ok", "sep_ok", "status")
  cases <- list(list(numeric(0), 1), list(rep(2, 50L), 2), list(as.numeric(1:100), 96),
                list(as.numeric(1:100), NA_real_))
  for (case in cases) {
    expect_silent(got <- min_tail_veto(case[[1L]], case[[2L]]))
    expect_identical(names(got), c("proceed", "diagnostics"))
    expect_identical(names(got$diagnostics), keys)
    # Never NA: this gate needs no engine, so it always reaches a verdict.
    expect_false(is.na(got$proceed))
  }
})
