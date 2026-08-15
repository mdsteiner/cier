# Tests for the rapid-page score (timing family; Bowling, Huang, Brower & Bragg 2023).
#
# Trust model: no CRAN package implements a page-time C/IER index (verified 2026-06-10),
# so the oracle (ref-page-time.R) re-derives the counting rule in base R and never calls
# the scorer. Conventions under test: the count is over pages whose MEAN PER-ITEM time
# falls strictly below `min_seconds` (default 2), `items_per_page` divides column-wise, an
# untimed page contributes no evidence, and a respondent with every page untimed abstains.

source(test_path("..", "reference", "ref-page-time.R"))

# The page payload rides alongside a response matrix, which this score never reads.
pt_responses <- function(n) matrix(3, nrow = n, ncol = 4L)

pt_value <- function(page_seconds, items_per_page, ...) {
  value_of("cier_page_time", pt_responses(NROW(page_seconds)),
           page_seconds = page_seconds, items_per_page = items_per_page, ...)
}

pt_call <- function(page_seconds, items_per_page, n = NROW(page_seconds), ...) {
  score_of("cier_page_time", pt_responses(n), page_seconds = page_seconds,
           items_per_page = items_per_page, ...)
}

# Five respondents, three two-item pages: rows 3 and 5 race pages, the rest are steady.
small_pages <- function() {
  matrix(c(20, 18, 22,
           19, 21, 20,
           3, 2, 24,
           22, 20, 19,
           2, 2, 2),
         nrow = 5L, byrow = TRUE)
}

# ---- Value ------------------------------------------------------------------

test_that("the value equals the independent counting-rule oracle exactly", {
  p <- small_pages()
  expect_identical(pt_value(p, c(2, 2, 2)),
                   ref_page_time(p, c(2, 2, 2), 2))
})

test_that("page-time counts pages whose mean per-item time is below min_seconds", {
  expect_identical(pt_value(small_pages(), c(2, 2, 2)), c(0, 0, 2, 0, 3))
})

test_that("rapidity is the per-ITEM mean, not the page total (divide pin)", {
  # 10 s over 10 items is 1 s/item -- rapid; the same 10 s over 2 items is not. The
  # second respondent is steady on both pages, so the all-rapid diagnostic stays quiet.
  p <- matrix(c(10, 10,
                60, 10), nrow = 2L, byrow = TRUE)
  expect_identical(pt_value(p, c(10, 2)), c(1, 0))
})

test_that("items_per_page divides COLUMN-wise, not row-wise (wrong-axis pin)", {
  # Column 1 holds 100 items and column 2 one, so 100 s is 1 s/item on the left and
  # 100 s/item on the right: a row-wise recycle would get both respondents backwards.
  p <- matrix(c(100, 100,
                400, 100), nrow = 2L, byrow = TRUE)
  expect_identical(pt_value(p, c(100, 1)), c(1, 0))
})

test_that("the Bowling boundary is strict: 1.9 s/item is rapid, 2.0 is not", {
  p <- matrix(c(1.9, 2.0,
                2.0, 2.0), nrow = 2L, byrow = TRUE)
  expect_identical(pt_value(p, c(1, 1)), c(1, 0))
})

test_that("min_seconds defaults to 2 and an override moves the threshold", {
  p <- matrix(c(1.5, 2.5, 3.5,
                9.0, 9.0, 9.0), nrow = 2L, byrow = TRUE)
  expect_identical(pt_value(p, c(1, 1, 1)), c(1, 0))
  expect_identical(pt_value(p, c(1, 1, 1), control = list(min_seconds = 3)), c(2, 0))
  expect_identical(pt_value(p, c(1, 1, 1), control = list(min_seconds = 0)), c(0, 0))
})

test_that("a fractional min_seconds above 1 is accepted", {
  p <- matrix(c(1.5, 2.5,
                9.0, 9.0), nrow = 2L, byrow = TRUE)
  expect_identical(pt_value(p, c(1, 1), control = list(min_seconds = 2.4)), c(1, 0))
})

# ---- Missing pages ----------------------------------------------------------

test_that("an untimed page gives no evidence, and all-untimed abstains", {
  p <- matrix(c(NA, 1,
                NA, 9,
                NA, NA), nrow = 3L, byrow = TRUE)
  v <- pt_value(p, c(1, 1))
  expect_identical(v[[1L]], 1)
  expect_identical(v[[2L]], 0)
  expect_true(is.na(v[[3L]]))
})

test_that("one untimed page does NOT make the respondent abstain", {
  p <- matrix(c(NA, 20, 20), nrow = 1L)
  expect_identical(pt_value(p, c(2, 2, 2)), 0)
})

# ---- The payload contract ---------------------------------------------------

test_that("a non-matrix / non-numeric page_seconds is a typed input error", {
  expect_error(pt_call(as.character(small_pages()), c(2, 2, 2), n = 5L),
               class = "cier_error_input")
})

test_that("a data.frame page_seconds is accepted (coerced)", {
  p <- as.data.frame(small_pages())
  expect_identical(pt_value(p, c(2, 2, 2)), c(0, 0, 2, 0, 3))
})

test_that("an empty page_seconds is a typed input error", {
  expect_error(pt_call(matrix(numeric(0L), nrow = 0L, ncol = 0L), numeric(0L), n = 3L),
               class = "cier_error_input")
})

test_that("NaN / infinite / negative page times are typed input errors", {
  expect_error(pt_call(matrix(c(1, NaN), nrow = 1L), c(1, 1)),
               class = "cier_error_input")
  expect_error(pt_call(matrix(c(1, Inf), nrow = 1L), c(1, 1)),
               class = "cier_error_input")
  expect_error(pt_call(matrix(c(1, -1), nrow = 1L), c(1, 1)),
               class = "cier_error_input")
})

test_that("zero page times are accepted and count rapid (maximal evidence)", {
  p <- matrix(c(0, 20,
                9, 20), nrow = 2L, byrow = TRUE)
  expect_identical(pt_value(p, c(1, 2)), c(1, 0))
})

test_that("items_per_page of the wrong length or shape is a typed input error", {
  p <- small_pages()
  expect_error(pt_call(p, c(2, 2)), class = "cier_error_input")
  expect_error(pt_call(p, c(2, NA, 2)), class = "cier_error_input")
  expect_error(pt_call(p, c(2, 2.5, 2)), class = "cier_error_input")
  expect_error(pt_call(p, c(2, 0, 2)), class = "cier_error_input")
  expect_error(pt_call(p, matrix(2, 1L, 3L)), class = "cier_error_input")
})

test_that("bad min_seconds values are typed input errors", {
  p <- small_pages()
  for (bad in list(-1, NA_real_, Inf, "2", c(2, 3))) {
    expect_error(pt_call(p, c(2, 2, 2), control = list(min_seconds = bad)),
                 class = "cier_error_input")
  }
})

test_that("half a payload pair is a typed input error", {
  expect_error(
    score_of("cier_page_time", pt_responses(5L), page_seconds = small_pages()),
    class = "cier_error_input"
  )
  expect_error(
    score_of("cier_page_time", pt_responses(5L), items_per_page = c(2, 2, 2)),
    class = "cier_error_input"
  )
})

test_that("a page payload with the wrong respondent count is a typed input error", {
  expect_error(pt_call(small_pages(), c(2, 2, 2), n = 6L),
               class = "cier_error_input")
})

# ---- The unit-mismatch diagnostic -------------------------------------------

test_that("every scored respondent racing a page warns about the unit", {
  p <- matrix(rep(1, 6L), nrow = 3L)
  expect_warning(pt_value(p, c(2, 2)), class = "cier_warning_all_flagged")
})

test_that("a non-default min_seconds broadens the hint and names its value", {
  p <- matrix(rep(4, 6L), nrow = 3L)
  w <- tryCatch(pt_value(p, c(1, 1), control = list(min_seconds = 5)),
                cier_warning_all_flagged = identity)
  expect_match(conditionMessage(w), "5", fixed = TRUE)
  expect_match(conditionMessage(w), "min_seconds")
})

test_that("a mixed result does not warn about the unit", {
  mixed <- matrix(c(1, 1,
                    20, 20), nrow = 2L, byrow = TRUE)
  expect_no_warning(pt_value(mixed, c(1, 1)))
  # An all-untimed payload scores nobody, so it raises the abstention warning rather than
  # the unit one: nothing was measured, so nothing can be all-rapid.
  expect_no_warning(
    withCallingHandlers(pt_value(matrix(NA_real_, 2L, 2L), c(1, 1)),
                        cier_warning_insufficient_items = function(w) {
                          invokeRestart("muffleWarning")
                        })
  )
})

test_that("one abstainer beside an all-rapid scored set still warns", {
  p <- matrix(c(1, 1,
                NA, NA), nrow = 2L, byrow = TRUE)
  expect_warning(pt_value(p, c(1, 1)), class = "cier_warning_all_flagged")
})
