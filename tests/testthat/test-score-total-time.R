# Tests for the total-completion-time score (timing family; Ward & Meade 2023, Huang et
# al. 2012).
#
# Trust model: the per-respondent value is the validated seconds vector itself (an
# identity), so the oracle (ref-total-time.R) re-derives the CONTRACT by base R, never
# calling the scorer. No CRAN parity partner exists -- no package implements completion
# time as a C/IER index (verified 2026-06-10) -- so oracle plus base-R primitives are the
# parity checks. Conventions under test: bare-numeric-vector input, strictly-positive
# seconds (zero / negative are input errors, NA abstains), and the identity value.

source(test_path("..", "reference", "ref-total-time.R"))

# The seconds payload rides alongside a response matrix, so every call needs one; it is
# never read by this score and its width is irrelevant.
tt_responses <- function(n) matrix(3, nrow = n, ncol = 4L)

tt_value <- function(seconds) {
  value_of("cier_total_time", tt_responses(length(seconds)), seconds = seconds)
}

tt_error <- function(seconds, n = length(seconds)) {
  score_of("cier_total_time", tt_responses(n), seconds = seconds)
}

small_seconds <- function() c(10, 20, 30, 40, 50)

# ---- Value ------------------------------------------------------------------

test_that("the value is the seconds vector verbatim (no transform)", {
  s <- small_seconds()
  expect_identical(tt_value(s), ref_total_time(s))
  expect_identical(tt_value(s), s)
})

test_that("an integer seconds vector is coerced to double, values unchanged", {
  s <- c(10L, 20L, 30L)
  expect_identical(tt_value(s), as.double(s))
})

test_that("a small-but-positive time is accepted and preserved", {
  expect_identical(tt_value(c(0.001, 10, 20)), c(0.001, 10, 20))
})

test_that("an NA time abstains and keeps rows aligned", {
  s <- c(10, NA, 30, 40)
  v <- tt_value(s)
  expect_identical(is.na(v), c(FALSE, TRUE, FALSE, FALSE))
  expect_identical(v[-2L], s[-2L])
})

test_that("an all-NA vector abstains for everyone, with a reason on every cell", {
  expect_warning(
    r <- reason_of("cier_total_time", tt_responses(3L), seconds = rep(NA_real_, 3L)),
    class = "cier_warning_insufficient_items"
  )
  expect_true(all(!is.na(r)))
})

# ---- The payload contract ---------------------------------------------------

test_that("a non-vector / non-numeric payload is a typed input error", {
  expect_error(tt_error(matrix(1:6, nrow = 3L), n = 3L), class = "cier_error_input")
  expect_error(tt_error(as.character(small_seconds())), class = "cier_error_input")
  expect_error(tt_error(as.list(small_seconds())), class = "cier_error_input")
})

test_that("an empty vector is a typed input error", {
  expect_error(tt_error(numeric(0L), n = 3L), class = "cier_error_input")
})

test_that("NaN / infinite seconds are typed input errors", {
  expect_error(tt_error(c(10, NaN, 30)), class = "cier_error_input")
  expect_error(tt_error(c(10, Inf, 30)), class = "cier_error_input")
})

test_that("zero and negative seconds are typed input errors", {
  expect_error(tt_error(c(0, 10, 20)), class = "cier_error_input")
  expect_error(tt_error(c(-1, 10, 20)), class = "cier_error_input")
})

test_that("the zero/negative seconds error carries the export-artefact hint", {
  err <- tryCatch(tt_error(c(0, 10, 20)), cier_error_input = identity)
  expect_match(conditionMessage(err), "positive", ignore.case = TRUE)
})

test_that("a seconds vector of the wrong length is a typed input error", {
  expect_error(
    score_of("cier_total_time", tt_responses(5L), seconds = c(10, 20)),
    class = "cier_error_input"
  )
})
