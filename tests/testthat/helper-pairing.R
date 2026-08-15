# Shared input-validation assertions for the synonym / antonym pairing scores. Both share
# check_responses() and resolve_pairing_cor()'s `reference` validation, so the rejection
# contract is identical -- only the method id and its valid fixture differ, passed in by
# the caller. Sign / direction-specific behaviour stays in each file.

# A bad payload (non-matrix / non-numeric / non-finite) or a malformed `critical_r` is a
# typed input error.
expect_pairing_payload_rejected <- function(method, x) {
  expect_error(score_of(method, 1:10), class = "cier_error_input")
  expect_error(score_of(method, matrix(letters[1:6], nrow = 2L)),
               class = "cier_error_input")
  bad <- x
  bad[1L, 1L] <- Inf
  expect_error(score_of(method, bad), class = "cier_error_input")
  for (r in list(0, 1, -0.1, NA_real_, c(0.4, 0.6), "x")) {
    expect_error(score_of(method, x, control = list(critical_r = r)),
                 class = "cier_error_input")
  }
  invisible(NULL)
}

# Every malformed `reference` selector is a typed input error: a wrong-length mask, a
# mask selecting nobody, an out-of-range index, fewer than three selected / external
# rows, a wrong column count, and a non-numeric external sample.
expect_pairing_reference_rejected <- function(method, x) {
  refs <- list(rep(TRUE, 5L), rep(FALSE, nrow(x)), c(1L, 2L, 999L), c(1L, 2L),
               x[1:2, ], x[, 1:3], matrix("a", 5L, ncol(x)))
  for (ref in refs) {
    expect_error(score_of(method, x, control = list(reference = ref)),
                 class = "cier_error_input")
  }
  invisible(NULL)
}
