# Shared schema assertion for the per-index cier_index contract: every public index
# wrapper returns the pinned 8-field list with $value (double) / $flagged (logical) of
# length n and the registry-declared $method / $direction. Factored so each index test
# pins its own wrapper's schema in one line (it still calls the wrapper with that
# index's own fixture, so a wrong method/direction/shape is caught per index). The
# generic new_cier_index invariants and the as.data.frame.cier_index row-frame contract
# are tested directly, once, in test-cier-index.R.
expect_cier_index_schema <- function(out, method, direction, n) {
  expect_s3_class(out, "cier_index")
  expect_type(out, "list")
  expect_identical(names(out),
                   c("value", "flagged", "method", "cutoff", "direction",
                     "cutoff_method", "cutoff_rate", "tie"))
  expect_type(out$value, "double")
  expect_type(out$flagged, "logical")
  expect_identical(length(out$value), n)
  expect_identical(length(out$flagged), n)
  expect_identical(out$method, method)
  expect_identical(out$direction, direction)
  expect_type(out$cutoff, "double")
  # The provenance triple is character / numeric / character, each NA or a vocabulary
  # label -- pinned for EVERY wrapper here, not just the handful test-cier-index.R
  # names, so a wrapper recording `tie = TRUE` cannot slip through.
  expect_type(out$cutoff_method, "character")
  expect_type(out$cutoff_rate, "double")
  expect_type(out$tie, "character")
  expect_true(is.na(out$tie) || out$tie %in% cier_flag_ties())
  invisible(out)
}
