# Extracted from test-cier-find-cutoff.R:461

# prequel ----------------------------------------------------------------------
fc_items <- bfi_items
fc_scores <- function(n = 394L) {
  cier_score(bfi_careless[seq_len(n), 1:44], fc_items(),
             methods = c("cier_longstring", "cier_irv"))
}

# test -------------------------------------------------------------------------
skip_on_cran()
scores <- fc_scores(60L)
cuts <- suppressWarnings(cier_find_cutoff(scores))
expect_snapshot(summary(cuts))
