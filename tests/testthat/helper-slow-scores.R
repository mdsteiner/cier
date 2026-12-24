# Data and slow, independent scoring for test-score.R and test-null.R.
reference <- new.env()
for (file in c("longstring-johnson2005", "irv-marjanovic-2015", "lazr-biemann2025",
               "rpr-goldammer-2024", "person-total-curran-2016", "bootstrap")) {
  sys.source(test_path("..", "reference", paste0("ref-", file, ".R")), reference)
}
prepare <- function(...) suppressMessages(cier_prepare(...))

# 40 persons, 4 scales of 11, 10, 8 and 1 items in mixed columns, 5 answer options. Correlated
# answers, as the item means would otherwise hardly differ; the last persons are straightliners.
scales <- c("a", "b", "c", "a", "d", "b", "a", "c", "b", "a", "b", "a", "c", "b", "a", "a", "c",
            "b", rep(c("b", "a", "c"), 4))
reversed <- seq_along(scales) %in% c(2, 4, 8, 9, 13, 20, 24)
answers <- with_local_seed(11, function() {
  latent <- matrix(rnorm(40 * 30), 40) + rnorm(40) + rep(rnorm(30), each = 40)
  x <- matrix(findInterval(latent, c(-2, -.7, .5, 1.6)) + 1L, 40)
  x[39:40, ] <- c(3L, 5L)
  x
})
holes <- with_local_seed(12, function() {
  x <- replace(answers, sample(length(answers), 250), NA)
  x[1, ] <- NA
  x[2, -5] <- NA
  x[3, -(1:4)] <- NA
  x
})
per_person <- with_local_seed(13, function() t(replicate(40, sample.int(30))))
orders <- list(columns = "columns", shared = per_person[1, ], per_person = per_person)

# Block by block, with the oracles.
# ranks: random order of the items in each of the 25 splits of rpr.
slow_scores <- function(answers, order, by, ranks) {
  n <- nrow(answers)
  n_items <- ncol(answers)
  keyed <- answers
  keyed[, reversed] <- 6L - keyed[, reversed]
  blocks <- switch(by, person = 1, scale = unique(scales), third = 1:3)
  if (identical(order, "columns")) order <- seq_len(n_items)
  out <- lapply(blocks, function(b) {
    items <- lapply(seq_len(n), function(i) {
      position <- if (is.matrix(order)) order[i, ] else order
      seen <- integer(n_items)
      seen[position] <- seq_len(n_items)
      switch(by, person = seen, scale = seen[scales[seen] == b],
             third = split(seen, rep(1:3, each = n_items / 3))[[b]])
    })
    in_block <- t(vapply(items, function(j) seq_len(n_items) %in% j, logical(n_items)))
    one_by_one <- vapply(seq_len(n), function(i) {
      raw <- answers[i, items[[i]]]
      c(longstring = if (sum(!is.na(raw)) < 2) NA else reference$ref_longstring_row(raw),
        irv = reference$ref_irv_row(raw),
        lazr = reference$ref_lazr_row(raw),
        person_total = reference$ref_person_total(keyed, i, items[[i]]))
    }, numeric(4))
    cbind(t(one_by_one), rpr = reference$ref_rpr(keyed, in_block, scales, ranks))
  })
  as.data.frame(do.call(rbind, out))
}
