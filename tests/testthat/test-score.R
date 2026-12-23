reference <- new.env()
for (file in c("longstring-johnson2005", "irv-marjanovic-2015", "lazr-biemann2025",
               "rpr-goldammer-2024", "person-total-curran-2016")) {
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

# Block by block and person by person, with the oracles.
slow_scores <- function(answers, order, by, seed) {
  n <- nrow(answers)
  n_items <- ncol(answers)
  keyed <- answers
  keyed[, reversed] <- 6L - keyed[, reversed]
  ranks <- with_local_seed(seed, function() replicate(25, order(sample.int(n_items))))
  blocks <- switch(by, person = 1, scale = unique(scales), third = 1:3)
  if (identical(order, "columns")) order <- seq_len(n_items)
  out <- lapply(blocks, function(b) {
    t(vapply(seq_len(n), function(i) {
      position <- if (is.matrix(order)) order[i, ] else order
      seen <- integer(n_items)
      seen[position] <- seq_len(n_items)
      items <- switch(by, person = seen, scale = seen[scales[seen] == b],
                      third = split(seen, rep(1:3, each = n_items / 3))[[b]])
      raw <- answers[i, items]
      longest <- if (sum(!is.na(raw)) < 2) NA else reference$ref_longstring_row(raw)[["longest"]]
      c(longstring = longest,
        irv = reference$ref_irv_row(raw),
        lazr = reference$ref_lazr_row(raw)$value,
        rpr = reference$ref_rpr_person(keyed[i, items], scales[items],
                                       ranks[items, , drop = FALSE]),
        person_total = reference$ref_person_total(keyed, i, items))
    }, numeric(5)))
  })
  as.data.frame(do.call(rbind, out))
}

test_that("all indices equal the oracles, per person, scale and third", {
  for (data in list(answers, holes)) {
    for (order in orders) {
      x <- prepare(data, scales = scales, reverse = reversed, range = c(1, 5), order = order)
      for (by in c("person", "scale", "third")) {
        s <- suppressMessages(cier_score(x, by = by, seed = 5))
        indices <- colnames(s$reasons)
        expected <- slow_scores(data, order, by, seed = 5)
        expect_equal(s$scores[indices], expected[indices], tolerance = 1e-10, label = by)
        expect_identical(unname(is.na(s$reasons)), unname(!is.na(s$scores[indices])))
      }
    }
  }
})

test_that("the oracle comparison covers rpr per third with an order per person", {
  x <- prepare(holes, scales = scales, reverse = reversed, range = c(1, 5), order = per_person)
  s <- cier_score(x, "rpr", "third", seed = 5)
  expect_gt(sum(!is.na(s$scores$rpr)), 10)
  expect_setequal(s$reasons, c(NA, "fewer than 3 scales with answers in both halves",
                               "zero variance"))
})

test_that("John's sequence gives the published Laz.R of 33/49 (Biemann et al., 2025, Eq. 4)", {
  x <- prepare(rbind(reference$ref_lazr_john_sequence(), 1:50), order = "columns")
  expect_equal(cier_score(x, "lazr")$scores$lazr[1], 33 / 49)
})

test_that("a scale with one item has no scores, and leaves rpr of the others alone", {
  x <- prepare(answers, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
  s <- cier_score(x, by = "scale")
  single <- s$scores$scale == "d"
  expect_true(all(is.na(s$scores[single, colnames(s$reasons)])))
  expect_false(anyNA(s$scores[!single, c("longstring", "irv")]))
  expect_false(anyNA(cier_score(x, "rpr")$scores$rpr[1:38]))
})

test_that("constant answers: no variance is NA with this reason, unless keying gives variance", {
  constant <- rbind(3L, 5L, answers[1:10, ])
  score <- function(reverse) {
    x <- prepare(constant, scales = scales, reverse = reverse, range = c(1, 5), order = "columns")
    s <- cier_score(x, seed = 1)
    list(scores = s$scores[1:2, -1], reasons = s$reasons[1:2, ])
  }
  plain <- score(FALSE)
  expect_equal(plain$scores$longstring, c(30, 30))
  expect_equal(plain$scores$irv, c(0, 0))
  expect_equal(plain$scores$lazr, c(1, 1))
  expect_true(all(plain$reasons[, c("rpr", "person_total")] == "zero variance"))
  # the midpoint stays constant when reversed, 5 turns into 1
  mixed <- score(reversed)
  expect_identical(is.na(mixed$scores$person_total), c(TRUE, FALSE))
  expect_identical(is.na(mixed$scores$rpr), c(TRUE, FALSE))
  # equal answers after keying, although the raw answers differ
  mirrored <- constant
  mirrored[1, ] <- ifelse(reversed, 1L, 5L)
  x <- prepare(mirrored, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
  expect_identical(unname(cier_score(x, c("rpr", "person_total"))$reasons[1, ]),
                   rep("zero variance", 2))
})

test_that("person_total: no variance in the item means, and nobody to compare with", {
  flat <- prepare(rbind(1:5, rep(3, 5), rep(4, 5)), reverse = FALSE)
  expect_identical(cier_score(flat, "person_total")$reasons[1, ], c(person_total = "zero variance"))
  alone <- cier_score(prepare(t(1:5), reverse = FALSE), "person_total")
  expect_match(alone$reasons, "answered by this person and by others")
  # item means of many persons may be close without being equal
  close <- rbind(1:3, matrix(3L, 20000, 3))
  close[2, 1] <- 2L
  close[3, 3] <- 4L
  s <- cier_score(prepare(close, reverse = FALSE), "person_total")
  expect_equal(s$scores$person_total[1], 1)
})

test_that("answers may be any whole numbers and ranges may differ between items", {
  wide <- cbind(c(-7L, 100L, 100L), c(2000000000L, 100L, 5L), c(-7L, 100L, 6L), c(-7L, 100L, 7L))
  s <- cier_score(prepare(wide, order = "columns"), c("longstring", "irv", "lazr"))
  expect_equal(s$scores$longstring, c(2, 4, 1))
  expect_equal(s$scores$irv, apply(wide, 1, stats::sd))
  expect_equal(s$scores$lazr[2:3], c(1, 1))
  # reversed item 4 on 0..10: 10 - answer
  x <- prepare(rbind(c(1, 2, 3, 6), c(2, 2, 4, 5), c(1, 3, 3, 9)), range = cbind(0, c(5, 5, 5, 10)),
               reverse = c(FALSE, FALSE, FALSE, TRUE))
  expect_equal(cier_score(x, "person_total")$scores$person_total[1],
               stats::cor(c(1, 2, 3, 4), c(1.5, 2.5, 3.5, 3)))
})

test_that("scores do not depend on the row, and the seed is local", {
  shuffled <- 40:1
  score <- function(rows, by) {
    x <- prepare(holes[rows, ], scales = scales, reverse = reversed, range = c(1, 5),
                 order = per_person[rows, ], seconds = abs(answers[rows, ]))
    cier_score(x, by = by, seed = 3)$scores
  }
  for (by in c("person", "third")) {
    forward <- score(1:40, by)
    backward <- score(shuffled, by)
    backward$person <- shuffled[backward$person]
    keys <- intersect(c("third", "person"), names(forward))
    sorted <- backward[do.call(order, unname(backward[keys])), ]
    expect_identical(unname(as.list(sorted)), unname(as.list(forward)))
  }
  set.seed(1)
  expected <- runif(1)
  set.seed(1)
  score(1:40, "person")
  expect_identical(runif(1), expected)
})

test_that("a person without an order lacks only what needs it", {
  order <- replace(per_person, cbind(4, 7), NA)
  x <- prepare(answers, scales = scales, reverse = reversed, range = c(1, 5), order = order,
               seconds = answers)
  complete <- prepare(answers, scales = scales, reverse = reversed, range = c(1, 5),
                      order = per_person, seconds = answers)
  s <- cier_score(x, seed = 1)
  needs <- c("longstring", "lazr")
  expect_identical(unique(s$reasons[4, needs]), "presented position of an item missing")
  expect_true(all(is.na(s$scores[4, needs])))
  s$scores[4, needs] <- cier_score(complete)$scores[4, needs]
  expect_equal(s$scores, cier_score(complete, seed = 1)$scores)
  third <- cier_score(x, by = "third")
  expect_true(all(is.na(third$scores[third$scores$person == 4, colnames(third$reasons)])))
})

test_that("time is the mean per item, and NA where it is not known", {
  score <- function(seconds, by = "person", order = "columns") {
    x <- prepare(answers[1:3, 1:18], scales = scales[1:18], seconds = seconds, order = order)
    cier_score(x, "time", by)$scores$time
  }
  expect_equal(score(c(18, 36, NA)), c(1, 2, NA))
  expect_equal(score(rbind(c(10, 26), c(9, NA), c(0, 9))), c(2, NA, .5))
  items <- matrix(c(1:36, rep(NA, 18)), 3, byrow = TRUE)
  items[1, 18] <- NA
  expect_equal(score(items), c(9, 27.5, NA))
  of_a <- which(scales[1:18] == "a")
  expect_equal(score(items, "scale")[c(1, 10, 11)], c(mean(items[1, of_a]), 5, 23))
  expect_equal(score(items, "third")[c(1, 7, 8)], c(3.5, 15, 33.5))
  each <- rbind(1:18, 18:1, 1:18)
  expect_equal(score(items, "third", each)[c(1, 2, 7, 8)], c(3.5, 33.5, 15, 21.5))
})

test_that("an index that cannot be computed is NA with a reason and a message if asked for", {
  x <- prepare(answers, scales = scales, order = "columns")
  expect_no_message(s <- cier_score(x))
  expect_identical(colnames(s$reasons), c("longstring", "irv", "lazr"))
  expect_message(s <- cier_score(x, c("irv", "rpr")), class = "cier_message_score")
  expect_true(all(is.na(s$scores$rpr)))
  expect_match(s$reasons[, "rpr"], "reverse", fixed = TRUE)
  expect_error(cier_score(x, "rpr"), class = "cier_error_no_index")
  expect_error(cier_score(prepare(unname(answers)), by = "scale"), class = "cier_error_no_index")
  expect_error(cier_score(x, "evenodd"), class = "cier_error_input")
  expect_error(cier_score(answers), class = "cier_error_input")
  expect_error(cier_score(x, seed = "a"), class = "cier_error_input")
})

test_that("print() shows the tail to look at and why scores are missing", {
  x <- prepare(holes, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
  s <- cier_score(x, by = "scale")
  expect_output(print(s), "40 persons x 4 scales")
  expect_output(print(s), "irv +low")
  expect_output(print(s), "irv: fewer than 2 answers (", fixed = TRUE)
})
