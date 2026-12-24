test_that("all indices equal the oracles, per person, scale and third", {
  for (data in list(answers, holes)) {
    for (order in orders) {
      x <- prepare(data, scales = scales, reverse = reversed, range = c(1, 5), order = order)
      for (by in c("person", "scale", "third")) {
        s <- suppressMessages(cier_score(x, by = by, seed = 5))
        indices <- colnames(s$reasons)
        ranks <- with_local_seed(5, function() replicate(25, order(sample.int(30))))
        expected <- slow_scores(data, order, by, ranks)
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

test_that("Laz.R equals the printed examples (Biemann et al., 2025, Table 1)", {
  # First 10, 20, ..., 50 items. NA: .57 and .64 are printed, but Eq. 3 gives .577 and .645.
  printed <- read.table(colClasses = c("character", rep("numeric", 5)), text = "
    11111111112222222222333333333344444444445555555555 1.00 .91 .88 .86 .85
    11122233344455511122233344455511122233344455511122  .56 .57 .58 .56 .56
    11111222223333344444555556666677777111112222233333  .82 .75 .72 .71 .70
    11122233344455566677711122233344455566677711122233  .56 .58  NA .56 .56
    12345432123454321234543212345432123454321234543212  .67 .64  NA .63 .63
    12345676543212345676543212345676543212345676543212  .78 .65 .60 .59 .59
    45214215113443542155112443344225455242155414515435  .56 .41 .33 .29 .27
    45555131334254524451433551413532243331254225415135  .72 .44 .35 .30 .28
    11272625321364576441472674546644751767275621474615  .67 .40 .30 .27 .24
    53521322311143266411411774175532121526123136144625  .44 .41 .37 .34 .27")
  patterns <- t(sapply(strsplit(printed$V1, ""), as.integer))
  for (k in 1:5) {
    lazr <- cier_score(prepare(patterns[, 1:(10 * k)], order = "columns"), "lazr")$scores$lazr
    expect_lt(max(abs(lazr - printed[[k + 1]]), na.rm = TRUE), .005 + 1e-9)
  }
})

test_that("rpr equals the printed examples (Goldammer et al., 2024, Tables 1 to 3)", {
  careful <- c(4, 3, 4, 4, 4, 3, 4, 4, 3, 3, 3, 3, 2, 3, 3, 3, 3, 4, 3, 4)
  careless <- c(6, 5, 1, 5, 3, 2, 5, 1, 4, 1, 2, 5, 6, 5, 1, 6, 1, 1, 1, 5)
  x <- prepare(rbind(careful, careless), scales = rep(1:5, each = 4), reverse = FALSE)
  # items in the first half of each scale: even ones (Table 2), three random splits (Table 3)
  first <- list(c(2, 4, 2, 4, 2, 4, 2, 4, 2, 4), c(1, 2, 2, 4, 2, 4, 1, 3, 1, 3),
                c(3, 4, 2, 4, 1, 2, 3, 4, 1, 4), c(1, 3, 2, 4, 1, 4, 1, 2, 1, 2))
  items <- sapply(first, function(i) {
    i <- i + rep(4 * 0:4, each = 2)
    as.integer(c(i, setdiff(1:20, i)))
  })
  rpr <- function(splits) {
    c(rpr_cpp(x$responses, numeric(20), rep(1, 20), rep(1:5, each = 4), 5L, matrix(1L, 1, 20), 1L,
              items[, splits, drop = FALSE])$value)
  }
  expect_equal(round(sapply(1:4, rpr), 3), rbind(c(.525, .866, .811, .811),
                                                 c(.178, .025, .263, -.472)))
  expect_equal(round(rpr(2:4), 2), c(.83, -.06))
})

test_that("a scale with one item has no scores, and leaves rpr of the others alone", {
  x <- prepare(answers, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
  s <- cier_score(x, by = "scale")
  single <- s$scores$scale == "d"
  expect_true(all(is.na(s$scores[single, colnames(s$reasons)])))
  expect_false(anyNA(s$scores[!single, c("longstring", "irv")]))
  expect_false(anyNA(cier_score(x, "rpr", seed = 1)$scores$rpr[1:38]))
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
  expect_identical(unname(cier_score(x, c("rpr", "person_total"), seed = 1)$reasons[1, ]),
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
  s$scores[4, needs] <- cier_score(complete, seed = 1)$scores[4, needs]
  expect_equal(s$scores, cier_score(complete, seed = 1)$scores)
  third <- cier_score(x, by = "third", seed = 1)
  expect_true(all(is.na(third$scores[third$scores$person == 4, colnames(third$reasons)])))
})

test_that("a new index in `index_table` that needs the order has no scores without it", {
  local_mocked_bindings(index_table = transform(index_table, order = order | index == "irv"))
  x <- prepare(answers, order = replace(per_person, cbind(4, 7), NA))
  expect_identical(which(is.na(cier_score(x, "irv")$scores$irv)), 4L)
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

test_that("rpr without a seed is reported, and nothing else is", {
  x <- prepare(answers, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
  for (index in list(NULL, "rpr")) {
    expect_message(cier_score(x, index), "uses random splits", class = "cier_message_score")
    expect_no_message(cier_score(x, index, seed = 1))
  }
  expect_no_message(cier_score(x, c("irv", "person_total")))
  expect_no_message(cier_score(x, by = "scale"))
  # asked for, but not computed
  expect_no_message(cier_score(x, c("irv", "rpr"), "scale"),
                    message = "uses random splits")
})

test_that("print() shows the tail to look at and why scores are missing", {
  x <- prepare(holes, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
  s <- cier_score(x, by = "scale")
  expect_output(print(s), "40 persons x 4 scales")
  expect_output(print(s), "irv +low")
  expect_output(print(s), "irv: fewer than 2 answers (", fixed = TRUE)
})
