# 5 persons, 3 scales x 2 items, complete and valid
responses <- matrix(rep(1:5, length.out = 30), 5, 6, dimnames = list(
  NULL, c("ext_1", "agr_1", "opn_1", "ext_2_R", "agr_2", "opn_2")
))
prepare <- function(...) suppressMessages(cier_prepare(...))
full <- function(...) {
  args <- utils::modifyList(list(responses = responses, reverse = "ext_2_R", range = c(1, 5),
                                 order = "columns", seconds = rep(60, 5)), list(...),
                            keep.null = TRUE)
  do.call(prepare, args)
}
possible <- function(x, by = "person") names(which(is.na(index_reasons(x, by))))
all_indices <- c("longstring", "irv", "lazr", "rpr", "person_total", "time")

test_that("everything is possible when everything is stated", {
  expect_identical(possible(full()), all_indices)
  item_times <- full(seconds = matrix(3, 5, 6))
  expect_identical(possible(item_times, "scale"), setdiff(all_indices, "rpr"))
  expect_identical(possible(item_times, "third"), setdiff(all_indices, "rpr"))
})

test_that("rpr per third needs a third with 2 items of each of 3 scales", {
  # 3 scales x 6 items in mixed columns
  mixed <- matrix(1:5, 5, 18, dimnames = list(NULL, paste0(c("a", "b", "c"), rep(1:6, each = 3))))
  blocked <- c(matrix(1:18, 3, byrow = TRUE))
  given <- function(order) {
    "rpr" %in% possible(prepare(mixed, reverse = FALSE, order = order), "third")
  }
  expect_true(given("columns"))
  expect_false(given(blocked))
  expect_true(given(rbind(blocked, blocked, 1:18, 1:18, 1:18)))
  expect_identical(tabulate(thirds(44)), c(15L, 15L, 14L))
  expect_identical(tabulate(thirds(7)), c(3L, 2L, 2L))
})

test_that("unknown and unstated order withhold exactly what needs the order", {
  for (order in list("unknown", NULL)) {
    x <- full(order = order)
    expect_null(x$order$position)
    expect_identical(possible(x), setdiff(all_indices, c("longstring", "lazr")))
    expect_identical(possible(x, "scale"), c("irv", "person_total"))
    expect_identical(possible(x, "third"), character(0))
  }
})

test_that("missing keying, scales and times withhold what needs them", {
  expect_identical(possible(full(reverse = NULL)), setdiff(all_indices, c("rpr", "person_total")))
  expect_identical(possible(full(seconds = NULL)), setdiff(all_indices, "time"))
  expect_false("time" %in% possible(full(), "scale"))
  expect_false("time" %in% possible(full(seconds = matrix(9, 5, 3)), "third"))
  expect_false("rpr" %in% possible(full(scales = rep(c("a", "b"), 3))))
  # a third scale with a single item does not count
  expect_false("rpr" %in% possible(full(scales = c("a", "a", "b", "b", "b", "c"))))
  bare <- full(responses = unname(responses), reverse = FALSE)
  expect_identical(possible(bare, "scale"), character(0))
})

test_that("cier_prepare() says what it assumed and stays silent otherwise", {
  expect_message(cier_prepare(responses), class = "cier_message_prepare")
  expect_no_message(cier_prepare(responses, scales = rep(c("a", "b", "c"), 2), reverse = FALSE,
                                 range = c(1, 5), order = "unknown"))
})

test_that("one message names what is easily stated wrong, and only that", {
  # What the message says beyond that for complete input
  told <- function(...) {
    args <- list(responses = responses, scales = rep("a", 6), reverse = FALSE, range = c(1, 5),
                 order = "columns")
    said <- character(0)
    withCallingHandlers(
      do.call(cier_prepare, utils::modifyList(args, list(...), keep.null = TRUE)),
      cier_message_prepare = function(m) {
        said <<- c(said, gsub("\\s+", " ", cli::ansi_strip(conditionMessage(m))))
        rlang::cnd_muffle(m)
      }
    )
    expect_lte(length(said), 1L)
    said
  }
  expect_length(told(), 0L)
  coded <- replace(responses, 1, -99)
  expect_match(told(responses = coded, range = NULL), "`range` not stated, answers from -99 to 5",
               fixed = TRUE)
  expect_length(told(seconds = rep(NA_real_, 5)), 0L)
  expect_match(told(seconds = rep(6e5, 5)), "100000 s per item", fixed = TRUE)
  expect_match(told(seconds = rep(24000, 5)), "4000 s per item", fixed = TRUE)

  mixed <- cbind(rep(0:1, 3), rep(c(5, 7), 3))
  expect_match(told(range = mixed), "different answer formats (0 to 5 and 1 to 7)", fixed = TRUE)
  # irv and longstring suffer from it as well, and need no keying.
  expect_match(told(range = mixed, reverse = NULL), "different answer formats", fixed = TRUE)

  with_gender <- cbind(responses, gender = 1L)
  expect_match(told(responses = with_gender, scales = NULL), "\"gender\": no number at the end")
  expect_length(told(responses = with_gender, scales = rep("a", 7)), 0L)
  expect_no_match(told(responses = unname(responses), scales = NULL), "no number")
  # Names without any number say nothing about single columns.
  letters_only <- `colnames<-`(responses, letters[1:6])
  expect_match(told(responses = letters_only, scales = NULL), "`cier_sensitivity()` only",
               fixed = TRUE)
  expect_no_match(told(responses = letters_only, scales = NULL), "no number")
})

test_that("scales are read from names only where the names show them", {
  expect_identical(full()$scales, c("ext", "agr", "opn", "ext", "agr", "opn"))
  bfi <- detect_scales(names(bfi_careless)[1:44])
  expect_identical(c(table(bfi)), c(v_BFI_AG = 9L, v_BFI_CON = 9L, v_BFI_EX = 8L,
                                    v_BFI_NEU = 8L, v_BFI_OP = 10L))
  expect_identical(detect_scales(c("Q1_1", "Q1_2", "Q2_1", "Q2_2")), c("Q1", "Q1", "Q2", "Q2"))
  expect_null(detect_scales(c("item1", "item2", "item3", "item4")))
  expect_null(detect_scales(c("ext_1", "ext_2", "agr_1", "agr_2", "age")))
  expect_null(detect_scales(c("ext1_t2", "ext2_t2", "agr1_t2", "agr2_t2")))
  expect_null(detect_scales(c("1", "2", "3", "4")))
})

test_that("names in another encoding than declared are neither a warning nor blamed", {
  latin1 <- `colnames<-`(responses, paste0("m\xfcde_", 1:6))
  expect_no_warning(expect_no_message(
    cier_prepare(latin1, scales = rep("a", 6), reverse = FALSE, range = c(1, 5), order = "columns")
  ))
  expect_no_warning(expect_no_message(
    cier_prepare(latin1), message = "no number"
  ))
  expect_identical(detect_scales(c("m\u00fcde_1", "m\u00fcde_2", "a1", "a2")),
                   rep(c("m\u00fcde", "a"), each = 2))
})

test_that("item information is matched by name where names match", {
  shuffled <- c(4, 2, 6, 1, 3, 5)
  items <- colnames(responses)
  named <- function(x) stats::setNames(x, items)[shuffled]
  keyed <- items == "ext_2_R"
  ranges <- cbind(rep(1, 6), 5:10)
  x <- full(scales = named(letters[1:6]), reverse = named(keyed), order = named(6:1),
            range = `rownames<-`(ranges, items)[shuffled, ])
  expect_identical(x$scales, letters[1:6])
  expect_identical(x$reverse, keyed)
  expect_identical(x$order$position, 6:1)
  expect_equal(unname(x$range), ranges)
  by_person <- matrix(6:1, 5, 6, byrow = TRUE, dimnames = list(NULL, items))[, shuffled]
  x <- full(order = by_person, seconds = by_person)
  expect_identical(x$order$position[2, ], 6:1)
  expect_equal(x$seconds$values[2, ], 6:1)
  expect_error(full(scales = stats::setNames(letters[1:6], c(items[1:5], "other"))),
               class = "cier_error_input")
})

test_that("invalid input is an error", {
  bad <- list(
    list(responses = 1:5),
    list(responses = responses / 2),
    list(responses = data.frame(ext_1 = 1:2, id = c("a", "b"))),
    list(responses = data.frame(ext_1 = 1:2, check = c(TRUE, FALSE))),
    list(responses = data.frame(a = 1:2, b = I(matrix(1:4, 2)))),
    list(responses = replace(responses, 1, Inf)),
    list(responses = replace(responses, 1, 3e9)),
    list(responses = responses[0, ]),
    list(responses = `colnames<-`(responses, rep("a", 6))),
    list(scales = c("a", "b")),
    list(scales = c(NA, "a", "a", "b", "b", "b")),
    list(reverse = "no_item"),
    list(reverse = character(0)),
    list(reverse = c(TRUE, NA, FALSE, FALSE, FALSE, FALSE)),
    list(reverse = c(TRUE, FALSE)),
    list(range = NULL),
    list(range = c(5, 1)),
    list(range = c(1, 4)),
    list(range = 5),
    list(range = array(1:3)),
    list(range = c(1, Inf)),
    list(range = c(1, 5.5)),
    list(order = "random"),
    list(order = 1:5),
    list(order = matrix(1:6, 4, 6, byrow = TRUE)),
    list(order = c(1, 2, 3, 4, 5, 5)),
    list(order = c(1:5, NA)),
    list(order = 1:6 / 2),
    list(seconds = rep(60, 4)),
    list(seconds = c(0, 1, 1, 1, 1)),
    list(seconds = matrix(-1, 5, 6)),
    list(seconds = matrix(1, 5, 7)),
    list(seconds = matrix(1, 5, 2, dimnames = list(NULL, c("ext_1", "agr_1"))))
  )
  for (args in bad) {
    expect_error(do.call(full, args), class = "cier_error_input", label = deparse1(args))
  }
})

test_that("answers outside the range are an error that names the columns", {
  with_id <- cbind(id = 101:105, responses)
  with_id[2, "opn_2"] <- -99
  error <- expect_error(full(responses = with_id), class = "cier_error_input")
  expect_identical(error$data$items, c("id", "opn_2"))
  # the range itself can be wrong
  error <- expect_error(full(range = c(1, 4)), class = "cier_error_input")
  expect_identical(error$data$answers, c(1L, 5L))
})

test_that("missing answers and range per item are kept", {
  answers <- replace(responses, 7, NA)
  x <- full(responses = as.data.frame(answers), range = cbind(1, c(5, 5, 5, 7, 5, 5)))
  expect_equal(x$responses, answers)
  expect_identical(unname(x$range[, "max"]), c(5, 5, 5, 7, 5, 5))
})

test_that("declared missing codes are missing", {
  # as read by haven, which is not loaded here
  spss <- function(x, ...) structure(x, ..., class = c("haven_labelled_spss", "haven_labelled"))
  answers <- data.frame(a = 1:4, b = 1:4)
  answers$a <- spss(c(1, 2, 99, NA), na_values = c(98, 99))
  answers$b <- spss(c(-5, 0, 3, NA), na_range = c(-Inf, -1))
  expect_identical(unname(prepare(answers)$responses), cbind(c(1L, 2L, NA, NA), c(NA, 0L, 3L, NA)))
})

test_that("names that match no item are reported, and position decides", {
  upper <- stats::setNames(letters[1:6], toupper(colnames(responses)))
  told <- function(...) {
    args <- list(responses, scales = letters[1:6], reverse = FALSE, order = "unknown")
    do.call(cier_prepare, utils::modifyList(args, list(...)))
  }
  expect_message(x <- told(scales = upper), class = "cier_message_prepare")
  expect_identical(x$scales, letters[1:6])
  pages <- matrix(9, 5, 2, dimnames = list(NULL, c("page_1", "page_2")))
  expect_no_message(told(seconds = pages), message = "match no item")
})

test_that("row numbers of a data frame are not item names", {
  numbered <- `colnames<-`(responses[, 1:4], c("3", "1", "2", "4"))
  x <- prepare(numbered, range = data.frame(min = 1, max = 5:8))
  expect_equal(unname(x$range[, "max"]), 5:8)
  named <- data.frame(min = 1, max = 5:8, row.names = c("1", "2", "3", "4"))
  expect_equal(unname(prepare(numbered, range = named)$range[, "max"]), c(7, 5, 6, 8))
})

test_that("one-dimensional arrays, e.g. from tapply(), are vectors", {
  totals <- tapply(rep(30, 10), rep(1:5, 2), sum)
  expect_equal(c(full(seconds = totals)$seconds$values), rep(60, 5))
  expect_identical(full(order = array(6:1))$order$position, 6:1)
  expect_equal(unname(full(range = array(c(1, 5)))$range[1, ]), c(1, 5))
})

test_that("time differences are converted to seconds", {
  minutes <- as.difftime(1:5, units = "mins")
  expect_equal(c(full(seconds = minutes)$seconds$values), 60 * 1:5)
  expect_equal(c(full(seconds = data.frame(total = minutes))$seconds$values), 60 * 1:5)
  # not for a matrix, but the suggested conversion works and keeps the names
  shuffled <- responses[, 6:1]
  seconds <- structure(shuffled, class = "difftime", units = "mins")
  error <- expect_error(full(seconds = seconds), class = "cier_error_input")
  for (step in error$data$convert) eval(str2lang(step))
  expect_equal(full(seconds = seconds)$seconds$values, 60 * unname(responses))
})

test_that("a vector of times is checked like a column of a data frame", {
  # a missing code declared in SPSS, as read by haven
  coded <- structure(c(9999, 60, 70, 80, NA), na_values = 9999)
  for (seconds in list(coded, data.frame(total = coded))) {
    expect_identical(c(full(seconds = seconds)$seconds$values), c(NA, 60, 70, 80, NA))
  }
  clock <- as.POSIXct("2026-01-01", tz = "UTC") + 1:5
  for (seconds in list(clock, as.POSIXlt(clock), data.frame(total = clock), as.list(1:5))) {
    expect_error(full(seconds = seconds), class = "cier_error_input")
  }
  some_named <- stats::setNames(1:5, c("a", NA, "b", "c", "d"))
  expect_equal(c(full(seconds = some_named)$seconds$values), 1:5)
})

test_that("the unit of the times follows from their shape", {
  expect_identical(full()$seconds$unit, "total")
  expect_identical(full(seconds = matrix(9, 5, 3))$seconds$unit, "page")
  expect_identical(full(seconds = matrix(3, 5, 6))$seconds$unit, "item")
})

test_that("print() always shows the range of the answers", {
  coded <- replace(responses, 1, -99)
  expect_output(print(prepare(coded)), "not stated, answers from -99 to 5", fixed = TRUE)
  expect_output(print(full(range = c(0, 7))), "0 to 7, answers from 1 to 5", fixed = TRUE)
  expect_output(print(prepare(replace(responses, TRUE, NA))), "not stated, no answers",
                fixed = TRUE)
})

test_that("print() spells out the sequence and the reasons", {
  x <- full(order = c(2, 3, 1, 4, 5, 6), seconds = NULL)
  expect_output(print(x), "Person 1 saw opn_1, ext_1, agr_1, ext_2_R")
  expect_output(print(x), "time: times not stated", fixed = TRUE)
  some_missing <- full(seconds = replace(matrix(3, 5, 6), cbind(1:5, 1:5), NA))
  expect_output(print(some_missing), "per item, median 3 s per item", fixed = TRUE)
  expect_output(print(full(order = "unknown")), "longstring: presented order unknown", fixed = TRUE)
  expect_output(print(full(order = "unknown")), "irv, rpr, person_total per third: presented order",
                fixed = TRUE)
})
