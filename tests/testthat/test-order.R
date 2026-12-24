# Oracle: walk through the sequence and note where each item was seen.
slow_position <- function(seen) {
  position <- integer(length(seen))
  for (at in seq_along(seen)) {
    position[seen[at]] <- at
  }
  position
}

# 1 -> 2 -> 3 -> 1 is not its own inverse, so swapping the directions shows.
seen_one <- c(3L, 1L, 2L, 5L, 4L)

test_that("position -> item and back, one order for all", {
  position <- slow_position(seen_one)
  expect_false(identical(position, seen_one))
  expect_identical(presented_items(position), seen_one)
  expect_identical(presented_items(seen_one), position)
})

test_that("position -> item and back, one order per person", {
  seen <- with_local_seed(1, function() t(replicate(50, sample.int(7L))))
  position <- t(apply(seen, 1L, slow_position))
  expect_identical(presented_items(position), seen)
  expect_identical(presented_items(seen), position)

  # the answers in the sequence shown, and back to columns
  answers <- matrix(seq_len(350L), 50L, 7L)
  at <- function(columns) cbind(c(row(columns)), c(columns))
  shown <- matrix(answers[at(presented_items(position))], 50L)
  expect_identical(shown[3L, 1L], answers[3L, seen[3L, 1L]])
  expect_identical(matrix(shown[at(position)], 50L), answers)
})

test_that("cier_prepare() keeps the direction of `order`", {
  answers <- matrix(1:5, 2L, 5L)
  position <- slow_position(seen_one)
  prepared <- function(order) {
    suppressMessages(cier_prepare(answers, order = order))$order$position
  }
  expect_identical(prepared(position), position)
  both <- rbind(position, 1:5, deparse.level = 0)
  expect_identical(prepared(both), both)
  expect_identical(prepared("columns"), 1:5)
})

test_that("one order for all as a vector is checked like a column of a data frame", {
  prepared <- function(order) {
    suppressMessages(cier_prepare(matrix(1L, 2L, 3L), order = order))$order$position
  }
  # a missing code declared in SPSS, as read by haven
  expect_error(prepared(structure(c(99, 2, 1), na_values = 99)), class = "cier_error_input")
  expect_identical(prepared(structure(c(3, 2, 1), na_values = 99)), 3:1)
  error <- expect_error(prepared(c(1, 1, 2)), class = "cier_error_input")
  expect_identical(error$data$rows, 1L)
})

test_that("gaps are closed and an incomplete person is NA, others unchanged", {
  position <- rbind(c(1, NA, 2), c(9, 2, 4), c(3, 2, 1))
  prepared <- suppressMessages(cier_prepare(matrix(1L, 3L, 3L), order = position))
  expect_identical(prepared$order$position, rbind(NA, c(3L, 1L, 2L), 3:1))
  expect_output(print(prepared), "missing for 1). Person 2 saw item2, item3, item1", fixed = TRUE)
})

test_that("duplicated positions are an error that names the rows", {
  position <- rbind(c(1, 1, 2), 1:3, c(1, NA, 1), c(2, 2, 1))
  error <- expect_error(suppressMessages(cier_prepare(matrix(1L, 4L, 3L), order = position)),
                        class = "cier_error_input")
  expect_identical(error$data$rows, c(1L, 4L))
})

test_that("the conversion suggested for item names gives positions", {
  answers <- matrix(1L, 2L, 5L, dimnames = list(NULL, letters[1:5]))
  converted <- function(shown) {
    error <- expect_error(cier_prepare(answers, order = shown), class = "cier_error_input")
    position <- eval(str2lang(error$data$convert), list(responses = answers, order = shown))
    list(position = suppressMessages(cier_prepare(answers, order = position))$order$position,
         columns = error$data$columns)
  }
  expect_identical(converted(letters[seen_one])$position, slow_position(seen_one))
  shown <- rbind(letters[seen_one], letters[1:5])
  expected <- rbind(slow_position(seen_one), 1:5)
  expect_identical(converted(shown)$position, expected)
  as_factors <- data.frame(shown, stringsAsFactors = TRUE)
  expect_identical(converted(as_factors), list(position = expected, columns = names(as_factors)))
  # one sequence for all, in a column or a row
  for (one in list(data.frame(shown[1, ]), as.data.frame(shown[1, , drop = FALSE]))) {
    expect_identical(converted(one)$position, slow_position(seen_one))
  }
  # one row per item instead of one per person
  per_item <- data.frame(position = 1:5, item = letters[seen_one])
  expect_identical(converted(per_item)$position, slow_position(seen_one))
  expect_identical(converted(as.matrix(per_item))$position, slow_position(seen_one))
  # positions next to an ID
  error <- expect_error(cier_prepare(answers, order = data.frame(id = c("x", "y"), expected)),
                        class = "cier_error_input")
  expect_identical(error$data$columns, "id")
})

test_that("the conversion suggested for positions stored as text gives numbers", {
  answers <- matrix(1L, 2L, 5L, dimnames = list(NULL, letters[1:5]))
  position <- rbind(slow_position(seen_one), 1:5)
  as_text <- matrix(as.character(position), 2L)
  given <- list(as_text, as.data.frame(as_text), data.frame(as_text, stringsAsFactors = TRUE),
                as_text[1, ], factor(as_text[1, ]))
  for (order in given) {
    error <- expect_error(cier_prepare(answers, order = order), class = "cier_error_input")
    eval(str2lang(error$data$convert))
    result <- suppressMessages(cier_prepare(answers, order = order))$order$position
    expect_identical(result, if (is.matrix(result)) position else position[1, ])
  }
})
