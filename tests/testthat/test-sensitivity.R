reference <- new.env()
sys.source(test_path("..", "reference", "ref-random-removal.R"), reference)

keyed <- function(answers) {
  answers[, reversed] <- 6L - answers[, reversed]
  answers
}
excluded <- function(x, persons) {
  new_cier_action(x, "person", "exclude", "r", seq_len(nrow(x$responses)) %in% persons)
}
prepared <- function(answers) {
  prepare(answers, scales = scales, reverse = reversed, range = c(1, 5), order = "columns")
}

test_that("statistics, 95% limit and rank equal the slow oracle, also with missing answers", {
  for (data in list(answers, holes)) {
    x <- prepared(data)
    out <- which(seq_len(40) %in% c(1, 5, 12, 33, 40)) # person 1 has no answers in `holes`
    s <- cier_sensitivity(excluded(x, out), draws = 39, seed = 7)$statistics
    before <- reference$ref_statistics(keyed(data), scales)
    after <- reference$ref_statistics(keyed(data)[-out, ], scales)
    expect_equal(s$all_data, before, tolerance = 1e-10)
    expect_equal(s$cleaned, after, tolerance = 1e-10)
    expect_equal(s$difference, after - before, tolerance = 1e-10)

    units <- which(rowSums(!is.na(data)) > 0)
    k <- length(intersect(out, units))
    drawn <- with_local_seed(7, function() replicate(39, units[sample.int(length(units))]))
    random <- apply(drawn[seq_len(k), ], 2, function(persons) {
      reference$ref_statistics(keyed(data)[-persons, ], scales) - before
    })
    expected <- lapply(seq_along(before), function(i) {
      reference$ref_rank(round(after - before, 10)[i], round(random, 10)[i, ])
    })
    expect_equal(s$rank, sapply(expected, `[[`, "rank"))
    expect_equal(s$random_95, sapply(expected, `[[`, "random_95"), tolerance = 1e-9)
    # the scale with a single item has neither alpha nor item-rest correlation
    expect_identical(s$of[s$statistic == "alpha"], c("a", "b", "c"))
    expect_identical(sum(s$statistic == "item_rest"), 29L)
  }
})

test_that("rank by hand: ties and draws without a result count against a small rank", {
  random <- rbind(c(1:18, NA), c(rep(2, 3), rep(0, 16)), 1:19)
  placed <- rank_change(c(0, 0, 0), c(-18, 2 + 1e-12, NA), random)
  expect_identical(placed$rank, c(3, 4, NA))
  expect_identical(placed$random_95, c(NA, 2, NA))
  expect_identical(placed$na_draws, c(1, 0, NA))
  # beyond the limit is the same as among the 5% largest
  expect_identical(rank_change(0, 19.5, t(1:19))[1:2], list(random_95 = 19, rank = 1))
  expect_identical(rank_change(0, 19, t(1:19))$rank, 2)
  # tiny values are not noise, but the last digits of large ones are
  expect_identical(rank_change(1e-15, 1.95e-14, 1e-15 * t(1:19))$rank, 1)
  expect_identical(rank_change(100, 0, 1e-14 * t(1:19))$rank, 20)
})

test_that("if a rule flags at random, every rank is equally likely", {
  x <- prepare(answers, scales = scales, reverse = FALSE)
  rank <- with_local_seed(5, function() {
    replicate(500, {
      d <- excluded(x, sample.int(40, 4))
      cier_sensitivity(d, statistic = c("mean", "cor"), draws = 19)$statistics$rank[c(1, 5)]
    })
  })
  for (i in 1:2) {
    expect_lt(abs(mean(rank[i, ] == 1) - .05), 4 * sqrt(.05 * .95 / 500))
    expect_lt(abs(mean(rank[i, ]) - 10.5), 4 * sqrt((20^2 - 1) / 12 / 500))
  }
})

test_that("the first random removal is that of cier_random()", {
  x <- prepared(holes)
  d <- excluded(x, 2:9)
  seen <- list()
  watch <- function(answers) {
    seen <<- c(seen, list(rownames(answers)))
    nrow(answers)
  }
  s <- cier_sensitivity(d, statistic = watch, draws = 19, seed = 3)
  expect_identical(seen[1:3], list(as.character(1:40), rownames(d$data),
                                   rownames(cier_random(d, seed = 3)$data)))
  expect_identical(s$statistics[c("all_data", "cleaned", "rank")],
                   data.frame(all_data = 40, cleaned = 32, rank = 20))
})

test_that("several actions share the draws, and partial has no rank", {
  x <- prepared(answers)
  blocks <- new_cier_action(x, "scale", "partial", "r", seq_len(160) %in% c(3, 50, 90))
  s <- cier_sensitivity(few = excluded(x, 1:3), many = excluded(x, 1:9), blocks, draws = 19,
                        seed = 1)
  expect_identical(s$actions$action, c("few", "many", "r per scale"))
  one <- cier_sensitivity(many = excluded(x, 1:9), draws = 19, seed = 1)$statistics
  expect_equal(s$statistics[s$statistics$action == "many", ], one, ignore_attr = TRUE)
  partial <- s$statistics[s$statistics$action == "r per scale", ]
  expect_true(all(is.na(partial$rank)))
  expect_equal(partial$cleaned,
               reference$ref_statistics(replace(keyed(answers), blocks$mask, NA), scales),
               tolerance = 1e-10)
  expect_output(print(s), "r per scale: 3 of 160 person x scale blocks set to NA")
  expect_output(print(s), "19 random removals")
  expect_output(print(s), "Methods for missing data")
})

test_that("what cannot be computed is NA", {
  x <- prepare(rbind(c(1, 2, 3, 3), c(2, 1, 3, 3), c(4, 5, 3, 3)), scales = c("a", "a", "b", "b"),
               reverse = FALSE)
  s <- cier_sensitivity(excluded(x, integer(0)), draws = 19)$statistics
  undefined <- s$statistic == "cor" |
    s$statistic %in% c("alpha", "item_rest") & s$of %in% c("b", "item3", "item4")
  expect_identical(is.na(s$all_data), undefined)
  expect_true(all(is.na(s$rank)))
  expect_true(all(is.na(cier_sensitivity(excluded(x, 1:3), draws = 19)$statistics$cleaned)))
  expect_no_warning(cier_sensitivity(excluded(x, 1:2), draws = 19))
  alone <- prepare(t(1:4), scales = c("a", "a", "b", "b"), reverse = FALSE)
  s <- cier_sensitivity(excluded(alone, integer(0)), draws = 19)$statistics
  expect_identical(is.na(s$all_data), rep(c(FALSE, TRUE), c(2, 9)))
  # varies in all data, but not among those who are left
  left <- cbind(3L, answers[, 2:6])
  left[1:5, 1] <- c(1L, 5L, 2L, 5L, 1L)
  x <- prepare(left, scales = c("a", "b", "b", "b", "c", "c"), reverse = FALSE)
  s <- cier_sensitivity(excluded(x, 1:5), statistic = c("sd", "cor"), draws = 19)$statistics
  expect_identical(s$cleaned[1], 0)
  expect_identical(is.na(s$cleaned), rep(c(FALSE, TRUE, FALSE), c(3, 2, 1)))
  expect_identical(is.na(s$rank), is.na(s$cleaned))
})

test_that("alpha is NA if a covariance would rest on one person, or if nothing varies", {
  alpha <- sapply(1:40, function(seed) {
    y <- with_local_seed(seed, function() matrix(sample(1:5, 31 * 3, TRUE), 31))
    y[seq(1, 29, 2), 1] <- NA
    y[seq(2, 28, 2), 2] <- NA # only persons 30 and 31 answered both, and 31 is left out
    cronbach_alpha(y, cbind(rep(1:0, c(30, 1))))
  })
  expect_true(all(is.na(alpha)))
  # persons 1 to 5 are left, with the same answers
  same <- sapply(1:5, function(k) {
    cronbach_alpha(replace(answers[, 1:6], cbind(1:5, rep(1:6, each = 5)), k),
                   cbind(rep(1:0, c(5, 35))))
  })
  expect_true(all(is.na(same)))
})

test_that("statistics that the scales do not allow", {
  one <- excluded(prepare(answers, scales = rep("a", 30), reverse = FALSE), 1:3)
  expect_error(cier_sensitivity(one, statistic = "cor"), "two scales", class = "cier_error_input")
  expect_identical(unique(cier_sensitivity(one, draws = 19)$statistics$statistic),
                   c("mean", "sd", "alpha", "item_rest"))
  single <- excluded(prepare(answers[, 1:3], scales = letters[1:3], reverse = FALSE), 1:3)
  expect_error(cier_sensitivity(single, statistic = "alpha"), "two items",
               class = "cier_error_input")
  expect_identical(unique(cier_sensitivity(single, draws = 19)$statistics$statistic),
                   c("mean", "sd", "cor"))
})

test_that("functions of the user, and wrong input", {
  x <- prepare(answers, scales = scales)
  d <- excluded(x, 1:4)
  expect_error(cier_sensitivity(d), class = "cier_error_input")
  # raw answers without a stated keying
  expect_message(
    s <- cier_sensitivity(d, statistic = function(a) c(m = mean(a), range(a)), draws = 19),
    class = "cier_message_sensitivity"
  )
  expect_identical(s$statistics$statistic, c("m", "value2", "value3"))
  expect_equal(s$statistics$all_data[1], mean(answers))
  x <- prepared(answers)
  d <- excluded(x, 1:4)
  s <- cier_sensitivity(d, statistic = mean, draws = 19)
  expect_equal(s$statistics$all_data, mean(keyed(answers)))
  sometimes <- function(a) if ("1" %in% rownames(a)) c(m = mean(a), s = sd(a)) else NA
  s <- cier_sensitivity(excluded(x, 2:20), statistic = sometimes, draws = 19, seed = 1)
  expect_identical(s$statistics$statistic, c("m", "s"))
  expect_true(all(s$statistics$na_draws > 0))
  never <- cier_sensitivity(d, statistic = function(a) NA, draws = 19)$statistics
  expect_true(is.na(never$all_data) && is.na(never$rank))
  expect_output(print(s), "na_draws: random removals without a result")
  # no result for all data, but one without person 1
  for (none in list(c(m = NA), NA)) {
    later <- function(a) if ("1" %in% rownames(a)) none else c(m = mean(a))
    partial <- new_cier_action(x, "scale", "partial", "p", seq_len(160) == 3)
    s <- cier_sensitivity(partial, d, statistic = later, draws = 19)$statistics
    expect_identical(s$statistic, c("m", "m"))
    expect_true(all(is.na(s[c("all_data", "difference", "random_95", "rank", "na_draws")])))
    expect_equal(s$cleaned, c(NA, mean(keyed(answers)[-(1:4), ])))
  }
  later <- function(a) if ("1" %in% rownames(a)) c(m = NA) else mean(a)
  s <- cier_sensitivity(d, statistic = later, draws = 19)$statistics
  expect_identical(s$statistic, "value1")
  later <- function(a) if ("1" %in% rownames(a)) NA else c(m = mean(a), s = sd(a))
  s <- cier_sensitivity(d, statistic = later, draws = 19)$statistics
  expect_identical(s$statistic, c("m", "s"))
  expect_identical(is.na(s$cleaned), c(FALSE, FALSE))
  other <- excluded(prepared(holes), 1:4)
  expect_error(cier_sensitivity(d, other), class = "cier_error_input")
  expect_error(cier_sensitivity(d, d), class = "cier_error_input")
  expect_error(cier_sensitivity(), class = "cier_error_input")
  error <- expect_error(cier_sensitivity(d, x, statistics = "mean"), class = "cier_error_input")
  expect_identical(error$data$names, "statistics")
  expect_error(cier_sensitivity(d, statistic = "omega"), class = "cier_error_input")
  expect_error(cier_sensitivity(d, statistic = function(a) "a"), class = "cier_error_input")
  expect_error(cier_sensitivity(d, statistic = function(a) seq_len(nrow(a))),
               class = "cier_error_input")
  expect_error(cier_sensitivity(d, statistic = function(a) sort(colMeans(a))),
               class = "cier_error_input")
  expect_error(cier_sensitivity(d, draws = 10), class = "cier_error_input")
  expect_error(cier_sensitivity(d, seed = "a"), class = "cier_error_input")
})
