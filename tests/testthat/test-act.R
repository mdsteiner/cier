# Flags given by hand, one argument per rule.
flags_of <- function(x, by, ...) {
  rules <- data.frame(...)
  n <- nrow(x$responses)
  units <- data.frame(person = rep_len(seq_len(n), nrow(rules)))
  units[[by]] <- if (by != "person") rep(item_blocks(x, by)$labels, each = n) else units$person
  structure(list(flags = cbind(units, rules), n_indices = as.matrix(rules), by = by, x = x),
            class = "cier_flags")
}
small <- matrix(1:24, 4, 6)
small_scales <- c("a", "b", "a", "b", "b", "a")

test_that("exclude: flagged persons go, NA stays and is counted", {
  x <- prepare(small, scales = small_scales, order = "columns")
  d <- cier_act(flags_of(x, "person", r = c(TRUE, NA, FALSE, TRUE)))
  expect_identical(d$kept, c(FALSE, TRUE, TRUE, FALSE))
  expect_identical(unname(d$mask), matrix(c(TRUE, FALSE, FALSE, TRUE), 4, 6))
  expect_identical(unname(as.matrix(d$data)), matrix(small, 4)[2:3, ], ignore_attr = TRUE)
  expect_identical(rownames(d$data), c("2", "3"))
  expect_identical(d$not_evaluated, 1L)
  expect_output(print(d), "2 of 4 persons excluded\n  1 persons not evaluated and kept")
})

test_that("partial: the flagged scale or third of a person, in the order that person saw", {
  flag <- c(TRUE, FALSE, FALSE, NA, FALSE, TRUE, FALSE, FALSE) # persons 1-4 in a, then in b
  x <- prepare(small, scales = small_scales, order = "columns")
  d <- cier_act(flags_of(x, "scale", r = flag), "partial")
  expected <- matrix(FALSE, 4, 6)
  expected[1, c(1, 3, 6)] <- TRUE
  expected[2, c(2, 4, 5)] <- TRUE
  expect_identical(unname(d$mask), expected)
  expect_identical(unname(is.na(as.matrix(d$data))), expected, ignore_attr = TRUE)
  expect_true(all(d$kept))

  # position of each item; person 2 saw items 4 and 6 last, person 3 has no order
  position <- rbind(1:6, c(1, 2, 3, 5, 4, 6), c(NA, 2:6), 6:1)
  x <- prepare(small, scales = small_scales, order = position)
  third <- c(FALSE, FALSE, NA, TRUE, FALSE, FALSE, NA, FALSE, TRUE, TRUE, NA, FALSE)
  d <- cier_act(flags_of(x, "third", r = third), "partial")
  expected <- matrix(FALSE, 4, 6)
  expected[1, 5:6] <- TRUE
  expected[2, c(4, 6)] <- TRUE
  expected[4, 5:6] <- TRUE
  expect_identical(unname(d$mask), expected)
  shared <- prepare(small, scales = small_scales, order = c(1, 2, 3, 5, 4, 6))
  d <- cier_act(flags_of(shared, "third", r = 1:12 == 10), "partial")
  expect_identical(which(d$mask, arr.ind = TRUE)[, 2], c(4L, 6L), ignore_attr = TRUE)

  # person 1 had no answers before, person 2 loses all
  gone <- prepare(rbind(NA, 1:6, 1:6), scales = small_scales)
  d <- cier_act(flags_of(gone, "scale", r = rep(c(NA, TRUE, FALSE), 2)), "partial")
  expect_output(print(d), "1 persons affected, 1 of them without any answer left")
})

test_that("the data go with the flags through all steps", {
  x <- prepare(holes, scales = scales, reverse = reversed, range = c(1, 5), order = per_person)
  for (by in c("person", "scale", "third")) {
    f <- cier_score(x, "irv", by) |> cier_find_cutoff(list(r = cut_share(.2, "irv"))) |> cier_flag()
    d <- cier_act(f, if (by == "person") "exclude" else "partial")
    expect_identical(d$x, x)
    expect_identical(sum(d$removed), f$rates$flagged |> as.integer())
    # also if the user sorts them or keeps only some
    f$flags <- f$flags[order(f$flags$r, f$flags$person), ]
    expect_identical(cier_act(f, d$action), d)
    f$flags <- f$flags[f$flags$r %in% TRUE, ]
    expect_identical(cier_act(f, d$action)$mask, d$mask)
  }
})

test_that("a column of flags that the user added serves as well", {
  x <- prepare(small, scales = small_scales)
  f <- flags_of(x, "person", r = 1:4 == 1)
  f$flags$check <- c(TRUE, NA, FALSE, TRUE)
  expect_identical(cier_act(f, rule = "check"),
                   cier_act(flags_of(x, "person", check = f$flags$check)))
  expect_identical(cier_act(f)$rule, "r")
  expect_error(cier_act(f, rule = "person"), class = "cier_error_input")
  f$flags$check <- c(1, 0, 0, 1) # 1 could also mean passed
  expect_error(cier_act(f, rule = "check"), class = "cier_error_input")
  blocks <- flags_of(x, "scale", r = 1:8 == 1)
  blocks$flags$check <- 1:8 == 6
  expect_identical(which(cier_act(blocks, "partial", "check")$removed), 6L)
  expect_error(cier_act(blocks, "partial", "scale"), class = "cier_error_input")
})

test_that("flags that no longer fit the data are an error", {
  x <- prepare(small, scales = small_scales, order = "columns")
  for (by in c("person", "scale", "third")) {
    f <- flags_of(x, by, r = seq_len(4 * c(person = 1, scale = 2, third = 3)[[by]]) %in% c(2, 4))
    f$flags$r[1] <- NA
    action <- if (by == "person") "exclude" else "partial"
    act_on <- function(flags) cier_act(replace(f, "flags", list(flags)), action)
    dropped <- lapply(unique(c("person", by, "r")), function(name) replace(f$flags, name, NULL))
    renamed <- lapply(unique(c("person", by)), function(name) {
      replace(f$flags, name, list(paste0("new_", f$flags[[name]])))
    })
    beyond <- transform(f$flags, person = person + 4L)
    as_text <- transform(f$flags, r = ifelse(r, "1", "0"))
    for (flags in c(dropped, renamed, list(beyond, as_text))) {
      error <- expect_error(act_on(flags), class = "cier_error_input")
      expect_identical(error$data$arg, "flags")
    }
    # This way of filtering turns a flag that is NA into a row of NA.
    expect_identical(act_on(f$flags[f$flags$r, ]), act_on(f$flags))
    converted <- transform(f$flags, person = factor(person), r = 1 * r)
    expect_identical(act_on(converted), act_on(f$flags))
  }
})

test_that("cier_random() removes as many units, and a part of what a stricter rule removes", {
  x <- prepare(holes, scales = scales, reverse = reversed, range = c(1, 5), order = per_person)
  for (by in c("person", "scale", "third")) {
    n_units <- 40 * c(person = 1, scale = 4, third = 3)[[by]]
    # persons 2 and 3 have some answers, person 1 has none
    f <- flags_of(x, by, few = seq_len(n_units) %in% 11:14, many = seq_len(n_units) %in% 11:30)
    action <- if (by == "person") "exclude" else "partial"
    d <- lapply(c("few", "many"), function(rule) cier_act(f, action, rule))
    for (seed in 1:5) {
      r <- lapply(d, cier_random, seed = seed)
      expect_identical(sapply(r, function(d) sum(d$removed)), c(4L, 20L))
      expect_true(all(r[[2]]$removed[r[[1]]$removed]))
      expect_false(any(r[[2]]$mask[1, ]))
    }
    expect_identical(cier_random(d[[1]], seed = 1), cier_random(d[[1]], seed = 1))
  }
  # every unit is equally likely
  often <- rowSums(with_local_seed(1, function() {
    d <- cier_act(flags_of(prepare(small), "person", r = c(TRUE, FALSE, FALSE, FALSE)))
    replicate(2000, cier_random(d)$removed)
  }))
  expect_true(all(abs(often / 2000 - 1 / 4) < 4 * sqrt(.25 * .75 / 2000)))
})

test_that("persons without an order have no thirds to draw", {
  x <- prepare(small, order = rbind(1:6, 1:6, c(NA, 2:6), 1:6))
  expect_equal(answered_units(x, "third"), setdiff(1:12, c(3, 7, 11)))
})

test_that("nobody or everybody flagged", {
  x <- prepare(small)
  none <- cier_act(flags_of(x, "person", r = rep(FALSE, 4)))
  expect_identical(dim(none$data), c(4L, 6L))
  expect_false(any(cier_random(none)$removed))
  all <- cier_act(flags_of(x, "person", r = rep(TRUE, 4)))
  expect_identical(dim(all$data), c(0L, 6L))
  expect_true(all(cier_random(all)$removed))
})

test_that("data without any answer", {
  x <- prepare(matrix(NA, 4, 6), scales = small_scales, reverse = FALSE)
  d <- cier_act(flags_of(x, "person", r = c(TRUE, NA, NA, NA)))
  expect_false(any(cier_random(d, seed = 1)$removed))
  expect_true(all(is.na(cier_sensitivity(d, draws = 19)$statistics$rank)))
})

test_that("wrong input is an error", {
  x <- prepare(small, scales = small_scales)
  persons <- flags_of(x, "person", r1 = 1:4 == 1, r2 = 1:4 == 2)
  expect_error(cier_act(persons), class = "cier_error_input")
  expect_error(cier_act(persons, rule = "r3"), class = "cier_error_input")
  expect_error(cier_act(persons, "partial", "r1"), class = "cier_error_input")
  expect_error(cier_act(flags_of(x, "scale", a = 1:8 == 1)), class = "cier_error_input")
  expect_error(cier_act(x), class = "cier_error_input")
  expect_error(cier_random(persons), class = "cier_error_input")
  expect_error(cier_random(cier_act(persons, rule = "r1"), seed = "a"), class = "cier_error_input")
})
