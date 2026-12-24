reference <- new.env()
for (file in c("chord-biemann-2025", "kneedle-satopaa-2011")) {
  sys.source(test_path("..", "reference", paste0("ref-", file, ".R")), reference)
}

# A cier_score object with given values: one argument per index.
scored <- function(..., by = "person", n_items = 10L) {
  values <- data.frame(...)
  n <- nrow(values) / length(n_items)
  units <- data.frame(person = rep(seq_len(n), length(n_items)))
  if (by != "person") {
    units[[by]] <- rep(seq_along(n_items), each = n)
  }
  reasons <- ifelse(is.na(as.matrix(values)), "a reason", NA)
  new_cier_score(cbind(units, values), reasons, by, stats::setNames(n_items, seq_along(n_items)))
}
find_quietly <- function(...) suppressMessages(cier_find_cutoff(...))
flagged <- function(scores, rule) cier_flag(find_quietly(scores, list(r = rule)))$flags$r

test_that("elbow and kneedle equal the oracles, position to share to quantile", {
  samples <- with_local_seed(1, function() {
    c(lapply(c(30, 101, 500), function(n) rexp(n)),
      lapply(c(30, 101, 500), function(n) c(rnorm(n), rnorm(n %/% 10, 5))),
      list(rnorm(200), runif(50), sqrt(runif(80)), rgeom(300, .4), c(rgeom(300, .4), rep(20, 40))))
  })
  for (x in samples) {
    for (name in c("irv", "lazr")) { # low and high scores suspicious
      sign <- if (name == "irv") -1 else 1
      s <- do.call(scored, stats::setNames(list(sign * x), name))
      for (rule in c("chord", "kneedle")) {
        expected <- reference[[paste0("ref_", rule)]](round(x, 10))
        cut <- if (rule == "chord") cut_elbow(name) else cut_kneedle(name)
        k <- cier_find_cutoff(s, cut)
        expect_equal(k$cutoffs$cutoff, sign * expected$cutoff, tolerance = 1e-9)
        expect_equal(k$cutoffs$nominal, as.numeric(expected$share), tolerance = 1e-12)
        expect_identical(cier_flag(k)$flags[[2]], round(x, 10) > expected$cutoff)
      }
    }
  }
})

test_that("elbow by hand: ties at the knee are not flagged", {
  # Sorted 10 2 1 1 1 0, line 10 8 6 4 2 0: farthest apart at position 2 of 6
  k <- cier_find_cutoff(scored(lazr = c(1, 0, 2, 10, 1, 1)), cut_elbow("lazr"))
  # quantile at 4/6: between the 4th (1) and the 5th (2) smallest, 1 + 1/3 * 1
  expect_equal(k$cutoffs$cutoff, 4 / 3)
  expect_equal(k$cutoffs$nominal, 1 / 3)
  expect_identical(cier_flag(k)$flags$elbow, c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  # 3 of 10 share the top score and the knee lies among the tied scores below them
  tied <- c(9, 9, 9, 1, 1, 1, 1, 1, 1, 0)
  k <- cier_find_cutoff(scored(lazr = tied), cut_elbow("lazr"))
  expect_equal(k$cutoffs$nominal, .4)
  expect_equal(k$cutoffs$cutoff, 1)
  expect_identical(cier_flag(k)$flags$elbow, tied > 1)
})

test_that("share: k = ceiling(share x n) of those with a score, ties flagged too", {
  x <- c(NA, 1:19, NA)
  expect_identical(which(flagged(scored(lazr = x), cut_share(.10, "lazr"))), 19:20)
  expect_identical(which(flagged(scored(irv = x), cut_share(.10, "irv"))), 2:3)
  expect_identical(which(flagged(scored(lazr = x), cut_share(.11, "lazr"))), 18:20)
  # .07 * 100 > 7 in floating point
  expect_identical(sum(flagged(scored(lazr = 1:100), cut_share(.07, "lazr"))), 7L)
  # the most suspicious 5 % are 1 of 20, but 4 share its score
  tied <- c(rep(9, 4), 1:8, 1:8)
  f <- cier_flag(cier_find_cutoff(scored(longstring = tied), cut_share(index = "longstring")))
  expect_identical(which(f$flags$share), 1:4)
  expect_equal(f$rates[c("evaluated", "flagged", "nominal", "realised")],
               data.frame(evaluated = 20, flagged = 4, nominal = .05, realised = .2))
})

test_that("share: at least one is flagged, and never everybody", {
  expect_identical(which(flagged(scored(lazr = 1:9), cut_share(1e-13, "lazr"))), 9L)
  # 2 of 20 wanted, but only one is above the lowest score
  few <- scored(longstring = c(2, rep(1, 19)))
  expect_identical(flagged(few, cut_share(.1, "longstring")), rep(NA, 20))
  expect_identical(which(flagged(few, cut_share(.05, "longstring"))), 1L)
  expect_identical(flagged(few, cut_share(.1)), rep(NA, 20))
})

test_that("the default share is .025 per composite and .05 for an index", {
  s <- scored(lazr = 1:100, rpr = 1:100 / 100)
  f <- cier_flag(cier_find_cutoff(s, list(two = cut_share(), one = cut_share(index = "rpr"))))
  expect_identical(which(f$flags$two), c(1:3, 98:100))
  expect_identical(which(f$flags$one), 1:5)
})

test_that("ties are not broken by floating-point noise", {
  # .1 + .2 > .3 in floating point
  noisy <- scored(lazr = c(.1 + .2, .3, .1, .2))
  expect_identical(which(flagged(noisy, cut_share(.1, "lazr"))), 1:2)
  # 1 and 3 have the same mean of z values, added up in a different order
  z_ties <- scored(longstring = c(4, 5, 4, 5, 5, 4), irv = -c(4, 2, 5, 1, 4, 5),
                   lazr = c(2, 2, 1, 5, 1, 4))
  k <- cier_find_cutoff(z_ties, cut_share(.1))
  expect_identical(sum(cier_flag(k)$flags$share), 2L)
  # sorted 9 6 5 4 3 3 2 2, line 9 8 ... 2: positions 2 to 5 are equally far, the first counts
  k <- cier_find_cutoff(scored(lazr = c(4, 6, 5, 2, 3, 2, 3, 9)), cut_elbow("lazr"))
  expect_equal(k$cutoffs$nominal, 1 / 4)
})

test_that("composites by hand, with NA, and a flag from either one", {
  s <- scored(longstring = c(2, 4, 6), irv = c(2, 1, 0), lazr = c(NA, .2, .4),
              rpr = c(.9, .5, NA), person_total = c(.5, NA, NA))
  k <- cier_find_cutoff(s, cut_share(.3))
  half <- sqrt(.5)
  expect_equal(k$values$invariability, c(-1, mean(c(0, 0, -half)), mean(c(1, 1, half))))
  # one person_total cannot be standardised, so only rpr counts
  expect_equal(k$values$inconsistency, c(-half, half, NA))
  expect_equal(k$cutoffs$indices, c("longstring, irv, lazr", "rpr"))
  expect_equal(unname(k$n_indices), cbind(c(2, 3, 3), c(1, 1, 0)))
  expect_equal(k$cutoffs$cutoff, c(mean(c(1, 1, half)), half))
  f <- cier_flag(k)
  expect_identical(f$flags$share, c(FALSE, TRUE, TRUE))
  expect_identical(unname(f$n_indices[, "share"]), c(3L, 4L, 3L))
  expect_equal(f$rates$evaluated, c(3, 2, 3))
  expect_equal(f$rates$flagged, c(1, 1, 2))
  expect_equal(f$rates$realised, c(1 / 3, 1 / 2, 2 / 3))
})

test_that("conventions: limits included or not as in the sources, by hand", {
  s <- scored(longstring = c(5, 4, 1, 1, 1, NA), irv = 1:6, rpr = c(1, .3, .29, 1, NA, NA),
              person_total = c(1, 0, 1, -.01, NA, NA), time = c(9, 2, 9, 9, 1.99, NA))
  f <- cier_flag(cier_find_cutoff(s, list(all = cut_convention(), one = cut_convention("each"))))
  expect_identical(f$flags$all, c(TRUE, FALSE, TRUE, TRUE, TRUE, NA))
  expect_identical(unname(f$n_indices[, "all"]), c(4L, 4L, 4L, 4L, 2L, 0L))
  expect_identical(f$flags$one_longstring, c(TRUE, FALSE, FALSE, FALSE, FALSE, NA))
  expect_identical(f$flags$one_rpr, c(FALSE, FALSE, TRUE, FALSE, NA, NA))
  expect_identical(f$flags$one_person_total, c(FALSE, FALSE, FALSE, TRUE, NA, NA))
  expect_identical(f$flags$one_time, c(FALSE, FALSE, FALSE, FALSE, TRUE, NA))
  expect_equal(f$rates$flagged[f$rates$score == "any"], 4)
  # half of an odd number of items
  expect_identical(flagged(scored(longstring = c(5, 6), n_items = 11L), cut_convention()),
                   c(FALSE, TRUE))
})

test_that("fixed thresholds by hand: inclusive, in the suspicious direction, NA stays NA", {
  s <- scored(longstring = c(10, 9, 11, 1, NA, NA), irv = 1:6, time = c(5, 1, 1.01, .99, NA, 1),
              rpr = c(.31, .3, NA, -1, NA, .3))
  rules <- list(two = cut_fixed(longstring = 10, time = 1), rpr = cut_fixed(rpr = .3))
  k <- cier_find_cutoff(s, rules)
  expect_identical(k$cutoffs$compare, c(">=", "<=", "<="))
  expect_identical(k$cutoffs$cutoff, c(10, 1, .3))
  f <- cier_flag(k)
  expect_identical(f$flags$two, c(TRUE, TRUE, TRUE, TRUE, NA, TRUE))
  expect_identical(unname(f$n_indices[, "two"]), c(2L, 2L, 2L, 2L, 0L, 1L))
  expect_equal(f$rates$evaluated, c(4, 5, 5, 4))
  expect_equal(f$rates$flagged, c(2, 3, 5, 3))
  expect_identical(f$flags$rpr, c(FALSE, TRUE, NA, TRUE, NA, TRUE))
  expect_identical(flagged(s, cut_fixed(longstring = 50, time = 0)), c(rep(FALSE, 4), NA, FALSE))
  # exactly at the threshold, up to floating-point noise; negative thresholds and 0
  thirds <- scored(lazr = c(1 / 3, .1 + .2, .3), person_total = c(-1 / 3, 0, .1))
  expect_identical(flagged(thirds, cut_fixed(lazr = 1 / 3)), c(TRUE, FALSE, FALSE))
  expect_identical(flagged(thirds, cut_fixed(lazr = .3)), rep(TRUE, 3))
  expect_identical(flagged(thirds, cut_fixed(person_total = -1 / 3)), c(TRUE, FALSE, FALSE))
  expect_identical(flagged(thirds, cut_fixed(person_total = 0)), c(TRUE, TRUE, FALSE))
})

test_that("fixed thresholds work for own indices, whichever end is suspicious", {
  answers <- rbind(c(1, 1, 1, 1), c(1, 2, 3, 3), 1:4, NA)
  x <- prepare(answers, scales = c("a", "a", "b", "b"), reverse = FALSE)
  distinct <- function(answers) apply(answers, 1, function(a) length(unique(a)))
  for (by in c("person", "scale")) {
    s <- cier_score(x, list(few = cier_index(distinct, "low"), many = cier_index(distinct, "high")),
                    by)
    f <- cier_flag(cier_find_cutoff(s, list(few = cut_fixed(few = 2), many = cut_fixed(many = 2))))
    counts <- if (by == "person") c(1, 3, 4, NA) else c(1, 2, 2, NA, 1, 1, 2, NA)
    expect_identical(f$flags$few, counts <= 2)
    expect_identical(f$flags$many, counts >= 2)
  }
})

test_that("a fixed longstring abstains on blocks, the other thresholds do not", {
  rules <- list(long = cut_fixed(longstring = 1), both = cut_fixed(longstring = 1, irv = .5))
  for (by in c("scale", "third")) {
    s <- scored(longstring = c(3, 1, 6, 2), irv = c(0, 1, .5, NA), by = by, n_items = c(3L, 6L))
    expect_message(k <- cier_find_cutoff(s, rules), class = "cier_message_cutoff")
    f <- cier_flag(k)
    expect_identical(f$flags$long, rep(NA, 4))
    expect_identical(f$flags$both, c(TRUE, FALSE, TRUE, NA))
    expect_identical(unname(f$n_indices[, "both"]), c(1L, 1L, 1L, 0L))
  }
})

test_that("a fixed threshold is a finite number with the name of an index", {
  s <- scored(longstring = 1:5)
  wrong <- list(list(), list(10), list(longstring = "10"), list(longstring = NA_real_),
                list(longstring = Inf), list(longstring = 1:2), list(longstring = NULL),
                list(longstring = 1, longstring = 2), list(longstring = 1, 2), list(each = 1),
                list(invariability = 1), list(longstring = 1, inconsistency = 1),
                list(composites = 1))
  for (args in wrong) {
    expect_error(do.call(cut_fixed, args), class = "cier_error_input", label = deparse1(args))
  }
  expect_error(cier_find_cutoff(s, cut_fixed(irv = 1, time = 1)), "\"irv\" and \"time\"",
               class = "cier_error_input")
})

test_that("mean plus .4 SD is strict", {
  x <- c(1, 2, 3, 4, 5) # mean 3, SD 1.58, cut-off 3.63
  expect_identical(flagged(scored(longstring = x), cut_mean_sd()), x > 3.63)
  expect_identical(flagged(scored(longstring = x), cut_mean_sd(0)), x > 3)
})

test_that("conventions and mean + k SD abstain on blocks, also next to other rules", {
  s <- scored(longstring = c(3, 1, 2, 2), by = "scale", n_items = c(3L, 6L))
  rules <- list(conv = cut_convention(), sd = cut_mean_sd(), share = cut_share(.2, "longstring"))
  expect_message(k <- cier_find_cutoff(s, rules), class = "cier_message_cutoff")
  f <- cier_flag(k)
  expect_identical(f$flags$conv, rep(NA, 4))
  expect_identical(f$flags$sd, rep(NA, 4))
  expect_identical(f$flags$share, c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(unname(f$n_indices[, "conv"]), rep(0L, 4))
  expect_identical(f$rates$realised[1:2], c(NA_real_, NA_real_))
})

test_that("blocks are pooled: longstring by block length, one mean and SD", {
  s <- scored(longstring = c(3, 1, 2, 6, 3, 2), irv = c(0, 1, 2, 0, 1, 2), by = "third",
              n_items = c(4L, 8L))
  k <- cier_find_cutoff(s, list(a = cut_share(.3), b = cut_share(.3, "longstring")))
  share <- c(3 / 4, 1 / 4, 2 / 4, 6 / 8, 3 / 8, 2 / 8)
  expect_equal(k$values$longstring, share)
  z <- function(x) (x - mean(x)) / sd(x)
  expect_equal(k$values$invariability, (z(share) - z(c(0, 1, 2, 0, 1, 2))) / 2)
  # k = 2 of 6 blocks
  expect_identical(cier_flag(k)$flags$b, c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE))
})

test_that("all blocks of a full straightliner are flagged by the share", {
  answers <- with_local_seed(4, function() matrix(sample(1:5, 60 * 23, TRUE), 60))
  answers[7, ] <- 4L
  scales <- rep(c("a", "b", "c"), c(5, 8, 10))
  x <- suppressMessages(cier_prepare(answers, scales = scales, reverse = FALSE, order = "columns"))
  for (by in c("scale", "third")) {
    s <- cier_score(x, by = by, seed = 1)
    expect_identical(unname(s$n_items), if (by == "scale") c(5L, 8L, 10L) else c(8L, 8L, 7L))
    f <- cier_flag(cier_find_cutoff(s, cut_share()))
    expect_identical(f$flags$share[f$flags$person == 7], rep(TRUE, 3))
  }
})

test_that("equal scores: share abstains, the others flag nobody; too few scores abstain", {
  same <- scored(longstring = rep(4, 5))
  expect_identical(flagged(same, cut_share(index = "longstring")), rep(NA, 5))
  for (rule in list(cut_elbow("longstring"), cut_kneedle("longstring"), cut_mean_sd())) {
    expect_identical(flagged(same, rule), rep(FALSE, 5))
  }
  expect_identical(flagged(scored(lazr = c(1, 2)), cut_elbow("lazr")), c(NA, NA))
  expect_identical(flagged(scored(longstring = c(4, NA)), cut_mean_sd()), c(NA, NA))
  expect_identical(flagged(scored(lazr = 1:3), cut_kneedle("lazr")), rep(NA, 3))
  # a straight line has no bend
  expect_identical(flagged(scored(lazr = 1:4), cut_kneedle("lazr")), rep(FALSE, 4))
  expect_identical(flagged(scored(lazr = 1:50 / 50), cut_kneedle("lazr")), rep(FALSE, 50))
  # an index without variance does not enter the composite
  k <- cier_find_cutoff(scored(longstring = 1:9, irv = rep(.1, 9), rpr = rep(NA_real_, 9)),
                        cut_share()) |> suppressMessages()
  expect_identical(k$cutoffs$indices, c("longstring", "rpr"))
  expect_identical(k$cutoffs$note, c(NA, "nobody has a score"))
  expect_identical(cier_flag(k)$flags$share, 1:9 == 9)
  # unless none has variance: then as for a single index
  expect_identical(flagged(same, cut_share()), rep(NA, 5))
  expect_identical(flagged(same, cut_elbow()), rep(FALSE, 5))
  expect_identical(find_quietly(same, cut_share())$cutoffs$note,
                   c("everybody would be flagged", "none of its indices is in `scores`"))
})

test_that("flags do not depend on the row", {
  s <- with_local_seed(2, function() {
    scored(longstring = rgeom(200, .3) + 1, irv = rgamma(200, 3), lazr = runif(200),
           rpr = runif(200), person_total = replace(rnorm(200), 1:20, NA))
  })
  rows <- with_local_seed(3, function() sample(200))
  shuffled <- s
  shuffled$scores <- s$scores[rows, ]
  shuffled$reasons <- s$reasons[rows, ]
  rules <- list(cut_share(), cut_elbow(), cut_kneedle(), cut_convention(), cut_mean_sd(),
                cut_fixed(longstring = 5, rpr = .1))
  flags <- function(s) cier_flag(cier_find_cutoff(s, rules))$flags
  expect_identical(unname(as.list(flags(s)[rows, ])), unname(as.list(flags(shuffled))))
})

test_that("scales and thirds can be sorted, but not left out", {
  bfi <- bfi_careless[1:150, 1:44]
  reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
  x <- suppressMessages(cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns"))
  null <- cier_null(x, by = c("scale", "third"), n_sim = 1500, seed = 1)
  rules <- list(share = cut_share(), long = cut_share(index = "longstring"), elbow = cut_elbow(),
                bootstrap = cut_bootstrap(null), ties = cut_bootstrap(null, index = "longstring"))
  for (by in c("scale", "third")) {
    s <- cier_score(x, by = by, seed = 1)
    k <- find_quietly(s, rules, seed = 1)
    # The random decision at the cut-off must stay with its person.
    expect_true(any(k$values$z_ties == k$cutoffs$cutoff[k$cutoffs$rule == "ties"]))
    by_person <- order(s$scores$person)
    shuffled <- with_local_seed(2, function() sample(nrow(s$scores)))
    for (rows in list(by_person, shuffled)) {
      other <- replace(s, "scores", list(s$scores[rows, ]))
      rownames(other$scores) <- NULL
      expect_identical(cier_flag(find_quietly(other, rules, seed = 1)), cier_flag(k))
      other$scores$person <- as.character(other$scores$person)
      expect_identical(cier_flag(find_quietly(other, rules, seed = 1)), cier_flag(k))
    }
    other$scores[[by]] <- NULL
    expect_error(cier_find_cutoff(other, cut_share()), class = "cier_error_input")
    n <- nrow(s$scores)
    for (rows in list(which(s$scores[[by]] != s$scores[[by]][1]), -n, c(2, 2:n), c(1:n, 1))) {
      other <- replace(s, "scores", list(s$scores[rows, ]))
      for (rule in list(cut_share(), cut_bootstrap(null))) {
        error <- expect_error(cier_find_cutoff(other, rule), class = "cier_error_input")
        expect_identical(error$data$arg, "scores")
      }
    }
  }
})

test_that("the values can be sorted and filtered before flagging", {
  # gaps, so that the number of scored indices and with it the cut-off differ between persons
  bfi <- as.matrix(bfi_careless[1:150, 1:44])
  bfi[1:60, -(1:2)] <- NA
  reversed <- setdiff(grep("_R$", colnames(bfi), value = TRUE), "v_BFI_OP9_R")
  x <- suppressMessages(cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns"))
  null <- suppressMessages(cier_null(x, by = c("person", "scale"), n_sim = 1500, seed = 1))
  rules <- list(share = cut_share(), all = cut_bootstrap(null, .2),
                ties = cut_bootstrap(null, .2, "longstring"))
  for (by in c("person", "scale")) {
    k <- find_quietly(cier_score(x, by = by, seed = 1), rules, seed = 1)
    f <- cier_flag(k)
    n <- nrow(k$values)
    shuffled <- with_local_seed(2, function() sample(n))
    for (rows in list(shuffled, shuffled[1:100])) {
      other <- k
      other$values <- k$values[rows, ]
      other$values$person <- as.numeric(other$values$person)
      moved <- cier_flag(other)
      expect_equal(moved$flags, f$flags[rows, ])
      expect_identical(moved$n_indices, f$n_indices[rows, ])
    }
    expect_equal(cier_flag(replace(k, "values", list(k$values[shuffled, ])))$rates, f$rates)
    other$values$person[1] <- 1000
    error <- expect_error(cier_flag(other), class = "cier_error_input")
    expect_identical(error$data$arg, "cutoffs")
  }
  expect_identical(unit_keys(data.frame(person = 1e5, scale = "a"), "scale"), "100000 a")

  # numbers of the participants instead of the rows
  s <- cier_score(x, seed = 1)
  f <- cier_flag(find_quietly(s, rules))
  for (id in list(7.5e12 + 1:150, 1 + 1:150 / 1000)) {
    s$scores$person <- id
    k <- find_quietly(s, rules)
    expect_identical(rownames(k$n_indices), unit_keys(k$values, "person"))
    expect_identical(cier_flag(k)$flags[-1], f$flags[-1])
    k$values <- k$values[150:1, ]
    expect_equal(cier_flag(k)$flags[-1], f$flags[150:1, -1])
  }
  k$values <- k$values[0, ]
  expect_identical(cier_flag(k)$rates$evaluated, rep(0, nrow(f$rates)))
  for (person in list(rep(1:75, each = 2), NULL)) {
    s$scores$person <- NULL
    s$scores$person <- person
    error <- expect_error(cier_find_cutoff(s, rules), class = "cier_error_input")
    expect_identical(error$data$arg, "scores")
  }
})

test_that("scores and values can be filtered on an index that is NA for some", {
  s <- scored(lazr = 1:20, rpr = replace(20:1 / 20, c(3, 8, 11), NA))
  kept <- s$scores$rpr > .2
  flag <- function(cutoffs) {
    f <- cier_flag(cutoffs)
    rownames(f$flags) <- NULL
    f
  }
  by_which <- replace(s, "scores", list(s$scores[which(kept), ]))
  with_na <- replace(s, "scores", list(s$scores[kept, ]))
  rules <- list(all = cut_share(), lazr = cut_share(.2, "lazr"))
  expect_identical(flag(find_quietly(with_na, rules)), flag(find_quietly(by_which, rules)))

  k <- find_quietly(s, c(rules, list(rpr = cut_share(.2, "rpr"))))
  by_which <- replace(k, "values", list(k$values[which(k$values$rpr > .2), ]))
  with_na <- replace(k, "values", list(k$values[k$values$rpr > .2, ]))
  expect_identical(flag(with_na), flag(by_which))
  # a row with values, but without its person, is not left out silently
  k$values$person[1] <- NA
  expect_error(cier_flag(k), class = "cier_error_input")
})

test_that("columns added to the scores never replace the values that are cut", {
  s <- scored(lazr = 1:20, rpr = 20:1 / 20)
  more <- s
  more$scores[c("invariability", "group")] <- list(0, "a")
  k <- cier_find_cutoff(more, cut_share())
  expect_named(k$values, c("person", "group", "invariability", "inconsistency"))
  expect_identical(cier_flag(k), cier_flag(cier_find_cutoff(s, cut_share())))

  careful <- with_local_seed(3, function() matrix(sample(1:3, 300 * 6, TRUE), 300))
  x <- prepare(careful, scales = rep(1:2, each = 3), reverse = FALSE, order = "columns")
  rule <- list(b = cut_bootstrap(cier_null(x, "irv", "scale", n_sim = 600, seed = 1), .2))
  s <- more <- cier_score(x, "irv", "scale")
  more$scores$z_b <- 0
  flags <- cier_flag(cier_find_cutoff(s, rule, seed = 1))
  expect_true(any(flags$flags$b))
  expect_identical(cier_flag(cier_find_cutoff(more, rule, seed = 1)), flags)
})

test_that("rules are named, and wrong input is an error", {
  s <- scored(lazr = 1:5, rpr = 1:5 / 5)
  k <- cier_find_cutoff(s, list(cut_share(), x = cut_elbow("each"), `{y}` = cut_convention()))
  expect_identical(unique(k$cutoffs$rule), c("share", "x_lazr", "x_rpr", "{y}"))
  expect_message(cier_find_cutoff(scored(rpr = c(NA, NA)), list(`{y}` = cut_convention())),
                 "{y}, rpr", fixed = TRUE)
  expect_error(cier_find_cutoff(s, list(cut_share(), cut_share(.1))), class = "cier_error_input")
  expect_error(cier_find_cutoff(s, list(person = cut_share())), class = "cier_error_input")
  blocks <- scored(lazr = 1:4, by = "scale", n_items = c(2L, 2L))
  expect_error(cier_find_cutoff(blocks, list(scale = cut_share())), class = "cier_error_input")
  expect_error(cier_find_cutoff(s, cut_share(index = "irv")), class = "cier_error_input")
  expect_error(cier_find_cutoff(s, cut_mean_sd()), class = "cier_error_input")
  expect_error(cier_find_cutoff(scored(time = 1:3), cut_share()), class = "cier_error_input")
  expect_error(cier_find_cutoff(s, .05), class = "cier_error_input")
  error <- expect_error(cier_find_cutoff(s, cut_share(), cut_elbow()), class = "cier_error_input")
  expect_identical(error$data$arg, "rules")
  expect_error(cier_find_cutoff(s$scores, cut_share()), class = "cier_error_input")
  expect_error(cier_flag(s), class = "cier_error_input")
  expect_error(cut_share(5), class = "cier_error_input")
  expect_error(cier_find_cutoff(s, cut_elbow("evenodd")), class = "cier_error_input")
  expect_error(cut_convention("irv"), class = "cier_error_input")
  expect_error(cut_mean_sd("a"), class = "cier_error_input")
})

test_that("print() shows cut-offs and rates", {
  s <- scored(longstring = 1:20, irv = 20:1, rpr = c(1:19, NA) / 20)
  k <- cier_find_cutoff(s, list(share = cut_share(), low = cut_share(index = "irv")))
  expect_output(print(k), "low +irv +<= 1.000 +5.0%")
  expect_output(print(k), "inconsistency: mean z value of rpr")
  expect_output(print(cier_flag(k)), "share +any +20 +2 +10.0%")
  expect_output(print(cut_share()), "share on composites")
  expect_output(print(cut_mean_sd(.5)), "mean_sd 0.5 on longstring")
  expect_output(print(cut_fixed(irv = .5, time = 1)), "fixed 0.5, 1 on irv, time")
})
