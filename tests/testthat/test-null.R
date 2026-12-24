tails <- c(longstring = TRUE, irv = FALSE, lazr = TRUE, rpr = FALSE, person_total = FALSE)
mild <- .3 + diag(.7, 30)
prepared <- function(data, order) {
  prepare(data, scales = scales, reverse = reversed, range = c(1, 5), order = order)
}
bootstrap_flags <- function(s, null, alpha, index = NULL, seed = NULL) {
  k <- suppressMessages(cier_find_cutoff(s, list(r = cut_bootstrap(null, alpha, index)), seed))
  cier_flag(k)$flags$r
}

test_that("null scores and flags equal the slow oracle", {
  # 20 persons with those who have special patterns, and 3 simulated data sets
  rows <- c(1:18, 39:40)
  settings <- list(list(data = answers[rows, ], order = "columns", cor = NULL),
                   list(data = holes[rows, ], order = per_person[rows, ], cor = mild))
  for (setting in settings) {
    x <- prepared(setting$data, setting$order)
    null <- suppressMessages(cier_null(x, n_sim = 50, cor = setting$cor, seed = 8))
    cor <- setting$cor %||% suppressMessages(smooth_cor(polychoric(x$responses)))
    set.seed(8)
    simulated <- reference$ref_simulate(setting$data, setting$order, cor, 3)
    for (by in c("person", "scale", "third")) {
      expected <- lapply(simulated, function(one) {
        ranks <- if (by != "scale") replicate(25, order(sample.int(30)))
        slow_scores(one$responses, one$order, by, ranks %||% matrix(1:30, 30))
      })
      scores <- null$scores[[by]]
      index <- dimnames(scores)[[3]]
      expect_identical(index, setdiff(names(tails), if (by == "scale") "rpr"))
      expected <- lapply(expected, function(e) array(as.matrix(e[index]), dim(scores) / c(3, 1, 1)))
      slow <- array(NA_real_, dim(scores))
      for (k in 1:3) slow[(k - 1) * 20 + 1:20, , ] <- expected[[k]]
      expect_equal(unname(scores), slow, tolerance = 1e-10, label = by)

      s <- suppressMessages(cier_score(x, by = by, seed = 2))
      observed <- array(as.matrix(s$scores[index]), c(20, dim(slow)[-1]))
      for (used in list(index, "lazr", c("irv", "person_total"))) {
        for (alpha in c(.01, .07, .3)) {
          flags <- bootstrap_flags(s, null, alpha, used, seed = 4)
          k <- match(used, index)
          if (by == "person") {
            slow_flags <- reference$ref_bootstrap_persons(
              matrix(observed[, 1, k], 20), matrix(slow[, 1, k], 60), tails[used], alpha
            )
          } else {
            slow_flags <- reference$ref_bootstrap_blocks(
              observed[, , k, drop = FALSE], slow[, , k, drop = FALSE], tails[used], alpha,
              with_local_seed(4, function() runif(20))
            )
            expect_equal(slow_flags$null_rate, alpha)
            slow_flags <- c(slow_flags$flags)
          }
          expect_identical(flags, slow_flags, label = paste(by, alpha, toString(used)))
        }
      }
    }
  }
})

test_that("with the true model, the share alpha of careful persons is flagged", {
  # 3 scales of 4 items, every second one reversed, so that short blocks have many ties
  sign <- rep(c(1, -1), 6)
  scale <- rep(1:3, each = 4)
  true <- outer(sign, sign) * (.2 + .3 * outer(scale, scale, `==`))
  diag(true) <- 1
  n <- 4000
  careful <- with_local_seed(21, function() {
    matrix(findInterval(matrix(rnorm(n * 12), n) %*% chol(true), c(-1.2, -.3, .5, 1.3)) + 1L, n)
  })
  x <- prepare(careful, scales = scale, reverse = sign < 0, range = c(1, 5), order = "columns")
  null <- cier_null(x, n_sim = 8000, cor = true, seed = 22)
  alpha <- .05
  # of the difference between two samples; blocks use half of the simulated persons
  margin <- 3.5 * sqrt(alpha * (1 - alpha) * (1 / n + 1 / 4000))
  s <- cier_score(x, seed = 23)
  for (index in c("irv", "lazr", "person_total")) {
    expect_lt(abs(mean(bootstrap_flags(s, null, alpha, index), na.rm = TRUE) - alpha), margin)
  }
  # Discrete, and a union of correlated tests: at most alpha. With 3 scales, more than 5 % of
  # careful persons have the lowest possible rpr of -1, which is never flagged.
  for (index in list("longstring", "rpr", NULL)) {
    expect_lt(mean(bootstrap_flags(s, null, alpha, index), na.rm = TRUE), alpha + margin)
  }
  for (by in c("scale", "third")) {
    s <- cier_score(x, by = by, seed = 23)
    for (index in list(NULL, "longstring", "person_total")) {
      flags <- matrix(bootstrap_flags(s, null, alpha, index, seed = 24), n)
      expect_lt(abs(mean(rowSums(flags, na.rm = TRUE) > 0) - alpha), margin)
    }
  }
})

test_that("persons: strictly beyond alpha / m, with m counted per person", {
  null <- cier_null(prepared(answers, "columns"), n_sim = 100, cor = mild, seed = 1)
  null$scores$person <- array(1:100, c(100, 1, 2), list(NULL, NULL, c("lazr", "irv")))
  scored <- function(...) {
    values <- data.frame(...)
    new_cier_score(cbind(person = seq_len(nrow(values)), values), ifelse(is.na(values), "", NA),
                   "person", c("1" = 30L))
  }
  # type 7 quantiles of 1..100: 90 % 90.1, 95 % 95.05
  s <- scored(lazr = c(91, 91, 95, 96, NA, NA), irv = c(NA, 50, 50, 50, 10, NA))
  k <- cier_find_cutoff(s, list(b = cut_bootstrap(null, .1)))
  expect_equal(k$cutoffs$cutoff, c(95.05, 90.1, 5.95, 10.9))
  expect_equal(k$cutoffs$alpha, c(.05, .1, .05, .1))
  expect_equal(k$cutoffs$n_indices, c(2, 1, 2, 1))
  f <- cier_flag(k)
  expect_identical(f$flags$b, c(TRUE, FALSE, FALSE, TRUE, TRUE, NA))
  expect_equal(f$rates$alpha, c(NA, NA, .1))
  expect_equal(f$rates$flagged, c(2, 1, 3))
  twice <- bootstrap_flags(s, null, .1, c("irv", "irv"))
  expect_identical(twice, bootstrap_flags(s, null, .1, "irv"))
  # a value equal to the critical one is not flagged
  null$scores$person[] <- rep(1:2, c(80, 20))
  expect_false(any(bootstrap_flags(scored(lazr = 1:2), null, .1)))
  each <- cier_flag(cier_find_cutoff(s, cut_bootstrap(null, .1, "each")))
  expect_named(each$flags, c("person", "bootstrap_lazr", "bootstrap_irv"))
  expect_equal(each$rates$alpha, c(.1, .1))
})

test_that("blocks: ties are drawn per person, by seed, and reported", {
  # 6 of 10 simulated persons share the largest value: flagged with probability .3 / .6
  largest <- rep(c(2, 1), c(6, 4))
  expect_equal(cut_at_random(largest, .3)[1:2], list(cutoff = 2, at_random = .5))
  expect_equal(cut_at_random(1:100, .07)[1:2], list(cutoff = 93, at_random = 0))
  careful <- with_local_seed(3, function() matrix(sample(1:3, 300 * 6, TRUE), 300))
  x <- prepare(careful, scales = rep(1:2, each = 3), reverse = FALSE, order = "columns")
  null <- suppressMessages(cier_null(x, "longstring", n_sim = 900, seed = 1))
  s <- cier_score(x, "longstring", "scale")
  flags <- function(seed, alpha = .05) bootstrap_flags(s, null, alpha, seed = seed)
  at <- s$scores$longstring == 3
  expect_identical(flags(1), flags(1))
  expect_false(identical(flags(1), flags(2)))
  expect_false(any(flags(1)[!at]))
  # both blocks of a person share the draw
  both <- rowSums(matrix(at, 300)) == 2
  expect_true(any(both))
  k <- cier_find_cutoff(s, cut_bootstrap(null, .05), seed = 1)
  expect_match(k$cutoffs$note, "scales exactly at the cut-off flagged for a random")
  expect_output(print(k), "z_bootstrap: largest z value of longstring")
  expect_lte(sum(flags(1, .02)), sum(flags(1, .05)))
  expect_true(all(flags(1, .05)[flags(1, .02)]))
  set.seed(5)
  expected <- runif(1)
  set.seed(5)
  cier_null(x, "longstring", n_sim = 300, seed = 1)
  cier_find_cutoff(s, cut_bootstrap(null), seed = 1)
  expect_identical(runif(1), expected)
})

test_that("scales of equal length in another order are not the same questionnaire", {
  items <- `colnames<-`(answers[, 1:8], letters[1:8])
  same_size <- function(columns) {
    prepare(items[, columns], scales = rep(c("a", "b"), each = 4)[columns], reverse = FALSE,
            order = "columns")
  }
  null <- cier_null(same_size(1:8), "irv", c("person", "scale"), n_sim = 80, seed = 1)
  for (by in c("person", "scale")) {
    s <- cier_score(same_size(1:8), "irv", by)
    expect_identical(null$n_items[[by]], s$n_items)
  }
  expect_s3_class(cier_find_cutoff(s, cut_bootstrap(null), seed = 1), "cier_cutoffs")
  # every item still has its scale, but the first scale is now the second
  reversed_columns <- cier_score(same_size(8:1), "irv", "scale")
  expect_error(cier_find_cutoff(reversed_columns, cut_bootstrap(null)), class = "cier_error_input")
})

test_that("a null whose items belong to other scales is refused", {
  data <- `colnames<-`(answers[, 1:12], letters[1:12])
  blocks <- rep(c("s1", "s2", "s3"), each = 4)
  mixed <- rep(c("s1", "s2", "s3"), 4)
  prepared <- function(data, scales) prepare(data, scales = scales, reverse = FALSE)
  null <- cier_null(prepared(data, blocks), c("irv", "rpr"), "person", n_sim = 80, seed = 1)
  per_scale <- cier_null(prepared(data, blocks), "irv", "scale", n_sim = 80, seed = 1)
  cut <- function(x, by, null, index = c("irv", if (by == "person") "rpr")) {
    cier_find_cutoff(cier_score(x, index, by, seed = 1), cut_bootstrap(null), seed = 1)
  }
  expect_error(cut(prepared(data, mixed), "person", null), "another scale",
               class = "cier_error_input")
  expect_error(cut(prepared(data, mixed), "scale", per_scale), "another scale",
               class = "cier_error_input")
  # the same items in other columns, or with other names in the same columns
  moved <- c(4:1, 8:5, 12:9)
  same <- list(prepared(data, blocks), prepared(data[, moved], blocks[moved]),
               prepared(unname(data), blocks))
  for (x in same) {
    expect_s3_class(cut(x, "person", null), "cier_cutoffs")
    expect_s3_class(cut(x, "scale", per_scale), "cier_cutoffs")
  }
  expect_error(cut(prepared(data[, c(5:8, 1:4, 9:12)], blocks), "scale", per_scale),
               "another scale", class = "cier_error_input")
  # per person, the scales matter only for rpr, and their names not at all
  expect_s3_class(cut(prepared(data, mixed), "person", null, "irv"), "cier_cutoffs")
  without_rpr <- cier_null(prepared(data, blocks), "irv", "person", n_sim = 80, seed = 1)
  expect_s3_class(cut(prepared(data, mixed), "person", without_rpr), "cier_cutoffs")
  expect_s3_class(cut(prepared(data, rep(3:1, each = 4)), "person", null), "cier_cutoffs")
  expect_error(cut(prepared(data, rep(3:1, each = 4)), "scale", per_scale),
               class = "cier_error_input")
  renamed <- `colnames<-`(data, replace(letters[1:12], 2, "new"))
  expect_error(cut(prepared(renamed, blocks), "person", null), "another name",
               class = "cier_error_input")
  # irv needs no more than the names to tell that some items are others
  error <- expect_error(cut(prepared(renamed, blocks), "person", null, "irv"),
                        class = "cier_error_input")
  expect_identical(error$data$differs, "name")
  # scales stated on one side only
  expect_s3_class(cut(prepare(data, reverse = FALSE), "person", null, "irv"), "cier_cutoffs")
})

test_that("a null with another keying is refused where the indices use it", {
  data <- `colnames<-`(answers[, 1:12], letters[1:12])
  keyed <- function(reverse, range = c(1, 5), columns = 1:12) {
    prepare(data[, columns], scales = rep(1:3, each = 4)[columns], reverse = reverse,
            range = range)
  }
  own <- cier_index(function(a) rowMeans(a), "high")
  index <- list("irv", "rpr", "person_total", own = own)
  null <- cier_null(keyed(c("b", "g")), index, "person", n_sim = 80, seed = 1)
  cut <- function(x, index, rule = cut_bootstrap(null)) {
    cier_find_cutoff(suppressMessages(cier_score(x, index, seed = 1)), rule)
  }
  for (one in list("rpr", "person_total", list(own = own))) {
    expect_s3_class(cut(keyed(c("g", "b"), columns = 12:1), one), "cier_cutoffs")
    # not reversed, and reversed on another range
    for (x in list(keyed(FALSE), keyed(c("b", "h")), keyed(c("b", "g"), c(0, 5)))) {
      error <- expect_error(cut(x, one), "another keying", class = "cier_error_input")
      expect_identical(error$data$differs, "keying")
    }
  }
  # irv reads the raw answers; not stated is not another keying
  for (x in list(keyed(FALSE), keyed(NULL))) {
    expect_s3_class(cut(x, "irv"), "cier_cutoffs")
  }
  # only the indices that the rule names count
  for (raw in c("irv", "person_total")) {
    result <- rlang::catch_cnd(cut(keyed(FALSE), index, cut_bootstrap(null, index = raw)), "error")
    expect_identical(is.null(result), raw == "irv")
  }
  expect_error(cut(keyed(FALSE), index, cut_bootstrap(null, index = "each")), "another keying",
               class = "cier_error_input")
  # asked for, but not computed on one side
  expect_s3_class(suppressMessages(cut(keyed(NULL), c("irv", "person_total"))), "cier_cutoffs")
  own_raw <- list(own = cier_index(function(a) rowMeans(a), "high", keyed = FALSE))
  not_stated <- cier_null(keyed(NULL), own_raw, "person", n_sim = 80, seed = 1)
  expect_s3_class(cut(keyed("b"), own_raw, cut_bootstrap(not_stated)), "cier_cutoffs")
  # the range of items that are not reversed does not matter
  wide <- cbind(1, rep(5:6, c(7, 5)))
  expect_s3_class(cut(keyed(c("b", "g"), wide), "rpr"), "cier_cutoffs")
})

test_that("a null with another order is refused where the indices use it", {
  data <- `colnames<-`(answers[, 1:12], letters[1:12])
  ordered <- function(order, columns = 1:12) {
    prepare(data[, columns], scales = rep(1:3, each = 4)[columns], reverse = FALSE, order = order)
  }
  index <- c("longstring", "irv", "lazr")
  levels <- c("person", "scale", "third")
  null <- cier_null(ordered("columns"), index, n_sim = 80, seed = 1)
  accepted <- function(x, by, index, null) {
    s <- cier_score(x, index, by)
    result <- rlang::catch_cnd(suppressMessages(cier_find_cutoff(s, cut_bootstrap(null), seed = 1)),
                               "cier_error_input")
    if (!is.null(result)) expect_identical(result$data$differs, "position")
    is.null(result)
  }
  blocks_swapped <- c(5:8, 1:4, 9:12)
  other <- list(ordered(12:1), ordered(blocks_swapped))
  for (one in c("longstring", "lazr")) {
    for (x in other) expect_false(accepted(x, "person", one, null))
    # the sequence within the scales is the same if whole scales change places
    expect_false(accepted(other[[1]], "scale", one, null))
    expect_true(accepted(other[[2]], "scale", one, null))
  }
  expect_true(accepted(other[[1]], "person", "irv", null))
  expect_true(accepted(other[[1]], "scale", "irv", null))
  expect_false(accepted(other[[2]], "third", "irv", null))
  # the same positions in moved columns, and orders that differ between persons
  moved <- c(4:1, 8:5, 12:9)
  each <- with_local_seed(1, function() t(replicate(40, sample.int(12))))
  per_person <- cier_null(ordered(each), index, n_sim = 80, seed = 1)
  for (by in levels) {
    expect_true(accepted(ordered("columns"), by, index, null))
    expect_true(accepted(ordered(moved, moved), by, index, null))
    expect_true(accepted(ordered(each), by, index, null))
    expect_true(accepted(ordered(each[40:1, ]), by, index, per_person))
  }
  # one order for all, stated for each person, with one person without a position
  as_matrix <- function(order) {
    ordered(rbind(replace(order, 1, NA), matrix(order, 39, 12, byrow = TRUE)))
  }
  expect_true(accepted(as_matrix(1:12), "person", index, null))
  expect_false(accepted(as_matrix(12:1), "person", index, null))
  expect_false(accepted(ordered(12:1), "person", index,
                        cier_null(as_matrix(1:12), index, "person", n_sim = 80, seed = 1)))
})

test_that("null scores do not depend on the rows, also with gaps and an order per person", {
  rows <- 40:1
  null <- lapply(list(1:40, rows), function(r) {
    suppressMessages(cier_null(prepared(holes[r, ], per_person[r, ]), n_sim = 80, seed = 1))
  })
  expect_equal(null[[1]]$scores, null[[2]]$scores, tolerance = 1e-10)
})

test_that("an index whose simulated scores are all the same gives no cut-off", {
  # items 1 and 2 have no answer in common, so that longstring is always 1 on their scale
  x <- prepare(cbind(answers[, 1:6] > 3, 1) + rep(c(0, 5, 0), c(40, 40, 200)),
               scales = c("a", "a", "b", "b", "b", "b", "c"), reverse = FALSE, order = "columns")
  null <- cier_null(x, c("longstring", "irv"), c("person", "scale"), n_sim = 80, seed = 1)
  s <- suppressMessages(cier_score(x, c("longstring", "irv"), "scale"))
  rules <- list(both = cut_bootstrap(null), one = cut_bootstrap(null, index = "longstring"))
  k <- cier_find_cutoff(s, rules, seed = 1)
  expect_equal(unname(k$n_indices), cbind(rep(c(1, 2, 0), each = 40), rep(c(0, 1, 0), each = 40)))
  expect_identical(is.na(cier_flag(k)$flags$one), rep(c(TRUE, FALSE, TRUE), each = 40))
  same <- prepare(matrix(3, 20, 4), order = "columns")
  expect_error(cier_find_cutoff(cier_score(same), cut_bootstrap(cier_null(same, by = "person"))),
               class = "cier_error_input")
})

test_that("polychoric correlations equal lavaan", {
  skip_if_not_installed("lavaan")
  slow <- function(x) {
    d <- as.data.frame(x)
    r <- suppressWarnings(lavaan::lavCor(d, ordered = names(d), output = "cor"))
    unname(unclass(r))
  }
  simulated <- function(n, rho, limits) {
    latent <- sqrt(rho) * rnorm(n) + sqrt(1 - rho) * matrix(rnorm(n * 4), n)
    latent[, 4] <- -latent[, 4]
    matrix(findInterval(latent, limits) + 1L, n)
  }
  samples <- with_local_seed(6, function() {
    list(simulated(300, .5, c(-1.4, -.5, .4, 1.3)), simulated(150, .3, c(.8, 1.5, 2)),
         simulated(400, .96, c(-1, 0, 1)), simulated(150, .6, 1.7))
  })
  # the last sample has 2 x 2 tables with an empty cell
  expect_true(any(table(samples[[4]][, 1], samples[[4]][, 4]) == 0))
  for (x in samples) {
    expect_equal(polychoric(x), slow(x), tolerance = 1e-4)
  }
  # a strong correlation of skewed items: without the finer quadrature, .0024 lower
  x <- with_local_seed(10, function() {
    latent <- sqrt(.97) * rnorm(300) + sqrt(.03) * matrix(rnorm(600), 300)
    matrix(findInterval(latent, c(1.5, 2)) + 1L, 300)
  })
  expect_equal(polychoric(x)[1, 2], slow(x)[1, 2], tolerance = 2e-4)
  # with gaps, a pair rests on the persons who answered both items
  gaps <- samples[[1]]
  gaps[1:60, 1] <- NA
  gaps[40:120, 2] <- NA
  both <- stats::complete.cases(gaps[, 1:2])
  expect_equal(polychoric(gaps)[1, 2], slow(gaps[both, 1:2])[1, 2], tolerance = 1e-4)
})

test_that("polychoric correlations at their limits", {
  x <- cbind(rep(1:3, each = 5), rep(1:3, each = 5), rep(3:1, each = 5), 2L)
  expect_equal(polychoric(x)[1, ], c(1, .9999, -.9999, 0))
  never_both <- replace(x, cbind(1:15, rep(1:2, c(7, 8))), NA)
  expect_error(polychoric(never_both), class = "cier_error_polychoric")
  impossible <- matrix(c(1, .9, -.9, .9, 1, .9, -.9, .9, 1), 3)
  expect_message(smooth <- smooth_cor(impossible), class = "cier_message_null")
  expect_gt(min(eigen(smooth)$values), 0)
  expect_lt(min(eigen(smooth)$values), 1e-5)
  expect_equal(diag(smooth), rep(1, 3))
  expect_identical(smooth_cor(mild), mild)
})

test_that("item pairs with a correlation at the limit are counted and reported", {
  # one pair in the same order, two in the opposite one, and an item without variance
  x <- cbind(rep(1:3, each = 5), rep(1:3, each = 5), rep(3:1, each = 5), 2L)
  null <- function(data, ...) {
    cier_null(prepare(data, reverse = FALSE), "irv", "person", n_sim = 30, seed = 1, ...)
  }
  counts <- list()
  result <- withCallingHandlers(null(x), cier_message_null = function(m) {
    counts <<- c(counts, m$data$n_at_limit)
    invokeRestart("muffleMessage")
  })
  expect_identical(result$n_at_limit, 3L)
  expect_identical(counts, list(3L))
  expect_no_message(none <- null(answers[, 1:4]))
  expect_identical(none$n_at_limit, 0L)
  # a given matrix was not estimated here
  expect_identical(suppressMessages(null(x, cor = polychoric(x)))$n_at_limit, NA_integer_)
  # the search for the maximum can stop just before the limit
  expect_identical(suppressMessages(count_at_limit(matrix(c(1, -.9998996, -.9998996, 1), 2))), 1L)
})

test_that("simulated persons keep frequencies, gaps, orders and items nobody varied on", {
  data <- holes
  data[, 5] <- NA
  data[, 6] <- 4L
  x <- prepared(data, per_person)
  sets <- with_local_seed(1, function() simulate_null(x, mild, 20000))
  all <- do.call(rbind, lapply(sets, function(s) s$responses))
  expect_identical(dim(all), c(20000L, 30L))
  expect_true(all(is.na(all[, 5])))
  expect_setequal(all[, 6], 4L)
  expect_equal(mean(is.na(all)), mean(is.na(data)), tolerance = .02)
  for (j in c(1, 12)) {
    expect_equal(c(prop.table(table(all[, j]))), c(prop.table(table(data[, j]))), tolerance = .05)
  }
  # gaps and order come from the same person
  drawn <- sets[[1]]
  from <- match(apply(drawn$order$position, 1, toString), apply(x$order$position, 1, toString))
  expect_identical(unname(is.na(drawn$responses)), unname(is.na(data[from, ])))
})

test_that("own indices are scored, simulated and cut like the others", {
  spread <- cier_index(function(a) apply(a, 1, stats::sd, na.rm = TRUE), "low", keyed = FALSE)
  keyed_mean <- cier_index(function(a) rowMeans(a, na.rm = TRUE), "high")
  x <- prepared(holes, "columns")
  for (by in c("person", "scale", "third")) {
    index <- list("irv", "rpr", mine = spread, average = keyed_mean)
    s <- suppressMessages(cier_score(x, index, by))
    expect_equal(s$scores$mine, s$scores$irv)
    expect_identical(s$reasons[is.na(s$scores$mine), "mine"][1],
                     "no answers, or its function gave no value")
    null <- suppressMessages(cier_null(x, list("irv", mine = spread), by, n_sim = 100, seed = 1))
    expect_equal(null$scores[[by]][, , "mine"], null$scores[[by]][, , "irv"])
    rules <- lapply(list(irv = "irv", own = "mine"), function(i) cut_bootstrap(null, .2, i))
    flags <- cier_flag(suppressMessages(cier_find_cutoff(s, rules, seed = 1)))$flags
    expect_identical(flags$own, flags$irv)
  }
  expect_identical(s$suspicious, c(irv = "low", rpr = "low", mine = "low", average = "high"))
  keyed <- replace(holes, TRUE, ifelse(reversed[col(holes)], 6 - holes, holes))
  s <- cier_score(x, list(average = keyed_mean))
  expect_equal(s$scores$average[-1], rowMeans(keyed, na.rm = TRUE)[-1])
  expect_identical(which(cier_flag(cier_find_cutoff(s, cut_share(.05, "average")))$flags$share),
                   which(rank(-s$scores$average) <= 2))

  expect_match(index_reasons(prepared(answers, per_person), "third", list(a = spread))[["a"]],
               "order differs")
  no_keys <- prepare(answers, order = "columns")
  expect_message(cier_score(no_keys, list("irv", a = keyed_mean)), class = "cier_message_score")
  wrong <- cier_index(function(a) 1:3, "low")
  expect_error(cier_score(x, list(a = wrong)), class = "cier_error_input")
  for (index in list(spread, list(spread), list(irv = spread), list(z_a = spread), list(1))) {
    expect_error(cier_score(x, index), class = "cier_error_input")
  }
  expect_error(cier_index(mean), class = "cier_error_input")
  expect_error(cier_index("mean", "low"), class = "cier_error_input")
})

test_that("levels and indices without a null distribution", {
  unknown <- prepare(answers, scales = scales, reverse = FALSE, order = "unknown",
                     seconds = answers)
  expect_message(null <- cier_null(unknown, n_sim = 80, seed = 1), class = "cier_message_null")
  expect_output(print(null), "80 simulated persons in data sets of 40\n  person: irv, rpr, person")
  expect_named(null$scores, c("person", "scale"))
  # time has no null and does not count among the indices
  k <- cier_find_cutoff(cier_score(unknown, seed = 1), cut_bootstrap(null))
  expect_error(cier_find_cutoff(cier_score(unknown, "irv"),
                                cut_bootstrap(null, index = c("irv", "person_total"))),
               "person_total", class = "cier_error_input")
  expect_identical(unique(k$cutoffs$score), c("irv", "rpr", "person_total"))
  expect_equal(max(k$cutoffs$n_indices), 3)
  expect_error(cier_null(unknown, by = "third"), class = "cier_error_no_index")
  expect_error(cier_null(unknown, "time"), class = "cier_error_input")
  # an index that was asked for and is left out is reported
  expect_message(asked <- cier_null(unknown, c("irv", "lazr"), "person", n_sim = 80, seed = 1),
                 "lazr per person: presented order unknown", class = "cier_message_null")
  expect_identical(dimnames(asked$scores$person)[[3]], "irv")
  person <- cier_null(unknown, by = "person", n_sim = 80, seed = 1)
  expect_error(cier_find_cutoff(cier_score(unknown, by = "scale"), cut_bootstrap(person)),
               class = "cier_error_input")
  fewer <- cier_score(prepare(answers[, 1:20], reverse = FALSE))
  expect_error(cier_find_cutoff(fewer, cut_bootstrap(person)), class = "cier_error_input")
  expect_error(cut_bootstrap(person, index = "longstring"), class = "cier_error_input")
  expect_error(cut_bootstrap(person, alpha = 5), class = "cier_error_input")
  expect_error(cut_bootstrap(.01), class = "cier_error_input")
  expect_error(cier_null(answers), class = "cier_error_input")
  expect_error(cier_null(unknown, n_sim = 0), class = "cier_error_input")
  # names of one side are enough to match the items
  items <- colnames(unknown$responses)
  named <- matrix(polychoric(answers), 30, dimnames = list(items, items))
  one_side <- `rownames<-`(named[30:1, 30:1], NULL)
  expect_equal(check_cor(one_side, unknown), unname(named))
  expect_equal(check_cor(t(one_side), unknown), unname(named))
  for (cor in list(diag(3), replace(mild, 2, .5), replace(mild, 1, 2), "a")) {
    expect_error(cier_null(unknown, by = "person", cor = cor), class = "cier_error_input")
  }
})

test_that("own indices: nobody without answers gets a score, and names may contain braces", {
  answered <- cier_index(function(a) rowSums(!is.na(a)), "low", keyed = FALSE)
  s <- suppressMessages(cier_score(prepared(holes, "columns"), list(n = answered), "scale"))
  empty <- c(vapply(unique(scales), function(b) {
    rowSums(!is.na(holes[, scales == b, drop = FALSE])) == 0
  }, logical(40)))
  expect_true(any(empty))
  expect_identical(is.na(s$scores$n), empty)
  no_keying <- prepare(answers, order = "columns")
  index <- list("irv", `a{b}` = cier_index(rowMeans, "high"))
  expect_message(s <- cier_score(no_keying, index), "a{b}: reverse-keyed items not stated",
                 fixed = TRUE, class = "cier_message_score")
  expect_true(all(is.na(s$scores[["a{b}"]])))
})
