contam_items <- function(sizes = c(A = 8L, B = 8L, C = 4L)) {
  data.frame(scale = rep(names(sizes), sizes), max = 5L)
}

contam_matrix <- function(n = 60L, k = 20L, seed = 1L) {
  withr::with_seed(seed, matrix(sample.int(5L, n * k, replace = TRUE), n, k))
}

# The same matrix carrying both shapes of gap a real export has: scattered skipped items,
# and one respondent who answered nothing at all.
gapped_matrix <- function() {
  x <- contam_matrix()
  x[cbind(1:10, 3:12)] <- NA_integer_
  x[7L, ] <- NA_integer_
  x
}

# Crossed calls report their arm count before they build; that message is not what these
# tests are about.
quietly <- function(...) suppressMessages(cier_contaminate(...))

three_layouts <- function() {
  list(blocked = list(rule = "blocked"), rotate = list(rule = "rotate"),
       permuted = list(rule = "permute", per = "respondent"))
}

# ---- the two masks -----------------------------------------------------------

test_that("the applied mask contains the changed mask, per cell and per person", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "sustained", seed = 2)
  truth <- contamination_truth(out)
  expect_true(all(truth$changed <= truth$applied))
  expect_gte(sum(truth$applied), sum(truth$changed))
  in_applied <- rowSums(truth$applied) > 0L
  in_changed <- rowSums(truth$changed) > 0L
  expect_true(all(in_changed <= in_applied))
})

test_that("the applied mask is strictly wider than the changed one on a coarse scale", {
  # At k = 5 a uniform replacement reproduces the response already there about one time
  # in five, so the two masks must not coincide.
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                          mechanism = "random", extent = "full", seed = 3)
  truth <- contamination_truth(out)
  expect_gt(sum(truth$applied), sum(truth$changed))
})

test_that("the per-cell mechanism identifier marks exactly the applied cells", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "midpoint", extent = "sustained", seed = 4)
  truth <- contamination_truth(out)
  expect_identical(!is.na(truth$applied_by), truth$applied)
  expect_identical(unique(truth$applied_by[truth$applied]), "midpoint")
})

test_that("the cell masks carry the response column names", {
  # ON A MATRIX WITH GAPS TOO, because the applied mask is narrowed there and a narrowing
  # that dropped the dimnames would lose the names on exactly the data that has them.
  for (x in list(contam_matrix(), gapped_matrix())) {
    colnames(x) <- paste0("q", seq_len(ncol(x)))
    out <- cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                            extent = "sustained", seed = 4)
    truth <- contamination_truth(out)
    expect_identical(colnames(truth$applied), colnames(x))
    expect_identical(colnames(truth$changed), colnames(x))
    expect_identical(colnames(truth$applied_by), colnames(x))
    expect_identical(colnames(truth$contaminable$scale), c("A", "B", "C"))
  }
})

test_that("realised prevalence is reported at both levels and meets its target", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "full", seed = 5)
  truth <- contamination_truth(out)
  expect_identical(names(truth$prevalence),
                   c("planted", "person_applied", "person_changed", "cell_applied",
                     "cell_changed"))
  expect_equal(truth$prevalence[["planted"]], 0.3)
  expect_equal(truth$prevalence[["person_applied"]], 0.3)
  # Every cell of a careless row is applied at full extent, so the cell-level figure is
  # the person-level one.
  expect_equal(truth$prevalence[["cell_applied"]], 0.3)
  expect_lt(truth$prevalence[["cell_changed"]], truth$prevalence[["cell_applied"]])
})

test_that("realised cell prevalence is about half the person figure under sustained onset", {
  cells <- vapply(1:30, function(t) {
    out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.4,
                            mechanism = "random", extent = "sustained", seed = 100 + t)
    contamination_truth(out)$prevalence[["cell_applied"]]
  }, numeric(1L))
  # The tolerance has to clear the Monte-Carlo error of the mean itself: 30 replicates of 24
  # careless rows is 720 draws, so a mean of a variate with SD ~0.29 carries an SE of about
  # 0.004 -- and a tolerance at one SE is a test that fails on a third of correct draw sets.
  expect_equal(mean(cells), 0.4 * 21 / 40, tolerance = 0.05)
})

test_that("selection counts and the marginal collision probability are reported per item", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "sustained", seed = 6)
  selected <- contamination_truth(out)$selected
  expect_identical(selected$cells, sum(contamination_truth(out)$applied))
  expect_length(selected$per_item, 20L)
  expect_length(selected$collision, 20L)
  # A five-category item with a flat marginal collides at about 1/5.
  expect_equal(mean(selected$collision), 0.2, tolerance = 0.1)
  expect_equal(selected$expected_unchanged,
               stats::weighted.mean(selected$collision, selected$per_item),
               tolerance = 1e-12)
})

test_that("a peaked item raises the collision probability above the uniform one", {
  x <- contam_matrix()
  x[, 1L] <- c(rep(1L, 39L), rep(2L, 12L), rep(3L, 6L), rep(4L, 2L), rep(5L, 1L))
  out <- cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                          extent = "full", seed = 7)
  collision <- contamination_truth(out)$selected$collision
  expect_gt(collision[[1L]], 0.4)
  expect_lt(mean(collision[-1L]), 0.3)
})

# ---- extent ------------------------------------------------------------------

test_that("sustained onset gives a realised extent uniform on 1/J .. 1", {
  realised <- unlist(lapply(1:40, function(t) {
    out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                            mechanism = "random", extent = "sustained", seed = 200 + t)
    contamination_truth(out)$e_person
  }))
  expect_setequal(unique(realised), seq_len(20L) / 20)
  expect_equal(mean(realised), 21 / 40, tolerance = 0.02)
})

test_that("the onset stops at the last scored position, so no run is planted past it", {
  # The onset is conditioned on a scored item remaining. Drawn over the whole administered
  # sequence instead, one landing in a trailing block of check or quality items would corrupt
  # nothing at all -- and a zero-extent draw is not a careless respondent a detector missed,
  # it is a contamination that never happened, so the planted share would fall below
  # `prevalence` by that share of the slots without saying so.
  trailing <- structure(seq_len(20L), admin_length = 30L)
  extents <- function(order) {
    unlist(lapply(1:10, function(t) {
      out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                              mechanism = "random", extent = "sustained", order = order,
                              seed = 400 + t)
      contamination_truth(out)$e_person
    }))
  }
  realised <- extents(trailing)
  expect_gt(min(realised), 0)
  expect_setequal(unique(realised), seq_len(20L) / 20)
  # Asserted as an identity rather than through a Monte-Carlo mean: ten slots carrying no
  # scored column are inert, so at one seed the realised extents are the ones the same
  # sequence without them gives, draw for draw.
  expect_identical(realised, extents(NULL))
})

test_that("the onset support is each respondent's own last scored position", {
  # t_max is per respondent, not per data set: half this sample saw the scored items in the
  # last twenty slots of a thirty-slot sequence and half in the first twenty.
  mask <- matrix(rep(seq_len(20L), each = 60L), 60L, 20L)
  mask[1:30, ] <- mask[1:30, ] + 10L
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                          mechanism = "random", extent = "sustained", order = mask,
                          seed = 41)
  truth <- contamination_truth(out)
  expect_identical(truth$length, 30L)
  expect_true(all(truth$onset <= matrixStats::rowMaxs(mask)))
  expect_gt(min(truth$e_person), 0)
})

test_that("a per-respondent order moves which cells the run lands on, not the extent", {
  # A permutation of the same columns cannot change the distribution of a rank drawn
  # uniformly over the sequence -- only which columns hold those ranks.
  fixed <- unlist(lapply(1:40, function(t) {
    out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                            mechanism = "random", extent = "sustained", seed = 300 + t)
    contamination_truth(out)$e_person
  }))
  permuted <- unlist(lapply(1:40, function(t) {
    out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                            mechanism = "random", extent = "sustained",
                            order = list(rule = "permute", per = "respondent"),
                            seed = 300 + t)
    contamination_truth(out)$e_person
  }))
  expect_identical(sort(fixed), sort(permuted))
})

test_that("full extent affects every cell of every selected respondent", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "full", seed = 8)
  truth <- contamination_truth(out)
  expect_identical(truth$e_person[truth$careless], rep(1, sum(truth$careless)))
  expect_identical(truth$e_person[!truth$careless], rep(0, sum(!truth$careless)))
})

test_that("per-scale realised extent is a scale column per respondent, NA-free", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "sustained", seed = 9)
  truth <- contamination_truth(out)
  expect_identical(dim(truth$e_scale), c(60L, 3L))
  expect_identical(colnames(truth$e_scale), c("A", "B", "C"))
  expect_false(anyNA(truth$e_scale))
  expect_identical(is.na(truth$e_scale_reason), TRUE)
})

test_that("per-scale realised extent abstains with a reason where no scale is declared", {
  out <- cier_contaminate(contam_matrix(), data.frame(max = rep(5L, 20L)),
                          prevalence = 0.3, mechanism = "random", extent = "sustained",
                          seed = 10)
  truth <- contamination_truth(out)
  expect_null(truth$e_scale)
  expect_match(truth$e_scale_reason, "scale", fixed = TRUE)
})

test_that("blocking concentrates the per-scale extent and interleaving spreads it", {
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 1, mechanism = "random",
    extent = "sustained", order = three_layouts(), seed = 11
  )
  truth <- contamination_truth(out)
  spread <- vapply(truth$arms, function(arm) {
    means <- colMeans(arm$e_scale)
    max(means) / min(means)
  }, numeric(1L))
  expect_gt(spread[["random/sustained/blocked"]], spread[["random/sustained/permuted"]])
  expect_equal(spread[["random/sustained/permuted"]], 1, tolerance = 0.15)
})

test_that("realised extent is reported under the changed mask as well as the applied one", {
  # A deletion rule scored against cells a mechanism rewrote to their own value is scored
  # against work no index could see, so the changed extent is the one such a benchmark ranks
  # on -- and at k = 5 a uniform replacement reproduces the response about one time in five,
  # so the two figures must not coincide.
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "full", seed = 12)
  truth <- contamination_truth(out)
  expect_true(all(truth$e_person_changed <= truth$e_person))
  expect_lt(mean(truth$e_person_changed[truth$careless]), 1)
  expect_identical(dim(truth$e_scale_changed), dim(truth$e_scale))
  expect_true(all(truth$e_scale_changed <= truth$e_scale))
  expect_identical(colnames(truth$e_scale_changed), c("A", "B", "C"))
})

# ---- a chosen onset ----------------------------------------------------------

test_that("a supplied onset is planted exactly, and is indexed by row", {
  # Every row gets a start, and the careless ones must carry the one supplied for THEM --
  # not the one supplied for their position in the careless set.
  starts <- rep(c(3L, 7L, 11L, 15L), length.out = 60L)
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = starts, seed = 21)
  truth <- contamination_truth(out)
  expect_identical(truth$onset[truth$careless], starts[truth$careless])
  expect_true(all(is.na(truth$onset[!truth$careless])))
  # The run opens at that column and reaches the end of the sequence.
  for (i in which(truth$careless)) {
    expect_identical(which(truth$applied[i, ]), seq.int(starts[[i]], 20L))
  }
})

test_that("a supplied onset survives the prevalence that selected the respondent", {
  starts <- rep(c(4L, 9L, 14L), length.out = 60L)
  runs <- lapply(c(0.2, 0.5, 0.9), function(p) {
    contamination_truth(cier_contaminate(contam_matrix(), contam_items(), prevalence = p,
                                         mechanism = "random", extent = starts, seed = 22))
  })
  shared <- Reduce(`&`, lapply(runs, function(truth) truth$careless))
  expect_gt(sum(shared), 0L)
  expect_length(unique(lapply(runs, function(truth) truth$onset[shared])), 1L)
})

test_that("a drawn onset supplied back reproduces the call bytewise", {
  drawn <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                            mechanism = "staircase", extent = "sustained", seed = 23)
  starts <- contamination_truth(drawn)$onset
  starts[is.na(starts)] <- 1L
  replanted <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                                mechanism = "staircase", extent = starts, seed = 23)
  expect_identical(replanted$responses, drawn$responses)
  expect_identical(contamination_truth(replanted)$digest,
                   contamination_truth(drawn)$digest)
})

test_that("a touched share is a share of the presented sequence, per respondent", {
  # Where the sequence is exactly the scored items, the share is the realised extent.
  plain <- contamination_truth(cier_contaminate(contam_matrix(), contam_items(),
                                                prevalence = 1, mechanism = "random",
                                                extent = 0.25, seed = 24))
  expect_identical(plain$onset, rep(16L, 60L))
  expect_equal(plain$e_person, rep(0.25, 60L))
  # And it is resolved against each respondent's OWN last scored position: half this sample
  # saw the twenty scored items in the last twenty slots of a thirty-slot sequence, half in
  # the first twenty, so a quarter of the sequence starts in a different slot for each half.
  mask <- matrix(rep(seq_len(20L), each = 60L), 60L, 20L)
  mask[1:30, ] <- mask[1:30, ] + 10L
  split <- contamination_truth(cier_contaminate(contam_matrix(), contam_items(),
                                                prevalence = 1, mechanism = "random",
                                                extent = 0.25, order = mask, seed = 24))
  expect_identical(split$onset, ifelse(seq_len(60L) <= 30L, 23L, 16L))
})

test_that("a share never resolves to a run that touches nothing", {
  # A quarter of one position rounds to zero, and a careless respondent with nothing
  # careless about them drags realised prevalence below the target with nothing saying so.
  out <- cier_contaminate(contam_matrix(n = 20L, k = 4L), contam_items(c(A = 4L)),
                          prevalence = 1, mechanism = "random", extent = 0.01, seed = 25)
  truth <- contamination_truth(out)
  expect_identical(truth$onset, rep(4L, 20L))
  expect_true(all(truth$e_person > 0))
})

test_that("a chosen onset past the last scored position is refused, not clamped", {
  starts <- rep(1L, 60L)
  starts[[7L]] <- 21L
  expect_error(
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3, extent = starts,
                     seed = 26),
    class = "cier_error_onset"
  )
  # Refused for a row the selection did not pick either, so which respondents were drawn
  # cannot decide whether the call runs.
  expect_error(
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0, extent = starts,
                     seed = 26),
    class = "cier_error_onset"
  )
  # The bound is the ROW's own last scored position, not the sample's shortest. Here rows
  # 1:30 saw the twenty scored items in slots 11..30 and the rest in slots 1..20, so an
  # onset of 21 is legal for the first half and past the end for the second.
  mask <- matrix(rep(seq_len(20L), each = 60L), 60L, 20L)
  mask[1:30, ] <- mask[1:30, ] + 10L
  ragged <- function(row) {
    starts <- rep(1L, 60L)
    starts[[row]] <- 21L
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3, extent = starts,
                     order = mask, seed = 26)
  }
  expect_no_error(ragged(1L))
  expect_error(ragged(60L), class = "cier_error_onset")
})

test_that("a chosen onset consumes no variates and both shapes consume the same", {
  # This is what keeps every call that draws its onset byte-identical to what it was before
  # the caller could choose one. Counted on the plan directly: through the verb, the
  # mechanism's own draw count moves with the applied-cell count and hides the difference.
  consumed <- function(chosen, shape = "uniform") {
    marker <- withr::with_seed(99, {
      invisible(contaminate_onsets(chosen, shape, rep(20L, 60L), 60L, NULL))
      stats::runif(1L)
    })
    match(marker, withr::with_seed(99, stats::runif(200L))) - 1L
  }
  expect_identical(consumed(NULL), 60L)
  expect_identical(consumed(NULL, "linear"), 60L)
  expect_identical(consumed(list(position = rep(5L, 60L))), 0L)
  expect_identical(consumed(list(share = 0.5)), 0L)
})

test_that("the onset shape re-maps one variate rather than drawing a second", {
  uniform <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                              mechanism = "random", extent = "sustained", seed = 27)
  linear <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                             mechanism = "random", extent = "sustained",
                             onset = "linear", seed = 27)
  # The linear hazard is stochastically larger at every variate, so a re-map moves every
  # respondent's start later or leaves it. Two independent draws would not.
  expect_true(all(contamination_truth(linear)$onset >=
                    contamination_truth(uniform)$onset))
  expect_identical(contamination_truth(linear)$careless,
                   contamination_truth(uniform)$careless)
})

test_that("the linear onset inverts its discrete distribution exactly", {
  # The continuous inverse ceiling(t * sqrt(u)) misses by a slot at both ends, so the
  # reference is the tabulated inverse CDF of P(T = t) proportional to t.
  brute <- function(u, t) {
    cdf <- cumsum(seq_len(t)) / (t * (t + 1) / 2)
    vapply(u, function(x) which(cdf >= x)[[1L]], integer(1L))
  }
  u <- withr::with_seed(28, stats::runif(2000L))
  for (t in c(1L, 2L, 3L, 12L, 44L, 200L)) {
    expect_identical(contaminate_onset_draw(u, "linear", t), brute(u, t), info = t)
  }
  # And it is a proper onset for a per-respondent support, first slot to last.
  t_max <- withr::with_seed(29, sample.int(30L, 2000L, replace = TRUE))
  drawn <- contaminate_onset_draw(u, "linear", t_max)
  expect_true(all(drawn >= 1L & drawn <= t_max))
})

test_that("naming an onset shape beside a chosen onset is refused", {
  expect_error(
    cier_contaminate(contam_matrix(), contam_items(), extent = 0.5, onset = "linear",
                     seed = 30),
    class = "cier_error_input"
  )
  # A drawn arm beside a full one still shapes a real draw, so it runs.
  expect_no_error(
    quietly(contam_matrix(), contam_items(), extent = c("full", "sustained"),
            onset = "linear", seed = 30)
  )
})

test_that("extent refuses what is neither a label, a share nor one position per row", {
  # 2^31 is the one that would otherwise pass every check and coerce to NA with a bare base
  # warning, planting a careless respondent with nothing careless about them.
  for (bad in list(0, -0.5, 1.5, c(1, 2, 3), rep(1.5, 60L), rep(0L, 60L), NA_real_,
                   c(NA, rep(1L, 59L)), TRUE, numeric(0), c(2^31, rep(1L, 59L)))) {
    expect_error(
      cier_contaminate(contam_matrix(), contam_items(), extent = bad, seed = 31),
      class = "cier_error_input"
    )
  }
})

# ---- pre-existing missing responses ------------------------------------------

test_that("a cell nobody answered stays missing and enters neither mask", {
  x <- gapped_matrix()
  out <- cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                          extent = "full", seed = 40)
  truth <- contamination_truth(out)
  gaps <- is.na(x)
  expect_identical(is.na(out$responses), gaps)
  expect_false(any(truth$applied[gaps]))
  expect_false(any(truth$changed[gaps]))
  expect_true(all(is.na(truth$applied_by[gaps])))
  # Non-vacuous: the run covered every one of those cells, and would have written there.
  expect_true(all(truth$careless))
  expect_gt(sum(gaps), 0L)
})

test_that("preserving the gaps leaves what an answered cell receives alone", {
  # The mechanism writes over the whole span and the gaps go back after, so a walk cannot
  # re-phase on a skipped item: every answered cell carries the value it carries under the
  # wider reading, and only the gaps differ between the two.
  x <- gapped_matrix()
  plant <- function(preserve) {
    cier_contaminate(x, contam_items(), prevalence = 0.5, mechanism = "alternating",
                     extent = "sustained", preserve_missing = preserve, seed = 41)
  }
  keep <- plant(TRUE)
  overwrite <- plant(FALSE)
  observed <- !is.na(x)
  expect_identical(keep$responses[observed], overwrite$responses[observed])
  expect_identical(contamination_truth(keep)$careless,
                   contamination_truth(overwrite)$careless)
})

test_that("preserve_missing = FALSE writes into the gaps and counts that as a change", {
  x <- gapped_matrix()
  out <- cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                          extent = "full", preserve_missing = FALSE, seed = 40)
  truth <- contamination_truth(out)
  gaps <- is.na(x)
  expect_false(anyNA(out$responses))
  expect_true(all(truth$applied[gaps]))
  expect_true(all(truth$changed[gaps]))
  # Which is what preserving them prevents: the run manufactures respondents with complete
  # data, so the same sample before and after no longer holds the same N.
  expect_gt(sum(stats::complete.cases(out$responses)),
            sum(stats::complete.cases(x)))
})

test_that("preserving the gaps is exactly the wider run with the gaps put back", {
  # The whole default, as one identity: run it wide, restore the gaps in the responses and
  # take them out of both masks, and that IS what the default returns -- cell for cell, at
  # the same seed. Anything the preservation did on its own, to a value or to a mask, breaks
  # it.
  x <- gapped_matrix()
  plant <- function(preserve) {
    cier_contaminate(x, contam_items(), prevalence = 0.6, mechanism = "staircase",
                     extent = "sustained", preserve_missing = preserve, seed = 45)
  }
  keep <- plant(TRUE)
  wide <- plant(FALSE)
  observed <- !is.na(x)
  restored <- wide$responses
  restored[!observed] <- NA_integer_
  expect_identical(keep$responses, restored)
  expect_identical(contamination_truth(keep)$applied,
                   contamination_truth(wide)$applied & observed)
  expect_identical(contamination_truth(keep)$changed,
                   contamination_truth(wide)$changed & observed)
})

test_that("the two readings are recorded, and the gaps move the seeded result", {
  x <- gapped_matrix()
  plant <- function(preserve, responses = x) {
    cier_contaminate(responses, contam_items(), prevalence = 0.5, mechanism = "random",
                     extent = "sustained", preserve_missing = preserve, seed = 42)
  }
  expect_true(contamination_truth(plant(TRUE))$preserve_missing)
  expect_false(contamination_truth(plant(FALSE))$preserve_missing)
  expect_false(identical(plant(TRUE)$responses, plant(FALSE)$responses))
  # And on a matrix with no gap at all the choice is inert, bytewise.
  complete <- contam_matrix()
  expect_identical(plant(TRUE, complete)$responses, plant(FALSE, complete)$responses)
  expect_identical(contamination_truth(plant(TRUE, complete))$e_person,
                   contamination_truth(plant(FALSE, complete))$e_person)
})

test_that("realised extent divides by the cells the run could have reached", {
  # Dividing by the column count would report a full-extent run as less than full on a
  # respondent who skipped an item, which reads as an extent the call never asked for.
  x <- gapped_matrix()
  out <- cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                          extent = "full", seed = 43)
  truth <- contamination_truth(out)
  answered <- rowSums(!is.na(x))
  expect_identical(truth$contaminable$person, answered)
  expect_identical(truth$e_person[answered > 0L], rep(1, sum(answered > 0L)))
  expect_identical(truth$e_scale[answered > 0L, ],
                   matrix(1, sum(answered > 0L), 3L,
                          dimnames = list(NULL, c("A", "B", "C"))))
  # A respondent who answered nothing has no extent: a share of no cells is not a number,
  # and a zero would report how much of data that is not there the run reached.
  expect_identical(truth$contaminable$person[[7L]], 0)
  expect_identical(truth$e_person[[7L]], NA_real_)
  expect_true(all(is.na(truth$e_scale[7L, ])))
  # Overwriting the gaps makes every column contaminable again, so the denominator is k.
  wide <- contamination_truth(
    cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                     extent = "full", preserve_missing = FALSE, seed = 43)
  )
  expect_identical(unique(wide$contaminable$person), as.double(ncol(x)))
  expect_identical(unique(wide$e_person), 1)
})

test_that("the per-scale denominator is the scale's own answered cells", {
  x <- contam_matrix()
  x[1L, 1:4] <- NA_integer_                  # half of scale A's eight items
  x[2L, 17:20] <- NA_integer_                # the whole of scale C's four
  out <- cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                          extent = "full", seed = 44)
  truth <- contamination_truth(out)
  # A full-extent run reaches all of every scale, so dividing by the scale's item count
  # instead would report scale A at one half for the first respondent.
  expect_identical(truth$contaminable$scale[1L, ], c(A = 4, B = 8, C = 4))
  expect_identical(truth$e_scale[1L, ], c(A = 1, B = 1, C = 1))
  # A scale they answered nothing on has no extent, and only that scale.
  expect_identical(truth$contaminable$scale[2L, ], c(A = 8, B = 8, C = 0))
  expect_identical(truth$e_scale[2L, ], c(A = 1, B = 1, C = NA_real_))
  expect_false(anyNA(truth$e_scale[-2L, ]))
})

# ---- crossed arms ------------------------------------------------------------

test_that("mechanism arms share the applied mask exactly and differ only in the changed one", {
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.5,
    mechanism = c("random", "straightline"), extent = "sustained", seed = 12
  )
  arms <- contamination_truth(out)$arms
  expect_identical(arms[[1L]]$applied, arms[[2L]]$applied)
  expect_false(identical(arms[[1L]]$changed, arms[[2L]]$changed))
  expect_identical(arms[[1L]]$selected$cells, arms[[2L]]$selected$cells)
})

test_that("the corrupted presented positions are identical across layout arms", {
  for (extent in contaminate_extents()) {
    out <- quietly(
      contam_matrix(), contam_items(), prevalence = 0.5, mechanism = "random",
      extent = extent, order = three_layouts(), seed = 13
    )
    positions <- lapply(contamination_truth(out)$arms, corrupted_positions)
    expect_length(unique(positions), 1L)
  }
})

test_that("the layout is inert for every truth quantity at full extent", {
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.5, mechanism = "random",
    extent = contaminate_extents(), order = three_layouts(), seed = 14
  )
  truth <- contamination_truth(out)
  full <- truth$arms[grepl("/full/", names(truth$arms))]
  for (field in c("applied", "e_person", "e_scale")) {
    expect_length(unique(lapply(full, `[[`, field)), 1L)
  }
  expect_length(unique(lapply(full, function(arm) arm$selected$cells)), 1L)
  # The changed mask is not among them: it depends on the values written, exactly as it
  # does across mechanism arms.
  sustained <- truth$arms[grepl("/sustained/", names(truth$arms))]
  expect_length(unique(lapply(sustained, `[[`, "e_scale")), 3L)
})

test_that("a one-value mechanism is byte-identical across layout arms at full extent", {
  # The strong form of the null control, and it holds exactly where the mechanism writes
  # one value along the whole run. A walking mechanism hands a different item each step
  # under a different layout, which is the manipulation rather than a defect.
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.5, mechanism = "straightline",
    extent = "full", order = three_layouts(), seed = 14
  )
  expect_length(unique(lapply(out$arms, `[[`, "responses")), 1L)
  walking <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.5, mechanism = "diagonal",
    extent = "full", order = three_layouts(), seed = 14
  )
  expect_length(unique(lapply(walking$arms, `[[`, "responses")), 3L)
  # ... and it is a permutation of one presented row, not a different pattern.
  blocked <- walking$arms[["diagonal/full/blocked"]]
  permuted <- walking$arms[["diagonal/full/permuted"]]
  expect_identical(sort(blocked$responses[1L, ]), sort(permuted$responses[1L, ]))
})

test_that("layout arms differ under a sustained onset", {
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.5, mechanism = "random",
    extent = "sustained", order = three_layouts(), seed = 14
  )
  expect_length(unique(lapply(out$arms, `[[`, "responses")), 3L)
})

test_that("a generated layout corrupts an equal cell count in every arm", {
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.5, mechanism = "random",
    extent = "sustained", order = three_layouts(), seed = 15
  )
  truth <- contamination_truth(out)
  expect_true(truth$complete)
  counts <- vapply(truth$arms, function(arm) arm$selected$cells, integer(1L))
  expect_length(unique(counts), 1L)
})

test_that("the arm grid names every combination and the flat slots follow the arm count", {
  single <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.2,
                             mechanism = "random", seed = 16)
  expect_false(is.null(single$responses))
  expect_s3_class(single$order, "cier_order")
  expect_length(single$arms, 1L)
  crossed <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.2,
    mechanism = c("random", "midpoint"), extent = contaminate_extents(), seed = 16
  )
  expect_null(crossed$responses)
  expect_null(crossed$order)
  expect_identical(names(crossed$arms), contamination_truth(crossed)$grid$arm)
  expect_length(crossed$arms, 4L)
})

test_that("an unbounded cross is refused with the arm count and the allocation", {
  # Seven mechanisms is already six times the guard; crossing all of them against both
  # extents and three layouts is the shape the guard exists to refuse, not a shape worth
  # building twice here.
  seven <- utils::head(setdiff(contaminate_mechanisms(), "donor"), 7L)
  err <- tryCatch(
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.2,
                     mechanism = seven, extent = contaminate_extents(),
                     order = three_layouts(), seed = 17),
    cier_error_too_many_arms = function(e) e
  )
  expect_s3_class(err, "cier_error_too_many_arms")
  expect_identical(err$data$observed, 42L)
  expect_gt(err$data$megabytes, 0)
  expect_no_error(quietly(
    contam_matrix(), contam_items(), prevalence = 0.2,
    mechanism = seven, extent = contaminate_extents(),
    order = three_layouts(), max_arms = 42L, seed = 17
  ))
})

test_that("a crossed call reports its arm count before it builds anything", {
  expect_message(
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.2,
                     mechanism = c("random", "midpoint"), seed = 18),
    class = "cier_message_contaminate_arms"
  )
  expect_no_message(
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.2,
                     mechanism = "random", seed = 18)
  )
})

# ---- draws -------------------------------------------------------------------

test_that("a call at one seed and replicate reproduces bytewise and restores the RNG", {
  args <- list(contam_matrix(), contam_items(), prevalence = 0.3,
               mechanism = "random", extent = "sustained", seed = 19, replicate = 3L)
  set.seed(42)
  before <- .Random.seed
  first <- do.call(cier_contaminate, args)
  expect_identical(.Random.seed, before)
  second <- do.call(cier_contaminate, args)
  expect_identical(first, second)
})

test_that("the draw digest is shared across arms of a replicate and moves between them", {
  crossed <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.3,
    mechanism = c("random", "straightline"), extent = "sustained", seed = 20
  )
  single <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                             mechanism = "random", extent = "sustained", seed = 20)
  expect_identical(contamination_truth(crossed)$digest,
                   contamination_truth(single)$digest)
  later <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                            mechanism = "random", extent = "sustained", seed = 20,
                            replicate = 2L)
  expect_false(identical(contamination_truth(single)$digest,
                         contamination_truth(later)$digest))
})

test_that("a replicate at one seed draws a new spine, not the same one relabelled", {
  # THE DIGEST CANNOT TEST THIS AND MUST NOT BE READ AS IF IT COULD. contaminate_digest()
  # takes the replicate as an INPUT, so it moves between replicates whether or not a single
  # draw did -- which is how the base stream came to be the one stream the replicate did not
  # key. The quantities below are the draws themselves.
  #
  # What breaks without this: a Monte-Carlo loop holding `seed` and advancing `replicate`
  # gets the same careless respondents with the same onsets every time, so every
  # between-replicate variance it reports is a variance of nothing.
  spine <- function(t) {
    truth <- contamination_truth(
      cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                       mechanism = "random", extent = "sustained", seed = 20,
                       replicate = t)
    )
    list(careless = truth$careless, onset = truth$onset, applied = truth$applied)
  }
  drawn <- lapply(1:4, spine)
  for (field in c("careless", "onset", "applied")) {
    values <- lapply(drawn, `[[`, field)
    expect_length(unique(values), length(values))
  }
  # The count is cumulative and stays on target, so what moved is WHO and WHERE -- not how
  # many. A reseed that also changed the count would be a different bug wearing this fix.
  expect_length(unique(vapply(drawn, function(x) sum(x$careless), numeric(1L))), 1L)
  # And each replicate is still bytewise reproducible on re-call, in any order.
  expect_identical(spine(3L), drawn[[3L]])
  expect_identical(spine(1L), drawn[[1L]])
})

test_that("a replicate at one seed draws a new simulated dataset", {
  # The same property on the generating verb, where its absence was starkest: every
  # replicate returned one identical matrix, so a simulation arm's standard errors were
  # exactly zero.
  items <- data.frame(scale = rep(c("E", "A"), each = 4L), max = 5L)
  drawn <- lapply(1:4, function(t) {
    sim <- cier_simulate(n = 60L, items = items, prevalence = 0.2,
                         replicate = t, seed = 11L)
    list(responses = sim$responses, careless = sim$truth$careless)
  })
  expect_length(unique(lapply(drawn, `[[`, "responses")), 4L)
  expect_length(unique(lapply(drawn, `[[`, "careless")), 4L)
  expect_identical(
    local({
      sim <- cier_simulate(n = 60L, items = items, prevalence = 0.2,
                           replicate = 2L, seed = 11L)
      list(responses = sim$responses, careless = sim$truth$careless)
    }),
    drawn[[2L]]
  )
})

test_that("dropping a mechanism from the cross moves no other arm's draws", {
  three <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.3,
    mechanism = c("random", "midpoint", "straightline"), extent = "sustained", seed = 21
  )
  two <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.3,
    mechanism = c("random", "straightline"), extent = "sustained", seed = 21
  )
  expect_identical(three$arms[["straightline/sustained/columns"]]$responses,
                   two$arms[["straightline/sustained/columns"]]$responses)
})

test_that("adding a layout arm moves no careless row and no onset", {
  one <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "sustained",
                          order = three_layouts()["blocked"], seed = 22)
  three <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.3, mechanism = "random",
    extent = "sustained", order = three_layouts(), seed = 22
  )
  expect_identical(contamination_truth(one)$careless,
                   contamination_truth(three)$careless)
  expect_identical(contamination_truth(one)$onset, contamination_truth(three)$onset)
})

test_that("the careless count is balanced across replicates", {
  counts <- vapply(1:10, function(t) contaminate_target_count(50L, 0.07, t), integer(1L))
  expect_identical(counts, rep(c(3L, 4L), 5L))
  expect_equal(sum(counts) / (10 * 50), 0.07)
})

test_that("a layout takes no draw from the main stream, mixed response widths included", {
  # The order runs on its own substream, so across two layout levels at one seed the main
  # stream's realised draw set is identical: same careless rows, same onsets, same digest,
  # same realised extents. Run on ONE response width and on two, because the two are
  # different claims: on a mixed-width battery the producer group key carries each row's
  # response window, so a layout can split the groups a mechanism writes in, and the main
  # stream's independence has to be measured there rather than argued from the homogeneous
  # case.
  batteries <- list(
    one_width = data.frame(scale = rep(c("A", "B"), each = 10L), max = 5L),
    mixed_width = data.frame(scale = rep(c("A", "B"), each = 10L),
                             max = rep(c(5L, 3L), 10L))
  )
  run <- function(items, rule, mechanism) {
    clean <- withr::with_seed(2L, {
      vapply(items$max, function(m) sample.int(m, 80L, replace = TRUE), integer(80L))
    })
    per <- if (identical(rule, "permute")) "respondent" else "sample"
    cier_contaminate(clean, items, prevalence = 0.3, extent = "sustained",
                     mechanism = mechanism, seed = 21,
                     order = list(rule = rule, per = per))
  }
  for (label in names(batteries)) {
    items <- batteries[[label]]
    for (mechanism in c("random", "straightline_uniform", "staircase")) {
      info <- paste(label, mechanism)
      blocked <- run(items, "blocked", mechanism)$truth
      permuted <- run(items, "permute", mechanism)$truth
      expect_identical(permuted$careless, blocked$careless, info = info)
      expect_identical(permuted$onset, blocked$onset, info = info)
      expect_identical(permuted$digest, blocked$digest, info = info)
      # a permutation of the same slots
      expect_identical(permuted$e_person, blocked$e_person, info = info)
      # And the manipulation happened: the run landed on different scales.
      expect_false(identical(permuted$e_scale, blocked$e_scale), info = info)
    }
  }
})

# ---- who becomes careless ----------------------------------------------------

test_that("with no anchor the draw is uniform and says so", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.25, seed = 40)
  sel <- out$truth$selection
  expect_identical(sel$rule, "uniform")
  expect_null(sel$anchor)
  expect_identical(sel$point_biserial, NA_real_)
  expect_identical(sel$realised, sel$target)
})

test_that("both link signs are supported and move the association in opposite directions", {
  # The reason both signs exist: screening deletes high scorers under a positive link and low
  # scorers under a negative one, so the mean of the retained sample moves the other way each
  # time. A package supporting one sign would imply screening biases means in a fixed
  # direction.
  clean <- contam_matrix(n = 400L)
  items <- contam_items()
  run <- function(link) {
    cier_contaminate(clean, items, prevalence = 0.2, anchor = "A", link = link,
                     seed = 41)$truth
  }
  up <- run(log(2))
  down <- run(-log(2))
  flat <- run(0)
  expect_identical(up$selection$rule, "score")
  expect_gt(up$selection$point_biserial, 0.05)
  expect_lt(down$selection$point_biserial, -0.05)
  expect_lt(abs(flat$selection$point_biserial), 0.1)
  # The count is exact under every link -- it is a fixed-size draw, which is also why the
  # coefficient is a selection weight rather than an odds ratio.
  expect_identical(sum(up$careless), 80L)
  expect_identical(sum(down$careless), 80L)
  # And the retained sample's mean moves in opposite directions, which is the point.
  keep_mean <- function(truth) mean(truth$clean[!truth$careless, 1:8])
  expect_lt(keep_mean(up), keep_mean(down))
})

test_that("the anchoring score is keyed, and a supplied vector is taken as given", {
  clean <- contam_matrix(n = 200L)
  items <- contam_items()
  items$reverse_keyed <- rep(c(FALSE, TRUE), 10L)
  keyed <- clean[, 1:8]
  keyed[, c(2L, 4L, 6L, 8L)] <- 6L - keyed[, c(2L, 4L, 6L, 8L)]
  named <- cier_contaminate(clean, items, prevalence = 0.2, anchor = "A",
                            link = log(2), seed = 42)
  supplied <- cier_contaminate(clean, items, prevalence = 0.2,
                               anchor = rowMeans(keyed), link = log(2), seed = 42)
  expect_identical(named$truth$careless, supplied$truth$careless)
  # An unkeyed mean is a different score, so it selects a different set.
  raw <- cier_contaminate(clean, items, prevalence = 0.2,
                          anchor = rowMeans(clean[, 1:8]), link = log(2), seed = 42)
  expect_false(identical(raw$truth$careless, named$truth$careless))
})

test_that("an unusable anchor is a typed error rather than a silent uniform draw", {
  clean <- contam_matrix()
  expect_error(cier_contaminate(clean, contam_items(), anchor = rep(1, 60L)),
               class = "cier_error_anchor")
  expect_error(cier_contaminate(clean, contam_items(), anchor = "Z"),
               class = "cier_error_input")                 # an unknown key, not an anchor fault
  expect_error(
    cier_contaminate(clean, data.frame(max = rep(5L, 20L)), anchor = "A"),
    class = "cier_error_anchor"
  )
  expect_error(cier_contaminate(clean, contam_items(), anchor = rnorm(5L)),
               class = "cier_error_input")
  expect_error(cier_contaminate(clean, contam_items(), link = "up"),
               class = "cier_error_input")
})

# ---- the administration order ------------------------------------------------

test_that("a lost order is a typed error rather than a silent identity", {
  expect_error(
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                     mechanism = "random", order = "lost", seed = 23),
    class = "cier_error_order_lost"
  )
})

test_that("a NULL order plants over the stored column order", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", extent = "sustained", seed = 24)
  expect_identical(out$order$mode, "fixed")
  columns <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                              mechanism = "random", extent = "sustained",
                              order = list(rule = "columns"), seed = 24)
  expect_identical(out$responses, columns$responses)
})

test_that("a prepared object contributes the order it was prepared with", {
  x <- contam_matrix()
  position <- withr::with_seed(2L, t(replicate(nrow(x), sample.int(ncol(x)))))
  prepared <- suppressMessages(cier_prepare(x, contam_items(), order = position))
  out <- cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                          extent = "sustained", order = prepared, seed = 25)
  expect_identical(out$order$position, position)
})

test_that("crossed layouts must share one administered sequence length", {
  x <- contam_matrix()
  long <- matrix(seq_len(ncol(x)) + 5L, nrow(x), ncol(x), byrow = TRUE)
  expect_error(
    quietly(
      x, contam_items(), prevalence = 0.3, mechanism = "random", extent = "sustained",
      order = list(short = list(rule = "blocked"), long = long), seed = 26
    ),
    class = "cier_error_input"
  )
})

test_that("an order list carrying a rule is one layout, not a set of them", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", order = list(rule = "blocked"), seed = 27)
  expect_length(out$arms, 1L)
  expect_identical(names(out$arms), "random/full/order")
})

test_that("a row recording fewer positions than the sample is named or excluded", {
  x <- contam_matrix()
  position <- withr::with_seed(4L, t(replicate(nrow(x), sample.int(ncol(x)))))
  position[1:5, 1:3] <- NA_integer_
  err <- tryCatch(
    cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                     extent = "sustained", order = position, seed = 28),
    cier_error_unrecorded_rows = function(e) e
  )
  expect_s3_class(err, "cier_error_unrecorded_rows")
  expect_identical(err$data$observed, 1:5)
  excluded <- cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                               extent = "sustained", order = position,
                               unrecorded_rows = "exclude", seed = 28)
  truth <- contamination_truth(excluded)
  expect_false(any(truth$careless[1:5]))
  expect_identical(sum(truth$careless), 18L)
})

test_that("a call mixing extents excludes for the sake of its sustained arm", {
  # The pool is decided once for the whole call, so a full-extent arm alongside a
  # sustained one must not buy back the rows the sustained arm cannot cover.
  x <- contam_matrix()
  position <- withr::with_seed(4L, t(replicate(nrow(x), sample.int(ncol(x)))))
  position[1:5, 1:3] <- NA_integer_
  out <- quietly(x, contam_items(), prevalence = 0.3, mechanism = "random",
                 extent = contaminate_extents(), order = position,
                 unrecorded_rows = "exclude", seed = 29)
  truth <- contamination_truth(out)
  expect_false(any(truth$careless[1:5]))
  expect_identical(sum(truth$careless), 18L)
})

test_that("an unrecorded row is fully contaminable where every arm is at full extent", {
  x <- contam_matrix()
  position <- withr::with_seed(4L, t(replicate(nrow(x), sample.int(ncol(x)))))
  position[1:5, 1:3] <- NA_integer_
  out <- cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                          extent = "full", order = position, seed = 29)
  truth <- contamination_truth(out)
  expect_true(all(truth$applied))
  expect_identical(truth$e_person, rep(1, nrow(x)))
})

test_that("a column nobody records shortens the run instead of refusing the call", {
  x <- contam_matrix()
  position <- matrix(seq_len(20L), nrow(x), 20L, byrow = TRUE)
  position[, 18:20] <- NA_integer_
  out <- cier_contaminate(x, contam_items(), prevalence = 1, mechanism = "random",
                          extent = "sustained", order = position, seed = 30)
  truth <- contamination_truth(out)
  expect_false(truth$complete)
  expect_true(all(!truth$applied[, 18:20]))
  expect_lt(mean(truth$e_person), 21 / 40)
})

# ---- the container -----------------------------------------------------------

test_that("the row-alignment contract is recorded on the container", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = "random", seed = 31)
  rows <- contamination_truth(out)$rows
  expect_identical(rows$source, "self")
  expect_true(rows$aligned)
  expect_identical(rows$n, 60L)
  # A container that does not declare the alignment is not a valid container: the
  # exclusion of cross-person substitution cannot be reintroduced by accident.
  mutant <- contamination_truth(out)
  mutant$rows$aligned <- FALSE
  expect_error(validate_cier_truth(mutant), class = "cier_error_input")
})

test_that("no changed cell is built from another respondent's row", {
  x <- contam_matrix()
  out <- cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                          extent = "sustained", seed = 32)
  truth <- contamination_truth(out)
  expect_identical(truth$clean, x)
  # Outside the applied mask every cell is this respondent's own clean response, and
  # inside it every cell came from the mechanism -- nothing was carried across rows.
  expect_identical(out$responses[!truth$applied], x[!truth$applied])
})

test_that("the damage block reports five clean-versus-contaminated quantities", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.5,
                          mechanism = "straightline", extent = "full", seed = 33)
  damage <- contamination_truth(out)$damage
  expect_identical(names(damage),
                   c("mean_shift_max", "mean_shift_mean", "sd_shift_max",
                     "sd_shift_mean", "inter_item_r_change", "inter_item_r_change_abs",
                     "pairwise_r_change_max"))
  expect_true(all(is.finite(damage)))
  # Straightlining half the sample raises every inter-item correlation.
  expect_gt(damage[["inter_item_r_change"]], 0)
})

test_that("the damage block is measured against the matrix as supplied", {
  # At prevalence 0 nothing is contaminated, so damage against the PERTURBED copy would be
  # exactly zero on every quantity. The block answers what the whole call did to the matrix
  # the caller handed in, so a response style that moves every clean row is damage.
  x <- contam_matrix()
  style <- cier_perturb(acquiescent = list(prevalence = 1, prob = 0.9))
  out <- cier_contaminate(x, contam_items(), prevalence = 0, mechanism = "random",
                          extent = "full", perturb = style, seed = 91)
  truth <- contamination_truth(out)
  expect_identical(out$responses, truth$clean)          # nothing was contaminated
  expect_false(identical(truth$clean, x))               # but every clean row moved
  expect_gt(truth$damage[["mean_shift_mean"]], 0)
  # The cell masks stay on the perturbed copy: a response style is not carelessness.
  expect_false(any(truth$applied))
  expect_false(any(truth$changed))
})

test_that("dropping the perturb spec reads the contamination alone, paired", {
  x <- contam_matrix()
  style <- cier_perturb(acquiescent = list(prevalence = 1, prob = 0.9))
  with_style <- cier_contaminate(x, contam_items(), prevalence = 0.3,
                                 mechanism = "straightline_uniform", extent = "full",
                                 perturb = style, seed = 92)
  without <- cier_contaminate(x, contam_items(), prevalence = 0.3,
                              mechanism = "straightline_uniform", extent = "full",
                              seed = 92)
  a <- contamination_truth(with_style)
  b <- contamination_truth(without)
  # Same careless set, same onsets, same planted cells -- so the two damage blocks differ by
  # the transformation layer and by nothing else.
  expect_identical(a$careless, b$careless)
  expect_identical(a$onset, b$onset)
  expect_identical(a$applied, b$applied)
  expect_gt(a$damage[["mean_shift_mean"]], b$damage[["mean_shift_mean"]])
  # Paired on who and where, not always on what: a mechanism reading the clean copy reads the
  # PERTURBED one, so it plants different values in the two runs.
  expect_identical(with_style$responses[a$applied], without$responses[a$applied])
  drawn <- function(spec) {
    cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "marginal",
                     extent = "full", perturb = spec, seed = 92)
  }
  m_with <- drawn(style)
  m_without <- drawn(NULL)
  planted <- contamination_truth(m_with)$applied
  expect_identical(planted, contamination_truth(m_without)$applied)
  expect_gt(sum(m_with$responses[planted] != m_without$responses[planted]), 0L)
})

test_that("the mean absolute correlation change is not the change in the mean", {
  # Signed changes cancel, so the signed mean understates a mechanism that raises as many
  # pairs as it lowers -- which is every alternating and every straightlining pattern once
  # the items are keyed in both directions. The pair mean|dr| + max|dr| is what carries the
  # information: the ratio between them separates a mechanism moving every pair a little
  # from one moving a few pairs a lot.
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                          mechanism = c("alternating", "random"), extent = "full",
                          seed = 77)
  truth <- contamination_truth(out)
  for (arm in truth$arms) {
    damage <- arm$damage
    # |mean| <= mean|.| always; the diagnostic is only worth carrying because the gap is
    # wide on a real mechanism rather than a rounding difference.
    expect_gte(damage[["inter_item_r_change_abs"]], abs(damage[["inter_item_r_change"]]))
    expect_lte(damage[["inter_item_r_change_abs"]], damage[["pairwise_r_change_max"]])
  }
  alternating <- truth$arms[["alternating/full/columns"]]$damage
  expect_gt(alternating[["inter_item_r_change_abs"]],
            2 * abs(alternating[["inter_item_r_change"]]))
})

test_that("a mechanism preserving the marginals damages the covariance and not the means", {
  # The midpoint mechanism moves the item means; a same-value replacement would not.
  # What matters here is that the two halves of the block move independently.
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.5,
                          mechanism = "random", extent = "full", seed = 34)
  damage <- contamination_truth(out)$damage
  expect_lt(damage[["mean_shift_mean"]], 0.5)
  expect_gt(abs(damage[["pairwise_r_change_max"]]), 0.1)
})

test_that("the container keeps the clean copy and the storage mode of the input", {
  x <- contam_matrix()
  storage.mode(x) <- "double"
  out <- cier_contaminate(x, contam_items(), prevalence = 0.3, mechanism = "random",
                          seed = 35)
  expect_identical(storage.mode(out$responses), "double")
  expect_identical(contamination_truth(out)$clean, x)
})

test_that("zero prevalence plants nothing and still returns a whole container", {
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0,
                          mechanism = "random", extent = "sustained", seed = 36)
  truth <- contamination_truth(out)
  expect_identical(out$responses, truth$clean)
  expect_false(any(truth$applied))
  expect_identical(truth$selection$realised, 0L)
  expect_identical(truth$prevalence[["cell_changed"]], 0)
})

# ---- arguments ---------------------------------------------------------------

test_that("an unknown or repeated level is a typed error", {
  x <- contam_matrix()
  items <- contam_items()
  expect_error(cier_contaminate(x, items, mechanism = "speeder"),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism = c("random", "random")),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, extent = "partial"),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism_params = list(random = list(q = 1))),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, prevalence = 1.5), class = "cier_error_input")
  expect_error(cier_contaminate(x, items, replicate = 0L), class = "cier_error_input")
})

test_that("a mechanism knob reaches the producer", {
  knobs <- list(straightline = list(anchor = "value", value = 2L))
  out <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.5,
                          mechanism = "straightline", extent = "full",
                          mechanism_params = knobs, seed = 37)
  truth <- contamination_truth(out)
  expect_true(all(out$responses[truth$careless, ] == 2L))
})

# ---- the pattern break --------------------------------------------------------

test_that("a break overwrites written cells and leaves the rest of the pattern standing", {
  # A staircase with a break is still a staircase most of the way; without one it is a
  # perfectly deterministic sequence that anything reading transitions separates at once.
  walk <- list(step = 1L, start = 1L, bounce = TRUE)
  plant <- function(knobs) {
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 1,
                     mechanism = "diagonal", extent = "full", seed = 41,
                     mechanism_params = list(diagonal = knobs))
  }
  intact <- plant(walk)
  broken <- plant(c(walk, list(break_prob = 0.25)))
  moved <- intact$responses != broken$responses
  # Roughly a quarter of the cells break, and a break can land on the value already there,
  # so the realised share of MOVED cells is 0.25 * (1 - 1/k) = 0.2. Three SE on 1200 cells
  # is about 0.035.
  expect_lt(abs(mean(moved) - 0.2), 0.035)
  # Only cells the arm wrote, and each break is a value that item can actually take.
  expect_true(all(broken$responses >= 1L & broken$responses <= 5L))
  expect_true(all(contamination_truth(broken)$applied[moved]))
  # A break draws on EACH ITEM's own range, not on the widest item's: on a battery mixing
  # 4-, 7- and 5-option items a shared range would put a 7 into a four-option column.
  maxs <- rep(c(4L, 7L, 5L), each = 4L)
  mixed_items <- data.frame(scale = rep(c("A", "B", "C"), each = 4L), max = maxs)
  mixed <- withr::with_seed(2L, {
    matrix(vapply(rep(maxs, each = 40L), function(m) sample.int(m, 1L), integer(1L)),
           40L, 12L)
  })
  out <- cier_contaminate(mixed, mixed_items, prevalence = 1, mechanism = "diagonal",
                          extent = "full", seed = 45,
                          mechanism_params = list(diagonal = c(walk,
                                                               list(break_prob = 0.5))))
  expect_identical(apply(out$responses, 2L, max), maxs)
  expect_true(all(out$responses >= 1L))
  # The unbroken cells still carry the walk, so the pattern is degraded and not replaced.
  expect_true(all(intact$responses[!moved] == broken$responses[!moved]))
})

test_that("break_prob = 0 draws nothing at all", {
  # A break nobody asked for must not move the stream every other mechanism runs on -- the
  # draw is SKIPPED, not made and discarded, so the whole object is byte-identical to a
  # call that never mentions the knob.
  plant <- function(knobs = list()) {
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.5,
                     mechanism = "alternating", extent = "sustained", seed = 42,
                     mechanism_params = knobs)
  }
  bare <- plant()
  zero <- plant(list(alternating = list(break_prob = 0)))
  expect_identical(bare$responses, zero$responses)
  expect_identical(contamination_truth(bare), contamination_truth(zero))
  # ...and a break that IS asked for does move it, so the pin above is not vacuous.
  some <- plant(list(alternating = list(break_prob = 0.3)))
  expect_false(identical(bare$responses, some$responses))
})

test_that("the break is one draw over the whole sample, not one per mixture member", {
  # Drawn inside the group loop, a respondent's break would be addressed by their rank
  # inside their mixture member, so re-weighting the mixture would re-break everybody. The
  # cells a member's respondents break must be the same whether that member is planted on
  # its own or beside two others.
  items <- contam_items()
  x <- contam_matrix()
  knobs <- list(break_prob = 0.4, step = 1L, start = 1L, bounce = TRUE)
  alone <- cier_contaminate(x, items, prevalence = 1, mechanism = "diagonal",
                            extent = "full", seed = 43,
                            mechanism_params = list(diagonal = knobs))
  # The Bernoulli runs over every respondent and every item before any masking, so the
  # break mask is a property of the seed and the matrix shape alone.
  narrower <- cier_contaminate(x, items, prevalence = 0.4, mechanism = "diagonal",
                               extent = "full", seed = 43,
                               mechanism_params = list(diagonal = knobs))
  planted <- contamination_truth(narrower)$applied
  expect_identical(alone$responses[planted], narrower$responses[planted])
})

test_that("break_prob is refused where it cannot be applied and outside [0, 1]", {
  x <- contam_matrix()
  # A registered parameterisation takes no knobs, break_prob included.
  expect_error(
    cier_contaminate(x, contam_items(), mechanism = "staircase",
                     mechanism_params = list(staircase = list(break_prob = 0.2))),
    class = "cier_error_input"
  )
  # A mechanism that already writes noise has nothing to break.
  expect_error(
    cier_contaminate(x, contam_items(), mechanism = "random",
                     mechanism_params = list(random = list(break_prob = 0.2))),
    class = "cier_error_input"
  )
  expect_error(
    cier_contaminate(x, contam_items(), mechanism = "diagonal",
                     mechanism_params = list(diagonal = list(break_prob = 1.5))),
    class = "cier_error_input"
  )
  # It is the contamination layer's knob, so the simulator refuses it rather than accepting
  # it and quietly writing an unbroken pattern.
  expect_error(
    cier_simulate(20L, contam_items(), patterns = c(diagonal = 1),
                  pattern_params = list(diagonal = list(break_prob = 0.2))),
    class = "cier_error_input"
  )
})

test_that("the walk knobs default to exactly the walk they defaulted to before", {
  # `hold = 1` and absent `lo`/`hi` are not merely equivalent in effect: they must consume
  # the same variates in the same order, or every seeded contamination output moves at once.
  plant <- function(knobs = list()) {
    cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.5,
                     mechanism = "diagonal", extent = "sustained", seed = 44,
                     mechanism_params = knobs)
  }
  bare <- plant()
  spelt <- plant(list(diagonal = list(hold = 1L, lo = 1L, hi = 5L)))
  expect_identical(bare$responses, spelt$responses)
  expect_identical(contamination_truth(bare), contamination_truth(spelt))
})

test_that("asking for more careless respondents than are eligible is a typed error", {
  x <- contam_matrix()
  position <- withr::with_seed(4L, t(replicate(nrow(x), sample.int(ncol(x)))))
  position[1:50, 1:3] <- NA_integer_
  expect_error(
    cier_contaminate(x, contam_items(), prevalence = 0.5, mechanism = "random",
                     extent = "sustained", order = position,
                     unrecorded_rows = "exclude", seed = 38),
    class = "cier_error_prevalence"
  )
})

# ---- printing ----------------------------------------------------------------

test_that("print renders the contaminated data set and its truth container", {
  skip_on_cran()
  out <- quietly(
    contam_matrix(), contam_items(), prevalence = 0.3, mechanism = c("random", "midpoint"),
    extent = "sustained", seed = 39
  )
  expect_snapshot(print(out))
  expect_snapshot(print(contamination_truth(out)))
  single <- cier_contaminate(contam_matrix(), contam_items(), prevalence = 0.3,
                             mechanism = "random", extent = "full", seed = 39)
  expect_snapshot(print(single))
})

test_that("the truth summary says which reading a matrix with gaps was contaminated under", {
  skip_on_cran()
  # The reading decides the applied cell count, and no cell total says which was used.
  shown <- function(responses, preserve = TRUE, prevalence = 0.3) {
    out <- cier_contaminate(responses, contam_items(), prevalence = prevalence,
                            mechanism = "random", extent = "full",
                            preserve_missing = preserve, seed = 39)
    paste(utils::capture.output(print(contamination_truth(out))), collapse = " ")
  }
  x <- gapped_matrix()
  expect_match(shown(x), sprintf("Missing responses: %d cells", sum(is.na(x))))
  expect_match(shown(x), "outside both cell masks", fixed = TRUE)
  expect_match(shown(x, preserve = FALSE), "overwritten", fixed = TRUE)
  # And nothing is said where there was no gap to report.
  expect_no_match(shown(contam_matrix()), "Missing responses", fixed = TRUE)
  # The arm line still reports a mean extent with a careless respondent who answered
  # nothing in the sample: their share of no cells is NA, and averaging it in would print
  # the whole arm as NA.
  expect_match(shown(x, prevalence = 1), "mean extent 1.00", fixed = TRUE)
})

test_that("a link with nothing to link to is refused rather than silently uniform", {
  # The one failure a caller could not see in the output: a uniform careless set looks
  # exactly like a score-related one that happened to relate to nothing.
  expect_error(
    cier_contaminate(contam_matrix(), contam_items(), link = log(2)),
    class = "cier_error_anchor"
  )
  expect_error(cier_simulate(20L, contam_items(), link = -log(2)),
               class = "cier_error_anchor")
})

test_that("an anchor naming no scale says so, rather than blaming the data", {
  expect_error(
    cier_contaminate(contam_matrix(), contam_items(), anchor = character(0),
                     link = log(2)),
    class = "cier_error_anchor"
  )
})

# ---- an undeclared item polarity ---------------------------------------------

test_that("contamination runs on an undeclared polarity, and is identical to a declared one", {
  # `reverse_keyed = NA` is what an archived instrument with no authoritative key declares.
  # No mechanism reads polarity, so refusing the whole verb for it would refuse a run for a
  # fact the run never reads -- and the proof is that the result is byte-identical to the
  # same call on an all-forward key.
  items <- contam_items()
  items$reverse_keyed <- rep(c(TRUE, FALSE, NA), length.out = nrow(items))
  forward <- contam_items()
  forward$reverse_keyed <- FALSE
  x <- contam_matrix()
  unknown <- cier_contaminate(x, items, prevalence = 0.2, extent = "sustained", seed = 5)
  declared <- cier_contaminate(x, forward, prevalence = 0.2, extent = "sustained", seed = 5)
  expect_identical(unknown$responses, declared$responses)
  for (field in c("applied", "changed", "onset", "applied_by")) {
    expect_identical(contamination_truth(unknown)[[field]],
                     contamination_truth(declared)[[field]], info = field)
  }
})

test_that("the two paths that reflect an item ask for the key, and only they do", {
  items <- contam_items()
  items$reverse_keyed <- rep(c(TRUE, FALSE, NA), length.out = nrow(items))
  items$min <- 1L
  x <- contam_matrix()
  # A scale-score anchor keys the scales it names.
  expect_error(
    quietly(x, items, prevalence = 0.2, anchor = "C", seed = 5),
    class = "cier_error_keying_unknown"
  )
  # A `reverse` slip reflects whatever item it lands on, so it asks for the whole key.
  expect_error(
    quietly(x, items, prevalence = 0.2, seed = 5,
            perturb = cier_perturb(slip = list(prevalence = 0.3, rate = 0.1,
                                               kind = "reverse"))),
    class = "cier_error_keying_unknown"
  )
  # `noise` is the slip that reads no keying, and it runs.
  expect_no_error(
    quietly(x, items, prevalence = 0.2, seed = 5,
            perturb = cier_perturb(slip = list(prevalence = 0.3, rate = 0.1,
                                               kind = "noise")))
  )
  # And an anchor over scales whose own items ARE declared is not blocked by a hole in a
  # scale it never reads.
  clean_scale <- items
  clean_scale$reverse_keyed[clean_scale$scale == "A"] <- FALSE
  expect_no_error(quietly(x, clean_scale, prevalence = 0.2, anchor = "A", seed = 5))
})
