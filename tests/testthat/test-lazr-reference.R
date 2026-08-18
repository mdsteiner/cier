# Tests for the Laz.R reference layer: the two values a score is read against, the lookup
# that supplies them, and the four ways it declines to.
#
# Trust model: the table is a RECORD OF A MEASUREMENT, so these tests RE-DERIVE it rather
# than restate it. The floor cells are re-simulated from the seed and replicate count each
# row carries -- an independent transcription of the draw, so agreement is two
# implementations agreeing rather than one file quoting itself. The staircase cells are
# re-derived by scoring the walk the staircase MECHANISM plants, which is what ties the
# tabulated value to the walk the package actually writes.
#
# Two assertions that would pass on a WRONG implementation are deliberately not made here:
# the closed-form asymptote is not asserted at an item count where the walk's cycle does
# not divide evenly, and the fixed-start value is never compared against a value averaged
# over starting positions. Both are checked in their inverted form instead.

# A minimal items frame declaring one response width for every item.
lazr_items <- function(k, n_items) {
  data.frame(scale = rep("a", n_items), reverse_keyed = FALSE,
             max = rep(as.integer(k), n_items))
}

# The staircase mechanism's own walk at (J, k), scored.
lazr_staircase_scored <- function(j, k) {
  row <- sim_block_diagonal(1L, rep(1L, j), rep(as.integer(k), j),
                            params = contaminate_mechanism_table()$staircase$params)
  kernel_lazr(matrix(as.double(row), nrow = 1L))$value[[1L]]
}

# The same triangle wave entered at another category, or walked the other way. Only
# (start 1, ascending) is registered; this is what the alternatives score.
lazr_walk_scored <- function(j, k, start, direction) {
  period <- 2L * (k - 1L)
  m <- ((start - 1L) + direction * (seq_len(j) - 1L)) %% period
  row <- ifelse(m < k, m + 1L, 2L * k - 1L - m)
  kernel_lazr(matrix(as.double(row), nrow = 1L))$value[[1L]]
}

# ---- the table ---------------------------------------------------------------

test_that("the table is one row per (J, k) over a contiguous grid, with its provenance", {
  tab <- lazr_reference_table()
  expect_false(is.null(tab))
  expect_named(tab, c("items", "categories", "floor_mean", "floor_sd", "floor_p95",
                      "staircase", "replicates", "seed"))
  expect_false(anyNA(tab))
  expect_identical(anyDuplicated(tab[c("items", "categories")]), 0L)
  expect_identical(sort(unique(tab$items)), 3:500)
  expect_identical(sort(unique(tab$categories)), 2:11)
  expect_identical(nrow(tab), 498L * 10L)
  # Both references are Laz.R values and live in the same (0, 1] range as a score.
  expect_true(all(tab$floor_mean > 0 & tab$floor_mean <= 1))
  expect_true(all(tab$staircase > 0 & tab$staircase <= 1))
  expect_true(all(tab$floor_p95 >= tab$floor_mean))
  # Provenance travels with every row: a cell reproduces from the row alone.
  expect_true(all(tab$replicates >= 2000L & tab$seed > 0))
})

test_that("a floor cell reproduces from the seed and replicate count it carries", {
  # The measurement, re-run here from the row itself. The draw is transcribed rather than
  # shared with the script that wrote the csv, so this catches a table edited by hand as
  # well as one produced by a different procedure.
  tab <- lazr_reference_table()
  for (key in list(c(10L, 5L), c(20L, 5L), c(44L, 6L))) {
    row <- tab[tab$items == key[[1L]] & tab$categories == key[[2L]], ]
    m <- with_local_seed(row$seed, function() {
      matrix(as.double(sample.int(key[[2L]], row$replicates * key[[1L]], replace = TRUE)),
             nrow = row$replicates, ncol = key[[1L]])
    })
    v <- kernel_lazr(m)$value
    expect_equal(round(mean(v), 6L), row$floor_mean)
    expect_equal(round(stats::sd(v), 6L), row$floor_sd)
    expect_equal(round(stats::quantile(v, .95, names = FALSE, type = 7L), 6L),
                 row$floor_p95)
  }
})

test_that("every staircase cell is the walk the staircase mechanism plants", {
  # The tabulated value is not a formula and not a simulation: it is the registered
  # mechanism's own sequence, scored. Swept over the whole grid, so a mechanism whose
  # start, direction or step moved invalidates the table loudly instead of quietly.
  tab <- lazr_reference_table()
  got <- vapply(seq_len(nrow(tab)), function(i) {
    round(lazr_staircase_scored(tab$items[[i]], tab$categories[[i]]), 6L)
  }, numeric(1L))
  expect_equal(got, tab$staircase)
})

# ---- the closed forms, which are intuition and are not reported ---------------

test_that("the tabulated staircase matches k/(2k-2) only where the cycle divides evenly", {
  # The asymptote is exact exactly where (J-1) is a whole number of half-cycles, and is an
  # UNDERSTATEMENT everywhere else -- a truncated cycle over-weights the transitions it
  # does contain. Asserting it at an arbitrary J is the mistake this pins against.
  tab <- lazr_reference_table()
  sub <- tab[tab$categories >= 3L, ]
  closed <- sub$categories / (2 * sub$categories - 2)
  divides <- (sub$items - 1L) %% (2L * (sub$categories - 1L)) == 0L
  expect_true(any(divides) && any(!divides))
  expect_true(all(abs(sub$staircase[divides] - closed[divides]) < 1e-6))
  excess <- sub$staircase[!divides] - closed[!divides]
  expect_true(all(excess > 0))
  expect_gt(max(excess), 0.01)                   # and not merely by a rounding grain
  # k = 2 is the exception and is not a defect: the walk IS endpoint alternation there,
  # so every item count scores exactly 1 and the closed form is right by coincidence.
  expect_true(all(tab$staircase[tab$categories == 2L] == 1))
})

test_that("the closed random floor inverts the reading where the tabulated one does not", {
  # (k-1)/(J-1) + 1/k is badly overstated at short J: at six options and ten items it
  # EXCEEDS the staircase value, which would place unpatterned responding above the most
  # regular pattern the index is built to catch. The measured floor does not.
  ref <- lazr_reference(lazr_items(6L, 10L), 10L)
  closed_floor <- (6 - 1) / (10 - 1) + 1 / 6
  expect_gt(closed_floor, ref$staircase)
  expect_lt(ref$floor_mean, ref$staircase)
})

# ---- the walk's start, which the tabulated value fixes ------------------------

test_that("the staircase value depends on its start and direction", {
  # The reason the mechanism registers a start rather than defaulting to one: at six
  # options and ten items the same walk entered elsewhere spans a tenth of the scale's
  # range, which is wider than the whole distance to the floor's 95th percentile there.
  vals <- unlist(lapply(c(1L, -1L), function(direction) {
    vapply(seq_len(2L * (6L - 1L)),
           function(s) lazr_walk_scored(10L, 6L, s, direction), numeric(1L))
  }))
  expect_gt(max(vals) - min(vals), 0.1)
  expect_equal(lazr_staircase_scored(10L, 6L), max(vals))
})

test_that("the tabulated value is the registered walk, not an average over starts", {
  # Averaging over starting positions gives a different number at the same (J, k), and it
  # is the number a table built without a registered start would hold.
  ref <- lazr_reference(lazr_items(5L, 20L), 20L)
  over_starts <- vapply(seq_len(2L * (5L - 1L)),
                        function(s) lazr_walk_scored(20L, 5L, s, 1L), numeric(1L))
  expect_equal(ref$staircase, round(lazr_walk_scored(20L, 5L, 1L, 1L), 6L))
  expect_false(isTRUE(all.equal(ref$staircase, mean(over_starts), tolerance = 1e-4)))
})

# ---- the registered blind spot -----------------------------------------------

test_that("every period-1 and period-2 pattern scores exactly 1, at every J and k", {
  # Straightlining, endpoint alternation and adjacent alternation alike. This is what
  # "the index reads regularity" means at its limit, and it is exact rather than close:
  # every transition is deterministic, so every row-normalised probability is 1.
  values <- unlist(lapply(2:11, function(k) {
    # Every period-1 sequence (each category held), and every period-2 one: the endpoint
    # seesaw and each adjacent pair.
    periods <- c(lapply(seq_len(k), function(c) c), list(c(1L, k)),
                 lapply(seq_len(k - 1L), function(a) c(a, a + 1L)))
    lapply(c(3L, 4L, 5L, 10L, 20L, 21L, 44L), function(j) {
      vapply(periods, function(values) {
        kernel_lazr(matrix(as.double(rep_len(values, j)), nrow = 1L))$value
      }, numeric(1L))
    })
  }))
  expect_gt(length(values), 500L)
  expect_identical(unique(values), 1)                      # exactly, not approximately
})

# ---- separation, and where it collapses --------------------------------------

test_that("the staircase sits above the floor at every tabulated (J, k)", {
  tab <- lazr_reference_table()
  expect_true(all(tab$staircase > tab$floor_mean))
  expect_gt(min(tab$staircase - tab$floor_mean), 0.01)
})

test_that("the floor falls with length, and the long tail is noise-bounded", {
  # The shape the reference has to have: more transitions, less predictable by accident.
  # Beyond sixty items the cells are measured at fewer replicates and adjacent lengths
  # cross by up to a thousandth -- immaterial against a separation of tenths, and bounded
  # here so that it stays that.
  tab <- lazr_reference_table()
  for (k in 2:11) {
    sub <- tab[tab$categories == k, ]
    sub <- sub[order(sub$items), ]
    steps <- diff(sub$floor_mean)
    expect_true(all(steps[sub$items[-1L] <= 60L] < 0), info = k)
    expect_true(all(steps < 0.001), info = k)
  }
})

test_that("the two references overlap on the short scales, and where they stop", {
  # The applied consequence, and it is not the one-number fact it is usually stated as:
  # the overlap is a band in BOTH counts. At ten items the top 5% of unpatterned
  # responding reaches the staircase at four to seven options -- the commonest survey
  # widths -- while at eleven options it takes twenty-three items to come apart, so
  # twenty is not a safe length there either. Inside the band, how far a respondent sits
  # below the staircase is not evidence about them, and no gap or share rule reading
  # Laz.R can be interpreted as separating pattern from noise.
  tab <- lazr_reference_table()
  at10 <- tab[tab$items == 10L, ]
  expect_identical(sort(at10$categories[at10$floor_p95 >= at10$staircase]), 4:7)
  at20 <- tab[tab$items == 20L, ]
  expect_identical(sort(at20$categories[at20$floor_p95 >= at20$staircase]), 10:11)
  # The first length from which the two stay apart, per option count. Measured off the
  # table rather than derived from anything, and it grows with the option count.
  first_clear <- vapply(2:11, function(k) {
    sub <- tab[tab$categories == k, ]
    sub <- sub[order(sub$items), ]
    clear <- sub$floor_p95 < sub$staircase
    sub$items[[Position(function(i) all(clear[i:length(clear)]), seq_along(clear))]]
  }, integer(1L))
  expect_identical(first_clear, c(7L, 10L, 11L, 13L, 14L, 16L, 18L, 20L, 22L, 23L))
  expect_true(lazr_reference_overlaps(lazr_reference(lazr_items(5L, 10L), 10L)))
  expect_false(lazr_reference_overlaps(lazr_reference(lazr_items(5L, 20L), 20L)))
})

# ---- the lookup: what it answers, and what it refuses ------------------------

test_that("a hit returns the tabulated row and its separation", {
  ref <- lazr_reference(lazr_items(5L, 20L), 20L)
  tab <- lazr_reference_table()
  row <- tab[tab$items == 20L & tab$categories == 5L, ]
  expect_identical(ref$status, "ok")
  expect_true(is.na(ref$reason))
  expect_identical(ref$floor_mean, row$floor_mean)
  expect_identical(ref$staircase, row$staircase)
  expect_equal(ref$separation, row$staircase - row$floor_mean)
  expect_identical(ref$replicates, row$replicates)
})

test_that("the lookup refuses rather than approximating, and says which refusal", {
  # Four refusals, each of which would otherwise be answered with the wrong number.
  mixed <- data.frame(scale = "a", reverse_keyed = FALSE,
                      max = c(rep(4L, 10L), rep(7L, 10L)))
  no_width <- data.frame(scale = rep("a", 20L), reverse_keyed = FALSE)
  expect_identical(lazr_reference(mixed, 20L)$status, "mixed_lattice")
  expect_identical(lazr_reference(no_width, 20L)$status, "lattice_unknown")
  expect_identical(lazr_reference(NULL, 20L)$status, "lattice_unknown")
  expect_identical(lazr_reference(lazr_items(5L, 2L), 2L)$status, "too_short")
  expect_identical(lazr_reference(lazr_items(5L, 501L), 501L)$status, "off_grid")
  expect_identical(lazr_reference(lazr_items(12L, 20L), 20L)$status, "off_grid")
  for (status in c("mixed_lattice", "lattice_unknown", "too_short", "off_grid")) {
    expect_match(lazr_reference_reason(status), "[a-z]")
  }
  # A refusal is a refusal on every field: no value is left to be read as an answer.
  refused <- lazr_reference(mixed, 20L)
  expect_true(all(is.na(c(refused$floor_mean, refused$floor_p95, refused$staircase,
                          refused$separation, refused$categories))))
  expect_false(lazr_reference_overlaps(refused))
})

test_that("an items frame the package calls unusable is an unknown width, not an error", {
  # Laz.R needs no item metadata, so it scores batteries whose frame every index that DOES
  # read one would reject -- and cier_prepare() records that as `unusable` rather than
  # raising. The lookup has to reach the same verdict: reading a column off a matrix is a
  # subscript error, and an untyped one, on a call its sibling sequence indices complete.
  x <- withr::with_seed(5L, matrix(sample.int(5L, 20L * 6L, TRUE), 20L, 6L))
  as_matrix <- cbind(max = rep(5L, 6L))
  expect_identical(lazr_reference(as_matrix, 6L)$status, "lattice_unknown")
  # Recorded as unusable AND said so: a frame quietly demoted is how a sequence index comes
  # to score the stored column order without anything raising.
  expect_warning(prepared <- cier_prepare(x, as_matrix),
                 class = "cier_warning_items_unusable")
  expect_identical(prepared$design$items, "unusable")
  out <- suppressWarnings(score_of("cier_lazr", x, as_matrix))
  expect_identical(out$diagnostics$reference$status, "lattice_unknown")
  expect_false(anyNA(out$value))
  # The same call on the other two sequence indices, which is the parity that fixes what
  # counts as correct here.
  for (m in c("cier_longstring", "cier_autocorrelation")) {
    expect_no_error(suppressWarnings(score_of(m, x, as_matrix)))
  }
})

test_that("the reference is keyed on the unit's own item and option counts", {
  # Not on the instrument's: the same responses scored as a shorter unit are read against
  # a different floor, and the floor moves fastest exactly where scales are short.
  expect_gt(lazr_reference(lazr_items(5L, 10L), 10L)$floor_mean,
            lazr_reference(lazr_items(5L, 40L), 40L)$floor_mean)
  expect_false(identical(lazr_reference(lazr_items(4L, 20L), 20L)$floor_mean,
                         lazr_reference(lazr_items(7L, 20L), 20L)$floor_mean))
})

# ---- on the score record -----------------------------------------------------

test_that("print reports the reference, the blind spot, and the overlap where it bites", {
  # Asserted by content rather than by snapshot on purpose: a snapshot would put the
  # measured floor into a second file, where a re-measurement of the table would show up
  # as a print regression and invite a blind re-record.
  printed <- function(n_items) {
    x <- withr::with_seed(9L, matrix(sample.int(5L, 40L * n_items, TRUE), 40L, n_items))
    rec <- suppressWarnings(cier_score(x, lazr_items(5L, n_items),
                                       methods = "cier_lazr"))
    paste(cli::ansi_strip(utils::capture.output(print(rec))), collapse = " ")
  }
  short <- printed(10L)
  long <- printed(20L)
  ref <- lazr_reference(lazr_items(5L, 20L), 20L)
  expect_match(long, "Laz.R reference", fixed = TRUE)
  expect_match(long, as.character(signif(ref$floor_mean, 3L)), fixed = TRUE)
  expect_match(long, as.character(signif(ref$staircase, 3L)), fixed = TRUE)
  expect_match(long, "REGULARITY, not improbability", fixed = TRUE)
  # The overlap warning appears exactly where the two references overlap.
  expect_match(short, "OVERLAP", fixed = TRUE)
  expect_false(grepl("OVERLAP", long, fixed = TRUE))

  mixed <- data.frame(scale = "a", reverse_keyed = FALSE,
                      max = rep(c(4L, 7L), each = 10L))
  x <- withr::with_seed(9L, matrix(sample.int(4L, 40L * 20L, TRUE), 40L, 20L))
  refused <- paste(cli::ansi_strip(utils::capture.output(
    print(suppressWarnings(cier_score(x, mixed, methods = "cier_lazr")))
  )), collapse = " ")
  expect_match(refused, "no reference -- mixed response widths", fixed = TRUE)
  expect_match(refused, "REGULARITY, not improbability", fixed = TRUE)
})

test_that("summary adds the per-respondent concentration the value is read with", {
  x <- withr::with_seed(12L, matrix(sample.int(5L, 40L * 20L, TRUE), 40L, 20L))
  rec <- suppressWarnings(cier_score(x, lazr_items(5L, 20L), methods = "cier_lazr"))
  out <- paste(cli::ansi_strip(utils::capture.output(summary(rec))), collapse = " ")
  expect_match(out, "Concentration sum(p^2)", fixed = TRUE)
  expect_match(out, "categories used", fixed = TRUE)
  # print() carries the unit-level reference only; the per-respondent half is summary's.
  expect_false(grepl("Concentration sum",
                     paste(utils::capture.output(print(rec)), collapse = " "),
                     fixed = TRUE))
})

test_that("a scored Laz.R column carries its reference, and refuses on a mixed battery", {
  maxima <- rep(c(5L, 7L), each = 10L)
  x <- withr::with_seed(11L, vapply(maxima, function(m) sample.int(m, 30L, TRUE),
                                    integer(30L)))
  single <- suppressWarnings(score_of("cier_lazr", x, lazr_items(7L, 20L)))
  expect_identical(single$diagnostics$reference$status, "ok")
  expect_identical(single$diagnostics$reference$items, 20L)
  expect_identical(single$diagnostics$reference$categories, 7L)

  items <- data.frame(scale = "a", reverse_keyed = FALSE, max = maxima)
  mixed <- suppressWarnings(score_of("cier_lazr", x, items))
  expect_identical(mixed$diagnostics$reference$status, "mixed_lattice")
  # The SCORE is unaffected: only the reference refuses.
  expect_identical(single$value, mixed$value)
})

# ---- the reference values, end to end ----------------------------------------
#
# Everything above works on the table and on the kernel. This is the leg that closes the
# loop through the public verbs: the two reference values are read at the (J, k) a SCORED
# RECORD landed on, and what the package itself plants at that (J, k) is scored against
# them. Nothing here is hard-coded to an item count -- the counts are taken off the record,
# so a battery of another shape moves the expectation with it rather than failing.

lazr_e2e_battery <- function(j = 20L, k = 5L) {
  data.frame(scale = rep(c("A", "B"), each = j / 2L), reverse_keyed = FALSE, max = k)
}

# One planting, scored: uniform noise with the staircase mechanism run over a quarter of
# the sample's whole sequences. Returns the record beside the rows it planted in.
lazr_e2e_planted <- function(j = 20L, k = 5L) {
  items <- lazr_e2e_battery(j, k)
  clean <- withr::with_seed(41L, matrix(sample.int(k, 400L * j, TRUE), 400L, j))
  out <- cier_contaminate(clean, items, prevalence = 0.25, mechanism = "staircase",
                          extent = "full", seed = 7)
  list(items = items,
       record = suppressWarnings(cier_score(out$responses, out$items,
                                            methods = "cier_lazr")),
       planted = rowSums(contamination_truth(out)$applied) > 0L)
}

test_that("planted regularity scores the tabulated staircase, and noise the floor", {
  # The staircase mechanism run over the whole sequence, scored through the verb: every
  # planted row lands on the tabulated value EXACTLY, and the untouched rows -- uniform
  # noise, which is what the floor is a measurement of -- centre on the tabulated floor.
  e2e <- lazr_e2e_planted()
  rec <- e2e$record
  ref <- rec$diagnostics[[1L]]$reference

  # The reference the record carries is the one keyed on what it actually scored.
  expect_identical(ref$status, "ok")
  expect_identical(ref$items, rec$methods$n_items)
  expect_identical(ref$categories, 5L)

  planted <- e2e$planted
  expect_gt(sum(planted), 50L)
  value <- rec$value[, 1L]
  # Exact, at the table's own precision: the walk is deterministic once its start is fixed,
  # so a tabulated staircase cell is not a simulation and carries no Monte-Carlo slack.
  expect_identical(unique(round(value[planted], 6L)), ref$staircase)
  # The floor IS simulated, so it is compared at its measurement's own scale.
  expect_equal(mean(value[!planted]), ref$floor_mean, tolerance = 0.02)
  expect_lt(mean(value[!planted]), ref$floor_p95)
  # And the two references separate here, which is what makes the comparison readable at
  # this length -- the overlap band is short scales, and twenty items is outside it at k = 5.
  expect_false(lazr_reference_overlaps(ref))
  expect_gt(min(value[planted]), stats::quantile(value[!planted], 0.95, names = FALSE))
})

test_that("the reference a record carries is the tabulated row at its own (J, k)", {
  # Read off the record rather than off a hard-coded pair, on the bundled battery. The
  # closed form is NOT asserted: 44 items at five options is not a whole number of
  # half-cycles, so k/(2k-2) understates the walk -- which is checked in that direction
  # instead, because asserting the asymptote here is the mistake it invites.
  nm <- names(bfi_careless)[1:44]
  items <- data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
                      reverse_keyed = grepl("_R$", nm), max = 5L)
  rec <- suppressWarnings(cier_score(bfi_careless[, 1:44], items, methods = "cier_lazr"))
  ref <- rec$diagnostics[[1L]]$reference
  tab <- lazr_reference_table()
  row <- tab[tab$items == ref$items & tab$categories == ref$categories, ]
  expect_identical(nrow(row), 1L)
  expect_identical(ref$floor_mean, row$floor_mean)
  expect_identical(ref$staircase, row$staircase)
  expect_identical(ref$items, rec$methods$n_items)
  # The cycle does not divide evenly at this length, so the closed form sits BELOW the
  # tabulated walk. Quoting it would understate what the most regular pattern scores.
  expect_false((ref$items - 1L) %% (2L * (ref$categories - 1L)) == 0L)
  expect_gt(ref$staircase, ref$categories / (2 * ref$categories - 2))
  # Real respondents reach it: the reference is a value this battery produces, not a limit.
  expect_gt(sum(rec$value[, 1L] >= ref$staircase, na.rm = TRUE), 0L)
})

test_that("the tabulated staircase moves if the reference is keyed on transitions", {
  # Mutation: look the reference up at J - 1, the number of TRANSITIONS a complete row
  # contributes, instead of at the item count. It is the plausible off-by-one for a
  # transition statistic, it stays on the grid, and the value it returns is wrong -- so the
  # end-to-end assertion above would fail rather than pass one item to the left.
  e2e <- lazr_e2e_planted()
  j <- nrow(e2e$items)
  mutant <- lazr_reference(e2e$items[-1L, ], j - 1L)
  expect_identical(mutant$status, "ok")
  expect_false(identical(unique(round(e2e$record$value[e2e$planted, 1L], 6L)),
                         mutant$staircase))
})
