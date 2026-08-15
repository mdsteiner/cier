# Tests for cier_prepare() -- the prepared-data record, printed before anything is scored.
#
# Trust model. Nothing here is a new statistic: it is (1) ARITHMETIC ON THE DATA, checked
# against ref-design-record.R, which counts every quantity the other way round; and (2)
# TWO DERIVATIONS THE PACKAGE ALREADY OWNS, re-used rather than restated -- the payload
# skip reason a battery records, and R/eligibility.R's structural rules. So the tests that
# matter most are the ones asserting the report CANNOT disagree with either: a battery's
# `$skipped` is exactly the payload and backend-limit rows, and a cell called ineligible is
# a cut the cutoff layer withdraws.
#
# The three-valued `eligible` is the other contract: NA is "undecided", not "no". Two of
# the four rules read the scores, which do not exist when the data is prepared.

source(test_path("..", "reference", "ref-design-record.R"))

# 44 five-point BFI items in five keyed scales -- the bundled sample, which is also the
# fixture the documented longest-string finding is measured on.
prep_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L,
             stringsAsFactors = FALSE)
}

prep_responses <- function(rows = seq_len(394L)) {
  m <- as.matrix(bfi_careless[rows, 1:44])
  storage.mode(m) <- "double"
  m
}

# A {5,9} mixed battery over four scales -- the condition four of the fifteen study
# datasets are in (kay_s2, kay_s5, osp_dass, peer_2022).
mixed_items <- function() {
  data.frame(scale = rep(c("A", "B", "C", "D"), each = 11L),
             reverse_keyed = rep(c(FALSE, TRUE), times = 22L),
             max = c(rep(5L, 20L), rep(9L, 24L)), stringsAsFactors = FALSE)
}

mixed_responses <- function(n = 200L) {
  withr::with_seed(20260804L, {
    m <- cbind(matrix(sample.int(5L, n * 20L, replace = TRUE), n, 20L),
               matrix(sample.int(9L, n * 24L, replace = TRUE), n, 24L))
  })
  storage.mode(m) <- "double"
  m
}

# ---- schema ------------------------------------------------------------------

test_that("cier_prepare returns a cier_data with the pinned schema", {
  prepared <- cier_prepare(prep_responses(), prep_items())
  expect_s3_class(prepared, "cier_data")
  expect_identical(names(prepared),
                   c("raw", "keyed", "items", "scales", "order", "fingerprint",
                     "design", "indices", "cells", "budgets"))
  expect_identical(
    names(prepared$indices),
    c("index", "computable", "cause", "reason", "order_sensitive", "lattice", "note",
      "n_scored", "n_distinct", "n_upper", "mad")
  )
  expect_identical(names(prepared$cells),
                   c("index", "selector", "eligible", "status", "rule"))
  expect_identical(names(prepared$budgets), c("share", "n_required", "resolvable"))
  # Every index appears exactly once, in registry order, and every vocabulary holds.
  expect_identical(prepared$indices$index, cier_method_specs()$method)
  expect_true(all(prepared$indices$cause %in% cier_design_causes()))
  expect_true(all(prepared$indices$lattice %in% cier_lattice_exposures()))
  expect_true(all(prepared$cells$status %in%
                    c(cier_eligibility_statuses(), "not_evaluated")))
  expect_true(all(prepared$cells$rule[!is.na(prepared$cells$rule)] %in%
                    cier_eligibility_rules()))
  # `computable` and `cause` are one fact stated twice; they must never come apart.
  expect_identical(prepared$indices$computable, prepared$indices$cause == "ok")
})

# ---- the design record against the oracle ------------------------------------

test_that("the design record counts what the oracle counts, the other way round", {
  cases <- list(
    bundled = list(responses = prep_responses(), items = prep_items()),
    mixed = list(responses = mixed_responses(), items = mixed_items()),
    no_items = list(responses = prep_responses(1:120), items = NULL)
  )
  # A design with holes in it, including a respondent who answered nothing and an item
  # nobody answered -- the two counts a "share missing" alone cannot report.
  holed <- prep_responses(1:60)
  holed[3L, ] <- NA
  holed[, 7L] <- NA
  holed[10:20, 2L] <- NA
  cases$holed <- list(responses = holed, items = prep_items())
  for (nm in names(cases)) {
    dg <- cier_prepare(cases[[nm]]$responses, cases[[nm]]$items)$design
    want <- ref_missing(cases[[nm]]$responses)
    for (key in names(want)) {
      expect_identical(as.integer(dg[[key]]), as.integer(want[[key]]),
                       info = paste(nm, key))
    }
    expect_identical(dg$n, nrow(cases[[nm]]$responses), info = nm)
    expect_identical(dg$k, ncol(cases[[nm]]$responses), info = nm)
    expect_identical(dg$categories, ref_categories(cases[[nm]]$items, dg$k), info = nm)
    expect_identical(dg$mixed_lattice, ref_mixed_lattice(cases[[nm]]$items, dg$k),
                     info = nm)
    # The oracle SEARCHES a 1e-5 grid where the record uses the closed form, so it can
    # only place the answer to the grid step.
    expect_lt(abs(dg$min_share - ref_min_share(dg$n)), 1e-5, label = nm)
  }
})

test_that("the review budgets resolve exactly where an order statistic exists", {
  for (n in c(1L, 9L, 10L, 11L, 39L, 40L, 41L, 99L, 100L, 101L, 394L)) {
    budgets <- design_budgets(n)
    expect_identical(budgets$share, cier_review_budgets(), info = n)
    expect_identical(budgets$resolvable,
                     vapply(budgets$share, function(s) ref_budget_resolvable(n, s),
                            logical(1L)),
                     info = n)
  }
  # And the count the table reports is the count the resolver abstains on -- one
  # arithmetic, so a budget called resolvable is one that cuts.
  for (share in cier_review_budgets()) {
    n_required <- design_budgets(1L)$n_required[design_budgets(1L)$share == share]
    scores <- as.numeric(seq_len(n_required))
    expect_false(is.na(suppressWarnings(
      resolve_percentile_cutoff(scores, "upper", share, rlang::current_env())
    )), info = share)
    expect_true(is.na(suppressWarnings(
      resolve_percentile_cutoff(scores[-1L], "upper", share, rlang::current_env())
    )), info = share)
  }
})

test_that("an undeclared response lattice is unknown, not homogeneous", {
  # The distinction the whole mixed-lattice report rests on. `items` without `max` says
  # nothing about the battery's formats, and reporting FALSE there would promote silence
  # into a declaration of homogeneity.
  responses <- mixed_responses()
  bare <- data.frame(scale = rep(c("A", "B", "C", "D"), each = 11L),
                     stringsAsFactors = FALSE)
  dg <- cier_prepare(responses, bare)$design
  expect_true(is.na(dg$mixed_lattice))
  expect_null(dg$categories)
  # The observed spans are offered instead, and they are a floor rather than a reading.
  expect_equal(dg$observed_lattice, c(5, 9))
  expect_true(isTRUE(cier_prepare(responses, mixed_items())$design$mixed_lattice))
  expect_false(cier_prepare(prep_responses(), prep_items())$design$mixed_lattice)
})

test_that("administration order is reported, never inferred", {
  responses <- prep_responses(1:60)
  items <- prep_items()
  dg <- cier_prepare(responses, items)$design
  expect_identical(dg$order_mode, "fixed")
  expect_true(is.na(dg$order_matches_columns))
  # Saying so in as many words is the same state, and not only in the label: an unstated
  # order IS the column order, so the two objects must agree everywhere.
  expect_identical(cier_prepare(responses, items, order = "fixed"),
                   cier_prepare(responses, items))
  items$order <- seq_len(44L)
  dg <- cier_prepare(responses, items)$design
  expect_identical(dg$order_mode, "recorded")
  expect_true(dg$order_matches_columns)
  # The case worth catching: an order that contradicts the column order. cier scores the
  # columns either way, so this report is the only thing that can say so.
  items$order <- rev(seq_len(44L))
  dg <- cier_prepare(responses, items)$design
  expect_identical(dg$order_mode, "recorded")
  expect_false(dg$order_matches_columns)
  expect_identical(cier_order_modes(), c("fixed", "recorded", "lost"))
  # A column recording nothing is a typed error, not a column quietly ignored.
  items$order <- rep(1L, 44L)
  expect_error(cier_prepare(responses, items), class = "cier_error_input")
  items$order <- seq_len(44L) + 0.5
  expect_error(cier_prepare(responses, items), class = "cier_error_input")
  # Exactly the three sequence-reading indices declare the dependence.
  specs <- cier_method_specs()
  expect_setequal(specs$method[specs$order_sensitive],
                  c("cier_longstring", "cier_autocorrelation", "cier_lazr"))
})

test_that("a lost presentation order withdraws the sequence family", {
  # Randomised presentation that was never exported. Nothing in a response matrix records
  # a randomiser, so this is the caller's to declare -- and once declared it is a
  # feasibility verdict, not a caveat: there is no sequence for those three to read.
  responses <- prep_responses(1:120)
  prepared <- cier_prepare(responses, prep_items(), order = "lost")
  expect_identical(prepared$design$order_mode, "lost")
  blocked <- prepared$indices[prepared$indices$cause == "order_lost", , drop = FALSE]
  expect_setequal(blocked$index,
                  c("cier_longstring", "cier_autocorrelation", "cier_lazr"))
  expect_identical(unique(blocked$reason), order_lost_reason())
  expect_true(all(blocked$cause %in% cier_design_causes()))
  # The verdict the report prints and the skip the score path will take are one lookup, so
  # they cannot come apart.
  expect_identical(design_skip_reason(prepared, "cier_lazr"), order_lost_reason())
  expect_true(is.na(design_skip_reason(prepared, "cier_irv")))
  # No cells for an index that cannot be scored, and no sequence to offer: seq_len(k)
  # would assert the one order known to be wrong.
  expect_false(any(prepared$cells$index %in% blocked$index))
  expect_null(prepared$order$position)
  expect_true(is.na(prepared$design$order_matches_columns))
  # Everything that does not read the sequence is untouched.
  untouched <- cier_prepare(responses, prep_items())
  expect_identical(sum(prepared$indices$computable),
                   sum(untouched$indices$computable) - 3L)
  expect_identical(prepared$keyed, untouched$keyed)
})

test_that("the order declaration takes only what a caller can know", {
  responses <- prep_responses(1:60)
  items <- prep_items()
  # "recorded" is read off `items`, never declared: a caller who has the order puts it in
  # the column.
  expect_error(cier_prepare(responses, items, order = "recorded"),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, items, order = 3L), class = "cier_error_input")
  expect_error(cier_prepare(responses, items, order = c("fixed", "lost")),
               class = "cier_error_input")
  # And a declaration alongside an `order` column is a contradiction rather than a
  # preference, so neither is allowed to win silently.
  ordered <- items
  ordered$order <- seq_len(44L)
  for (declared in c("fixed", "lost")) {
    err <- tryCatch(cier_prepare(responses, ordered, order = declared),
                    cier_error_input = function(e) e)
    expect_s3_class(err, "cier_error_input")
    expect_identical(cier_condition_data(err)$arg, "order")
  }
  # The contradiction is read off the column's PRESENCE, so it is reported even where the
  # column is malformed -- telling a caller to repair a column they are about to drop is
  # the wrong half of the answer.
  junk <- items
  junk$order <- rep(1L, 44L)
  err <- tryCatch(cier_prepare(responses, junk, order = "lost"),
                  cier_error_input = function(e) e)
  expect_identical(cier_condition_data(err)$arg, "order")
  # With no declaration the column is the record, and a malformed one still raises.
  expect_error(cier_prepare(responses, junk), class = "cier_error_input")
})

# ---- the data half -----------------------------------------------------------

test_that("the raw matrix is the responses as they will be scored", {
  # `$raw` is the COERCED matrix, not the object handed in: a data.frame and the matrix it
  # coerces to must prepare identically, or two callers with the same data would be
  # scoring two different things.
  from_frame <- cier_prepare(bfi_careless[1:60, 1:44], prep_items())
  expect_true(is.matrix(from_frame$raw))
  expect_identical(from_frame$raw, as.matrix(bfi_careless[1:60, 1:44]))
  expect_identical(cier_prepare(from_frame$raw, prep_items())$fingerprint,
                   from_frame$fingerprint)
})

test_that("the keyed matrix reflects exactly the reverse-keyed items", {
  # Against the oracle's cell-by-cell reflection, on a battery whose two blocks reflect
  # about different centres.
  responses <- mixed_responses(60L)
  items <- mixed_items()
  prepared <- cier_prepare(responses, items)
  expect_identical(prepared$keyed, ref_keyed(responses, items))
  expect_true(is.na(prepared$design$keyed_reason))
  # The forward items are untouched, and the reverse ones are not. (Cell by cell they can
  # agree -- a response at the midpoint reflects onto itself -- so the block is what is
  # compared.)
  rk <- items$reverse_keyed
  expect_identical(prepared$keyed[, !rk], prepared$raw[, !rk])
  expect_false(identical(prepared$keyed[, rk], prepared$raw[, rk]))
  # It is the same matrix the indices that key build for themselves, so a prepared matrix
  # and an index's own keying cannot come apart.
  expect_identical(
    prepared$keyed,
    apply_split_half_keying(responses, check_items_ht(items, 44L), forward_range = FALSE)
  )
  # With nothing reverse-keyed there is nothing to reflect.
  forward <- items
  forward$reverse_keyed <- FALSE
  expect_identical(cier_prepare(responses, forward)$keyed, responses)
  # And the reflection range-checks the REVERSE items only, because a forward item's
  # declared range never enters its keyed value. So the keyed matrix exists on data the
  # split-half family's own input check refuses, and reading `$keyed` is not a licence to
  # skip that check -- the index still makes it.
  stray <- responses
  stray[1L, which(!rk)[[1L]]] <- 99
  expect_false(is.null(cier_prepare(stray, items)$keyed))
  expect_error(suppressWarnings(suppressMessages(cier_even_odd(stray, items))),
               class = "cier_error_input")
})

test_that("an unknowable keying leaves no keyed matrix, with the reason", {
  responses <- prep_responses(1:60)
  # No metadata at all: no keying is declared, so there is nothing to key by.
  bare <- cier_prepare(responses)
  expect_null(bare$keyed)
  expect_match(bare$design$keyed_reason, "No `items` frame", fixed = TRUE)
  # A frame that cannot be read carries the reason it cannot.
  unusable <- cier_prepare(responses, prep_items()[1:5, ])
  expect_null(unusable$keyed)
  expect_match(unusable$design$keyed_reason, "5 rows for 44 items")
  # A reverse-keyed item with no `max` cannot be reflected -- and the reason is the
  # validator's own sentence, not a paraphrase of it.
  no_max <- prep_items()
  no_max$max <- NULL
  missing_max <- cier_prepare(responses, no_max)
  expect_null(missing_max$keyed)
  expect_match(missing_max$design$keyed_reason, "Reverse-keyed items need an integer max")
  # As is a response outside the range the reflection is taken in.
  out_of_range <- responses
  out_of_range[1L, which(prep_items()$reverse_keyed)[[1L]]] <- 99
  expect_match(cier_prepare(out_of_range, prep_items())$design$keyed_reason,
               "must lie within the declared scale range")
  # None of it pre-empts the index: a missing keyed matrix is not a computability verdict,
  # and the index still raises for itself.
  expect_true(all(missing_max$indices$computable[missing_max$indices$index %in%
                                                   c("cier_even_odd", "cier_ht")]))
  expect_error(suppressMessages(cier_even_odd(responses, no_max)),
               class = "cier_error_input")
})

test_that("the scale map and the administration order are the ones a scorer needs", {
  responses <- prep_responses(1:60)
  items <- prep_items()
  # A cyclic administration order: item j was presented (j - 1)th, so it is NOT its own
  # inverse and reading the column as the item shown at each position would show.
  items$order <- c(2:44, 1L)
  prepared <- cier_prepare(responses, items)
  expect_identical(prepared$order$position, c(2:44, 1L))
  expect_identical(prepared$design$order_mode, "recorded")
  expect_identical(prepared$design$order_per, "sample")
  expect_identical(unname(order_presented(prepared$raw, prepared$order)),
                   ref_presented(prepared$raw, prepared$order$position, 44L))
  # The map partitions the columns, and it agrees with the count the record reports.
  expect_identical(prepared$scales, ref_scale_map(items, 44L))
  expect_setequal(unlist(prepared$scales, use.names = FALSE), seq_len(44L))
  expect_identical(length(prepared$scales), prepared$design$n_scales)
  # With no `order` column the column order stands, which is what cier reads administration
  # order to be -- and the accessor then hands the kernels `$raw` itself.
  bare <- cier_prepare(responses, prep_items())
  expect_identical(bare$design$order_mode, "fixed")
  expect_null(bare$order$position)
  expect_identical(order_presented(bare$raw, bare$order), bare$raw)
  # And with no usable `scale` column there is no map -- an unstated battery is not a
  # battery of one scale.
  expect_null(cier_prepare(responses)$scales)
  expect_true(is.na(cier_prepare(responses)$design$n_scales))
})

# ---- the fingerprint is a guard ----------------------------------------------

test_that("a prepared object that no longer describes its inputs is a typed error", {
  # The one failure mode the object introduces: everything in it is derived from `$raw`
  # AND `$items`, so editing either makes the keyed matrix, the verdicts and the cells
  # wrong rather than absent. Checked, never trusted.
  prepared <- cier_prepare(prep_responses(1:60), prep_items())
  expect_identical(check_cier_data(prepared), prepared)
  stale <- prepared
  stale$raw[1L, 1L] <- stale$raw[1L, 1L] + 1
  err <- tryCatch(check_cier_data(stale), cier_error_stale_data = function(e) e)
  expect_s3_class(err, "cier_error_stale_data")
  expect_s3_class(err, "cier_error_input")
  payload <- cier_condition_data(err)
  expect_identical(payload$expected, prepared$fingerprint$hash)
  expect_false(identical(payload$observed, payload$expected))
  expect_identical(payload$arg, "x")
  expect_identical(payload$field, "raw")
  # The items frame is the other input, and the keyed matrix is what goes wrong when it
  # moves: flipping the keying leaves `$keyed` reflecting a keying the object no longer
  # carries, which is a wrong answer rather than a missing one.
  rekeyed <- prepared
  rekeyed$items$reverse_keyed <- !rekeyed$items$reverse_keyed
  err <- tryCatch(check_cier_data(rekeyed), cier_error_stale_data = function(e) e)
  expect_s3_class(err, "cier_error_stale_data")
  expect_identical(cier_condition_data(err)$field, "items")
  # Both inputs at once: the payload names every field that moved, not the first one, so
  # a hash added later reports itself rather than hiding behind these two.
  both <- prepared
  both$raw[1L, 1L] <- both$raw[1L, 1L] + 1
  both$items$reverse_keyed <- !both$items$reverse_keyed
  err <- tryCatch(check_cier_data(both), cier_error_stale_data = function(e) e)
  expect_identical(cier_condition_data(err)$field, c("raw", "items"))
  expect_length(cier_condition_data(err)$observed, 2L)
  expect_match(conditionMessage(err), "no longer describes")
  # A hash is only as good as the hasher that made it, and a prepared object outlives the
  # session it was made in. Where the recorded hasher does not match, the tamper check has
  # no evidence to read and does not invent any -- the identity check below still runs.
  reopened <- prepared
  reopened$fingerprint$hasher <- "0.0.0"
  reopened$raw[1L, 1L] <- reopened$raw[1L, 1L] + 1
  expect_identical(check_cier_data(reopened), reopened)
  expect_error(check_cier_data(reopened, prep_responses(1:60)),
               class = "cier_error_stale_data")
})

test_that("a prepared object used against different responses is a typed error", {
  prepared <- cier_prepare(prep_responses(1:60), prep_items())
  expect_identical(check_cier_data(prepared, prep_responses(1:60)), prepared)
  # Different respondents, same shape: the dimensions cannot catch this and the comparison
  # with `$raw` must.
  err <- tryCatch(check_cier_data(prepared, prep_responses(2:61)),
                  cier_error_stale_data = function(e) e)
  expect_s3_class(err, "cier_error_stale_data")
  expect_identical(cier_condition_data(err)$expected, c(60L, 44L))
  expect_identical(cier_condition_data(err)$observed, c(60L, 44L))
  # A different shape entirely, and something that is not a cier_data at all.
  expect_error(check_cier_data(prepared, prep_responses(1:59)),
               class = "cier_error_stale_data")
  expect_error(check_cier_data(prepared$raw), class = "cier_error_input")
  # The guard coerces what it is handed, because the object was built from what
  # check_responses() made of the input. Comparing the argument as given would report the
  # very data.frame cier_prepare() read as different data, and a guard that cries stale on
  # the identical input is one callers learn to route around.
  from_frame <- cier_prepare(bfi_careless[1:60, 1:44], prep_items())
  expect_identical(check_cier_data(from_frame, bfi_careless[1:60, 1:44]), from_frame)
  expect_error(check_cier_data(from_frame, bfi_careless[2:61, 1:44]),
               class = "cier_error_stale_data")
  # And responses that are not responses at all are an input error, not a stale object --
  # blamed on the argument the CALLER named, not on this helper's own parameter.
  err <- tryCatch(check_cier_data(from_frame, "nope", responses_arg = "x"),
                  cier_error_input = function(e) e)
  expect_s3_class(err, "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "x")
  # The fingerprint identifies the responses and nothing else: two prepares of the same
  # matrix agree, and a changed cell does not.
  expect_identical(cier_prepare(prep_responses(1:60))$fingerprint$hash,
                   prepared$fingerprint$hash)
  expect_identical(prepared$fingerprint$n, 60L)
  expect_identical(prepared$fingerprint$k, 44L)
})

# ---- per-index computability -------------------------------------------------

test_that("an absent payload is the only reason the default battery cannot run", {
  prepared <- cier_prepare(prep_responses(), prep_items())
  out <- prepared$indices[!prepared$indices$computable, , drop = FALSE]
  expect_identical(out$index,
                   c("cier_total_time", "cier_page_time", "cier_attention"))
  expect_true(all(out$cause == "payload"))
  # Supplying a payload makes its index computable, and nothing else moves.
  with_times <- cier_prepare(prep_responses(), prep_items(), seconds = rep(300, 394L))
  expect_true(with_times$indices$computable[
    with_times$indices$index == "cier_total_time"
  ])
  expect_identical(sum(with_times$indices$computable),
                   sum(prepared$indices$computable) + 1L)
})

test_that("the three kinds of obstacle are told apart, because they are fixed differently", {
  # A payload nobody supplied.
  bare <- cier_prepare(prep_responses())
  expect_identical(bare$indices$cause[bare$indices$index == "cier_gnormed"], "payload")
  # A backend that can read the metadata and still cannot score it.
  mixed <- cier_prepare(mixed_responses(), mixed_items())
  gnormed <- mixed$indices[mixed$indices$index == "cier_gnormed", , drop = FALSE]
  expect_identical(gnormed$cause, "backend_limit")
  expect_identical(gnormed$reason, single_ncat_reason())
  # A metadata frame that cannot serve the index. A battery does NOT skip these -- the
  # index's typed error surfaces -- which is why they carry their own cause.
  one_scale <- prep_items()
  one_scale$scale <- "only"
  prepared <- cier_prepare(prep_responses(1:60), one_scale)
  blocked <- prepared$indices[prepared$indices$cause == "metadata", , drop = FALSE]
  expect_setequal(blocked$index,
                  c("cier_even_odd", "cier_personal_reliability"))
  expect_error(
    suppressWarnings(suppressMessages(
      cier_screen(prep_responses(1:60), one_scale, methods = "cier_even_odd")
    )),
    class = "cier_error_input"
  )
})

test_that("the scale-count obstacle names exactly the indices that raise on one scale", {
  # cier_methods_requiring_scales() is a two-row list rather than a registry column, so it
  # is pinned behaviourally: every metadata index is run against a one-scale frame, and the
  # ones that raise must be exactly the ones the report blocks.
  responses <- prep_responses(1:60)
  one_scale <- prep_items()
  one_scale$scale <- "only"
  raised <- vapply(cier_methods_requiring_items(), function(method) {
    out <- tryCatch(
      suppressWarnings(suppressMessages(
        do.call(method, list(responses, one_scale, cutoff = "none"))
      )),
      cier_error = function(e) e
    )
    inherits(out, "cier_error")
  }, logical(1L))
  expect_setequal(names(raised)[raised], cier_methods_requiring_scales())
})

test_that("a design-level skip never pre-empts an error the index would raise", {
  # The invariant behind the three causes: `backend_limit` lets a battery skip an index
  # BEFORE it runs, so anything read to reach that verdict must be data the index's own
  # validators would have accepted. Two ways to get that wrong, both regressions once the
  # battery stopped calling the index to find out.
  responses <- prep_responses(1:60)
  colnames(responses) <- names(bfi_careless)[1:44]
  mixed <- prep_items()
  mixed$max <- c(rep(5L, 22L), rep(9L, 22L))

  # (1) A `max` check_items_max_personfit() rejects (max < min + 1) must leave the lattice
  # UNKNOWN, or Gnormed's mixed-battery refusal is reported in place of the input error
  # that actually stops it.
  degenerate <- mixed
  degenerate$max[[1L]] <- 1L
  prepared <- cier_prepare(responses, degenerate)
  expect_true(is.na(prepared$design$mixed_lattice))
  expect_identical(prepared$indices$cause[prepared$indices$index == "cier_gnormed"], "ok")
  expect_error(suppressWarnings(suppressMessages(
    cier_screen(responses, degenerate, methods = "cier_gnormed")
  )), class = "cier_error_input")

  # (2) A misaligned `items` frame is check_items_frame()'s error, and the frame must be
  # seen as unusable rather than have a lattice read off it.
  misaligned <- mixed
  misaligned$item <- paste0("not_", names(bfi_careless)[1:44])
  prepared <- cier_prepare(responses, misaligned)
  expect_identical(prepared$design$items, "unusable")
  expect_identical(prepared$indices$cause[prepared$indices$index == "cier_gnormed"],
                   "metadata")
  expect_error(suppressWarnings(suppressMessages(
    cier_screen(responses, misaligned, methods = "cier_gnormed")
  )), class = "cier_error_input")

  # And with an aligned frame the refusal is reported, which is the case the pair guards.
  aligned <- mixed
  aligned$item <- names(bfi_careless)[1:44]
  prepared <- cier_prepare(responses, aligned)
  expect_identical(prepared$indices$cause[prepared$indices$index == "cier_gnormed"],
                   "backend_limit")
})

test_that("a stray wide-range column neither warns nor vanishes from the report", {
  # `responses` is meant to hold option codes, but nothing stops a numeric id or epoch
  # column coming along. Reported in full and in double: coercing the span to integer would
  # warn on a success path and then drop the one column worth seeing.
  responses <- cbind(prep_responses(1:60),
                     seq(1, 3e9, length.out = 60L) %/% 1)
  prepared <- expect_no_warning(cier_prepare(responses))
  observed <- prepared$design$observed_lattice
  expect_false(anyNA(observed))
  expect_gt(max(observed), .Machine$integer.max)
})

test_that("an items frame that cannot be read is reported, not raised", {
  # The report is a report: refusing to produce one because the metadata is malformed would
  # withhold the answer for the six matrix-only indices, which is exactly the answer a
  # caller with a broken `items` frame needs.
  responses <- prep_responses(1:60)
  for (bad in list(prep_items()[1:5, ], "nope", list(scale = "a"))) {
    prepared <- cier_prepare(responses, bad)
    expect_identical(prepared$design$items, "unusable")
    expect_true(nzchar(prepared$design$items_reason))
    expect_true(all(prepared$indices$computable[prepared$indices$index %in%
                                                  c("cier_irv", "cier_longstring")]))
    expect_true(all(prepared$indices$cause[prepared$indices$index ==
                                             "cier_even_odd"] == "metadata"))
  }
  # And the index validators still raise on it when they run.
  expect_error(cier_even_odd(responses, prep_items()[1:5, ]),
               class = "cier_error_input")
})

# ---- the no-keys path --------------------------------------------------------

test_that("a bare matrix is prepared in full, and says what it cannot carry", {
  # First contact: no keying vector, no scale map, no timing. Everything that does not
  # need them is answered, and everything that does says so with a reason a caller can
  # act on.
  prepared <- cier_prepare(prep_responses(1:120))
  needs_items <- c("cier_even_odd", "cier_personal_reliability", "cier_gnormed",
                   "cier_ht")
  blocked <- prepared$indices[!prepared$indices$computable, , drop = FALSE]
  expect_setequal(blocked$index,
                  c(needs_items, "cier_total_time", "cier_page_time", "cier_attention"))
  expect_true(all(blocked$cause == "payload"))
  expect_true(all(grepl("needs item metadata", blocked$reason[blocked$index %in%
                                                                needs_items])))
  # Eight indices still run, and the cutoff layer still has an opinion about every one of
  # them: the cells enumerate the computable indices and no others.
  expect_identical(sum(prepared$indices$computable), 8L)
  expect_setequal(unique(prepared$cells$index),
                  prepared$indices$index[prepared$indices$computable])
  expect_gt(sum(prepared$cells$eligible, na.rm = TRUE), 0L)
  # The data half reports its absences rather than inventing defaults.
  expect_null(prepared$keyed)
  expect_null(prepared$scales)
  expect_identical(prepared$design$order_mode, "fixed")
  expect_null(prepared$order$position)
  expect_identical(prepared$items, NULL)
  expect_true(is.na(prepared$design$keying_declared))
  expect_true(is.na(prepared$design$n_scales))
  expect_identical(prepared$design$items, "absent")
  # And the review budgets are answered from n alone, so they are answered here too.
  expect_identical(prepared$budgets$resolvable, c(TRUE, TRUE, TRUE, TRUE))
  thin <- cier_prepare(prep_responses(1:30))
  expect_identical(thin$budgets$resolvable, c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(thin$budgets$share[!thin$budgets$resolvable], c(0.01, 0.025))
})

test_that("a bare matrix takes the payloads that need no metadata", {
  # The other half of first contact: the two timing indices need no `items` frame, so a
  # caller with export timings gets them without one.
  prepared <- cier_prepare(prep_responses(1:60), seconds = rep(300, 60L))
  expect_true(prepared$indices$computable[prepared$indices$index == "cier_total_time"])
  expect_identical(sum(prepared$indices$computable), 9L)
  expect_true(any(prepared$cells$index == "cier_total_time"))
})

# ---- the mixed-lattice report ------------------------------------------------

test_that("mixed_lattice is per index, never a blanket abstention", {
  prepared <- cier_prepare(mixed_responses(), mixed_items())
  exposure <- stats::setNames(prepared$indices$lattice, prepared$indices$index)
  # The four verdicts the study needs kept apart. Only Gnormed refuses.
  expect_identical(exposure[["cier_longstring"]], "alphabet")
  expect_identical(exposure[["cier_irv"]], "weighted")
  expect_identical(exposure[["cier_lazr"]], "alphabet")
  expect_identical(exposure[["cier_mahalanobis"]], "none")
  expect_identical(exposure[["cier_gnormed"]], "refuses")
  expect_identical(sum(prepared$indices$lattice == "refuses"), 1L)
  # Every index but Gnormed is still computable, and the ones it bites carry a note saying
  # how. A note is not a refusal.
  still <- prepared$indices[prepared$indices$lattice != "refuses", , drop = FALSE]
  expect_true(all(still$computable | still$cause == "payload"))
  bitten <- prepared$indices[prepared$indices$lattice %in% c("weighted", "alphabet"), ]
  expect_false(anyNA(bitten$note))
  # On a homogeneous battery the column is a property of the index with no bearing here,
  # so no note is attached.
  expect_true(all(is.na(cier_prepare(prep_responses(), prep_items())$indices$note)))
})

test_that("a note reaches the reader as prose, with no continuation leaking through", {
  # A note is rendered as a VALUE (cat, not cli), so a `\` line continuation would reach
  # the user as a literal backslash -- the failure mode every multi-line abstention hint in
  # the package had until 2026-08-03. Checked on both notes an index can carry.
  two_scale <- prep_items()
  two_scale$scale <- rep(c("A", "B"), each = 22L)
  prepared <- cier_prepare(prep_responses(1:60), two_scale)
  note <- prepared$indices$note[prepared$indices$index == "cier_even_odd"]
  expect_match(note, "two scorable scale blocks")
  mixed <- cier_prepare(mixed_responses(), mixed_items())$indices$note
  for (text in c(note, mixed[!is.na(mixed)])) {
    expect_false(grepl("\\", text, fixed = TRUE), info = text)
    expect_false(grepl("\n", text, fixed = TRUE), info = text)
  }
  # And the note is not a refusal: the index still runs, and warns for itself.
  expect_true(prepared$indices$computable[prepared$indices$index == "cier_even_odd"])
})

test_that("the lattice verdicts are what the kernels actually do", {
  # Measured, not asserted. On a {5,9} battery, per-item range standardisation is a
  # diagonal rescale: Mahalanobis is invariant to one and IRV is not.
  responses <- mixed_responses()
  rescaled <- responses %*% diag(rep(c(0.5, 3), c(20L, 24L)))
  expect_equal(kernel_mahalanobis(responses)$value,
               kernel_mahalanobis(rescaled)$value, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(kernel_irv(responses), kernel_irv(rescaled))))
  # And the exposure that matters most, which is not the extra weight but the LEVEL gap
  # between the blocks: a respondent choosing the same relative position on every item is
  # invariant on a homogeneous battery and is not on a mixed one, so the perfect
  # position-straightliner the index exists to catch acquires variability out of nothing.
  # (How far up the distribution that carries them is a property of the battery; the
  # measured figure for a realistic one is in ?cier_prepare.)
  straight <- c(rep(3, 20L), rep(5, 24L))
  expect_identical(kernel_irv(matrix(straight[1:20], nrow = 1L))[[1L]], 0)
  expect_identical(kernel_irv(matrix(straight[21:44], nrow = 1L))[[1L]], 0)
  expect_gt(kernel_irv(matrix(straight, nrow = 1L))[[1L]], 0.9)
})

# ---- the cells ---------------------------------------------------------------

test_that("a cell needing the scores is undecided, never eligible, before they exist", {
  prepared <- cier_prepare(prep_responses(), prep_items())
  cells <- prepared$cells
  # Only the computable indices have cells at all, and only the selectors that can cut
  # them -- a rule defined for the other tail is not a cell that exists.
  expect_setequal(unique(cells$index),
                  prepared$indices$index[prepared$indices$computable])
  expect_false("chord" %in% cells$selector[cells$index == "cier_irv"])   # lower tail
  expect_false("chisq" %in% cells$selector[cells$index == "cier_irv"])   # index-bound
  # Every cell carrying a score-reading rule is NA, and every cell carrying none is TRUE.
  scoreless <- cells$rule %in% c("R-SUPPORT", "R-SCALE")
  expect_true(all(is.na(cells$eligible[scoreless])))
  expect_true(all(cells$eligible[is.na(cells$rule)]))
  expect_identical(unique(cells$status[is.na(cells$eligible)]), "not_evaluated")
})

test_that("scores decide the cells, and the longest string is the case that shows it", {
  # The finding the eligibility module exists to report: the same index is ineligible for
  # every shape rule on 120 respondents and eligible on all 394, while the rank-based rules
  # cut it either way.
  small <- cier_prepare(prep_responses(1:120), prep_items(),
                        scores = list(cier_longstring =
                                        kernel_longstring(prep_responses(1:120))))
  full <- cier_prepare(prep_responses(), prep_items(),
                       scores = list(cier_longstring =
                                       kernel_longstring(prep_responses())))
  pick <- function(prepared, selector) {
    cells <- prepared$cells
    cells$eligible[cells$index == "cier_longstring" & cells$selector == selector]
  }
  shape <- c("chord", "kneedle", "max_gap")
  for (selector in shape) {
    expect_false(pick(small, selector), info = selector)
    expect_true(pick(full, selector), info = selector)
  }
  expect_true(pick(small, "percentile"))
  expect_true(pick(full, "percentile"))
  # Conformal is undecided either way: its rule reads a calibration sample that lives on
  # the cier_cutoff() spec, not in the data.
  expect_true(is.na(pick(small, "conformal")))
  expect_true(is.na(pick(full, "conformal")))
  # The evidence behind the verdict is on the index row, and is the measured count.
  row <- small$indices[small$indices$index == "cier_longstring", , drop = FALSE]
  expect_identical(row$n_distinct, 15L)
  expect_lt(row$n_distinct, cier_support_floors()[["distinct"]])
  expect_identical(full$indices$n_distinct[full$indices$index == "cier_longstring"], 25L)
})

test_that("an ineligible cell is a cut the cutoff layer withdraws", {
  # The invariant the whole module exists for, checked end to end rather than by reading
  # the registry: a cell called ineligible is one the wrapper declines to cut.
  #
  # The STATUS need not match the cell's. A selector's own abstention is more specific and
  # is better advice, so it wins where it fires first -- a curve selector finds too few
  # grid points, a robust fence a zero scale -- and only a selector that would otherwise
  # have resolved reports the rule. What must hold everywhere is the withdrawal itself,
  # and that the status is one the selector declares.
  responses <- prep_responses(1:120)
  prepared <- cier_prepare(responses, prep_items(),
                           scores = list(cier_longstring = kernel_longstring(responses)))
  refused <- prepared$cells[prepared$cells$index == "cier_longstring" &
                              !is.na(prepared$cells$eligible) &
                              !prepared$cells$eligible, ]
  expect_gt(nrow(refused), 0L)
  specs <- cier_cutoff_specs()
  seen <- character(0L)
  for (i in seq_len(nrow(refused))) {
    selector <- refused$selector[[i]]
    row <- specs[specs$method == selector, , drop = FALSE]
    # An engine-backed selector abstains `engine_unavailable` where its Suggests package
    # is absent, so those rows are checked only where the engine is installed.
    if (!is.na(row$engine) && !requireNamespace(row$engine, quietly = TRUE)) {
      next
    }
    warned <- tryCatch(cier_longstring(responses, cutoff = cier_cutoff(selector)),
                       cier_warning_insufficient_items = function(w) w)
    out <- suppressWarnings(cier_longstring(responses, cutoff = cier_cutoff(selector)))
    expect_true(is.na(out$cutoff), info = selector)
    expect_true(all(is.na(out$flagged)), info = selector)
    status <- cier_condition_data(warned)$status
    expect_true(status %in% split_registry_field(row$abstains), info = selector)
    seen <- c(seen, status)
  }
  # And the rule is demonstrably what withdrew them, not an incidental agreement with
  # selectors that would have declined anyway. Asserted as a share of what was refused
  # rather than as a count, so cutting a selector cannot silently weaken it.
  expect_gt(length(seen), 0L)
  expect_gt(sum(seen == "insufficient_support_resolution"), length(seen) / 2)
})

test_that("R-DIM rules out every Mahalanobis cell and still lets the index cut", {
  # The one rule that can fail before anything is scored, and the one whose failure is
  # deliberately not an abstention: it impugns the score, so the cut still happens.
  responses <- prep_responses(1:100)                     # n = 100, k = 44, so 5k = 220
  prepared <- cier_prepare(responses, prep_items())
  cells <- prepared$cells[prepared$cells$index == "cier_mahalanobis", , drop = FALSE]
  expect_true(all(!cells$eligible))
  expect_true(all(cells$rule == "R-DIM"))
  expect_true(all(cells$status == "singular_or_illconditioned"))
  out <- suppressWarnings(cier_mahalanobis(responses))
  expect_false(is.na(out$cutoff))
  expect_false(anyNA(out$flagged))
  # And at n >= 5k the same cells come back undecided rather than refused.
  ok <- cier_prepare(prep_responses(), prep_items())$cells
  ok <- ok[ok$index == "cier_mahalanobis", , drop = FALSE]
  expect_false(any(!is.na(ok$eligible) & !ok$eligible))
})

# ---- the battery wiring ------------------------------------------------------

test_that("a battery's skips are exactly the rows the skip accessor names", {
  # One derivation, so `$skipped` and the prepared record cannot tell different stories
  # about what ran. The expected set is read through design_skip_reason() rather than
  # restated here, so a cause added to the skip set cannot leave this test behind.
  responses <- mixed_responses(120L)
  ran <- c("cier_irv", "cier_gnormed", "cier_ht", "cier_total_time")
  sc <- suppressWarnings(suppressMessages(
    cier_screen(responses, mixed_items(), methods = ran)
  ))
  prepared <- sc$design
  skipped <- !is.na(vapply(prepared$indices$index,
                           function(m) design_skip_reason(prepared, m), character(1L)))
  expected <- prepared$indices[skipped & prepared$indices$index %in% ran, , drop = FALSE]
  expect_setequal(sc$skipped$method, expected$index)
  expect_identical(sc$skipped$reason[match(expected$index, sc$skipped$method)],
                   expected$reason)
  # Gnormed is the backend limit, and the reason is the backend's own words.
  expect_identical(sc$skipped$reason[sc$skipped$method == "cier_gnormed"],
                   single_ncat_reason())
})

test_that("a battery leaves a prepared record whose score-dependent cells are decided", {
  items <- prep_items()
  sc <- suppressWarnings(suppressMessages(
    cier_screen(prep_responses(), items, methods = c("cier_longstring", "cier_irv"),
                cutoff = "none")
  ))
  prepared <- sc$design
  expect_s3_class(prepared, "cier_data")
  # The two that ran have their evidence; the rest keep the NA an unscored index has.
  ran <- prepared$indices$index %in% c("cier_longstring", "cier_irv")
  expect_false(anyNA(prepared$indices$n_distinct[ran]))
  expect_true(all(is.na(prepared$indices$n_distinct[!ran & prepared$indices$computable &
                                                      prepared$indices$index !=
                                                        "cier_longstring"])))
  decided <- prepared$cells[prepared$cells$index %in% c("cier_longstring", "cier_irv"), ]
  expect_true(all(is.na(decided$eligible) == (decided$rule %in% "R-CALIB")))
  # A record taken off a battery is the record cier_prepare() builds from the same inputs
  # plus those scores -- one object, two ways in.
  direct <- cier_prepare(prep_responses(), items,
                         scores = lapply(sc$indices, function(ix) ix$value))
  expect_identical(direct$cells, prepared$cells)
  expect_identical(direct$indices, prepared$indices)
  expect_identical(direct$design, prepared$design)
  expect_identical(direct$fingerprint, prepared$fingerprint)
  expect_identical(direct$keyed, prepared$keyed)
})

test_that("cier_prepare validates its inputs", {
  responses <- prep_responses(1:60)
  expect_error(cier_prepare(matrix(letters[1:12], nrow = 3L)),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, prep_items(), seconds = rep(1, 5L)),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, prep_items(), page_seconds = matrix(1, 60L, 4L)),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, prep_items(), scores = list(nope = rep(1, 60L))),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, prep_items(),
                            scores = list(cier_irv = rep(1, 5L))),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, prep_items(), scores = "nope"),
               class = "cier_error_input")
  # No scores is an answer -- nothing to decide the cells with -- rather than a malformed
  # argument, so a caller whose battery scored nothing still gets a report.
  prepared <- cier_prepare(responses, prep_items(), scores = list())
  expect_true(all(is.na(prepared$indices$n_scored)))
})

# ---- print -------------------------------------------------------------------

test_that("print leads with what the data can support", {
  skip_on_cran()
  responses <- mixed_responses(120L)
  expect_snapshot(print(cier_prepare(responses, mixed_items())))
  expect_snapshot(print(cier_prepare(prep_responses(), prep_items())))
})

test_that("both keying lines reach the reader as prose", {
  # No snapshot fixture is in either state -- they are complete and fully declared -- and
  # both lines are rendered as VALUES, so a wrong variable or a leaked continuation would
  # otherwise ship green.
  responses <- prep_responses(1:30)
  unkeyed <- prep_items()
  unkeyed$reverse_keyed <- NULL
  out <- capture.output(print(cier_prepare(responses, unkeyed)))
  expect_true(any(grepl("Keying: not declared -- every item is read as forward-keyed.",
                        out, fixed = TRUE)))
  expect_false(any(grepl("Keyed matrix:", out, fixed = TRUE)))
  no_max <- prep_items()
  no_max$max <- NULL
  out <- capture.output(print(cier_prepare(responses, no_max)))
  expect_true(any(grepl("Keying: 28 forward, 16 reverse-keyed.", out, fixed = TRUE)))
  expect_true(any(grepl("Keyed matrix: not built. Reverse-keyed items need an integer max",
                        out, fixed = TRUE)))
  expect_false(any(grepl("\\", paste(out, collapse = ""), fixed = TRUE)))
})

test_that("print leads with a lost presentation order", {
  skip_on_cran()
  # The verdict has to arrive before the inventory: on this data the sequence family is
  # gone, and a reader who learns that at the bottom has already read the report wrong.
  expect_snapshot(print(cier_prepare(prep_responses(1:120), prep_items(),
                                     order = "lost")))
})

test_that("print reads the first-contact path, where there is no items frame at all", {
  skip_on_cran()
  # The report most people see first: a bare matrix, no keying, no scales. It must still
  # say which indices run, which cannot and why, what could cut them, and which review
  # budgets this n resolves.
  expect_snapshot(print(cier_prepare(prep_responses(1:120))))
})

test_that("print reads the branches a complete, well-declared design never reaches", {
  # The two fixtures above are complete, unordered and fully declared, so five sections
  # render only their happy arm. Each of these carries its own sprintf pluralisation and
  # would otherwise regress silently.
  skip_on_cran()
  # An n too small for the first two review budgets, holes including a respondent who
  # answered nothing and an item nobody answered, and an `order` contradicting the columns.
  holed <- prep_responses(1:30)
  holed[3L, ] <- NA
  holed[, 7L] <- NA
  ordered <- prep_items()
  ordered$order <- rev(seq_len(44L))
  expect_snapshot(print(cier_prepare(holed, ordered)))
  # An `items` frame that cannot be read: the unusable line, the metadata reasons, and
  # the tail telling the reader the battery stops rather than shrinks.
  expect_snapshot(print(cier_prepare(prep_responses(1:30), prep_items()[1:5, ])))
})

test_that("summary delegates to print", {
  skip_on_cran()
  prepared <- cier_prepare(prep_responses(1:60), prep_items())
  expect_identical(capture.output(summary(prepared)), capture.output(print(prepared)))
})
