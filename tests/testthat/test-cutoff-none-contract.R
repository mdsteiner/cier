# The score-only contract: `cutoff = "none"` asks an index for scores and nothing else.
#
# Pinned uniformly across all 15 wrappers, so a future index or refactor cannot regress it:
#
#   1. `$value` is bit-identical to the default call -- score-only changes cutoffs, never
#      scores.
#   2. `$cutoff` is NA, `$cutoff_method` / `$cutoff_rate` / `$tie` are NA (no provenance,
#      because no resolver ran), and every `$flagged` entry is NA -- "not evaluated",
#      never a FALSE standing in for it. Nobody is a flagged case.
#   3. No cutoff-resolver condition is raised, even on input where the default call warns.
#   4. It stays distinguishable from "the cutoff could not be resolved". Both flag NA --
#      neither evaluated anyone -- but the abstaining resolver keeps the provenance of the
#      strategy it tried, and it is what cier_screen() records in $unresolved.
#   5. Inside cier_screen() both stay distinguishable per cell ($status "not_requested" vs
#      "unresolved") and neither counts as evidence: an index that evaluated nobody cannot
#      make its vote eligible for anybody.

# ---- fixtures ---------------------------------------------------------------

# A 1..5 Likert matrix spanning the scale (so the person-fit indices can zero-base it),
# with genuine structure from the BFI so the pair indices find qualifying pairs.
none_responses <- function(n = 120L) {
  resp <- as.matrix(bfi_careless[seq_len(n), 1:44])
  storage.mode(resp) <- "double"
  resp
}

none_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L,
             stringsAsFactors = FALSE)
}

# Deterministic standalone payloads for the timing / attention wrappers, aligned to
# `n` respondents over three pages.
none_payloads <- function(n = 120L) {
  withr::with_seed(31L, {
    list(seconds = stats::runif(n, 60, 900),
         page_seconds = matrix(stats::runif(3L * n, 4, 90), nrow = n),
         items_per_page = c(15L, 15L, 14L),
         checks = matrix(sample.int(5L, 2L * n, replace = TRUE), nrow = n),
         pass = list(1:3, 1:3))
  })
}

# The threshold the BFI's strongest pairs actually clear (the default 0.6 finds none), so
# the pair indices' branch is non-vacuous.
none_pairing_r <- 0.4

# Every wrapper as a pair of thunks -- the default call and the score-only call -- so the
# two can be compared value for value.
none_runners <- function(resp, items, pay) {
  pairing_r <- none_pairing_r
  list(
    list(id = "cier_longstring",
         default = function() cier_longstring(resp),
         none = function() cier_longstring(resp, cutoff = "none")),
    list(id = "cier_irv",
         default = function() cier_irv(resp),
         none = function() cier_irv(resp, cutoff = "none")),
    list(id = "cier_even_odd",
         default = function() cier_even_odd(resp, items),
         none = function() cier_even_odd(resp, items, cutoff = "none")),
    list(id = "cier_personal_reliability",
         default = function() cier_personal_reliability(resp, items, seed = 1),
         none = function() {
           cier_personal_reliability(resp, items, seed = 1, cutoff = "none")
         }),
    list(id = "cier_psychsyn",
         default = function() cier_psychsyn(resp, critical_r = pairing_r),
         none = function() {
           cier_psychsyn(resp, critical_r = pairing_r, cutoff = "none")
         }),
    list(id = "cier_psychant",
         default = function() cier_psychant(resp, critical_r = pairing_r),
         none = function() {
           cier_psychant(resp, critical_r = pairing_r, cutoff = "none")
         }),
    list(id = "cier_mahalanobis",
         default = function() cier_mahalanobis(resp),
         none = function() cier_mahalanobis(resp, cutoff = "none")),
    list(id = "cier_person_total",
         default = function() cier_person_total(resp),
         none = function() cier_person_total(resp, cutoff = "none")),
    list(id = "cier_gnormed",
         default = function() cier_gnormed(resp, items, seed = 1),
         none = function() cier_gnormed(resp, items, cutoff = "none")),
    list(id = "cier_ht",
         default = function() cier_ht(resp, items),
         none = function() cier_ht(resp, items, cutoff = "none")),
    list(id = "cier_autocorrelation",
         default = function() cier_autocorrelation(resp),
         none = function() cier_autocorrelation(resp, cutoff = "none")),
    list(id = "cier_lazr",
         default = function() cier_lazr(resp),
         none = function() cier_lazr(resp, cutoff = "none")),
    list(id = "cier_total_time",
         default = function() cier_total_time(pay$seconds),
         none = function() cier_total_time(pay$seconds, cutoff = "none")),
    list(id = "cier_page_time",
         default = function() cier_page_time(pay$page_seconds, pay$items_per_page),
         none = function() {
           cier_page_time(pay$page_seconds, pay$items_per_page, cutoff = "none")
         }),
    list(id = "cier_attention",
         default = function() cier_attention(pay$checks, pay$pass),
         none = function() cier_attention(pay$checks, pay$pass, cutoff = "none"))
  )
}

none_quiet <- function(fn) suppressMessages(suppressWarnings(fn()))

# ---- 1-2. the contract, across every wrapper --------------------------------

test_that("cutoff = 'none' keeps the score and resolves no cutoff (every index)", {
  resp <- none_responses()
  items <- none_items()
  pay <- none_payloads()
  ids <- character(0L)
  for (r in none_runners(resp, items, pay)) {
    ids <- c(ids, r$id)
    base <- none_quiet(r$default)
    out <- none_quiet(r$none)
    expect_s3_class(out, "cier_index")
    # (1) the score is untouched
    expect_identical(out$value, base$value, info = paste(r$id, "value"))
    # (2) no cutoff, no provenance, no evaluated flag
    expect_identical(out$cutoff, NA_real_, info = paste(r$id, "cutoff"))
    expect_identical(out$cutoff_method, NA_character_,
                     info = paste(r$id, "cutoff_method"))
    expect_identical(out$cutoff_rate, NA_real_, info = paste(r$id, "cutoff_rate"))
    expect_identical(out$tie, NA_character_, info = paste(r$id, "tie"))
    # No resolver ran, so no curve was walked and there is no realised grid either.
    expect_identical(out$grid, NA_character_, info = paste(r$id, "grid"))
    expect_identical(out$n_grid, NA_integer_, info = paste(r$id, "n_grid"))
    # And nobody was compared to anything, so no respondent is "on the cutoff".
    expect_true(all(is.na(index_boundary(out))), info = paste(r$id, "boundary"))
    expect_true(all(is.na(out$flagged)), info = paste(r$id, "flagged all NA"))
    expect_length(out$flagged, length(out$value))
    expect_identical(cier_flagged_cases(out), integer(0L),
                     info = paste(r$id, "no flagged cases"))
    expect_true(is_score_only(out), info = paste(r$id, "is_score_only"))
    # The default call resolved a cutoff (or recorded why it could not), so score-only is
    # a real change of mode rather than both calls landing on the same object.
    expect_false(is_score_only(base), info = paste(r$id, "default not score-only"))
    # Liveness: on this fixture every index except the two pair indices (which find no
    # qualifying pairs and abstain wholesale) flags at least one respondent, so
    # "flags nobody" above is a measured difference, not an all-abstain no-op.
    if (!r$id %in% c("cier_psychsyn", "cier_psychant")) {
      expect_gt(length(cier_flagged_cases(base)), 0L,
                label = paste(r$id, "default flagged count"))
    }
  }
  # The contract covers every registered method, not a subset that drifted.
  expect_setequal(ids, cier_method_specs()$method)
})

# ---- 3. silence -------------------------------------------------------------

test_that("cutoff = 'none' raises no cutoff-resolver condition where the default does", {
  # n = 10 gives 10 finite scores, below the ceiling(1 / 0.05) = 20 a 5% tail needs, so
  # the default percentile resolver abstains with a warning.
  resp <- none_responses(10L)
  expect_warning(cier_irv(resp), class = "cier_warning_insufficient_items")
  expect_silent(cier_irv(resp, cutoff = "none"))
  # A constant respondent block saturates the default cutoff; score-only stays silent.
  flat <- matrix(3, nrow = 40L, ncol = 12L)
  expect_warning(cier_irv(flat), class = "cier_warning_insufficient_items")
  expect_silent(cier_irv(flat, cutoff = "none"))
  # Gnormed's Monte-Carlo null cannot be built below two complete respondents; the
  # score-only path never asks for it.
  items <- none_items()
  one <- none_responses(1L)
  expect_warning(cier_gnormed(one, items, seed = 1),
                 class = "cier_warning_insufficient_items")
  expect_silent(cier_gnormed(one, items, cutoff = "none"))
})

test_that("cutoff = 'none' skips the Monte-Carlo null rather than discarding it", {
  # "The resolver never ran" has a deterministic signature: a call that skipped the
  # Monte-Carlo null draws no random numbers, so it cannot depend on the random stream.
  # (A resolve-then-discard implementation would pass the value assertions above.)
  resp <- none_responses()
  items <- none_items()
  set.seed(11)
  a <- cier_gnormed(resp, items, cutoff = "none")
  set.seed(4242)
  b <- cier_gnormed(resp, items, cutoff = "none")
  expect_identical(a, b)
  # Nor does it advance the stream, so a following draw is unmoved.
  set.seed(11)
  invisible(cier_gnormed(resp, items, cutoff = "none"))
  after <- stats::runif(1L)
  set.seed(11)
  expect_identical(after, stats::runif(1L))
  # Positive control: the default cutoff DOES track the stream, so the above is a real
  # property of score-only, not of Gnormed.
  set.seed(11)
  d1 <- suppressWarnings(cier_gnormed(resp, items))
  set.seed(4242)
  d2 <- suppressWarnings(cier_gnormed(resp, items))
  expect_false(identical(d1$cutoff, d2$cutoff))
})

# ---- 4. distinct from an unresolved cutoff ----------------------------------

test_that("score-only and an unresolved cutoff stay distinguishable", {
  resp <- none_responses(10L)                 # too few scores for a 5% tail
  unres <- suppressWarnings(cier_irv(resp))
  none <- cier_irv(resp, cutoff = "none")
  # Both carry an NA cutoff, and neither evaluated anyone, so both flag NA ...
  expect_true(is.na(unres$cutoff))
  expect_true(is.na(none$cutoff))
  expect_true(all(is.na(unres$flagged)))
  expect_true(all(is.na(none$flagged)))
  # ... the provenance is the whole discriminator: the resolver that ran and abstained
  # kept the strategy it tried, score-only recorded none.
  expect_identical(unres$cutoff_method, "percentile")
  expect_identical(unres$cutoff_rate, 0.05)
  expect_identical(unres$tie, "inclusive")
  expect_false(is_score_only(unres))
  expect_identical(none$cutoff_method, NA_character_)
  expect_true(is_score_only(none))
})

test_that("every abstaining resolver keeps its provenance, so none reads as score-only", {
  # `is_score_only()` infers the mode from "NA cutoff AND NA provenance", and
  # cier_screen()'s $unresolved row is gated on it. So EVERY resolver that abstains must
  # still record its strategy -- one that returned NA provenance would be reported as
  # "scores only" and silently dropped from $unresolved. One case per resolver.
  items <- none_items()
  flat_items <- data.frame(max = 5L)[rep(1L, 12L), , drop = FALSE]
  flat <- matrix(3, nrow = 40L, ncol = 12L)
  abstained <- list(
    percentile = function() cier_irv(none_responses(10L)),
    mc_null_gnormed = function() {
      cier_gnormed(none_responses(1L), items, seed = 1)
    },
    mc_null_ht = function() cier_ht(flat, flat_items, method = "mc_null", seed = 1),
    chord = function() cier_lazr(flat, cutoff_method = "chord"),
    median_relative = function() {
      cier_total_time(rep(NA_real_, 5L), frac_median = 0.5)
    }
  )
  expected <- c(percentile = "percentile", mc_null_gnormed = "mc_null",
                mc_null_ht = "mc_null", chord = "chord",
                median_relative = "median_relative")
  for (k in names(abstained)) {
    out <- none_quiet(abstained[[k]])
    expect_true(is.na(out$cutoff), info = paste(k, "abstained"))
    expect_identical(out$cutoff_method, expected[[k]], info = paste(k, "provenance"))
    expect_false(is_score_only(out), info = paste(k, "not score-only"))
    # The strategy survives an abstention; the REALISED grid cannot, because nothing was
    # walked. An abstaining curve selector reporting a grid would be reporting fiction.
    expect_identical(out$grid, NA_character_, info = paste(k, "grid"))
    expect_identical(out$n_grid, NA_integer_, info = paste(k, "n_grid"))
  }
})

test_that("print and summary say the cutoff was not requested, with no flag rate", {
  out <- cier_irv(none_responses(), cutoff = "none")
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    p <- paste(capture.output(print(out)), collapse = " ")
    s <- paste(capture.output(summary(out)), collapse = " ")
  })
  expect_match(p, "Cutoff: not requested", fixed = TRUE)
  expect_match(p, "Flagged: -- of 120 scored respondents (cutoff not requested)",
               fixed = TRUE)
  # A "0 of 120 (0.0%)" line would read as a measured flag rate.
  expect_no_match(p, "0.0%", fixed = TRUE)
  expect_no_match(p, "unresolved", fixed = TRUE)
  expect_no_match(p, "Cutoff method", fixed = TRUE)
  expect_match(s, "Cutoff: not requested", fixed = TRUE)
  expect_match(s, "Flagged: -- of 120 scored (cutoff not requested)", fixed = TRUE)
  expect_no_match(s, "At or above the cutoff", fixed = TRUE)
})

test_that("print and summary name an UNRESOLVED cutoff, with no flag rate", {
  # The companion misreport: at share = 0.001 on n = 40 there are far too few scores to
  # cut the tail, so no cutoff resolves and nobody is evaluated. A "0 of 40 (0.0%)" line
  # here would be a measured-looking flag rate for an index that never cut anything.
  out <- suppressWarnings(cier_irv(none_responses(40L), share = 0.001))
  expect_true(is.na(out$cutoff))
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    p <- paste(capture.output(print(out)), collapse = " ")
    s <- paste(capture.output(summary(out)), collapse = " ")
  })
  expect_match(p, "Cutoff: none (unresolved)", fixed = TRUE)
  expect_match(p, "Flagged: -- of 40 scored respondents (cutoff unresolved)",
               fixed = TRUE)
  expect_no_match(p, "0.0%", fixed = TRUE)
  # The provenance still names the strategy that could not be resolved -- and names the
  # 0.1th percentile, not a "0th" that would read as the sample minimum.
  expect_match(p, "Cutoff method: 0.1th sample percentile (share = 0.001)",
               fixed = TRUE)
  expect_match(s, "Flagged: -- of 40 scored (cutoff unresolved)", fixed = TRUE)
  expect_no_match(s, "At or below the cutoff", fixed = TRUE)
  # summary() is documented as the fuller view of the two, so it must not be the one
  # that loses the provenance: it has no separate "Cutoff method:" line, so it names
  # the strategy that failed on the Cutoff line itself.
  expect_match(s, "0.1th sample percentile (share = 0.001) could not be resolved",
               fixed = TRUE)
})

# ---- 5. neither mode is evidence, and the two stay apart per cell -----------

test_that("score-only and unresolved indices are named per cell and count as no evidence", {
  resp <- none_responses()
  items <- none_items()
  # cier_gnormed scores only; the two pair indices find no pair at the 0.6 default and so
  # resolve no cutoff. Everything else cuts normally, which keeps the "no evidence"
  # assertions below non-vacuous.
  sc <- none_quiet(function() {
    cier_screen(resp, items, seed = 1,
                control = list(cier_gnormed = list(cutoff = "none")))
  })
  expect_identical(unique(sc$status$cier_gnormed), "not_requested")
  expect_identical(unique(sc$status$cier_psychsyn), "unresolved")
  expect_true("cier_psychsyn" %in% sc$unresolved$method)
  expect_false("cier_gnormed" %in% sc$unresolved$method)   # none was asked for
  # Neither evaluated anyone, so neither makes its vote eligible for anyone. Both vote
  # alone in the default battery, so this is a direct statement about their votes.
  live <- names(sc$indices)[!names(sc$indices) %in%
                              c("cier_gnormed", "cier_psychsyn", "cier_psychant")]
  expect_identical(max(sc$evidence$n_eligible),
                   length(unique(unname(sc$vote_group[live]))))
  expect_identical(min(sc$evidence$n_abstained), 3L)
  # Positive control: the surviving votes DO evaluate people, so "no evidence" is about
  # these three indices, not about the screen.
  expect_gt(max(sc$evidence$n_eligible), 0L)
  expect_gt(sum(sc$evidence$status == "flagged"), 0L)
})

test_that("a battery-wide cutoff = 'none' screen is silent and prints no evidence block", {
  # Score-only asked for no cutoff anywhere, so "nobody was evaluated" is the answer, not
  # a finding. Warning about it -- or printing "N partial evidence (not evaluable)" beside
  # per-index lines already reading "scores only" -- would report an unrequested cutoff as
  # an abstention, which the whole score-only contract exists to prevent.
  resp <- none_responses()
  items <- none_items()
  expect_no_warning(sc <- cier_screen(resp, items, cutoff = "none"))
  expect_true(all(sc$evidence$status == "partial_evidence"))
  expect_identical(unique(unlist(sc$status)), "not_requested")
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  expect_false(any(grepl("Evidence per respondent", out, fixed = TRUE)))
  expect_false(any(grepl("not evaluable", out, fixed = TRUE)))
  expect_true(any(grepl("(scores only)", out, fixed = TRUE)))
  # Positive control: the block IS printed when a cutoff was asked for, so its absence
  # above is about score-only mode and not about print losing the section.
  sc2 <- none_quiet(function() cier_screen(resp, items, seed = 1))
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out2 <- capture.output(print(sc2))
  })
  expect_true(any(grepl("Evidence per respondent", out2, fixed = TRUE)))
})

# ---- validation -------------------------------------------------------------

test_that("cutoff = 'none' is mutually exclusive with every rival cutoff knob", {
  resp <- none_responses()
  items <- none_items()
  pay <- none_payloads()
  expect_error(cier_irv(resp, share = 0.1, cutoff = "none"), class = "cier_error_input")
  expect_error(cier_even_odd(resp, items, share = 0.1, cutoff = "none"),
               class = "cier_error_input")
  expect_error(cier_gnormed(resp, items, alpha = 0.1, cutoff = "none"),
               class = "cier_error_input")
  expect_error(cier_longstring(resp, frac = 0.4, cutoff = "none"),
               class = "cier_error_input")
  expect_error(cier_mahalanobis(resp, alpha = 0.01, cutoff = "none"),
               class = "cier_error_input")
  expect_error(cier_lazr(resp, cutoff = "none", cutoff_method = "chord"),
               class = "cier_error_input")
  expect_error(cier_total_time(pay$seconds, cutoff = "none", frac_median = 0.5),
               class = "cier_error_input")
  expect_error(cier_page_time(pay$page_seconds, pay$items_per_page, frac = 0.5,
                              cutoff = "none"),
               class = "cier_error_input")
})

test_that("a string cutoff other than 'none' is a typed error naming the sentinel", {
  resp <- none_responses()
  # By payload, not by prose: the message wording is free to change.
  err <- expect_error(cier_irv(resp, cutoff = "None"), class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "cutoff")
  expect_identical(cier_condition_data(err)$observed, "None")
  expect_error(cier_longstring(resp, cutoff = "auto"), class = "cier_error_input")
  expect_error(cier_attention(matrix(1:6, 3L), list(1, 2), cutoff = "auto"),
               class = "cier_error_input")
  # A numeric cutoff still gets the bounds message, not the sentinel one.
  expect_error(cier_irv(resp, cutoff = c(1, 2)), class = "cier_error_input")
})
