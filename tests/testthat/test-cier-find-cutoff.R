# cier_find_cutoff() and the cier_cutoffs record.
#
# The selectors themselves are pinned against their own oracles in test-cutoff-*.R, so
# nothing here re-derives a threshold. What is asserted here is the verb's own contract:
# which rules run by default, that a rule's promise travels with its number, that the
# burden printed beside a cutoff is the burden apply_flag() produces from it, and that a
# rule never asked and a rule that declined stay different answers.

fc_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = substr(sub("^v_BFI_", "", nm), 1L, 2L),
             reverse_keyed = grepl("_R$", nm), max = 5L, stringsAsFactors = FALSE)
}

# Two indices, opposite tails, one of them coarse-supported: enough to exercise the
# direction restrictions and the R-SUPPORT veto without scoring the whole battery.
fc_scores <- function(n = 394L) {
  cier_score(bfi_careless[seq_len(n), 1:44], fc_items(),
             methods = c("cier_longstring", "cier_irv"))
}

# ---- what runs by default ----------------------------------------------------

test_that("method = NULL resolves every admissible rule, in registry order", {
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  for (column in c("cier_longstring", "cier_irv")) {
    rows <- cuts$cutoffs[cuts$cutoffs$column == column, , drop = FALSE]
    spec <- cier_method_spec(column)
    # Every rule the eligibility layer says this cell has, minus the ones this call
    # cannot supply an input for -- those are on $refusals instead.
    admissible <- index_cutoff_methods(spec)
    refused <- cuts$refusals$selector[cuts$refusals$column == column]
    expect_identical(rows$selector, setdiff(admissible, refused), info = column)
    expect_identical(rows$direction, rep(spec$flag_direction, nrow(rows)), info = column)
  }
  # An upper-tail-only rule is not offered on a lower-tail index at all.
  expect_false(any(cuts$cutoffs$selector[cuts$cutoffs$column == "cier_irv"] %in%
                     c("chord", "kneedle")))
})

test_that("a rule with no input here is refused rather than abstained", {
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  # NO ROW, and a logged reason: "never asked" and "asked and declined" are different
  # answers, and folding them together would make an unsupplied input look like a finding.
  expect_false("conformal" %in% cuts$cutoffs$selector)
  expect_true("conformal" %in% cuts$refusals$selector)
  expect_match(cuts$refusals$reason[cuts$refusals$selector == "conformal"][[1L]],
               "calibration sample")
})

test_that("mc_null is refused on every index that owns it", {
  # The null is simulated by the index from the response block, and a score record does
  # not carry one. It is admissible for the person-fit indices and unavailable here.
  scores <- suppressWarnings(cier_score(bfi_careless[1:120, 1:44], fc_items(),
                                        methods = c("cier_gnormed", "cier_ht")))
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  expect_true("mc_null" %in% index_cutoff_methods(cier_method_spec("cier_gnormed")))
  expect_false("mc_null" %in% cuts$cutoffs$selector)
  expect_setequal(cuts$refusals$selector[cuts$refusals$column == "cier_gnormed"],
                  c("mc_null", "conformal"))
})

# ---- the record's contract ---------------------------------------------------

test_that("an unresolved cutoff carries exactly one reason, and a resolved one none", {
  # The record's half of the abstention doctrine, and the constructor enforces it.
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  expect_identical(is.na(cuts$cutoffs$cutoff), !is.na(cuts$cutoffs$reason))
  # An unresolved cutoff evaluates nobody, so its burden is NA and never 0.
  expect_true(all(is.na(cuts$cutoffs$n_flagged[is.na(cuts$cutoffs$cutoff)])))
  bad <- cuts$cutoffs
  bad$reason[[1L]] <- "invented"
  expect_error(new_cier_cutoffs(bad, cuts$diagnostics, cuts$refusals, "survey", 394L, ""),
               class = "cier_error_state")
})

test_that("the burden beside a cutoff is the burden apply_flag produces from it", {
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  rows <- cuts$cutoffs[!is.na(cuts$cutoffs$cutoff), , drop = FALSE]
  for (i in seq_len(nrow(rows))) {
    values <- scores$value[, rows$column[[i]]]
    flags <- apply_flag(values, rows$cutoff[[i]], rows$direction[[i]], rows$tie[[i]])
    info <- paste(rows$column[[i]], rows$selector[[i]])
    expect_identical(rows$n_flagged[[i]], sum(flags, na.rm = TRUE), info = info)
    expect_identical(rows$n_tied[[i]], sum(values == rows$cutoff[[i]], na.rm = TRUE),
                     info = info)
    expect_identical(rows$n_scored[[i]], sum(!is.na(values)), info = info)
  }
})

test_that("a curve rule records the grid it walked and a fence records its scale", {
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  rows <- cuts$cutoffs
  curve <- rows$selector %in% c("chord", "kneedle", "max_gap") & !is.na(rows$cutoff)
  # A resolver on a sorted curve is under-specified without its grid, so the realised
  # one travels with the number.
  expect_true(all(rows$grid[curve] == "all"))
  expect_true(all(!is.na(rows$n_grid[curve])))
  expect_true(all(is.na(rows$grid[!curve])))
  # The kernel's own diagnostics come back on the parallel list: the fence's scale is
  # what a reader needs to see why a robust rule cut where it did.
  at <- which(rows$selector == "mad" & rows$column == "cier_longstring")
  expect_true(all(c("median", "mad", "z") %in% names(cuts$diagnostics[[at]])))
})

test_that("cutting is invariant to where a respondent sits", {
  # The package-wide rule, at the cutoff layer: a permutation of the rows is the same
  # data set, so every cutoff, status and burden must be byte-identical under one.
  scores <- fc_scores(200L)
  set.seed(4L)
  perm <- sample(nrow(scores$value))
  shuffled <- scores
  shuffled$value <- scores$value[perm, , drop = FALSE]
  shuffled$reason <- scores$reason[perm, , drop = FALSE]
  shuffled$certified <- scores$certified[perm, , drop = FALSE]
  a <- suppressWarnings(cier_find_cutoff(scores))$cutoffs
  b <- suppressWarnings(cier_find_cutoff(shuffled))$cutoffs
  expect_identical(a, b)
})

# ---- promises ----------------------------------------------------------------

test_that("every rule carries its family's promise and what its level IS", {
  promises <- vapply(cier_cutoff_specs()$method, cutoff_promises, character(1L))
  expect_false(any(is.na(promises)))
  # The distinction the package refuses to blur, stated where a user reads the number.
  expect_match(promises[["percentile"]], "REVIEW BUDGET", fixed = TRUE)
  expect_match(promises[["percentile"]], "controls no error rate", fixed = TRUE)
  expect_match(promises[["conformal"]], "CALIBRATED LEVEL", fixed = TRUE)
  expect_false(grepl("REVIEW BUDGET", promises[["conformal"]], fixed = TRUE))
  # A rule that reads the shape of the scores has no level at all to set.
  expect_match(promises[["chord"]], "takes no level", fixed = TRUE)
})

test_that("chisq is a conventional threshold and says its alpha is not calibrated", {
  # Registered in family 1 because with the centroid and covariance estimated from the
  # same sample the exact null is a scaled Beta. The conventional number is still applied
  # verbatim -- that is what practice does -- and the promise is what stops it being read
  # as an error rate.
  row <- cier_cutoff_spec_row("chisq")
  expect_identical(row$family, "conventional")
  expect_identical(row$rate_arg, "alpha")
  expect_identical(row$default_rate, 0.001)
  expect_match(cutoff_promises("chisq"), "NOT a calibrated level", fixed = TRUE)
  expect_match(cutoff_promises("chisq"), "scaled Beta", fixed = TRUE)
})

test_that("conformal carries its exchangeability condition beside its promise", {
  # The one selector whose promise is a calibrated level, and the condition that VOIDS
  # that promise cannot be checked at run time -- cier holds no respondent id -- so it
  # travels with the number rather than living only in a help page.
  promise <- cutoff_promises("conformal")
  expect_match(promise, "EXCHANGEABLE", fixed = TRUE)
  expect_match(promise, "repeated administrations", fixed = TRUE)
  expect_match(promise, "no respondent id", fixed = TRUE)
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores$value[, "cier_longstring"],
                                            direction = "upper", method = "conformal",
                                            calib = scores$value[1:200, 1L]))
  expect_identical(cuts$cutoffs$promises[[1L]], promise)
  # Its comparator is not the caller's to set, so the record shows the one it cut with.
  expect_identical(cuts$cutoffs$tie[[1L]], "strict")
})

test_that("the family vocabulary and the registry agree", {
  specs <- cier_cutoff_specs()
  expect_identical(cier_cutoff_families(),
                   c("conventional", "review_budget", "robust_tail", "shape_gap",
                     "calibrated"))
  expect_true(all(specs$family %in% cier_cutoff_families()))
  bad <- specs
  bad$family[[1L]] <- "vibes"
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
})

# ---- abstention --------------------------------------------------------------

test_that("a rule that cannot cut abstains with a reason, once for the whole call", {
  constant <- rep(3, 50L)
  # Every rule declines on a constant score, and the verb says so once rather than
  # eleven times -- with one cause phrase per cell in the payload.
  w <- tryCatch(cier_find_cutoff(constant, direction = "upper"),
                cier_warning_insufficient_items = function(w) w)
  expect_s3_class(w, "cier_warning_insufficient_items")
  payload <- cier_condition_data(w)
  expect_identical(length(payload$reason), length(payload$method))
  cuts <- suppressWarnings(cier_find_cutoff(constant, direction = "upper"))
  expect_true(all(is.na(cuts$cutoffs$cutoff)))
  expect_true(all(!is.na(cuts$cutoffs$reason)))
  expect_true(all(cuts$cutoffs$status %in% c("constant_scores", "too_few_scores",
                                             "zero_scale", "no_gap", "no_knee")))
})

test_that("a cut that resolves while warning is reported, not swallowed", {
  # The verb collects conditions instead of signalling them, so the diagnostics that are
  # NOT abstentions would otherwise vanish: a rule that flags a majority may have landed
  # at or below the careful bulk, and a conformal level no calibration size can attain
  # resolves an infinite cutoff that flags nobody.
  skip_on_cran()
  bimodal <- c(stats::runif(80L, 0, 1), stats::runif(80L, 8, 9))
  cuts <- suppressWarnings(cier_find_cutoff(bimodal, direction = "upper",
                                            method = "chord"))
  expect_gt(cuts$cutoffs$n_flagged, cuts$cutoffs$n_scored / 2)
  expect_true(any(grepl("Watch:", utils::capture.output(print(cuts)), fixed = TRUE)))

  # Conformal at a level its calibration sample cannot carry: it RESOLVES (+/-Inf), so it
  # is not an abstention, and the record says so under its own status.
  thin <- suppressWarnings(cier_find_cutoff(as.numeric(1:50), direction = "upper",
                                            method = "conformal", alpha = 0.01,
                                            calib = as.numeric(1:40)))
  expect_identical(thin$cutoffs$status, "alpha_unattainable")
  expect_true(is.infinite(thin$cutoffs$cutoff))
  expect_true(is.na(thin$cutoffs$reason))
  expect_true(any(grepl("unattainable", utils::capture.output(print(thin)),
                        fixed = TRUE)))
})

test_that("the eligibility layer still vetoes a shape rule on a coarse support", {
  # A lattice-valued score with few distinct values: the shape rules are ineligible by
  # design, and the rank-based rules are not.
  coarse <- as.numeric(rep(1:6, length.out = 120L))
  cuts <- suppressWarnings(cier_find_cutoff(coarse, direction = "upper"))
  shape <- cuts$cutoffs[cuts$cutoffs$selector %in% c("chord", "kneedle", "max_gap"), ]
  expect_true(all(is.na(shape$cutoff)))
  # The veto is withheld where the rule's OWN abstention is the better advice, so a
  # tied widest gap is reported as one rather than as a coarse support.
  expect_setequal(shape$status,
                  c("insufficient_support_resolution", "tied_gap"))
  expect_false(is.na(cuts$cutoffs$cutoff[cuts$cutoffs$selector == "percentile"]))
})

# ---- the two shapes, and what each refuses -----------------------------------

test_that("a bare vector needs a direction and a record refuses one", {
  scores <- fc_scores()
  expect_error(cier_find_cutoff(as.numeric(1:50)), class = "cier_error_input")
  expect_error(cier_find_cutoff(scores, direction = "upper"),
               class = "cier_error_input")
  # A malformed tail is the package's own typed error, not base R's length>1 condition.
  expect_error(cier_find_cutoff(as.numeric(1:50), direction = c("upper", "lower")),
               class = "cier_error_input")
  expect_error(cier_find_cutoff(as.numeric(1:50), direction = "up"),
               class = "cier_error_input")
  # Which tail is suspicious is a property of the index, so a record cuts each column on
  # its own registered tail.
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  expect_identical(unique(cuts$cutoffs$direction[cuts$cutoffs$column == "cier_irv"]),
                   "lower")
})

test_that("naming a rule the score cannot be cut with is an error, not a silent drop", {
  scores <- fc_scores()
  expect_error(cier_find_cutoff(scores, method = "chord"), class = "cier_error_input")
  expect_error(cier_find_cutoff(scores, method = "nope"), class = "cier_error_input")
  expect_error(cier_find_cutoff(as.numeric(1:50), direction = "lower",
                                method = "kneedle"),
               class = "cier_error_input")
})

test_that("a knob reaches the rules that take it, and an unknown one is an error", {
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores, share = 0.10, z = 2))
  pct <- cuts$cutoffs[cuts$cutoffs$selector == "percentile", ]
  expect_true(all(pct$rate == 0.10))
  expect_true(all(pct$rate_arg == "share"))
  # `z` is a robust distance, not a level, so it moves the fence and nothing else.
  wide <- cuts$cutoffs$cutoff[cuts$cutoffs$selector == "mad" &
                                cuts$cutoffs$column == "cier_longstring"]
  tight <- suppressWarnings(cier_find_cutoff(scores))$cutoffs
  expect_lt(wide, tight$cutoff[tight$selector == "mad" &
                                 tight$column == "cier_longstring"])
  expect_error(cier_find_cutoff(scores, wibble = 1), class = "cier_error_input")
  # A level a rule does not take stays an error rather than being quietly renamed.
  expect_error(cier_find_cutoff(scores, method = "percentile", alpha = 0.05),
               class = "cier_error_input")
})

test_that("a cier_cutoff spec is used as it stands, and one rule appears once", {
  scores <- fc_scores()
  spec <- cier_cutoff("mad", z = 2)
  cuts <- suppressWarnings(
    cier_find_cutoff(scores, method = list("percentile", spec))
  )
  expect_setequal(unique(cuts$cutoffs$selector), c("percentile", "mad"))
  tuned <- cuts$cutoffs$cutoff[cuts$cutoffs$selector == "mad" &
                                 cuts$cutoffs$column == "cier_longstring"]
  default <- suppressWarnings(cier_find_cutoff(scores, method = "mad"))$cutoffs
  expect_lt(tuned, default$cutoff[default$column == "cier_longstring"])
  # The record is keyed by (score column x rule), so one rule twice has nowhere to go.
  expect_error(cier_find_cutoff(scores, method = list(spec, cier_cutoff("mad", z = 4))),
               class = "cier_error_input")
  expect_error(cier_find_cutoff(scores, method = list(1)), class = "cier_error_input")
  # A spec takes no knob from `...`, so a knob whose only rule arrived as one was ignored
  # -- which is the silent no-op this verb refuses.
  expect_error(cier_find_cutoff(scores, method = spec, z = 3),
               class = "cier_error_input")
})

test_that("calibration scores cut one column, never a battery", {
  scores <- fc_scores()
  # They are on ONE index's scale; broadcasting them would resolve a healthy-looking
  # cutoff off the wrong axis on every other column.
  err <- expect_error(cier_find_cutoff(scores, calib = scores$value[, 1L]),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "calib")
})

test_that("print renders the locked cli output", {
  skip_on_cran()
  # Two indices on 60 respondents: small enough to read, wide enough to show a rule that
  # cut, a rule that declined, and a rule that was never asked.
  scores <- fc_scores(60L)
  expect_snapshot(print(suppressWarnings(cier_find_cutoff(scores))))
})

test_that("print reports the burden as a count beside the share, and never sorts by it", {
  skip_on_cran()
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  out <- utils::capture.output(print(cuts))
  # A count beside every share: on a small pool a 5% budget is three people, and a
  # share-only display invites a precision the data cannot carry.
  burdens <- grep("  cut ", out, value = TRUE, fixed = TRUE)
  expect_gt(length(burdens), 0L)
  expect_true(all(grepl("flags \\d+ / \\d+ \\(", burdens)))
  # The rules keep registry order rather than being ranked by what they would cost.
  shown <- sub("^  ([a-z_]+) .*$", "\\1",
               grep("^  (percentile|chord|kneedle|mad|adjbox|max_gap) ", out,
                    value = TRUE))
  ls_rows <- cuts$cutoffs[cuts$cutoffs$column == "cier_longstring" &
                            !is.na(cuts$cutoffs$cutoff), ]
  expect_identical(utils::head(shown, nrow(ls_rows)), ls_rows$selector)
  expect_true(any(grepl("Spread:", out, fixed = TRUE)))
  expect_true(any(grepl("What each rule promises", out, fixed = TRUE)))
})
