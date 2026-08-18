# cier_find_cutoff() and the cier_cutoffs record.
#
# The selectors themselves are pinned against their own oracles in test-cutoff-*.R, so
# nothing here re-derives a threshold. What is asserted here is the verb's own contract:
# which rules run by default, that a rule's promise travels with its number, that the
# burden printed beside a cutoff is the burden apply_flag() produces from it, and that a
# rule never asked and a rule that declined stay different answers.

# The bundled BFI's items frame, taken from helper-score.R so the files that build it
# derive the scale label the same way.
fc_items <- bfi_items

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
    # ONE ROW PER TAIL, so a two-sided index takes each admissible rule twice -- and the
    # rules still appear in registry order, with the tails adjacent.
    tails <- index_tails(spec$flag_direction)
    expect_identical(unique(rows$selector), setdiff(admissible, refused), info = column)
    expect_identical(rows$direction, rep(tails, times = length(unique(rows$selector))),
                     info = column)
  }
  # An upper-tail-only rule has no two-sided form, so it is not offered on a two-sided
  # index at all -- family 4's two-sided form is the gap rule.
  irv <- cuts$cutoffs$selector[cuts$cutoffs$column == "cier_irv"]
  expect_false(any(irv %in% c("chord", "kneedle")))
  expect_true("max_gap" %in% irv)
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
  # `literal` joins them: it is admissible on any score, and there is no published
  # threshold cier could invent for one this index registers none for.
  expect_setequal(cuts$refusals$selector[cuts$refusals$column == "cier_gnormed"],
                  c("mc_null", "conformal", "literal"))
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

# ---- tie mass, and both realised burdens -------------------------------------

test_that("both realised burdens are on the record, and the tie mass is the difference", {
  # q_>=(c) and q_>(c) differ by exactly P(S = c), and on a lattice-valued score that
  # difference is most of the burden. Storing the realised burden and the mass on the cut
  # keeps the two arithmetically inseparable rather than reporting one of them.
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile",
                                            share = 0.025))
  rows <- cuts$cutoffs
  for (i in seq_len(nrow(rows))) {
    values <- scores$value[, rows$column[[i]]]
    cut <- rows$cutoff[[i]]
    inclusive <- if (identical(rows$direction[[i]], "upper")) {
      sum(values >= cut, na.rm = TRUE)
    } else {
      sum(values <= cut, na.rm = TRUE)
    }
    strict <- if (identical(rows$direction[[i]], "upper")) {
      sum(values > cut, na.rm = TRUE)
    } else {
      sum(values < cut, na.rm = TRUE)
    }
    expect_identical(rows$n_flagged[[i]], inclusive)      # the default comparator
    expect_identical(rows$n_tied[[i]], inclusive - strict)
  }
})

test_that("a share the tie mass straddles is reported as both bounds, never split", {
  # On the bundled data a 2.5% budget on the longest string lands on the scale maximum,
  # where 18 perfect straightliners sit exactly: no threshold treating equal scores equally
  # reaches 2.5% at all, so cier reports both bounds rather than choosing one.
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile",
                                            share = 0.025))
  ls <- cuts$cutoffs[cuts$cutoffs$column == "cier_longstring", , drop = FALSE]
  expect_gt(ls$n_tied, 0L)
  note <- cutoff_watch_note(ls)
  expect_match(note, "between the two burdens")
  expect_match(note, "splitting a tie at random")
  # The note points at both bounds rather than quoting this cell's counts: it is
  # de-duplicated on its text, and a within-scale block would otherwise print the same
  # finding once per scale.
  expect_match(note, "n_flagged", fixed = TRUE)
  expect_match(note, "n_tied", fixed = TRUE)
  expect_false(grepl(as.character(ls$n_flagged), note, fixed = TRUE))
  # On a score with no tie at the cut the budget IS attainable and nothing is said, so the
  # note is a finding rather than a standing caveat.
  continuous <- suppressWarnings(
    cier_find_cutoff(withr::with_seed(3L, rnorm(400L)), direction = "upper",
                     method = "percentile", share = 0.05)
  )
  # An interpolated quantile on a continuous score sits between two observed values, so
  # no respondent is on the cut and the two burdens coincide.
  expect_identical(continuous$cutoffs$n_tied, 0L)
  expect_identical(cutoff_watch_note(continuous$cutoffs), NA_character_)
})

# ---- family 1, and its unit of application -----------------------------------

test_that("a conventional threshold carries the object it was calibrated on", {
  # LongString alone: family 1 has no two-sided form, deliberately -- a published cut-off
  # is a one-sided number and there is no principled way to invent its mirror -- so naming
  # it on the two-sided index is a typed error rather than a half-rule.
  scores <- fc_scores()
  expect_error(cier_find_cutoff(scores, method = "fixed"), class = "cier_error_input")
  ls_only <- cier_score(bfi_careless[, 1:44], fc_items(), methods = "cier_longstring")
  cuts <- suppressWarnings(cier_find_cutoff(ls_only, method = "fixed"))
  row <- cuts$cutoffs
  # A published fraction of the instrument, taken from the index rather than from the
  # selector: which number is published is a fact about the index.
  expect_identical(row$family, "conventional")
  expect_identical(row$rate, cier_method_spec("cier_longstring")$default_cutoff_value)
  expect_identical(row$rate_arg, "frac")
  expect_identical(row$unit, "survey")
  expect_identical(row$cutoff, ceiling(0.5 * 44))
  # A rule refitted inside this dataset has no unit of application to carry.
  refitted <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
  expect_true(all(is.na(refitted$cutoffs$unit)))
})

test_that("a published number applied to the other object is reported as a different rule", {
  ls_only <- cier_score(bfi_careless[, 1:44], fc_items(), methods = "cier_longstring")
  cuts <- suppressWarnings(
    cier_find_cutoff(ls_only, method = cier_cutoff("fixed", frac = 0.5, unit = "scale"))
  )
  row <- cuts$cutoffs
  expect_identical(row$unit, "scale")
  note <- cutoff_watch_note(row)
  expect_match(note, "published scale-level threshold applied to a survey")
  expect_match(note, "not comparable with the studies that used it")
})

test_that("conformal's promise carries BOTH conditions cier cannot check", {
  # The rank correction's exchangeability assumption, and the larger one a reader gets
  # backwards: the calibration set is normally drawn from the contaminated data being
  # screened, so the level holds against that mixture rather than against careful
  # respondents. cier has no respondent id and no provenance for the calibration sample.
  promise <- cutoff_promises("conformal")
  expect_match(promise, "EXCHANGEABLE with the calibration sample")
  expect_match(promise, "contaminated mixture")
  expect_match(promise, "no provenance for the calibration sample")
  # It travels in the `promises` column, not only in a help page.
  clean <- fc_scores(120L)$value[, "cier_longstring"]
  cuts <- suppressWarnings(
    cier_find_cutoff(fc_scores()$value[, "cier_longstring"], direction = "upper",
                     method = cier_cutoff("conformal", calib = clean))
  )
  expect_match(cuts$cutoffs$promises, "contaminated mixture")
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
  # its own registered tail -- both of them where the index has two.
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  expect_identical(unique(cuts$cutoffs$direction[cuts$cutoffs$column == "cier_longstring"]),
                   "upper")
  expect_setequal(cuts$cutoffs$direction[cuts$cutoffs$column == "cier_irv"],
                  c("upper", "lower"))
  # A bare vector can ask for both, and then it is two cuts under one rule.
  bare <- suppressWarnings(cier_find_cutoff(as.numeric(1:200), direction = "both",
                                            method = "percentile"))
  expect_identical(bare$cutoffs$direction, c("upper", "lower"))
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
  # HALF THE BUDGET PER TAIL on the two-sided index, so the rule's total workload is the
  # budget that was asked for whichever index it runs on.
  expect_true(all(pct$rate == ifelse(pct$column == "cier_irv", 0.05, 0.10)))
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

test_that("as.data.frame is the cell frame, and the refusals stay off it", {
  cuts <- suppressWarnings(cier_find_cutoff(fc_scores(60L)))
  out <- as.data.frame(cuts)
  expect_identical(out, `rownames<-`(cuts$cutoffs, NULL))
  # A refused rule has no cut, no burden and no tail, so it is not a row here -- reading it
  # as one would make "never asked" and "asked and declined" the same answer.
  expect_true(nrow(cuts$refusals) > 0L)
  expect_length(intersect(paste(cuts$refusals$column, cuts$refusals$selector),
                          paste(out$column, out$selector)), 0L)
})

test_that("summary reads by rule where print reads by column", {
  skip_on_cran()
  scores <- fc_scores(60L)
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  expect_snapshot(summary(cuts))
  # Both realised burdens travel together here as everywhere else on this record, and a
  # curve rule says which curve it walked -- the same rule lands elsewhere on another grid.
  # The curve rules abstain at n = 60 for want of support, so the grid line needs the
  # whole sample.
  expect_true(any(grepl("flags .*, tied", utils::capture.output(summary(cuts)))))
  whole <- suppressWarnings(cier_find_cutoff(fc_scores()))
  expect_true(any(grepl("grid all,", utils::capture.output(summary(whole)),
                        fixed = TRUE)))
})

test_that("the scale-resolution block reports one line per rule per tail", {
  # A within-scale call is one row per (scale x rule x tail), and print() gives the range
  # over the scales rather than four hundred lines of a table `$cutoffs` already holds. The
  # two tails stay separate lines: one line covering both would report a range across a
  # boundary rather than across the scales.
  nm <- names(bfi_careless)[1:12]
  items <- data.frame(scale = rep(c("s1", "s2", "s3"), each = 4L),
                      reverse_keyed = grepl("_R$", nm), max = 5L,
                      stringsAsFactors = FALSE)
  scores <- suppressWarnings(cier_score(bfi_careless[, 1:12], items,
                                        methods = c("cier_irv", "cier_person_total"),
                                        by = "scale"))
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
  expect_identical(cuts$by, "scale")
  irv <- cuts$cutoffs[cuts$cutoffs$method == "cier_irv", , drop = FALSE]
  expect_identical(nrow(irv), 6L)                       # 3 scales x 2 tails
  expect_setequal(irv$direction, c("upper", "lower"))
  out <- utils::capture.output(print(cuts))
  expect_true(any(grepl("cier_irv [both tails, one cutoff each; share 0.05 splits", out,
                        fixed = TRUE)))
  expect_true(any(grepl("percentile  upper  cut", out, fixed = TRUE)))
  expect_true(any(grepl("percentile  lower  cut", out, fixed = TRUE)))
  # A one-sided index keeps the one line, with no empty tail column pushing its numbers.
  expect_true(any(grepl("cier_person_total [lower tail, 3 scales]", out, fixed = TRUE)))
})

test_that("print reports the burden as a count beside the share, and never sorts by it", {
  skip_on_cran()
  scores <- fc_scores()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  out <- utils::capture.output(print(cuts))
  # A count beside every share: on a small pool a 5% budget is three people, and a
  # share-only display invites a precision the data cannot carry.
  burdens <- grep("cut .* +flags ", out, value = TRUE)
  expect_gt(length(burdens), 0L)
  expect_true(all(grepl("flags \\d+ / \\d+ \\(", burdens)))
  # Both burdens, wherever a tie mass makes them different numbers.
  tied <- grep("score exactly on the cut; without them", burdens, value = TRUE)
  expect_gt(length(tied), 0L)
  # The rules keep registry order rather than being ranked by what they would cost.
  shown <- sub("^  ([a-z_]+) .*$", "\\1",
               grep("^  (percentile|fixed|chord|kneedle|mad|adjbox|max_gap) ", out,
                    value = TRUE))
  ls_rows <- cuts$cutoffs[cuts$cutoffs$column == "cier_longstring" &
                            !is.na(cuts$cutoffs$cutoff), ]
  expect_identical(utils::head(shown, nrow(ls_rows)), ls_rows$selector)
  expect_true(any(grepl("Spread:", out, fixed = TRUE)))
  expect_true(any(grepl("What each rule promises", out, fixed = TRUE)))
})


# ---- what a script can catch -------------------------------------------------

test_that("a resolved cut worth a second look leaves a condition, not just a line", {
  # Every condition a selector raises on the way to a number is collected rather than
  # signalled, so a battery does not bury its own report. Collected is not lost: a script
  # wrapping the verb in a handler has to be able to see a cut that flags everybody, and
  # a printed block is not something a loop over arms can read.
  # The case that costs: a strongly bimodal curve whose chord knee lands at or below the
  # careful bulk and flags everybody. Its row carries a finite cutoff and a healthy
  # status, so the burden is the only sign, and the burden is what looks like a finding.
  bimodal <- c(rep(0.30, 300L), seq(0.7, 1.0, length.out = 100L))
  saturated <- tryCatch(
    cier_find_cutoff(bimodal, method = "chord", direction = "upper"),
    cier_warning_cutoff_note = function(w) w
  )
  expect_s3_class(saturated, "cier_warning_cutoff_note")
  expect_match(cier_condition_data(saturated)$note, "more than half the scored")

  scores <- fc_scores()
  w <- tryCatch(cier_find_cutoff(scores), cier_warning_cutoff_note = function(w) w)
  expect_s3_class(w, "cier_warning_cutoff_note")
  payload <- cier_condition_data(w)
  expect_identical(length(payload$method), length(payload$note))
  # It reports only cuts that RESOLVED -- the abstentions have their own condition -- and
  # names the same finding print() puts beside each one.
  rows <- suppressWarnings(cier_find_cutoff(scores))$cutoffs
  noted <- rows[cutoff_watch_notes(rows) %in% payload$note, , drop = FALSE]
  expect_true(all(!is.na(noted$cutoff)))
  expect_setequal(payload$method, cutoff_cell_labels(noted))
})

test_that("the diagnostics list is named by the cell each entry belongs to", {
  cuts <- suppressWarnings(cier_find_cutoff(fc_scores()))
  # Parallel to $cutoffs and still indexable by position, but reaching one rule's
  # evidence no longer needs a three-column which().
  expect_identical(names(cuts$diagnostics), cutoff_cell_labels(cuts$cutoffs))
  key <- "cier_longstring x adjbox x upper"
  expect_true(key %in% names(cuts$diagnostics))
  expect_identical(cuts$diagnostics[[key]],
                   cuts$diagnostics[[which(names(cuts$diagnostics) == key)]])
  expect_true("mc_regime" %in% names(cuts$diagnostics[[key]]))
})
