# The gate contract, the cier_gate() spec, and the gated cut.
#
# The four gate kernels have a file each (test-gate-dip.R, test-gate-bic.R,
# test-gate-min-tail.R, test-gate-stability.R). This file owns what they share -- the
# list(proceed, diagnostics) shape, the FALSE-vs-NA doctrine -- and the wiring: the shape
# licence with its short-circuit, the minimum-tail veto, the percentile fallback and its
# record, and the two rules that must never bend.

# withr::with_seed rather than a bare set.seed at file scope: testthat runs the suite in
# one process, and a file-level draw would leave the stream advanced for whatever runs
# next.
bimodal_scores <- withr::with_seed(20260803L, c(rnorm(320L), rnorm(45L, mean = 7)))
clean_scores <- withr::with_seed(20260804L, rnorm(400L))

# Every gate, called through one signature, so the shared contract is asserted once.
all_gates <- function(values) {
  list(
    dip = dip_unimodality(values),
    bic = bic_separation(values, seed = 1L),
    min_tail = min_tail_veto(values, stats::quantile(values, 0.95, names = FALSE)),
    stability = stability_jaccard(
      values, function(v, d) mad_fence(v, d, z = 2)$cutoff, B = 10L, seed = 1L
    )
  )
}

# ---- the contract every gate honours ----------------------------------------

test_that("every gate returns list(proceed, diagnostics) with a declared status", {
  skip_if_not_installed("diptest")
  skip_if_not_installed("mclust")
  for (values in list(bimodal_scores, clean_scores, rep(2, 50L), numeric(0))) {
    gates <- all_gates(values)          # once per fixture: each call runs an mclust EM
    for (nm in names(gates)) {
      got <- gates[[nm]]
      expect_identical(names(got), c("proceed", "diagnostics"), info = nm)
      expect_true(is.logical(got$proceed) && length(got$proceed) == 1L, info = nm)
      expect_true(got$diagnostics$status %in% cier_gate_statuses(), info = nm)
    }
  }
})

test_that("a gate never returns a threshold or a flag", {
  # The whole of what makes a gate not a selector: it licenses a cut, it does not draw
  # one, so nothing on its record can be mistaken for a cutoff or a flag vector.
  skip_if_not_installed("diptest")
  for (got in all_gates(bimodal_scores)) {
    expect_false(any(c("cutoff", "value", "flagged") %in% names(got)))
    expect_false(any(c("cutoff", "flagged") %in% names(got$diagnostics)))
  }
})

test_that("NA means the gate did not run, and only that", {
  # The doctrine: FALSE is a verdict about the data (constant scores really are
  # unimodal), NA is the absence of one. Collapsing them would let an installation decide
  # the flag rate.
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  expect_identical(dip_unimodality(clean_scores)$proceed, NA)
  expect_identical(bic_separation(clean_scores)$proceed, NA)
  expect_identical(dip_unimodality(rep(2, 50L))$proceed, FALSE)
  expect_identical(bic_separation(rep(2, 50L))$proceed, FALSE)
  # The two gates that need no engine can never answer NA at all.
  expect_false(is.na(min_tail_veto(clean_scores, 2)$proceed))
  expect_false(is.na(stability_jaccard(clean_scores, function(v, d) 2,
                                       B = 5L)$proceed))
})

# ---- the shape licence and its short-circuit --------------------------------

test_that("the shape rule combines the two gates three-valued", {
  expect_true(gate_combine_shape(c(TRUE, FALSE), "any"))
  expect_false(gate_combine_shape(c(TRUE, FALSE), "all"))
  # A settled licence stays settled however many gates were skipped ...
  expect_true(gate_combine_shape(c(TRUE, NA), "any"))
  expect_false(gate_combine_shape(c(FALSE, NA), "all"))
  # ... and an unsettled one comes back NA rather than defaulting either way.
  expect_identical(gate_combine_shape(c(FALSE, NA), "any"), NA)
  expect_identical(gate_combine_shape(c(TRUE, NA), "all"), NA)
})

test_that("one dip verdict short-circuits the expensive gate without changing it", {
  skip_if_not_installed("diptest")
  skip_if_not_installed("mclust")
  spec <- function(rule) cier_gate(stages = c("dip", "bic"), rule = rule)
  # Bimodal: the dip rejects unimodality, so under "any" the BIC gate is never called.
  got <- gate_shape_licence(bimodal_scores, spec("any"))
  expect_true(got$licence)
  expect_identical(got$bic$diagnostics$status, "skipped")
  expect_identical(got$bic$proceed, NA)          # recorded, never a fabricated FALSE
  # Clean: the dip does not reject, so under "all" the BIC gate is skipped instead.
  got <- gate_shape_licence(clean_scores, spec("all"))
  expect_false(got$licence)
  expect_identical(got$bic$diagnostics$status, "skipped")
  # And the short-circuit changes no licence: running both gates lands in the same place.
  for (rule in cier_gate_rules()) {
    for (x in list(bimodal_scores, clean_scores)) {
      short <- gate_shape_licence(x, spec(rule))
      full <- gate_combine_shape(c(dip_unimodality(x)$proceed,
                                   bic_separation(x, seed = NULL)$proceed), rule)
      expect_identical(short$licence, full, info = rule)
    }
  }
})

test_that("a spec that asks for no shape gate is licensed unconditionally", {
  # Distinct from an NA licence: the question was never put, so nothing withholds an
  # answer to it.
  got <- gate_shape_licence(clean_scores, cier_gate(stages = "min_tail"))
  expect_true(got$licence)
  expect_identical(got$dip$diagnostics$status, "not_requested")
})

# ---- the cier_gate() spec ---------------------------------------------------

test_that("cier_gate validates its stages and normalises their order", {
  expect_identical(cier_gate()$stages, c("dip", "bic", "min_tail"))
  expect_identical(cier_gate(stages = c("min_tail", "dip"))$stages,
                   c("dip", "min_tail"))
  expect_error(cier_gate(stages = "nope"), class = "cier_error_input")
  expect_error(cier_gate(stages = character(0)), class = "cier_error_input")
  expect_error(cier_gate(stages = c("dip", "dip")), class = "cier_error_input")
})

test_that("a knob whose gate this spec does not run is a typed error", {
  # Same policy as cier_cutoff()'s unknown hyperparameters, for the same reason: a
  # setting that cannot bite is indistinguishable from a typo.
  expect_error(cier_gate(stages = "min_tail", alpha = 0.01),
               class = "cier_error_input")
  expect_error(cier_gate(stages = "dip", min_count = 20L), class = "cier_error_input")
  expect_error(cier_gate(stages = "dip", B = 50L), class = "cier_error_input")
  expect_error(cier_gate(stages = "dip", max_n = 1000), class = "cier_error_input")
  # `seed` serves both of the gates that draw, so it is refused only when NEITHER runs.
  expect_error(cier_gate(stages = "min_tail", seed = 1L), class = "cier_error_input")
  expect_identical(cier_gate(stages = "bic", seed = 1L)$seed, 1L)
  expect_identical(cier_gate(stages = "stability", seed = 1L)$seed, 1L)
  # `rule` combines the two shape gates, so with only one of them it does nothing.
  expect_error(cier_gate(stages = "dip", rule = "all"), class = "cier_error_input")
  expect_identical(cier_gate(rule = "all")$rule, "all")
})

test_that("cier_gate rejects out-of-range knobs on their own scales", {
  expect_error(cier_gate(alpha = 0), class = "cier_error_input")
  expect_error(cier_gate(min_count = 0), class = "cier_error_input")
  expect_error(cier_gate(min_prop = 1), class = "cier_error_input")
  expect_error(cier_gate(min_sep = -1), class = "cier_error_input")
  expect_error(cier_gate(fallback_share = 1), class = "cier_error_input")
  expect_error(cier_gate(stages = "stability", frac = 1), class = "cier_error_input")
  expect_error(cier_gate(stages = "stability", min_jaccard = 2),
               class = "cier_error_input")
  expect_error(cier_gate(max_n = 5), class = "cier_error_input")
  # `Inf` is the documented "no cap" and `0` the documented "any separation".
  expect_identical(cier_gate(max_n = Inf)$max_n, Inf)
  expect_identical(cier_gate(min_sep = 0)$min_sep, 0)
})

# ---- the gated cut ----------------------------------------------------------

# A resolver stub in the shape gated_cutoff() expects, for the wiring tests that are
# about the gate rather than about any particular selector.
resolve_at <- function(cutoff) {
  function(values) list(cutoff = cutoff, grid = NA_character_, n_grid = NA_integer_)
}

test_that("gate = TRUE is cier_gate()'s defaults, and FALSE is ungated", {
  expect_false(cier_cutoff("chord", gate = FALSE)$gate)
  expect_identical(cier_cutoff("chord", gate = TRUE)$gate, cier_gate())
  expect_identical(cier_cutoff("chord", gate = cier_gate(stages = "dip"))$gate$stages,
                   "dip")
})

test_that("a licensed cut stands, and carries the gate record beside its own", {
  skip_if_not_installed("diptest")
  gate <- cier_gate(stages = c("dip", "min_tail"))
  # The bimodal fixture rejects unimodality, and a cut in the trough leaves a tail that
  # is both big enough and well clear of the bulk.
  got <- gated_cutoff(bimodal_scores, "upper", gate, "inclusive", resolve_at(4), 0.05)
  expect_identical(got$cutoff, 4)
  expect_false(got$fallback_used)
  expect_identical(got$gate$outcome, "ok")
  expect_true(got$gate$licence)
  expect_identical(got$gate$min_tail, "ok")
  expect_true(got$gate$min_tail_proceed)
  # And the stages this spec did not ask for are recorded as not run, not as verdicts.
  expect_identical(got$gate$bic_proceed, NA)
  expect_identical(got$gate$stability, "not_requested")
})

test_that("a withheld licence cuts the fallback, records it, and says so", {
  skip_if_not_installed("diptest")
  skip_if_not_installed("mclust")
  # A clean unimodal column: no separable mode, so the chord knee is replaced.
  responses <- withr::with_seed(12L, matrix(rnorm(600L * 12L), 600L, 12L))
  spec <- cier_cutoff("chord", gate = TRUE)
  expect_warning(index <- cier_lazr(round(pnorm(responses) * 4) + 1, cutoff = spec),
                 class = "cier_warning_gate_fallback")
  index <- suppressWarnings(cier_lazr(round(pnorm(responses) * 4) + 1, cutoff = spec))
  # The provenance records the rule that ACTUALLY cut -- a percentile -- and the gate
  # record is the only thing that says a fallback is why.
  expect_identical(index$cutoff_method, "percentile")
  expect_identical(index$cutoff_rate, 0.05)
  expect_true(index$gate$fallback_used)
  expect_true(index$gate$outcome %in%
                c("no_separable_mode", "gate_veto", "selector_abstained"))
  expect_match(gate_phrase(index), "^Gate: ")
  expect_match(gate_phrase(index), "percentile instead")
  # And the flags are the fallback's, not the knee's.
  expect_identical(sum(index$flagged, na.rm = TRUE),
                   sum(index$value >= index$cutoff, na.rm = TRUE))
})

test_that("the fallback share matches the spec's own share, or the percentile default", {
  # Matching an `alpha` would be the share/alpha conflation the package refuses: a
  # calibrated level and a review budget are different quantities.
  expect_identical(gate_fallback_share(cier_cutoff("percentile", share = 0.2,
                                                   gate = TRUE)), 0.2)
  expect_identical(gate_fallback_share(cier_cutoff("gesd", alpha = 0.2, gate = TRUE)),
                   0.05)
  expect_identical(gate_fallback_share(cier_cutoff("chord", gate = TRUE)), 0.05)
  expect_identical(
    gate_fallback_share(cier_cutoff("gesd", alpha = 0.2,
                                    gate = cier_gate(fallback_share = 0.01))),
    0.01
  )
})

test_that("a valid non-finite cutoff keeps its empty flag set, ungated", {
  # THE HARD RULE. Conformal's `alpha_unattainable` resolves +/-Inf, which flags nobody
  # by design. Routing that through the minimum-tail veto would veto it by construction
  # and the fallback would then flag MORE people than the rule that already answered
  # "nobody" -- inverting the guarantee. Conformal is barred from gating outright, so
  # this is asserted on the general path, through a selector that is not.
  values <- as.numeric(1:100)
  got <- gated_cutoff(values, "upper", cier_gate(), "inclusive", resolve_at(Inf), 0.05)
  expect_identical(got$cutoff, Inf)
  expect_false(got$fallback_used)
  expect_identical(got$gate$outcome, "cut_flags_none")
  # No gate ran, and none is reported as having run.
  expect_identical(got$gate$licence, NA)
  expect_identical(got$gate$min_tail, "not_requested")
})

test_that("an abstaining selector goes to the fallback, with its reason carried over", {
  skip_if_not_installed("diptest")
  # The bimodal fixture, so the shape gate licenses and the abstention is what routes.
  values <- bimodal_scores
  resolve_na <- function(v) {
    cier_warn("cier_warning_insufficient_items", "nope",
              data = list(reason = "a made-up reason", status = "too_few_scores"))
    list(cutoff = NA_real_, grid = NA_character_, n_grid = NA_integer_)
  }
  # One message, not two: the selector's own "every flag is NA" would be false once the
  # fallback cuts, so it is folded into the gate's warning instead of contradicting it.
  warnings <- testthat::capture_warnings(
    got <- gated_cutoff(values, "upper", cier_gate(stages = "dip"), "inclusive",
                        resolve_na, 0.05)
  )
  expect_length(warnings, 1L)
  expect_match(warnings, "a made-up reason")
  expect_true(got$fallback_used)
  expect_identical(got$gate$outcome, "selector_abstained")
  expect_false(is.na(got$cutoff))
})

test_that("a gate that cannot be run leaves the cutoff unresolved, not fallen back", {
  # The engine doctrine one layer up: falling back here would make the realised flag rate
  # a property of which packages are installed rather than of the data.
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  values <- withr::with_seed(2L, rnorm(300L))
  expect_warning(
    got <- gated_cutoff(values, "upper", cier_gate(), "inclusive", resolve_at(2), 0.05),
    class = "cier_warning_insufficient_items"
  )
  expect_identical(got$cutoff, NA_real_)
  expect_false(got$fallback_used)
  expect_identical(got$gate$outcome, "gate_unavailable")
  # Which cier_screen() reads as an unresolved cutoff, under its own status.
  w <- tryCatch(
    gated_cutoff(values, "upper", cier_gate(), "inclusive", resolve_at(2), 0.05),
    cier_warning_insufficient_items = function(w) w
  )
  expect_identical(cier_condition_data(w)$status, "gate_unavailable")
})

test_that("an unresolved gated cutoff leaves every flag NA", {
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  responses <- withr::with_seed(4L, matrix(sample(1:5, 400L, replace = TRUE), 40L, 10L))
  index <- suppressWarnings(
    cier_irv(responses, cutoff = cier_cutoff("mad", gate = TRUE))
  )
  expect_identical(index$cutoff, NA_real_)
  expect_true(all(is.na(index$flagged)))
  expect_false(is_score_only(index))              # a cutoff WAS asked for
  expect_identical(index$gate$outcome, "gate_unavailable")
})

test_that("cier_screen records a gated fallback as a note rather than warning past it", {
  # The screen owns the abstention narrative, and a fallback cut belongs to it: without a
  # note the printed flag rate is an ordinary percentile one and nothing anywhere says the
  # rule the user asked for is not what cut.
  skip_if_not_installed("diptest")
  skip_if_not_installed("mclust")
  responses <- as.matrix(bfi_careless[, 1:44])
  storage.mode(responses) <- "double"
  screen <- suppressWarnings(
    cier_screen(responses, methods = c("cier_lazr", "cier_longstring"), seed = 1,
                cutoff = cier_cutoff("chord", gate = TRUE))
  )
  fell_back <- vapply(screen$indices, function(i) isTRUE(i$gate$fallback_used),
                      logical(1L))
  expect_true(any(fell_back))
  expect_setequal(screen$notes$method, names(fell_back)[fell_back])
  expect_true(all(grepl("percentile was cut instead", screen$notes$note)))
  # And the raw warning does not escape the screen the way a direct index call's does.
  expect_warning(
    cier_screen(responses, methods = "cier_lazr", seed = 1,
                cutoff = cier_cutoff("chord", gate = TRUE)),
    NA
  )
})

test_that("a cier_index cannot be built with a gate record print() cannot render", {
  # The constructor and the printer must agree about what a gate record is; a permitted
  # record that aborts on print is the same defect as a permitted NA cutoff_rate was.
  args <- list(c(1, 2, 3), c(TRUE, FALSE, FALSE), "cier_irv", 2, "lower")
  good <- list(stages = "min_tail", min_tail = "ok", min_tail_proceed = TRUE,
               outcome = "ok", fallback_used = FALSE, fallback_share = 0.05)
  expect_s3_class(do.call(new_cier_index, c(args, list(gate = good))), "cier_index")
  for (bad in list(modifyList(good, list(outcome = NA_character_)),
                   modifyList(good, list(fallback_used = NA)),
                   good[setdiff(names(good), "stages")])) {
    expect_error(do.call(new_cier_index, c(args, list(gate = bad))),
                 class = "cier_error_state")
  }
})

test_that("gating is a spec field, so the gated and ungated cuts are one argument apart", {
  skip_if_not_installed("diptest")
  responses <- as.matrix(bfi_careless[, 1:44])
  storage.mode(responses) <- "double"
  ungated <- cier_lazr(responses, cutoff = cier_cutoff("chord"))
  gated <- suppressWarnings(cier_lazr(responses, cutoff = cier_cutoff("chord",
                                                                      gate = TRUE)))
  # Same scores, so the contrast is the gate and nothing else.
  expect_identical(ungated$value, gated$value)
  expect_null(ungated$gate)
  expect_false(is.null(gated$gate))
})
