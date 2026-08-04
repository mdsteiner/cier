# Controlled-vocabulary accessors in R/constants.R.

test_that("cutoff-method vocabulary is the selector registry, in its order", {
  # Extended from the v0 four (percentile / fixed / chisq / mc_null) to every selector
  # the registry describes, so cier_cutoff() and resolve_cutoff() dispatch off one list.
  expect_identical(cier_cutoff_methods(),
                   c("percentile", "fixed", "chisq", "mc_null", "chord", "kneedle",
                     "mad", "adjbox", "mixture", "conformal", "triangle", "otsu",
                     "max_gap", "gesd", "gpd", "pelt", "locfdr", "median_relative",
                     "literal"))
  expect_identical(cier_cutoff_methods(), cier_cutoff_specs()$method)
})

test_that("selector input kinds, rate arguments and abstention statuses are pinned", {
  expect_identical(cier_cutoff_inputs(),
                   c("values", "values_calib", "index", "calibration", "none"))
  # `share`, `alpha` and `frac` name three different quantities and are never
  # interchangeable; the vocabulary is what keeps them apart.
  expect_identical(cier_cutoff_rate_args(), c("share", "alpha", "frac"))
  # `engine_unavailable` is the one status that is a property of the installation rather
  # than of the scores: a selector whose Suggests engine is missing declines like any
  # other cause, and never errors. `gate_unavailable` is its counterpart one layer up --
  # the gated path could not run a gate, so the compound rule resolved nothing.
  expect_identical(cier_cutoff_statuses(),
                   c("too_few_scores", "constant_scores", "too_few_grid_points",
                     "no_knee", "zero_scale", "no_finite_values",
                     "nonpositive_median", "too_few_items", "too_few_complete",
                     "too_few_varying", "degenerate_null", "no_null",
                     "engine_unavailable", "constant_subsample", "not_converged",
                     "no_crossover", "no_calibration", "no_tail",
                     "non_finite_variance", "no_gap", "tied_gap", "no_outlier",
                     "too_few_exceedances", "share_above_threshold", "fit_failed",
                     "no_changepoint", "no_separation", "gate_unavailable",
                     "insufficient_support_resolution"))
  # Every status here forces `flagged = NA`. Conformal's `alpha_unattainable` resolves a
  # +/-Inf cutoff that flags nobody, so listing it would make the one non-abstaining
  # "flags nobody" outcome indistinguishable from an abstention.
  expect_false("alpha_unattainable" %in% cier_cutoff_statuses())
})

test_that("the eligibility vocabularies are pinned, and split by what they gate", {
  expect_identical(cier_eligibility_rules(),
                   c("R-SUPPORT", "R-SCALE", "R-CALIB", "R-DIM"))
  expect_identical(cier_eligibility_statuses(),
                   c("ok", "not_evaluated", "insufficient_support_resolution",
                     "zero_scale", "alpha_unattainable",
                     "singular_or_illconditioned"))
  # THE INVARIANT THAT KEEPS THE MODULE HONEST: a rule's status is a cutoff abstention
  # exactly when failing it abstains a cut. R-SUPPORT and R-SCALE do; R-CALIB resolves a
  # +/-Inf cutoff instead, and R-DIM is a property of the design that cier_audit()
  # reports rather than a reason to refuse a threshold. Restating either of those two as
  # an abstention is the mistake the eligibility module exists to prevent.
  gate_a_cut <- c("insufficient_support_resolution", "zero_scale")
  expect_true(all(gate_a_cut %in% cier_cutoff_statuses()))
  expect_false(any(c("alpha_unattainable", "singular_or_illconditioned") %in%
                     cier_cutoff_statuses()))
})

test_that("the PELT penalty vocabulary offers only self-valued criteria", {
  # Element [1] is the default. Every entry fixes its own penalty value; "Manual" and
  # "Asymptotic" need one supplied and "CROPS" returns a range rather than a
  # segmentation, so none of the three is a rule cier could dispatch.
  expect_identical(cier_cutoff_penalties(),
                   c("MBIC", "SIC", "BIC", "AIC", "Hannan-Quinn"))
})

test_that("the curve-shape vocabulary defaults to the right-skewed C/IER shape", {
  # Element [1] is the default: the convex reading places a knee near the top of the
  # sorted curve, which is where a careless tail sits.
  expect_identical(cier_cutoff_curves(), c("convex", "concave"))
})

test_that("flag-direction vocabulary is upper/lower", {
  expect_identical(cier_flag_directions(), c("upper", "lower"))
})

test_that("the evaluation-grid vocabulary defaults to every score", {
  # Element [1] is the default, and "all" is today's behaviour: turning the grid on did
  # not move any existing cutoff.
  expect_identical(cier_cutoff_grids(), c("all", "unique", "thin"))
  expect_identical(cier_cutoff_grid_points(), 2000L)
})

test_that("accessors are pure (return a fresh copy each call)", {
  a <- cier_cutoff_methods()
  a[1] <- "tampered"
  expect_identical(cier_cutoff_methods()[1], "percentile")
})
