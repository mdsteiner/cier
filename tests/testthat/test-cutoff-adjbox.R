# The skew-adjusted boxplot fence (Hubert & Vandervieren 2008), selector id "adjbox".
#
# Trust model, two layers. ref-adjbox-hubert-vandervieren-2008.R computes the medcouple
# from its definition over all straddling pairs and the hinges from the order statistics,
# calling neither robustbase nor fivenum -- so it pins which skewness measure and which
# quartile convention the kernel asks for. It reproduces the deployed medcouple exactly
# only under reflection, i.e. at n <= 100, so above that the fence is checked against
# robustbase::adjboxStats(), the reference assembly of the same fence from the same
# engine. Both at tolerance 0. Same file shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-adjbox-hubert-vandervieren-2008.R"))

adjbox_samples <- function(n) {
  list(right_skewed = stats::rexp(n, rate = 3),
       normal = stats::rnorm(n),
       integer_scores = as.numeric(sample(0:44, n, replace = TRUE)),
       left_skewed = -stats::rexp(n, rate = 3))
}

# ---- the kernel against the oracle and the deployed fence -------------------

test_that("adjbox_fence matches the oracle exactly where the oracle is exact", {
  skip_if_not_installed("robustbase")
  set.seed(20260802L)
  for (n in c(5L, 12L, 47L, 100L)) {
    samples <- adjbox_samples(n)
    for (nm in names(samples)) {
      for (direction in cier_flag_directions()) {
        got <- adjbox_fence(samples[[nm]], direction)
        want <- ref_adjbox_fence(samples[[nm]], direction)
        info <- paste(n, nm, direction)
        expect_identical(got$cutoff, want$value, info = info)
        expect_identical(got$diagnostics$mc, want$mc, info = info)
        expect_identical(got$diagnostics$iqr, want$iqr, info = info)
      }
    }
  }
})

test_that("adjbox_fence reproduces robustbase's own fence, both tails, at any n", {
  # The wiring check the oracle cannot make above n = 100: same medcouple, same hinges,
  # same exponents, assembled the way the rule's reference implementation assembles them.
  #
  # THE ENGINE ARGUMENTS ARE PASSED ON BOTH SIDES, so this stays a wiring check. mc()'s
  # own doReflect default is length-based, and cier fixes it at TRUE at every n (the
  # medcouple is antisymmetric only under reflection, and both fences are read off one).
  # Leaving adjboxStats() on its default would compare two different medcouples above
  # n = 100 and call the difference a wiring fault.
  skip_if_not_installed("robustbase")
  set.seed(20260803L)
  for (n in c(37L, 150L, 400L)) {
    samples <- adjbox_samples(n)
    for (nm in names(samples)) {
      x <- samples[[nm]]
      fence <- suppressMessages(
        robustbase::adjboxStats(x, coef = 1.5, doScale = FALSE, doReflect = TRUE)$fence
      )
      info <- paste(n, nm)
      expect_identical(adjbox_fence(x, "upper")$cutoff, fence[[2L]], info = info)
      expect_identical(adjbox_fence(x, "lower")$cutoff, fence[[1L]], info = info)
    }
  }
})

test_that("a symmetric sample reduces the fence to the plain Tukey whisker", {
  # The medcouple is 0 with no skew, both exponents collapse to exp(0) = 1, and what is
  # left is the Tukey fence on the hinges. Hand-computable: x = 1:9 has hinges 3 and 7,
  # so the upper fence is 7 + 1.5 * 4 = 13 and the lower 3 - 1.5 * 4 = -3.
  skip_if_not_installed("robustbase")
  x <- as.numeric(1:9)
  expect_identical(adjbox_fence(x)$diagnostics$mc, 0)
  expect_identical(adjbox_fence(x)$cutoff, 13)
  expect_identical(adjbox_fence(x, "lower")$cutoff, -3)
  expect_identical(adjbox_fence(x)$diagnostics$iqr, 4)
})

test_that("the skew moves the two whiskers in opposite directions", {
  # The whole content of the rule: on a right-skewed sample the upper whisker lengthens
  # and the lower one SHORTENS relative to the symmetric fence, so a mutant applying one
  # exponent to both whiskers fails here even though both fences stay finite.
  skip_if_not_installed("robustbase")
  set.seed(4L)
  skewed <- stats::rexp(200L, rate = 1)
  mc <- adjbox_fence(skewed)$diagnostics$mc
  expect_gt(mc, 0)
  hinges <- stats::fivenum(skewed)
  iqr <- hinges[[4L]] - hinges[[2L]]
  expect_gt(adjbox_fence(skewed)$cutoff, hinges[[4L]] + 1.5 * iqr)
  expect_gt(adjbox_fence(skewed, "lower")$cutoff, hinges[[2L]] - 1.5 * iqr)
})

test_that("k scales the whisker and direction picks the side", {
  skip_if_not_installed("robustbase")
  x <- as.numeric(1:9)
  expect_gt(adjbox_fence(x, k = 3)$cutoff, adjbox_fence(x, k = 1.5)$cutoff)
  expect_lt(adjbox_fence(x, "lower", k = 3)$cutoff,
            adjbox_fence(x, "lower", k = 1.5)$cutoff)
  # k = 0 puts each fence on its own hinge -- legal arithmetic, and the boundary a
  # negative k would cross to fold the fence inside the box.
  expect_identical(adjbox_fence(x, k = 0)$cutoff, 7)
  expect_identical(adjbox_fence(x, k = 0)$diagnostics$k, 0)
})

# ---- the abstentions --------------------------------------------------------

test_that("adjbox_fence abstains below five scores and on a collapsed box", {
  skip_if_not_installed("robustbase")
  expect_identical(adjbox_fence(as.numeric(1:4))$status, "too_few_scores")
  expect_identical(adjbox_fence(c(1, 2, 3, 4, NA, Inf))$status, "too_few_scores")
  expect_identical(adjbox_fence(rep(3, 20L))$status, "constant_scores")
  # IQR zero without a constant vector: a tied mass spans both middle hinges, which a
  # bounded index with a point mass at its extreme really does produce.
  tied <- c(1, 2, rep(5, 30L), 8, 9)
  expect_identical(adjbox_fence(tied)$status, "zero_scale")
  expect_identical(adjbox_fence(tied)$cutoff, NA_real_)
  expect_identical(adjbox_fence(tied)$diagnostics$iqr, 0)
  # The study-side original returns all-FALSE flags on every one of these; cier returns
  # NA, so nobody is recorded as cleared by a rule that never ran.
  expect_identical(apply_flag(tied, adjbox_fence(tied)$cutoff, "upper"),
                   rep(NA, length(tied)))
})

test_that("adjbox_fence drops non-finite scores before the hinges", {
  skip_if_not_installed("robustbase")
  clean <- as.numeric(1:12)
  messy <- c(NA, clean[1:6], NaN, clean[7:12], Inf, -Inf)
  expect_identical(adjbox_fence(messy)$cutoff, adjbox_fence(clean)$cutoff)
  expect_identical(adjbox_fence(messy)$diagnostics$n_used, 12L)
})

# ---- the engine ------------------------------------------------------------

test_that("a missing engine abstains, and only where the engine was needed", {
  # The rule for every Suggests-backed selector: an uninstalled package is a reason not to
  # evaluate anyone, never an error. And the degenerate-data abstentions run FIRST, so an
  # installation without robustbase still resolves every case that never needed a
  # medcouple -- which is what keeps `engine_unavailable` a statement about the fit rather
  # than about the machine.
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  fitted <- adjbox_fence(as.numeric(1:20))
  expect_identical(fitted$status, "engine_unavailable")
  expect_identical(fitted$cutoff, NA_real_)
  expect_identical(fitted$diagnostics$mc, NA_real_)
  # ... but the hinges it had already computed are reported, and the earlier causes still
  # come out under their own names.
  expect_identical(fitted$diagnostics$iqr, 10)
  expect_identical(adjbox_fence(as.numeric(1:4))$status, "too_few_scores")
  expect_identical(adjbox_fence(rep(3, 20L))$status, "constant_scores")
  expect_identical(adjbox_fence(c(1, 2, rep(5, 30L), 8, 9))$status, "zero_scale")
  expect_warning(res <- resolve_adjbox_cutoff(as.numeric(1:20)),
                 class = "cier_warning_insufficient_items")
  expect_identical(res$cutoff, NA_real_)
})

test_that("an engine that runs and fails abstains instead of aborting the call", {
  skip_if_not_installed("robustbase")
  # The engine's own error is third-party and untyped. Mocked here rather than hunted,
  # because the contract is "whatever mc() raises becomes an abstention", not "this
  # particular vector is the corner robustbase gives up on".
  local_mocked_bindings(
    mc = function(...) stop("not 'converged' in 100 iterations"),
    .package = "robustbase"
  )
  failed <- adjbox_fence(as.numeric(1:20))
  expect_identical(failed$status, "engine_failed")
  expect_identical(failed$cutoff, NA_real_)
  expect_identical(failed$diagnostics$mc, NA_real_)
  # The hinges it reached before asking the engine still travel, as with engine_unavailable.
  expect_identical(failed$diagnostics$iqr, 10)
  # A non-finite medcouple is the same outcome: exp() of it would resolve a fence of NaN,
  # which would flag nobody while reporting a number.
  local_mocked_bindings(mc = function(...) NA_real_, .package = "robustbase")
  expect_identical(adjbox_fence(as.numeric(1:20))$status, "engine_failed")
})

test_that("a near-constant score column never aborts the cutting call", {
  skip_if_not_installed("robustbase")
  # The reachable shape: scores that differ only in their last bits, so min != max and the
  # MAD is non-zero -- both guards pass -- while mc() iterates and may give up. `method =
  # NULL` is the documented default, so adjbox runs on such a column unasked, and one
  # column's numerical corner must not abort a battery.
  #
  # NON-VACUITY IS PINNED ON THE MOCKED PATH ABOVE, NOT HERE. Whether the live engine gives
  # up on any particular vector is a property of robustbase's iteration and its version, so
  # asserting that it does would pin someone else's internals. What is cier's to promise,
  # and is asserted here, is that every outcome is a DECLARED status and none is an error.
  declared <- c(split_registry_field(
    cier_cutoff_specs()$abstains[cier_cutoff_specs()$method == "adjbox"]
  ), "ok")
  expect_true("engine_failed" %in% declared)
  near_constant <- lapply(1:12, function(s) {
    withr::with_seed(s, 19.047619047619047 + stats::rnorm(21L) * 1e-13)
  })
  for (i in seq_along(near_constant)) {
    resolved <- suppressWarnings(
      cier_find_cutoff(near_constant[[i]], method = "adjbox", direction = "upper")
    )
    expect_s3_class(resolved, "cier_cutoffs")
    expect_true(all(resolved$cutoffs$status %in% declared), info = paste("vector", i))
    # And an abstaining row never passes a number off as a cut.
    abstained <- resolved$cutoffs$status != "ok"
    expect_true(all(is.na(resolved$cutoffs$cutoff[abstained])), info = paste("vector", i))
  }
})

test_that("the registry declares the engine exactly where a selector has one", {
  specs <- cier_cutoff_specs()
  expect_identical(specs$engine[specs$method == "adjbox"], "robustbase")
  # The invariant the registry validates: engine and engine_unavailable are one fact.
  bad <- specs
  bad$engine[bad$method == "mad"] <- "robustbase"
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("adjbox_fence is pure and reports the same diagnostic keys on every path", {
  skip_if_not_installed("robustbase")
  results <- list(adjbox_fence(as.numeric(1:4)), adjbox_fence(rep(3, 20L)),
                  adjbox_fence(c(1, 2, rep(5, 30L), 8, 9)),
                  adjbox_fence(as.numeric(1:20)))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "k", "mc", "mc_regime", "q1", "q3", "iqr",
                       "fence_lower", "fence_upper"),
                     info = r$status)
  }
  # BOTH FENCES FROM ONE CALL: the two whiskers are one medcouple read at two ends, so a
  # two-sided cut is one fit, and a one-sided one still reports the end it did not cut at.
  fit <- adjbox_fence(as.numeric(1:20), "upper")
  expect_identical(fit$cutoff, fit$diagnostics$fence_upper)
  expect_identical(adjbox_fence(as.numeric(1:20), "lower")$cutoff,
                   fit$diagnostics$fence_lower)
  expect_lt(fit$diagnostics$fence_lower, fit$diagnostics$fence_upper)
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  # No condition of any kind, including mc()'s one-time doScale start-up message.
  for (values in list(as.numeric(1:4), rep(3, 20L), as.numeric(1:20),
                      stats::rexp(60L))) {
    expect_no_condition(adjbox_fence(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_adjbox_cutoff warns with the declared status on each abstention", {
  skip_if_not_installed("robustbase")
  cases <- list(too_few_scores = as.numeric(1:4),
                constant_scores = rep(3, 20L),
                zero_scale = c(1, 2, rep(5, 30L), 8, 9))
  for (status in names(cases)) {
    expect_warning(res <- resolve_adjbox_cutoff(cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res$cutoff, NA_real_, info = status)
    w <- tryCatch(resolve_adjbox_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})



test_that("k is validated as a whisker, not smuggled in as a rate", {
  expect_error(cier_cutoff("adjbox", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("adjbox", alpha = 0.05), class = "cier_error_input")
  # A negative multiplier folds the fence inside the box, inverting the rule silently.
  expect_error(cier_cutoff("adjbox", k = -1), class = "cier_error_input")
  expect_error(cier_cutoff("adjbox", k = c(1, 2)), class = "cier_error_input")
  # It walks no curve, so a grid is a knob it would have to ignore.
  expect_error(cier_cutoff("adjbox", grid = "unique"), class = "cier_error_input")
})


# ---- the medcouple cier asks for, and how far out it was read ---------------

test_that("the medcouple is antisymmetric, which is what makes one fit two fences", {
  skip_if_not_installed("robustbase")
  # mc(x) = -mc(-x) holds exactly only under reflection, and robustbase reflects only at
  # n <= 100 -- every survey cier cuts is past that. The identity is what makes `lower`
  # the same rule as `upper` read at the other end: negating the scores swaps the hinges
  # and the exponents, so the two fences must mirror.
  set.seed(20260818L)
  for (n in c(150L, 400L)) {
    samples <- adjbox_samples(n)
    for (nm in names(samples)) {
      x <- samples[[nm]]
      info <- paste(n, nm)
      expect_identical(adjbox_fence(x)$diagnostics$mc,
                       -adjbox_fence(-x)$diagnostics$mc, info = info)
      expect_equal(adjbox_fence(x, "lower")$cutoff, -adjbox_fence(-x, "upper")$cutoff,
                   info = info)
    }
  }
})

test_that("mc_regime names how far out the paper's fit was read", {
  skip_if_not_installed("robustbase")
  # A symmetric sample sits at the centre of the range the exponents were chosen on.
  expect_identical(adjbox_fence(as.numeric(1:9))$diagnostics$mc_regime, "fitted")
  # A saturated medcouple resolves a fence and reports a healthy status, so without the
  # marker nothing on the row says the whisker was scaled by a bound the medcouple ran
  # into rather than by a skew it measured. Not an abstention: the fence is a number every
  # scored respondent was judged by. This shape -- a two-value mode with a short tail --
  # is what a longest-string column looks like on a mostly careful sample, and its MAD is
  # non-zero, so the R-SCALE guard does not reach it.
  saturated <- c(rep(1, 7L), rep(2, 7L), 4, 8)
  expect_gt(stats::mad(saturated), 0)
  fit <- adjbox_fence(saturated)
  expect_identical(abs(fit$diagnostics$mc), 1)
  expect_identical(fit$diagnostics$mc_regime, "saturated")
  expect_identical(fit$status, "ok")
  expect_false(is.na(fit$cutoff))
  # And the middle band, which the fitted case alone would not distinguish from it.
  extrapolated <- c(rep(1, 10L), rep(2, 6L), 3, 4, 6, 7, 8, 9, 9, 20)
  expect_identical(adjbox_fence(extrapolated)$diagnostics$mc_regime, "extrapolated")
  # An abstention reached no medcouple, so it names no regime either.
  expect_identical(adjbox_fence(rep(3, 20L))$diagnostics$mc_regime, NA_character_)
  # The boundaries are exactly where the header says they are.
  expect_identical(medcouple_regime(0.6), "fitted")
  expect_identical(medcouple_regime(0.61), "extrapolated")
  expect_identical(medcouple_regime(-0.61), "extrapolated")
  expect_identical(medcouple_regime(-1), "saturated")
})

test_that("the two zero-scale degeneracies are told apart in the record", {
  skip_if_not_installed("robustbase")
  # One status, because R-SCALE is one rule and cier_prepare() predicts it by name; two
  # reasons, because an abstention-rate table groups on the reason and these are
  # different findings -- a box with no width at all, against a live box whose middle is
  # a spike and whose medcouple is therefore pinned by the tie mass.
  collapsed <- c(1, 2, rep(5, 30L), 8, 9)
  spiked <- c(rep(3, 12L), 4, 4, 5, 6, 7, 8, 9, 12)
  expect_identical(adjbox_fence(collapsed)$diagnostics$iqr, 0)
  expect_gt(adjbox_fence(spiked)$diagnostics$iqr, 0)
  for (x in list(collapsed, spiked)) {
    expect_identical(adjbox_fence(x)$status, "zero_scale")
  }
  reason <- function(x) {
    w <- tryCatch(resolve_adjbox_cutoff(x), cier_warning_insufficient_items = function(w) w)
    cier_condition_data(w)$reason
  }
  expect_false(identical(reason(collapsed), reason(spiked)))
  # Both name the median absolute deviation, which is what R-SCALE tests and what
  # mad_fence() reports the same status under; the shape behind it is what differs.
  for (r in c(reason(collapsed), reason(spiked))) {
    expect_match(r, "median absolute deviation is zero")
  }
  expect_match(reason(collapsed), "no width")
  expect_match(reason(spiked), "hinges apart")
})
