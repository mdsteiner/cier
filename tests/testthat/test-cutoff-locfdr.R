# Efron's (2004) empirical-null local false-discovery rate, selector id "locfdr".
#
# Trust model, two layers -- the split is between the half cier owns and the half it
# delegates. ref-locfdr-efron-2004.R implements the local fdr from its definition (a
# Poisson-spline marginal density over a binned z, divided into the null) and the cier
# selection rule on top, calling nothing from the locfdr package.
#   * The SELECTION rule -- robust-z, the one-sided restriction, the fdr threshold, the map
#     back to original score units -- is checked at tolerance 0, driven by the engine's own
#     fdr vector. Every decision cier makes is in there.
#   * The DENSITY half is checked in behaviour rather than to the digit: the oracle runs
#     the theoretical null where the kernel runs the empirical one, and re-deriving an
#     engine's internal discretisation would not be an independent check of it anyway.
# Same file shape as test-cutoff-adjbox.R.

source(test_path("..", "reference", "ref-locfdr-efron-2004.R"))

locfdr_sample <- function(n_bulk = 400L, n_tail = 60L, shift = 4) {
  c(stats::rnorm(n_bulk), stats::rnorm(n_tail, shift))
}

# ---- the half cier owns, exactly -------------------------------------------

test_that("the selection rule is the oracle's, at tolerance 0", {
  skip_if_not_installed("locfdr")
  set.seed(20260803L)
  for (i in seq_len(4L)) {
    x <- locfdr_sample()
    for (direction in cier_flag_directions()) {
      got <- locfdr_tail(x, direction)
      # Drive the oracle with the ENGINE's own fdr and null centre, so the only thing
      # under test is what cier does with them.
      z <- ref_locfdr_z(x)
      fit <- suppressWarnings(locfdr::locfdr(z, nulltype = 1, plot = 0))
      want <- ref_locfdr_select(x, z, fit$fdr,
                                as.numeric(fit$fp0["mlest", "delta"]), 0.2, direction)
      info <- paste(i, direction)
      expect_identical(got$status, want$status, info = info)
      expect_identical(got$cutoff, want$value, info = info)
      expect_identical(got$diagnostics$n_selected, want$n_selected, info = info)
    }
  }
})

test_that("the robust-z map reorders nobody, so it cannot move the flag set", {
  # The reason the cutoff can be reported on the original scale at all: the transform is
  # monotone increasing, so `values >= cutoff` picks out the same respondents either way.
  skip_if_not_installed("locfdr")
  set.seed(4L)
  x <- locfdr_sample()
  z <- ref_locfdr_z(x)
  expect_identical(order(x), order(z))
  got <- locfdr_tail(x)
  # The cutoff is one of the observed scores, not a z value.
  expect_true(got$cutoff %in% x)
  expect_identical(sum(x >= got$cutoff), sum(z >= (got$cutoff - stats::median(x)) /
                                               stats::mad(x)))
})

test_that("the fitted null is reported, and the cut sits on its suspicious side", {
  skip_if_not_installed("locfdr")
  set.seed(5L)
  x <- locfdr_sample()
  up <- locfdr_tail(x, "upper")
  down <- locfdr_tail(x, "lower")
  expect_true(is.finite(up$diagnostics$null_mean))
  expect_true(up$diagnostics$null_sd > 0)
  expect_true(up$diagnostics$p0 > 0 && up$diagnostics$p0 <= 1)
  # The contamination is on the high side, so the upper cut resolves above the null centre
  # and the lower one finds nothing to separate.
  expect_gt(up$cutoff, stats::median(x))
  expect_identical(down$status, "no_separation")
})

# ---- the density half, in behaviour ----------------------------------------

test_that("the kernel computes a local fdr, not a tail area", {
  # What the oracle can establish without reproducing the engine: on a two-group sample
  # the kernel's cut lands where an independently computed local fdr also falls below the
  # level, and the two flag sets overlap heavily. A tail-area FDR, or the wrong side of
  # the null, would not survive this.
  skip_if_not_installed("locfdr")
  set.seed(20260806L)
  x <- locfdr_sample(n_bulk = 600L, n_tail = 90L, shift = 4.5)
  got <- locfdr_tail(x)
  want <- ref_locfdr_cutoff(x)
  expect_identical(got$status, "ok")
  expect_identical(want$status, "ok")
  flagged <- x >= got$cutoff
  reference <- x >= want$value
  jaccard <- sum(flagged & reference) / sum(flagged | reference)
  expect_gt(jaccard, 0.6)
  # Both land out in the contaminated region rather than inside the bulk. Their ORDER is
  # not fixed: the empirical null estimates p0 < 1 here, which scales every local fdr down
  # and can put its cut below the theoretical-null one -- see the oracle's trust model.
  expect_gt(got$cutoff, stats::quantile(x, 0.8, names = FALSE))
  expect_gt(want$value, stats::quantile(x, 0.8, names = FALSE))
})

test_that("a larger alpha accepts a weaker separation, so it cuts no higher", {
  skip_if_not_installed("locfdr")
  set.seed(7L)
  x <- locfdr_sample()
  cuts <- vapply(c(0.05, 0.1, 0.2, 0.4),
                 function(a) locfdr_tail(x, alpha = a)$cutoff, numeric(1L))
  expect_false(is.unsorted(rev(cuts)))
  expect_gt(cuts[[1L]], cuts[[4L]])
})

# ---- the abstentions --------------------------------------------------------

test_that("locfdr_tail abstains on every documented cause", {
  skip_if_not_installed("locfdr")
  set.seed(8L)
  expect_identical(locfdr_tail(stats::rnorm(199L))$status, "too_few_scores")
  expect_identical(locfdr_tail(rep(3, 400L))$status, "constant_scores")
  # MAD zero without a constant vector: more than half the scores share one value.
  tied <- c(rep(5, 300L), stats::rnorm(150L, 20))
  expect_identical(locfdr_tail(tied)$status, "zero_scale")
  # The self-calibrating answer: a homogeneous sample holds no separable careless group,
  # so no score reaches the level and the rule resolves nothing.
  homogeneous <- stats::qnorm(stats::ppoints(600L))
  quiet <- locfdr_tail(homogeneous)
  expect_identical(quiet$status, "no_separation")
  expect_identical(quiet$cutoff, NA_real_)
  expect_identical(quiet$diagnostics$n_selected, 0L)
  # ... and the null it fitted is still reported, since it got that far.
  expect_true(is.finite(quiet$diagnostics$null_mean))
  # The study-side original returns all-FALSE flags on every one of these; cier returns NA,
  # so nobody is recorded as cleared by a rule that resolved no cutoff.
  expect_identical(apply_flag(homogeneous, quiet$cutoff, "upper"),
                   rep(NA, length(homogeneous)))
})

test_that("min_n is an argument, and lowering it really reaches the fit", {
  # The defect fixed on the way in: the floor was hard-coded at 200, so a researcher with
  # n = 150 could not lower it. It has to be a knob that changes the answer, not one the
  # kernel reports and ignores.
  skip_if_not_installed("locfdr")
  set.seed(9L)
  small <- c(stats::rnorm(120L), stats::rnorm(30L, 4))
  expect_identical(locfdr_tail(small)$status, "too_few_scores")
  expect_identical(locfdr_tail(small)$diagnostics$min_n, 200L)
  lowered <- locfdr_tail(small, min_n = 100L)
  expect_false(identical(lowered$status, "too_few_scores"))
  expect_identical(lowered$diagnostics$min_n, 100L)
  # ... and it moves in both directions: raising it above n declines a sample the default
  # would have fitted.
  big <- c(stats::rnorm(400L), stats::rnorm(60L, 4))
  expect_identical(locfdr_tail(big)$status, "ok")
  expect_identical(locfdr_tail(big, min_n = 1000L)$status, "too_few_scores")
})

test_that("an engine that errors abstains as fit_failed", {
  skip_if_not_installed("locfdr")
  set.seed(10L)
  local_mocked_bindings(locfdr = function(...) stop("no"), .package = "locfdr")
  broken <- locfdr_tail(locfdr_sample())
  expect_identical(broken$status, "fit_failed")
  expect_identical(broken$cutoff, NA_real_)
})

test_that("locfdr_tail drops non-finite scores before the robust rescaling", {
  skip_if_not_installed("locfdr")
  set.seed(11L)
  clean <- locfdr_sample()
  messy <- c(NA, clean[1:200], NaN, clean[201:460], Inf, -Inf)
  expect_identical(locfdr_tail(messy)$cutoff, locfdr_tail(clean)$cutoff)
  expect_identical(locfdr_tail(messy)$diagnostics$n_used, 460L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("locfdr_tail is pure and reports the same diagnostic keys on every path", {
  skip_if_not_installed("locfdr")
  set.seed(12L)
  results <- list(locfdr_tail(stats::rnorm(199L)), locfdr_tail(rep(3, 400L)),
                  locfdr_tail(c(rep(5, 300L), stats::rnorm(150L, 20))),
                  locfdr_tail(stats::qnorm(stats::ppoints(600L))),
                  locfdr_tail(locfdr_sample()))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "alpha", "min_n", "null_mean", "null_sd", "p0",
                       "n_selected"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  # No condition of any kind, including the engine's own misfit warnings.
  for (values in list(stats::rnorm(199L), rep(3, 400L), locfdr_sample(),
                      stats::qnorm(stats::ppoints(600L)))) {
    expect_no_condition(locfdr_tail(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_locfdr_cutoff warns with the declared status on each abstention", {
  skip_if_not_installed("locfdr")
  set.seed(13L)
  cases <- list(too_few_scores = stats::rnorm(199L),
                constant_scores = rep(3, 400L),
                zero_scale = c(rep(5, 300L), stats::rnorm(150L, 20)),
                no_separation = stats::qnorm(stats::ppoints(600L)))
  for (status in names(cases)) {
    expect_warning(res <- resolve_locfdr_cutoff(cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(resolve_locfdr_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
  # The floor the message names is the one in force, not the default.
  w <- tryCatch(resolve_locfdr_cutoff(stats::rnorm(120L), min_n = 300L),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$n_required, 300L)
})

test_that("locfdr cuts either tail through a spec, and records alpha as its level", {
  skip_if_not_installed("locfdr")
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("locfdr")))
  expect_identical(upper$cutoff_method, "locfdr")
  expect_identical(upper$cutoff_rate, 0.2)
  expect_identical(upper$grid, NA_character_)   # walks no curve
  expect_identical(upper$cutoff, resolve_locfdr_cutoff(upper$value, upper$direction))
  expect_identical(cier_cutoff("locfdr", min_n = 150L)$params$min_n, 150L)
  expect_identical(cier_cutoff("locfdr", alpha = 0.1)$rate, 0.1)
})

test_that("locfdr declines on a clean sample and resolves on a contaminated one", {
  # The self-calibrating property, which is the reason to run it -- and the skew weakness
  # that comes with it, since the estimated null is near-normal.
  skip_if_slow()
  skip_on_cran()
  skip_if_not_installed("locfdr")
  set.seed(20260807L)
  declines <- function(gen) {
    mean(vapply(seq_len(40L), function(i) {
      is.na(suppressWarnings(resolve_locfdr_cutoff(gen(1000L), "upper")))
    }, logical(1L)))
  }
  expect_gt(declines(stats::rnorm), 0.6)
  # A contaminated sample is separable, so it declines far less often.
  expect_lt(declines(function(n) c(stats::rnorm(n - 100L), stats::rnorm(100L, 4))), 0.1)
  # ... but a clean LOGNORMAL bulk holds no careless respondents and it resolves anyway:
  # skew reads as signal, the same weakness gesd has.
  expect_lt(declines(stats::rlnorm), 0.4)
})

test_that("alpha and min_n are validated as the different things they are", {
  expect_error(cier_cutoff("locfdr", share = 0.2), class = "cier_error_input")
  expect_error(cier_cutoff("locfdr", alpha = 0), class = "cier_error_input")
  expect_error(cier_cutoff("locfdr", alpha = 1), class = "cier_error_input")
  expect_error(cier_cutoff("locfdr", min_n = 0), class = "cier_error_input")
  expect_error(cier_cutoff("locfdr", min_n = 150.5), class = "cier_error_input")
  # It walks no curve, so a grid is a knob it would have to ignore.
  expect_error(cier_cutoff("locfdr", grid = "unique"), class = "cier_error_input")
})
