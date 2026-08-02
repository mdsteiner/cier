# The modified-Z fence (Iglewicz & Hoaglin 1993), selector id "mad".
#
# Trust model: ref-mad-iglewicz-hoaglin-1993.R re-derives the fence from the order
# statistics and never calls stats::mad() or the production kernel, so it pins the three
# things the kernel actually decides -- which centre, which scaling constant, which
# even-n convention. Tolerance 0. Same file shape as test-cutoff-kneedle.R.

source(test_path("..", "reference", "ref-mad-iglewicz-hoaglin-1993.R"))

# ---- the kernel against a hand computation and the oracle -------------------

test_that("mad_fence reproduces a hand-computed fence", {
  # x = 1:10. median 5.5; |x - 5.5| = 4.5, 3.5, 2.5, 1.5, .5, .5, 1.5, 2.5, 3.5, 4.5,
  # whose median is 2.5, so MAD = 2.5 * 1.4826 = 3.7065 and the upper fence at z = 3.5
  # is 5.5 + 3.5 * 3.7065 = 18.47275. Computed by hand, so a mutant dropping the 1.4826
  # scaling or centring on the mean fails here even if it still matches the oracle.
  # Tolerance rather than identity only because a decimal literal and the product that
  # produced it differ in the last bit (3.7065 vs 1.4826 * 2.5); everything the test is
  # about is orders larger.
  x <- as.numeric(1:10)
  expect_equal(mad_fence(x)$cutoff, 18.47275, tolerance = 1e-12)
  expect_equal(mad_fence(x, "lower")$cutoff, -7.47275, tolerance = 1e-12)
  expect_equal(mad_fence(x)$diagnostics$mad, 3.7065, tolerance = 1e-12)
  expect_identical(mad_fence(x)$diagnostics$median, 5.5)
})

test_that("mad_fence matches the oracle byte-for-byte, both tails", {
  set.seed(20260802L)
  samples <- list(
    right_skewed = rexp(150L, rate = 3),
    normal = rnorm(200L),
    integer_scores = as.numeric(sample(0:44, 120L, replace = TRUE)),
    even_n = as.numeric(1:24),               # pins the even-n median convention
    with_missing = c(rnorm(50L), NA, NaN, Inf, -Inf)
  )
  for (nm in names(samples)) {
    for (direction in cier_flag_directions()) {
      got <- mad_fence(samples[[nm]], direction)
      want <- ref_mad_fence(samples[[nm]], direction)
      expect_identical(got$cutoff, want$value, info = paste(nm, direction))
      expect_identical(got$diagnostics$mad, want$mad, info = paste(nm, direction))
    }
  }
})

test_that("z scales the fence and direction picks the side", {
  x <- as.numeric(1:10)
  centre <- 5.5
  wide <- mad_fence(x, z = 7)$cutoff
  narrow <- mad_fence(x, z = 3.5)$cutoff
  expect_gt(wide, narrow)
  # Symmetric about the median by construction: a mutant applying z to only one tail dies.
  expect_equal(narrow - centre, centre - mad_fence(x, "lower", z = 3.5)$cutoff)
  # z = 0 is the median itself -- legal arithmetic, and the boundary a negative z would
  # cross to put the upper fence BELOW the centre.
  expect_identical(mad_fence(x, z = 0)$cutoff, centre)
})

# ---- the abstentions --------------------------------------------------------

test_that("mad_fence abstains below two scores and on a collapsed scale", {
  expect_identical(mad_fence(c(4))$status, "too_few_scores")
  expect_identical(mad_fence(c(4, NA, Inf))$status, "too_few_scores")
  expect_identical(mad_fence(rep(NA_real_, 20L))$status, "too_few_scores")
  # More than half the scores tied at one value collapses the MAD to zero, which a
  # bounded index with a point mass at its extreme really does produce.
  tied <- c(rep(3, 30L), 1, 2, 9, 10)
  expect_identical(mad_fence(tied)$status, "zero_scale")
  expect_identical(mad_fence(tied)$cutoff, NA_real_)
  expect_identical(mad_fence(tied)$diagnostics$mad, 0)
  # The study-side original returns all-FALSE flags here; cier returns NA, so nobody is
  # recorded as cleared by a rule that never ran.
  expect_identical(apply_flag(tied, mad_fence(tied)$cutoff, "upper"),
                   rep(NA, length(tied)))
})

test_that("mad_fence drops non-finite scores before centring", {
  clean <- as.numeric(1:10)
  messy <- c(NA, clean[1:5], NaN, clean[6:10], Inf, -Inf)
  expect_identical(mad_fence(messy)$cutoff, mad_fence(clean)$cutoff)
  expect_identical(mad_fence(messy)$diagnostics$n_used, 10L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("mad_fence is pure and reports the same diagnostic keys on every path", {
  results <- list(mad_fence(c(4)), mad_fence(c(rep(3, 30L), 1, 2, 9, 10)),
                  mad_fence(as.numeric(1:10)))
  for (r in results) {
    expect_identical(names(r$diagnostics), c("n_used", "z", "median", "mad"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(c(4), c(rep(3, 30L), 1, 2), as.numeric(1:10))) {
    expect_no_condition(mad_fence(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_mad_cutoff warns with the declared status on each abstention", {
  cases <- list(too_few_scores = c(4),
                zero_scale = c(rep(3, 30L), 1, 2, 9, 10))
  for (status in names(cases)) {
    expect_warning(res <- resolve_mad_cutoff(cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(resolve_mad_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("mad cuts either tail through a spec, and records its provenance", {
  resp <- as.matrix(bfi_careless[seq_len(200L), 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("mad")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("mad")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "mad")
    expect_true(is.na(out$cutoff_rate))       # a distance, not a rate
    expect_identical(out$grid, NA_character_) # walks no curve
    expect_identical(out$cutoff,
                     resolve_mad_cutoff(out$value, out$direction))
  }
  # The side the fence sits on follows the index's flag direction, not a fixed tail.
  expect_gt(upper$cutoff, stats::median(upper$value, na.rm = TRUE))
  expect_lt(lower$cutoff, stats::median(lower$value, na.rm = TRUE))
  expect_identical(cier_cutoff("mad", z = 3)$params$z, 3)
})

test_that("a fence is not a review budget: it flags whatever the tail holds", {
  # The distinction the docs make, asserted rather than only written down. On the bundled
  # sample the same rule flags 7.6% of Laz.R scores and nobody at all on IRV, where a 5%
  # share flags 5.1% of both by construction.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  fenced <- function(out) mean(out$flagged, na.rm = TRUE)
  lazr_mad <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("mad")))
  irv_mad <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("mad")))
  lazr_share <- suppressWarnings(cier_lazr(resp, share = 0.05))
  irv_share <- suppressWarnings(cier_irv(resp, share = 0.05))
  expect_identical(fenced(irv_mad), 0)                    # the tail holds nobody
  expect_gt(fenced(lazr_mad), fenced(lazr_share))         # ... and here, more than 5%
  # The share, by contrast, cuts the same fraction of both samples whatever they hold.
  expect_equal(fenced(lazr_share), fenced(irv_share), tolerance = 1e-9)
})

test_that("z is validated as a distance, not smuggled in as a rate", {
  # `share` is a review budget and `alpha` a calibrated level; a robust-z distance is
  # neither, so it arrives as a hyperparameter and the rate names are refused.
  expect_error(cier_cutoff("mad", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("mad", alpha = 0.05), class = "cier_error_input")
  # A negative z puts the upper fence below the median, inverting the rule silently.
  expect_error(cier_cutoff("mad", z = -1), class = "cier_error_input")
  expect_error(cier_cutoff("mad", z = c(1, 2)), class = "cier_error_input")
  # It walks no curve, so a grid is a knob it would have to ignore.
  expect_error(cier_cutoff("mad", grid = "unique"), class = "cier_error_input")
})
