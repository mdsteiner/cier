# The widest-spacing break, selector id "max_gap".
#
# Trust model: ref-max-gap-dixon-1950.R forms the spacings with an explicit loop over
# adjacent pairs and scans for the maximum by hand, where the kernel uses diff() / max() /
# which.max(); its window arithmetic is written out for each direction rather than derived
# from a shared span, so a one-sided boundary error shows up as a disagreement instead of
# being mirrored. Tolerance 0. Same file shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-max-gap-dixon-1950.R"))

# ---- the kernel against a hand computation and the oracle -------------------

test_that("max_gap_break reproduces a hand-computed break", {
  # 1..8 then 20. n = 9, so at region = 0.5 the search starts at rank ceiling(4.5) = 5 and
  # runs 5, 6, 7, 8, 20: spacings 1, 1, 1, 12. The widest is unique, and the cut is its
  # midpoint, (8 + 20) / 2.
  x <- c(1, 2, 3, 4, 5, 6, 7, 8, 20)
  got <- max_gap_break(x)
  expect_identical(got$cutoff, 14)
  expect_identical(got$diagnostics$gap, 12)
  expect_identical(got$diagnostics$gap_lower, 8)
  expect_identical(got$diagnostics$gap_upper, 20)
  expect_identical(got$diagnostics$n_widest, 1L)
  # Mirrored downward on the mirrored scores.
  expect_identical(max_gap_break(-x, "lower")$cutoff, -14)
})

test_that("max_gap_break matches the oracle, both tails and both regions", {
  set.seed(20260803L)
  samples <- list(
    detached_tail = c(rnorm(180L), rnorm(12L, 9)),
    right_skewed = rexp(200L, rate = 2),
    normal = rnorm(150L),
    heavy_ties = c(rep(2, 60L), rep(3, 30L), 4, 5, 6, 9, 14),
    integer_scores = as.numeric(sample(0:44, 200L, replace = TRUE)),
    with_missing = c(rexp(100L, 2), NA, NaN, Inf, -Inf)
  )
  for (nm in names(samples)) {
    for (direction in cier_flag_directions()) {
      # 0.7 is not decoration: (1 - 0.7) * n is a hair ABOVE an integer at n = 10, 20, 50,
      # 100 and 300, so a window start taken with a bare ceiling() loses its boundary rank.
      # The oracle shares the definition, so this only bites if both round.
      for (region in c(0.25, 0.5, 0.7, 1)) {
        got <- max_gap_break(samples[[nm]], direction, region = region)
        want <- ref_max_gap_break(samples[[nm]], direction, region = region)
        info <- paste(nm, direction, region)
        expect_identical(got$status, want$status, info = info)
        expect_identical(got$cutoff, want$value, info = info)
        expect_identical(got$diagnostics$gap, want$gap, info = info)
        expect_identical(got$diagnostics$n_widest, want$n_widest, info = info)
      }
    }
  }
})

test_that("the window keeps its boundary rank at a region with IEEE noise in it", {
  # (1 - 0.7) * 10 evaluates to 3.0000000000000004, so a bare ceiling() would start the
  # search at rank 4 and drop rank 3 -- the boundary element the region definition exists
  # to include. Here the widest spacing straddles exactly that rank, so the slip does not
  # merely shift the window, it changes the cutoff and the flag set.
  x <- c(1, 2, 3, 50, 51, 52, 53, 54, 55, 60)
  got <- max_gap_break(x, region = 0.7)
  expect_identical(got$diagnostics$gap, 47)
  expect_identical(got$cutoff, 26.5)
  expect_identical(sum(x >= got$cutoff), 7L)
})

test_that("region decides how much of the distribution is searched", {
  # A wide spacing low in the distribution is invisible at region = 0.5 and found at 1.
  x <- c(1, 2, 3, 30, 31, 32, 33, 34, 35, 36)
  expect_identical(max_gap_break(x, region = 1)$diagnostics$gap, 27)
  narrow <- max_gap_break(x, region = 0.5)
  expect_identical(narrow$status, "tied_gap")
  # A region small enough to leave one score has no spacing in it at all.
  expect_identical(max_gap_break(x, region = 0.05)$status, "no_gap")
})

# ---- the abstentions --------------------------------------------------------

test_that("max_gap_break declines a tied widest spacing rather than cutting at one", {
  # The documented reason it exists: on a lattice every spacing is a multiple of the step,
  # so the widest is a many-way tie and which of the tied breaks got cut at would be an
  # accident of ordering, not a property of the sample.
  got <- max_gap_break(as.numeric(1:10))
  expect_identical(got$status, "tied_gap")
  expect_identical(got$cutoff, NA_real_)
  expect_identical(got$diagnostics$n_widest, 5L)
  expect_identical(got$diagnostics$gap, 1)
  set.seed(3L)
  lattice <- as.numeric(sample(0:20, 300L, replace = TRUE))
  expect_identical(max_gap_break(lattice)$status, "tied_gap")
  # Collapsing the ties first does not rescue it -- the SUPPORT is the lattice.
  expect_identical(max_gap_break(lattice, grid = "unique")$status, "tied_gap")
  # ... and nobody is recorded as cleared by a rule that declined.
  expect_identical(apply_flag(lattice, max_gap_break(lattice)$cutoff, "upper"),
                   rep(NA, length(lattice)))
})

test_that("max_gap_break abstains on too few, constant and all-tied scores", {
  expect_identical(max_gap_break(c(1, 2, 3))$status, "too_few_scores")
  expect_identical(max_gap_break(c(1, 2, 3, NA, Inf))$status, "too_few_scores")
  expect_identical(max_gap_break(rep(3, 40L))$status, "constant_scores")
  # The searched region is entirely tied even though the sample is not.
  expect_identical(max_gap_break(c(rep(5, 20L), 1, 2, 3, 4))$status, "no_gap")
  expect_identical(max_gap_break(rep(c(1, 2, 3), each = 20L), grid = "unique")$status,
                   "too_few_grid_points")
})

test_that("max_gap_break drops non-finite scores before sorting", {
  clean <- c(1, 2, 3, 4, 5, 6, 7, 8, 20)
  messy <- c(NA, clean, NaN, Inf, -Inf)
  expect_identical(max_gap_break(messy)$cutoff, max_gap_break(clean)$cutoff)
  expect_identical(max_gap_break(messy)$diagnostics$n_used, 9L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("max_gap_break is pure and reports the same diagnostic keys on every path", {
  results <- list(max_gap_break(c(1, 2, 3)), max_gap_break(rep(3, 40L)),
                  max_gap_break(c(rep(5, 20L), 1, 2, 3, 4)),
                  max_gap_break(as.numeric(1:10)),
                  max_gap_break(rep(c(1, 2, 3), each = 20L), grid = "unique"),
                  max_gap_break(c(1, 2, 3, 4, 5, 6, 7, 8, 20)))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "region", "gap", "gap_lower", "gap_upper", "n_widest",
                       "grid", "n_grid"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(c(1, 2, 3), rep(3, 40L), c(1, 2, 3, 4, 5, 6, 7, 8, 20))) {
    expect_no_condition(max_gap_break(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_max_gap_cutoff warns with the declared status on each abstention", {
  cases <- list(too_few_scores = list(c(1, 2, 3)),
                constant_scores = list(rep(3, 40L)),
                no_gap = list(c(rep(5, 20L), 1, 2, 3, 4)),
                tied_gap = list(as.numeric(1:10)),
                too_few_grid_points = list(rep(c(1, 2, 3), each = 20L),
                                           grid = "unique"))
  for (status in names(cases)) {
    args <- cases[[status]]
    expect_warning(res <- do.call(resolve_max_gap_cutoff, args),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, abstain_record(), info = status)
    w <- tryCatch(do.call(resolve_max_gap_cutoff, args),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("max_gap cuts either tail through a spec, and records grid provenance", {
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("max_gap")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("max_gap")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "max_gap")
    expect_true(is.na(out$cutoff_rate))
    expect_identical(out$grid, "all")
    expect_identical(out$n_grid, sum(is.finite(out$value)))
  }
  # On this sample the detached group the rule is built to find really is there: the 18
  # perfect straightliners sit ten longest-string points clear of everyone else.
  ls <- suppressWarnings(cier_longstring(resp, cutoff = cier_cutoff("max_gap")))
  expect_identical(ls$cutoff, 39)
  expect_identical(sum(ls$flagged, na.rm = TRUE), 18L)
})

test_that("region is validated as a fraction, not smuggled in as a rate", {
  expect_error(cier_cutoff("max_gap", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("max_gap", alpha = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("max_gap", region = 0), class = "cier_error_input")
  expect_error(cier_cutoff("max_gap", region = 1.5), class = "cier_error_input")
  # 1 is a legal ask -- search the whole distribution for the globally widest spacing.
  expect_identical(cier_cutoff("max_gap", region = 1)$params$region, 1)
  expect_identical(cier_cutoff("max_gap", grid = "unique")$grid, "unique")
})
