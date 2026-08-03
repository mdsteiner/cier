# The triangle histogram elbow (Zack, Rogers & Latt 1977), selector id "triangle".
#
# Trust model: ref-triangle-zack-1977.R bins with cut() where the kernel uses
# findInterval(), and measures the perpendicular distance by projection where the kernel
# uses the cross-product form -- and it works in the paper's RAW histogram coordinates
# where the kernel rescales both axes to [0, 1]. Agreement therefore pins two things at
# once: the geometry, and the claim in the kernel's header that the rescaling is a
# reporting choice which cannot move the elbow. Tolerance 0 on the threshold. Same file
# shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-triangle-zack-1977.R"))

# ---- the kernel against a hand computation and the oracle -------------------

test_that("triangle_elbow reproduces a hand-computed elbow", {
  # 20 ones, 10 twos, then one each of 3..10. n = 38, so Sturges' 7 is floored to 8 bins
  # of width 9/8 spanning [1, 10]: breaks 1, 2.125, 3.25, ..., 10. Bin 1 holds all 30 of
  # the 1s and 2s; bins 2-7 hold one score each; bin 8 holds 9 and 10. The peak is bin 1,
  # the tail end bin 8, and the interior bin furthest below the chord joining them is the
  # first, bin 2 -- so the cut is its upper break, 3.25.
  x <- c(rep(1, 20L), rep(2, 10L), 3, 4, 5, 6, 7, 8, 9, 10)
  got <- triangle_elbow(x)
  expect_identical(got$cutoff, 3.25)
  expect_identical(got$diagnostics$nbins, 8L)
  expect_identical(got$diagnostics$peak_bin, 1L)
  expect_identical(got$diagnostics$tail_end_bin, 8L)
  # The cut is a bin EDGE, so it need not be an observed score -- 3.25 is not one here.
  expect_false(got$cutoff %in% x)
})

test_that("triangle_elbow matches the oracle, both tails", {
  set.seed(20260803L)
  samples <- list(
    right_skewed = rexp(300L, rate = 2),
    left_skewed = -rexp(300L, rate = 2),
    normal = rnorm(200L),
    two_groups = c(rnorm(180L), rnorm(20L, 6)),
    integer_scores = as.numeric(sample(0:44, 250L, replace = TRUE)),
    with_missing = c(rexp(120L, 2), NA, NaN, Inf, -Inf)
  )
  for (nm in names(samples)) {
    for (direction in cier_flag_directions()) {
      got <- triangle_elbow(samples[[nm]], direction)
      want <- ref_triangle_elbow(samples[[nm]], direction)
      info <- paste(nm, direction)
      expect_identical(got$status, want$status, info = info)
      expect_identical(got$cutoff, want$value, info = info)
      expect_identical(got$diagnostics$nbins, want$nbins, info = info)
      expect_identical(got$diagnostics$peak_bin, want$peak_bin, info = info)
      expect_identical(got$diagnostics$tail_end_bin, want$tail_end_bin, info = info)
    }
  }
})

test_that("a request for `nbins` is honoured exactly, and moves the cut", {
  # nbins is the rule's resolution and the documented number to worry about: on the
  # bundled Laz.R scores the default reads 10 bins and cuts 9.1% of respondents, 20 bins
  # cut 12.7% and 80 bins 13.2%. Asserted rather than only written down.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  lazr <- cier_lazr(resp, cutoff = "none")$value
  share <- function(nbins, realised) {
    r <- triangle_elbow(lazr, nbins = nbins)
    # The realised count, asserted against a literal rather than against itself: the
    # default branch is Sturges floored at eight, and 394 scores put it at ten.
    expect_identical(r$diagnostics$nbins, realised)
    mean(lazr >= r$cutoff, na.rm = TRUE)
  }
  expect_equal(share(NULL, 10L), 0.0913706, tolerance = 1e-5)
  expect_equal(share(20L, 20L), 0.1269036, tolerance = 1e-5)
  expect_gt(share(80L, 80L), share(NULL, 10L))
  # More bins than scores is a lattice rather than a histogram, so the request is capped.
  expect_identical(triangle_elbow(as.numeric(1:20), nbins = 500L)$diagnostics$nbins, 20L)
})

test_that("the elbow does not move when the scores are rescaled or shifted", {
  # Every other curve rule in the package is scale-free and this one is too: the
  # perpendicular distance to a fixed chord picks up a constant factor under an affine
  # change of either axis, so the argmax cannot move. This is also why the oracle may work
  # in raw histogram coordinates while the kernel normalises.
  set.seed(9L)
  x <- rexp(400L, rate = 2)
  base <- triangle_elbow(x)$cutoff
  expect_equal(triangle_elbow(1000 * x)$cutoff, 1000 * base, tolerance = 1e-9)
  expect_equal(triangle_elbow(x + 50)$cutoff, base + 50, tolerance = 1e-9)
})

# ---- the abstentions --------------------------------------------------------

test_that("triangle_elbow abstains on too few, constant and tail-less scores", {
  expect_identical(triangle_elbow(as.numeric(1:7))$status, "too_few_scores")
  expect_identical(triangle_elbow(c(as.numeric(1:7), NA, Inf))$status, "too_few_scores")
  expect_identical(triangle_elbow(rep(3, 40L))$status, "constant_scores")
  # The busiest bin IS the far end of the upper tail, so there is no descending tail to
  # find an elbow on -- while the same scores read downward have one.
  piled <- c(1, 2, 3, rep(10, 30L))
  expect_identical(triangle_elbow(piled)$status, "no_tail")
  expect_identical(triangle_elbow(piled)$cutoff, NA_real_)
  expect_identical(triangle_elbow(piled, "lower")$status, "ok")
  # A grid can leave fewer points than the histogram needs even when the scores do not.
  expect_identical(triangle_elbow(rep(c(1, 2, 3), each = 20L), grid = "unique")$status,
                   "too_few_grid_points")
  # The study-side original returns all-FALSE flags on abstention; cier returns NA, so
  # nobody is recorded as cleared by a rule that never ran.
  expect_identical(apply_flag(piled, triangle_elbow(piled)$cutoff, "upper"),
                   rep(NA, length(piled)))
})

test_that("triangle_elbow drops non-finite scores before binning", {
  clean <- c(rep(1, 20L), rep(2, 10L), 3, 4, 5, 6, 7, 8, 9, 10)
  messy <- c(NA, clean, NaN, Inf, -Inf)
  expect_identical(triangle_elbow(messy)$cutoff, triangle_elbow(clean)$cutoff)
  expect_identical(triangle_elbow(messy)$diagnostics$n_used, 38L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("triangle_elbow is pure and reports the same diagnostic keys on every path", {
  results <- list(triangle_elbow(as.numeric(1:7)), triangle_elbow(rep(3, 40L)),
                  triangle_elbow(c(1, 2, 3, rep(10, 30L))),
                  triangle_elbow(rep(c(1, 2, 3), each = 20L), grid = "unique"),
                  triangle_elbow(c(rep(1, 20L), 2, 3, 4, 5, 6, 7, 8, 9, 10)))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "nbins", "peak_bin", "tail_end_bin", "max_dist",
                       "grid", "n_grid"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  # The CALL, not an already-computed value: the abstaining paths are where a kernel would
  # be tempted to warn, so each has to be re-run inside the expectation.
  set.seed(31L)
  for (values in list(as.numeric(1:7), rep(3, 40L),
                      rep(c(1, 2, 3), each = 20L), c(1, 2, 3, rep(10, 30L)),
                      stats::rexp(50L, 2))) {
    expect_no_condition(triangle_elbow(values))
    expect_no_condition(triangle_elbow(values, grid = "unique"))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_triangle_cutoff warns with the declared status on each abstention", {
  cases <- list(too_few_scores = list(as.numeric(1:7)),
                constant_scores = list(rep(3, 40L)),
                no_tail = list(c(1, 2, 3, rep(10, 30L))),
                too_few_grid_points = list(rep(c(1, 2, 3), each = 20L),
                                           grid = "unique"))
  for (status in names(cases)) {
    args <- cases[[status]]
    expect_warning(res <- do.call(resolve_triangle_cutoff, args),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, abstain_record(), info = status)
    w <- tryCatch(do.call(resolve_triangle_cutoff, args),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("triangle cuts either tail through a spec, and records grid provenance", {
  resp <- as.matrix(bfi_careless[seq_len(200L), 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("triangle")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("triangle")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "triangle")
    expect_true(is.na(out$cutoff_rate))          # a shape, not a rate
    expect_identical(out$grid, "all")            # ... but it does walk a curve
    expect_identical(out$n_grid, sum(is.finite(out$value)))
  }
  # The side the elbow sits on follows the index's flag direction.
  expect_gt(upper$cutoff, stats::median(upper$value, na.rm = TRUE))
  expect_lt(lower$cutoff, stats::median(lower$value, na.rm = TRUE))
  expect_identical(cier_cutoff("triangle", nbins = 30L)$params$nbins, 30L)
})

test_that("chord and triangle are one idea in two domains, and they disagree", {
  # The documented claim: both cut where a curve bends away from its chord, chord in the
  # rank domain and triangle in the value domain, so running both measures the domain
  # choice rather than corroborating either. On the bundled data the two flag sets overlap
  # at Jaccard .58 on Laz.R and .29 on Mahalanobis distance -- not a sensitivity check that
  # anyone should read as agreement.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  jaccard <- function(v) {
    chord <- suppressWarnings(resolve_chord_cutoff(v))$cutoff
    tri <- triangle_elbow(v)$cutoff
    a <- v >= chord
    b <- v >= tri
    sum(a & b, na.rm = TRUE) / sum(a | b, na.rm = TRUE)
  }
  lazr <- cier_lazr(resp, cutoff = "none")$value
  mahal <- suppressWarnings(cier_mahalanobis(resp, cutoff = "none")$value)
  expect_equal(jaccard(lazr), 0.58, tolerance = 0.02)
  expect_equal(jaccard(mahal), 0.29, tolerance = 0.02)
})

test_that("nbins is validated as a resolution, not smuggled in as a rate", {
  expect_error(cier_cutoff("triangle", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("triangle", alpha = 0.05), class = "cier_error_input")
  # Below three bins there is no interior bin at all, so the spec could only abstain.
  expect_error(cier_cutoff("triangle", nbins = 2L), class = "cier_error_input")
  expect_error(cier_cutoff("triangle", nbins = 12.5), class = "cier_error_input")
  expect_error(cier_cutoff("triangle", nbins = c(8L, 16L)), class = "cier_error_input")
  # It does walk a curve, so unlike mad it accepts a grid -- and refuses an unknown one.
  expect_identical(cier_cutoff("triangle", grid = "unique")$grid, "unique")
  expect_error(cier_cutoff("triangle", grid = "thin", n_grid = 5L),
               class = "cier_error_input")
})
