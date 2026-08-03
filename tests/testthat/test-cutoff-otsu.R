# The between-class-variance split (Otsu 1979), selector id "otsu".
#
# Trust model: ref-otsu-1979.R recomputes the criterion from scratch at every candidate
# split, where the kernel reads the whole sequence off two cumulative sums -- so the
# oracle pins the cumsum identity AND the tie rule, since the naive form makes two equal
# criterion values exactly equal while the cumsum form rounds them apart. Tolerance 0.
# Same file shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-otsu-1979.R"))

# ---- the kernel against a hand computation and the oracle -------------------

test_that("otsu_split reproduces a hand-computed split", {
  # Two clean groups of six: {1,1,1,2,2,2} and {10,10,10,11,11,11}. The best split has
  # w0 = w1 = 1/2 and means 1.5 and 10.5, so sigma_B^2 = 0.25 * 81 = 20.25. The boundary
  # is between 2 and 10, and the cutoff is the smallest score of the class being flagged.
  x <- c(1, 1, 1, 2, 2, 2, 10, 10, 10, 11, 11, 11)
  got <- otsu_split(x)
  expect_identical(got$cutoff, 10)
  expect_identical(got$diagnostics$between_var, 20.25)
  expect_identical(got$diagnostics$n_levels, 4L)
  expect_identical(otsu_split(x, "lower")$cutoff, 2)
  # `>=` reproduces Otsu's own upper class exactly -- which is why a strict comparator
  # would drop the whole boundary level out of it.
  expect_identical(sum(x >= got$cutoff), 6L)
})

test_that("otsu_split breaks a criterion plateau at the LOWEST split", {
  # x = 1, 2, 3: splitting after 1 gives (1/3)(2/3)(1 - 2.5)^2 and after 2 gives
  # (2/3)(1/3)(1.5 - 3)^2 -- both exactly 0.5. Otsu's rule takes the first, so the
  # boundary is 1 and the upper cutoff 2. The cumulative-sum form rounds the two apart, so
  # a kernel without its tolerance band would break the tie upward and return 3.
  got <- otsu_split(c(1, 2, 3))
  expect_identical(got$cutoff, 2)
  expect_identical(got$diagnostics$between_var, 0.5)
  expect_identical(otsu_split(c(1, 2, 3), "lower")$cutoff, 1)
})

test_that("otsu_split matches the oracle, both tails", {
  set.seed(20260803L)
  samples <- list(
    two_groups = c(rnorm(160L), rnorm(40L, 5)),
    normal = rnorm(200L),
    right_skewed = rexp(150L, rate = 3),
    integer_scores = as.numeric(sample(0:44, 200L, replace = TRUE)),
    heavy_ties = c(rep(2, 60L), rep(3, 30L), 4, 5, 6, 9),
    with_missing = c(rnorm(80L), NA, NaN, Inf, -Inf)
  )
  for (nm in names(samples)) {
    for (direction in cier_flag_directions()) {
      got <- otsu_split(samples[[nm]], direction)
      want <- ref_otsu_split(samples[[nm]], direction)
      info <- paste(nm, direction)
      expect_identical(got$status, want$status, info = info)
      expect_identical(got$cutoff, want$value, info = info)
      expect_identical(got$diagnostics$n_levels, want$n_levels, info = info)
      expect_equal(got$diagnostics$between_var, want$between_var, tolerance = 1e-12,
                   info = info)
    }
  }
})

test_that("otsu always finds a boundary, including where there is nothing to divide", {
  # The documented presupposition, asserted. On a clean unimodal sample the rule cuts
  # through the middle and flags about half the respondents -- so a resolved Otsu cutoff
  # is never evidence that a careless subpopulation exists.
  set.seed(11L)
  shares <- vapply(seq_len(50L), function(i) {
    z <- stats::rnorm(1000L)
    mean(z >= otsu_split(z)$cutoff)
  }, numeric(1L))
  expect_true(all(!is.na(shares)))
  expect_gt(mean(shares), 0.40)
  expect_lt(mean(shares), 0.60)
})

# ---- the abstentions --------------------------------------------------------

test_that("otsu_split abstains below two scores and on a point mass", {
  expect_identical(otsu_split(c(4))$status, "too_few_scores")
  expect_identical(otsu_split(c(4, NA, Inf))$status, "too_few_scores")
  expect_identical(otsu_split(rep(NA_real_, 20L))$status, "too_few_scores")
  expect_identical(otsu_split(rep(7, 40L))$status, "constant_scores")
  expect_identical(otsu_split(rep(7, 40L))$cutoff, NA_real_)
  # The study-side original returns all-FALSE flags on abstention; cier returns NA.
  expect_identical(apply_flag(rep(7, 40L), otsu_split(rep(7, 40L))$cutoff, "upper"),
                   rep(NA, 40L))
})

test_that("otsu_split abstains rather than erroring when the criterion overflows", {
  # A backstop rather than a path any cier index reaches: the weighted sums need scores of
  # magnitude ~1e154 before the between-class variance stops being finite. The contract it
  # protects is that the kernel never errors.
  huge <- c(rep(-1e200, 10L), rep(1e200, 10L))
  expect_identical(otsu_split(huge)$status, "non_finite_variance")
  expect_identical(otsu_split(huge)$cutoff, NA_real_)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("otsu_split is pure and reports the same diagnostic keys on every path", {
  results <- list(otsu_split(c(4)), otsu_split(rep(7, 40L)),
                  otsu_split(c(rep(-1e200, 10L), rep(1e200, 10L))),
                  otsu_split(c(1, 1, 2, 2, 10, 10)))
  for (r in results) {
    expect_identical(names(r$diagnostics), c("n_used", "n_levels", "between_var"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(c(4), rep(7, 40L), c(1, 1, 2, 2, 10, 10))) {
    expect_no_condition(otsu_split(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_otsu_cutoff warns with the declared status on each abstention", {
  cases <- list(too_few_scores = c(4),
                constant_scores = rep(7, 40L),
                non_finite_variance = c(rep(-1e200, 10L), rep(1e200, 10L)))
  for (status in names(cases)) {
    expect_warning(res <- resolve_otsu_cutoff(cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(resolve_otsu_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("a majority cut is reported rather than resolved silently", {
  # Otsu on a unimodal bulk lands inside it, which is exactly the case the saturation
  # diagnostic exists for: warn, but still return the cutoff.
  set.seed(4L)
  expect_warning(resolve_otsu_cutoff(stats::rnorm(500L), "lower"),
                 class = "cier_warning_saturated_cutoff")
})

test_that("otsu cuts either tail through a spec, and records its provenance", {
  resp <- as.matrix(bfi_careless[seq_len(200L), 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("otsu")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("otsu")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "otsu")
    expect_true(is.na(out$cutoff_rate))          # a split, not a rate
    expect_identical(out$grid, NA_character_)    # exact on the distinct scores
    expect_identical(out$n_grid, NA_integer_)
    # The cutoff is an observed score: it IS the boundary level of one of the classes.
    expect_true(out$cutoff %in% out$value)
  }
})

test_that("otsu takes no level and no grid", {
  expect_error(cier_cutoff("otsu", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("otsu", alpha = 0.05), class = "cier_error_input")
  # The criterion is evaluated exactly on the distinct scores, so there is no coarser or
  # finer curve to ask for.
  expect_error(cier_cutoff("otsu", grid = "unique"), class = "cier_error_input")
  expect_error(cier_cutoff("otsu", n_grid = 500L), class = "cier_error_input")
  expect_error(cier_cutoff("otsu", nbins = 20L), class = "cier_error_input")
  expect_identical(cier_cutoff("otsu")$params, list())
})
