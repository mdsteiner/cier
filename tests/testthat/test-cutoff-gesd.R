# Rosner's generalised extreme studentised deviate test, selector id "gesd".
#
# Trust model: ref-gesd-rosner-1983.R peels naively -- recomputing mean() and sd() over
# what is left at every step and scanning for the extreme -- where the kernel reads every
# step's moments off two cumulative sums with no loop, exploiting that the peel always
# removes from the tested end. Two different routes to one sequence. They differ in the
# last bits (two-pass sd against a one-pass centred form), so the counts and the threshold
# compare exactly and the deviates to tolerance. Same file shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-gesd-rosner-1983.R"))

# ---- the kernel against a hand computation and the oracle -------------------

test_that("gesd_peel reproduces Rosner's critical value", {
  # lambda_1 at n = 20, alpha = 0.05, one-sided: with t = qt(1 - 0.05/20, df = 18),
  # lambda = 19 t / sqrt((18 + t^2) * 20) = 2.5565813345. Hard-coded rather than
  # recomputed, so a mutant in the degrees of freedom or in the Bonferroni divisor fails
  # here even if it still matches the oracle.
  set.seed(6L)
  x <- c(stats::rnorm(19L), 40)
  got <- gesd_peel(x, max_out = 3L)
  expect_equal(got$diagnostics$lambda[[1L]], 2.5565813345, tolerance = 1e-9)
  expect_identical(got$diagnostics$n_out, 1L)
  expect_identical(got$cutoff, 40)
})

test_that("gesd_peel keeps the LARGEST clearing step, not the first", {
  # The many-outlier procedure's whole point. Three outliers tied at 12 mask one another:
  # the first deviate need not clear its critical value, but the third does once the other
  # two are gone -- and Rosner's rule then flags all three.
  set.seed(1L)
  x <- c(round(stats::rnorm(20L), 3), 12, 12, 12)
  got <- gesd_peel(x, max_out = 6L)
  expect_identical(got$diagnostics$n_out, 3L)
  expect_identical(got$cutoff, 12)
  # A threshold, not a list: all three tied scores are on the flagged side of it.
  expect_identical(sum(x >= got$cutoff), 3L)
})

test_that("gesd_peel matches the oracle, both tails", {
  set.seed(20260803L)
  samples <- list(
    clean_normal = rnorm(200L),
    few_outliers = c(rnorm(150L), 8, 9, 11),
    right_skewed = rexp(200L, rate = 2),
    integer_scores = as.numeric(sample(0:44, 200L, replace = TRUE)),
    far_from_zero = rnorm(200L, mean = 1e6),
    with_missing = c(rnorm(100L), 9, 10, NA, NaN, Inf, -Inf)
  )
  for (nm in names(samples)) {
    for (direction in cier_flag_directions()) {
      for (max_out in list(NULL, 5L)) {
        got <- gesd_peel(samples[[nm]], direction, max_out = max_out)
        want <- ref_gesd_peel(samples[[nm]], direction, max_out = max_out)
        info <- paste(nm, direction, length(max_out))
        expect_identical(got$status, want$status, info = info)
        expect_identical(got$cutoff, want$value, info = info)
        expect_identical(got$diagnostics$n_out, want$n_out, info = info)
        expect_identical(got$diagnostics$max_out, want$max_out, info = info)
        expect_equal(got$diagnostics$R, want$R, tolerance = 1e-8, info = info)
        expect_equal(got$diagnostics$lambda, want$lambda, tolerance = 1e-12,
                     info = info)
      }
    }
  }
})

test_that("centring keeps the peel stable on scores far from zero", {
  # The one-pass variance loses log10(|mean| / sd) digits to cancellation without it, which
  # is enough to mis-count the peel on an index whose scores sit a long way from the
  # origin. Shifting the sample must not move anything but the threshold.
  set.seed(8L)
  x <- c(stats::rnorm(200L), 8, 9, 11)
  base <- gesd_peel(x)
  shifted <- gesd_peel(x + 1e7)
  expect_identical(shifted$diagnostics$n_out, base$diagnostics$n_out)
  expect_equal(shifted$diagnostics$R, base$diagnostics$R, tolerance = 1e-7)
  expect_equal(shifted$cutoff - 1e7, base$cutoff, tolerance = 1e-7)
})

# ---- alpha is a level; max_out is a budget ----------------------------------

test_that("alpha behaves like a level: the test declines on a clean sample", {
  set.seed(2L)
  statuses <- vapply(seq_len(40L), function(i) gesd_peel(stats::rnorm(500L))$status,
                     character(1L))
  # It declines far more often than not, and where it does not it flags a handful.
  expect_gt(mean(statuses == "no_outlier"), 0.8)
  expect_identical(gesd_peel(stats::rnorm(500L), alpha = 1e-6)$status, "no_outlier")
})

test_that("max_out caps what the test may return, and the default cap binds", {
  # The documented honesty point: alpha is calibrated, max_out is a review budget wearing
  # its clothes. On the bundled longest-string scores the default cap -- a tenth of 394 --
  # is reached exactly, so the reported count IS the cap; lifted, the test stops at 47.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  ls <- cier_longstring(resp, cutoff = "none")$value
  capped <- gesd_peel(ls)
  expect_identical(capped$diagnostics$max_out, 39L)
  expect_identical(capped$diagnostics$n_out, 39L)
  lifted <- gesd_peel(ls, max_out = 100L)
  expect_identical(lifted$diagnostics$n_out, 47L)
  expect_gt(sum(ls >= lifted$cutoff, na.rm = TRUE), sum(ls >= capped$cutoff, na.rm = TRUE))
  # Rosner's cap is clamped so the t degrees of freedom at the last step stay >= 1.
  expect_identical(gesd_peel(as.numeric(1:20), max_out = 500L)$diagnostics$max_out, 18L)
})

# ---- the abstentions --------------------------------------------------------

test_that("gesd_peel abstains below fifteen scores, on a point mass and on no outlier", {
  expect_identical(gesd_peel(as.numeric(1:14))$status, "too_few_scores")
  expect_identical(gesd_peel(c(as.numeric(1:14), NA, Inf))$status, "too_few_scores")
  expect_identical(gesd_peel(rep(3, 40L))$status, "constant_scores")
  set.seed(2L)
  clean <- gesd_peel(stats::rnorm(200L))
  expect_identical(clean$status, "no_outlier")
  expect_identical(clean$cutoff, NA_real_)
  expect_identical(clean$diagnostics$n_out, 0L)
  # The study-side original returns all-FALSE flags on abstention; cier returns NA, so
  # "the test found nobody" is not recorded as "everyone was cleared".
  expect_identical(apply_flag(c(1, 2, 3), clean$cutoff, "upper"), rep(NA, 3L))
})

test_that("gesd_peel drops non-finite scores before peeling", {
  set.seed(12L)
  clean <- c(stats::rnorm(30L), 9, 10)
  messy <- c(NA, clean, NaN, Inf, -Inf)
  expect_identical(gesd_peel(messy)$cutoff, gesd_peel(clean)$cutoff)
  expect_identical(gesd_peel(messy)$diagnostics$n_used, 32L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("gesd_peel is pure and reports the same diagnostic keys on every path", {
  set.seed(2L)
  results <- list(gesd_peel(as.numeric(1:14)), gesd_peel(rep(3, 40L)),
                  gesd_peel(stats::rnorm(200L)),
                  gesd_peel(c(stats::rnorm(20L), 40)))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "alpha", "max_out", "n_out", "R", "lambda"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(as.numeric(1:14), rep(3, 40L), c(stats::rnorm(20L), 40))) {
    expect_no_condition(gesd_peel(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_gesd_cutoff warns with the declared status on each abstention", {
  set.seed(2L)
  cases <- list(too_few_scores = as.numeric(1:14),
                constant_scores = rep(3, 40L),
                no_outlier = stats::rnorm(200L))
  for (status in names(cases)) {
    expect_warning(res <- resolve_gesd_cutoff(cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(resolve_gesd_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("gesd cuts either tail through a spec, and records alpha as its level", {
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  out <- suppressWarnings(cier_longstring(resp, cutoff = cier_cutoff("gesd")))
  expect_identical(out$cutoff_method, "gesd")
  expect_identical(out$cutoff_rate, 0.05)        # a calibrated level, not a share
  expect_identical(out$grid, NA_character_)      # walks no curve
  expect_identical(out$cutoff, resolve_gesd_cutoff(out$value, out$direction))
  # An index whose tail holds nothing the test will call an outlier resolves nothing --
  # and every flag is NA rather than FALSE.
  irv <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("gesd")))
  expect_identical(irv$cutoff, NA_real_)
  expect_true(all(is.na(irv$flagged)))
  expect_identical(irv$cutoff_method, "gesd")
  expect_false(is_score_only(irv))
})

test_that("gesd takes alpha as its level and max_out as a budget beside it", {
  # `alpha` is a real family-wise level, so it is the level name; `max_out` caps how many
  # respondents may be flagged, which is a review budget and must not be spelled `share`
  # either -- it is a count, not a fraction.
  expect_identical(cier_cutoff("gesd")$rate, 0.05)
  expect_identical(cier_cutoff("gesd", alpha = 0.01)$rate, 0.01)
  expect_error(cier_cutoff("gesd", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("gesd", alpha = 0), class = "cier_error_input")
  expect_identical(cier_cutoff("gesd", max_out = 25L)$params$max_out, 25L)
  expect_error(cier_cutoff("gesd", max_out = 0L), class = "cier_error_input")
  expect_error(cier_cutoff("gesd", max_out = 2.5), class = "cier_error_input")
  # It walks no curve, so a grid is a knob it would have to ignore.
  expect_error(cier_cutoff("gesd", grid = "unique"), class = "cier_error_input")
})
