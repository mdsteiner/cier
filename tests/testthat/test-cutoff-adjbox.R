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
  skip_if_not_installed("robustbase")
  set.seed(20260803L)
  for (n in c(37L, 150L, 400L)) {
    samples <- adjbox_samples(n)
    for (nm in names(samples)) {
      x <- samples[[nm]]
      fence <- suppressMessages(robustbase::adjboxStats(x, coef = 1.5)$fence)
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
  expect_identical(res, NA_real_)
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
    expect_identical(names(r$diagnostics), c("n_used", "k", "mc", "q1", "q3", "iqr"),
                     info = r$status)
  }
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
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(resolve_adjbox_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("adjbox cuts either tail through a spec, and records its provenance", {
  skip_if_not_installed("robustbase")
  resp <- as.matrix(bfi_careless[seq_len(200L), 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("adjbox")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("adjbox")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "adjbox")
    expect_true(is.na(out$cutoff_rate))       # a whisker, not a rate
    expect_identical(out$grid, NA_character_) # walks no curve
    expect_identical(out$cutoff, resolve_adjbox_cutoff(out$value, out$direction))
  }
  expect_gt(upper$cutoff, stats::median(upper$value, na.rm = TRUE))
  expect_lt(lower$cutoff, stats::median(lower$value, na.rm = TRUE))
  expect_identical(cier_cutoff("adjbox", k = 3)$params$k, 3)
})

test_that("mad and adjbox are not one rule with a knob moved", {
  # The claim ?cier_cutoff makes, asserted rather than only written down: at their own
  # papers' defaults the two flag shares that differ by an order of magnitude, and which
  # of them flags more depends on the direction of the skew.
  skip_if_not_installed("robustbase")
  set.seed(20260804L)
  share <- function(fn, x) mean(x >= fn(x, "upper"), na.rm = TRUE)
  normal <- stats::rnorm(4000L)
  lognormal <- stats::rlnorm(4000L)
  expect_lt(share(resolve_mad_cutoff, normal), share(resolve_adjbox_cutoff, normal))
  expect_gt(share(resolve_mad_cutoff, lognormal),
            share(resolve_adjbox_cutoff, lognormal))
  # ... and on the bundled Laz.R scores the documented example holds: the MAD fence flags
  # respondents where the skew-adjusted one clears the score maximum and flags nobody.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  lz <- suppressWarnings(cier_lazr(resp, cutoff = "none"))$value
  expect_gt(sum(lz >= resolve_mad_cutoff(lz, "upper"), na.rm = TRUE), 0L)
  expect_gt(resolve_adjbox_cutoff(lz, "upper"), max(lz, na.rm = TRUE))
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
