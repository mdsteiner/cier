# Tests for the attention-check injection -- the direct half of cier_simulate().
# Checks are generated OUTSIDE the response matrix, as a checks x pass pair a researcher
# scores with their own rule: cier ships no attention-check index, because a direct check
# is computed on the researcher's own data and usually combined with several others.
# Failure is probabilistic on BOTH sides (careless rows fail at p_fail_careless = 0.75,
# attentive at p_fail_attentive = 0.05 -- documented conventions, not estimates), so
# neither group separates perfectly.
#
# Trust model: oracle-only. The oracle (ref-sim-times.R) re-derives the injection by hand
# with a coordinated draw order, including the deterministic p_fail = 0 / 1 edges.

source(test_path("..", "reference", "ref-sim-times.R"))

# =============================================================================
# FAST TIER
# =============================================================================

# ---- Shape + membership contract --------------------------------------------


test_that("n_checks = 0 returns NULL slots and consumes no RNG", {
  out <- sim_direct_checks(5L, rep(FALSE, 5L), 0L)
  # the full named-list shape, not a bare NULL (whose $checks is also NULL).
  expect_identical(out, list(checks = NULL, pass = NULL))
  a <- withr::with_seed(1L, stats::runif(1L))
  b <- withr::with_seed(1L, {
    sim_direct_checks(5L, rep(FALSE, 5L), 0L)
    stats::runif(1L)
  })
  expect_identical(a, b)
})

# ---- Oracle parity (coordinated draw order) ---------------------------------

test_that("the injection matches the independent hand re-derivation", {
  careless <- c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE)
  prod <- withr::with_seed(20260612L, sim_direct_checks(8L, careless, 4L))
  ref <- ref_direct_checks(20260612L, 8L, careless, 4L)
  expect_identical(prod$checks, ref$checks)
  expect_identical(prod$pass, ref$pass)
  prod2 <- withr::with_seed(20260613L, sim_direct_checks(8L, careless, 4L))
  expect_false(identical(prod$checks, prod2$checks))      # RNG genuinely used
})

test_that("oracle parity holds under overridden failure probabilities", {
  careless <- rep(c(TRUE, FALSE), 6L)
  prod <- withr::with_seed(
    55L, sim_direct_checks(12L, careless, 2L,
                           p_fail_careless = 0.4, p_fail_attentive = 0.2)
  )
  ref <- ref_direct_checks(55L, 12L, careless, 2L,
                           p_fail_careless = 0.4, p_fail_attentive = 0.2)
  expect_identical(prod$checks, ref$checks)
  expect_identical(prod$pass, ref$pass)
})

# ---- Input validation --------------------------------------------------------

test_that("the injection rejects malformed inputs", {
  ok_careless <- rep(FALSE, 5L)
  expect_error(sim_direct_checks(5L, ok_careless, -1L), class = "cier_error_input")
  expect_error(sim_direct_checks(5L, ok_careless, 1.5), class = "cier_error_input")
  expect_error(sim_direct_checks(5L, ok_careless, NA), class = "cier_error_input")
  expect_error(sim_direct_checks(5L, c(1, 0, 1, 0, 1), 2L),  # not logical
               class = "cier_error_input")
  expect_error(sim_direct_checks(5L, rep(FALSE, 4L), 2L),    # wrong length
               class = "cier_error_input")
  expect_error(sim_direct_checks(5L, c(TRUE, NA, FALSE, FALSE, FALSE), 2L),
               class = "cier_error_input")                   # NA carelessness
  expect_error(sim_direct_checks(5L, ok_careless, 2L, p_fail_careless = 1.2),
               class = "cier_error_input")
  expect_error(sim_direct_checks(5L, ok_careless, 2L, p_fail_attentive = -0.1),
               class = "cier_error_input")
})

# =============================================================================
# SLOW TIER -- large-n failure-rate contract
# =============================================================================

test_that("large-n failure rates land on the documented conventions", {
  skip_on_cran()
  skip_if_slow()
  careless <- rep(c(TRUE, FALSE), each = 2000L)
  out <- withr::with_seed(20260612L, sim_direct_checks(4000L, careless, 4L))
  key_mat <- matrix(unlist(out$pass), nrow = 4000L, ncol = 4L, byrow = TRUE)
  failed <- out$checks != key_mat
  rate_careless <- mean(failed[careless, ])
  rate_attentive <- mean(failed[!careless, ])
  expect_lt(abs(rate_careless - 0.75), 0.03)
  expect_lt(abs(rate_attentive - 0.05), 0.02)
})
