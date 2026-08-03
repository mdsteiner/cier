# The dip-test gate (Hartigan & Hartigan 1985), gate id "dip".
#
# Trust model: ref-gate-dip-hartigan-1985.R owns the guards, their ORDER relative to the
# engine, and the `p < alpha` comparison, and takes the statistic from an engine seam --
# so the oracle pins everything cier's kernel decides, at tolerance 0, and the dip itself
# stays diptest's (see the oracle header for why it is not re-derived). Same file shape as
# test-cutoff-mad.R.

source(test_path("..", "reference", "ref-gate-dip-hartigan-1985.R"))

# The engine seam the oracle is driven through: diptest, called exactly as the kernel
# calls it, but from the oracle's side of the fence.
engine_dip <- function(x) {
  test <- suppressWarnings(diptest::dip.test(x, simulate.p.value = FALSE))
  list(dip = unname(test$statistic), p = test$p.value)
}

expect_gate_agrees <- function(got, want, info = NULL) {
  expect_identical(got$proceed, want$proceed, info = info)
  expect_identical(got$diagnostics$status, want$status, info = info)
  expect_identical(got$diagnostics$n_used, want$n_used, info = info)
  expect_equal(got$diagnostics$p_value, want$p_value, info = info)
  invisible(got)
}

test_that("dip_unimodality matches the oracle on both verdicts", {
  skip_if_not_installed("diptest")
  set.seed(20260803L)
  samples <- list(
    clean_normal = rnorm(300L),
    right_skewed = rexp(300L, rate = 2),
    two_modes = c(rnorm(280L), rnorm(40L, mean = 6)),
    integer_support = as.numeric(rbinom(300L, 10L, 0.3)),
    with_missing = c(rnorm(200L), NA_real_, Inf, -Inf)
  )
  for (nm in names(samples)) {
    x <- samples[[nm]]
    expect_gate_agrees(dip_unimodality(x),
                       ref_dip_gate(x, dip_fn = engine_dip), info = nm)
  }
})

test_that("a separated second mode licenses a cut and a clean sample does not", {
  # The behavioural layer: the direction of the verdict, which is the one way this gate
  # can be wrong without looking wrong. The null is UNIMODALITY, so rejecting it is what
  # licenses a cut.
  skip_if_not_installed("diptest")
  set.seed(20260803L)
  expect_true(dip_unimodality(c(rnorm(300L), rnorm(120L, mean = 8)))$proceed)
  expect_false(dip_unimodality(rnorm(600L))$proceed)
})

test_that("alpha is a level, and moves the verdict at the margin", {
  skip_if_not_installed("diptest")
  set.seed(20260803L)
  x <- c(rnorm(300L), rnorm(30L, mean = 3.4))
  p <- dip_unimodality(x)$diagnostics$p_value
  # Bracketing the realised p-value from both sides pins the comparison as strict `<` on
  # the p-value rather than on the statistic, whichever way this sample happens to fall.
  expect_true(dip_unimodality(x, alpha = min(p * 2, 0.999))$proceed)
  expect_false(dip_unimodality(x, alpha = p / 2)$proceed)
})

test_that("the degenerate guards decline, and decline WITHOUT the engine", {
  # The half of the contract that keeps `engine_unavailable` a statement about the machine
  # rather than about the data: an installation with no diptest still reaches a real FALSE
  # on every case that never needed it.
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  for (x in list(numeric(0), c(1, 2, 3), c(NA_real_, 4, 5, Inf), rep(2, 50L))) {
    got <- dip_unimodality(x)
    expect_identical(got$proceed, FALSE)
    expect_true(got$diagnostics$status %in% c("too_few_scores", "constant_scores"))
    expect_identical(got$diagnostics$dip, NA_real_)
  }
})

test_that("a missing engine leaves the verdict NA, never FALSE", {
  # The doctrine this gate exists to carry: FALSE is "no separable mode", NA is "nobody
  # looked". A FALSE here would make the flag rate a property of the installation.
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  x <- withr::with_seed(11L, rnorm(200L))
  got <- dip_unimodality(x)
  expect_identical(got$proceed, NA)
  expect_identical(got$diagnostics$status, "engine_unavailable")
  # The oracle, with its own engine seam withheld, lands in the same place.
  expect_identical(ref_dip_gate(x, dip_fn = NULL)$status, "engine_unavailable")
  expect_identical(ref_dip_gate(x, dip_fn = NULL)$proceed, NA)
})

test_that("the kernel is pure: no condition, and the same diagnostic keys everywhere", {
  keys <- c("n_used", "alpha", "dip", "p_value", "status")
  cases <- list(numeric(0), rep(2, 50L), rnorm(200L))
  for (x in cases) {
    expect_silent(got <- dip_unimodality(x))
    expect_identical(names(got), c("proceed", "diagnostics"))
    expect_identical(names(got$diagnostics), keys)
  }
})

test_that("the gate draws no random numbers", {
  # `simulate.p.value = FALSE` pins the tabulated p-value, so the verdict needs no seed
  # and the caller's stream is untouched.
  skip_if_not_installed("diptest")
  x <- withr::with_seed(99L, rnorm(200L))
  set.seed(7L)
  before <- .Random.seed
  invisible(dip_unimodality(x))
  expect_identical(.Random.seed, before)
})
