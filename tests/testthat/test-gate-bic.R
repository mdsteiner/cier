# The two-against-one-component BIC gate (Schwarz 1978), gate id "bic".
#
# Trust model: ref-gate-bic-schwarz-1978.R owns the guards, their ORDER relative to the
# engine, the "best BIC within each component count" reduction and the comparison, driven
# through an engine seam so the kernel is pinned at tolerance 0; and it fits the same two
# models independently by EM, so the VERDICT is checked against an optimiser that shares
# no code with mclust. Same file shape as test-gate-dip.R.

source(test_path("..", "reference", "ref-gate-bic-schwarz-1978.R"))

# The engine seam the oracle is driven through: mclust's own BIC matrix, reduced by the
# oracle rather than by the kernel.
engine_bic <- function(x) {
  table <- suppressWarnings(
    mclust::mclustBIC(x, G = 1:2, modelNames = c("E", "V"), verbose = FALSE)
  )
  components <- as.integer(rownames(table))
  best <- function(g) {
    row <- as.numeric(table[components == g, ])
    row <- row[is.finite(row)]
    if (length(row) > 0L) max(row) else NA_real_
  }
  list(one = best(1L), two = best(2L))
}

test_that("bic_separation matches the oracle, both verdicts, driven off the engine", {
  skip_if_not_installed("mclust")
  set.seed(20260803L)
  samples <- list(
    clean_normal = rnorm(400L),
    two_modes = c(rnorm(350L), rnorm(60L, mean = 6)),
    right_skewed = rexp(400L, rate = 2),
    with_missing = c(rnorm(300L), NA_real_, Inf)
  )
  for (nm in names(samples)) {
    x <- samples[[nm]]
    got <- bic_separation(x, seed = 1L)
    want <- ref_bic_gate(x, fit_fn = engine_bic)
    expect_identical(got$proceed, want$proceed, info = nm)
    expect_identical(got$diagnostics$status, want$status, info = nm)
    expect_identical(got$diagnostics$n_used, want$n_used, info = nm)
    expect_equal(got$diagnostics$bic1, want$bic1, info = nm)
    expect_equal(got$diagnostics$bic2, want$bic2, info = nm)
  }
})

test_that("an independent EM reaches the same licence", {
  # The second layer: two optimisers of the same two likelihoods agree on the VERDICT,
  # which is what rules out the gate comparing the wrong pair or reading Schwarz's
  # criterion with the sign flipped. They do not agree to the digit and are not asked to.
  skip_if_not_installed("mclust")
  set.seed(20260803L)
  cases <- list(
    separated = c(rnorm(350L), rnorm(80L, mean = 8)),
    clean = rnorm(500L)
  )
  for (nm in names(cases)) {
    x <- cases[[nm]]
    expect_identical(bic_separation(x, seed = 1L)$proceed,
                     ref_bic_gate(x, fit_fn = ref_mixture_bic)$proceed, info = nm)
  }
})

test_that("the degenerate guards decline, and decline WITHOUT the engine", {
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  cases <- list(
    list(x = numeric(0), status = "too_few_scores"),
    list(x = as.numeric(1:9), status = "too_few_scores"),
    list(x = rep(3, 100L), status = "constant_scores")
  )
  for (case in cases) {
    got <- bic_separation(case$x)
    expect_identical(got$proceed, FALSE, info = case$status)
    expect_identical(got$diagnostics$status, case$status, info = case$status)
  }
  # The capped-fit guard too: a column that varies whose capped slice does not. Reached
  # before the engine on purpose, since the cap can ship on.
  tied <- c(rep(0, 500L), 1, 2, 3)
  got <- bic_separation(tied, max_n = 50L, seed = 1L)
  expect_identical(got$proceed, FALSE)
  expect_identical(got$diagnostics$status, "constant_subsample")
})

test_that("a missing engine leaves the verdict NA, never FALSE", {
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  got <- bic_separation(withr::with_seed(11L, rnorm(400L)))
  expect_identical(got$proceed, NA)
  expect_identical(got$diagnostics$status, "engine_unavailable")
})

test_that("max_n caps the fit sample and is recorded, seeded, and RNG-neutral", {
  skip_if_not_installed("mclust")
  x <- withr::with_seed(5L, c(rnorm(2000L), rnorm(300L, mean = 6)))
  capped <- bic_separation(x, seed = 3L, max_n = 500L)
  expect_identical(capped$diagnostics$n_used, 2300L)
  expect_identical(capped$diagnostics$n_fit, 500L)
  # Same seed, same slice, same verdict; and the caller's stream comes back untouched.
  expect_identical(capped, bic_separation(x, seed = 3L, max_n = 500L))
  set.seed(7L)
  before <- .Random.seed
  invisible(bic_separation(x, seed = 3L, max_n = 500L))
  expect_identical(.Random.seed, before)
  # Uncapped is the default, and reports the whole column as the fit sample.
  expect_identical(bic_separation(x, seed = 3L)$diagnostics$n_fit, 2300L)
})

test_that("the kernel is pure: no condition, and the same diagnostic keys everywhere", {
  skip_if_not_installed("mclust")
  keys <- c("n_used", "n_fit", "bic1", "bic2", "delta_bic", "status")
  cases <- list(numeric(0), rep(2, 50L), withr::with_seed(2L, rnorm(200L)))
  for (x in cases) {
    expect_silent(got <- bic_separation(x, seed = 1L))
    expect_identical(names(got), c("proceed", "diagnostics"))
    expect_identical(names(got$diagnostics), keys)
  }
})
