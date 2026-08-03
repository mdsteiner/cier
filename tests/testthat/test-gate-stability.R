# The subsampling-stability gate (Hennig 2007 Jaccard; Politis et al. 1999 subsampling),
# gate id "stability".
#
# Trust model: ref-gate-stability-hennig-2007.R scores each draw by set algebra on
# respondent indices rather than by the kernel's counting identity, so it pins the
# arithmetic at tolerance 0. It reproduces the draws rather than checking them -- the one
# thing an oracle cannot verify independently -- so every `cutoff_fun` here is
# deterministic. Pure base R on both sides; no engine, so no second trust layer.

source(test_path("..", "reference", "ref-gate-stability-hennig-2007.R"))

# Deterministic selectors, so the oracle's redrawn subsamples line up with the kernel's.
cut_mad <- function(v, d) mad_fence(v, d, z = 2)$cutoff
cut_quantile <- function(v, d) {
  as.numeric(stats::quantile(v, if (identical(d, "upper")) 0.95 else 0.05,
                             names = FALSE))
}

test_that("stability_jaccard matches the oracle across selectors, tails and ties", {
  set.seed(20260803L)
  samples <- list(
    two_modes = c(rnorm(300L), rnorm(40L, 8)),
    clean = rnorm(300L),
    skewed = rexp(300L, 2),
    integer_support = as.numeric(rbinom(300L, 10L, 0.3))
  )
  for (nm in names(samples)) {
    x <- samples[[nm]]
    for (fn in list(cut_mad, cut_quantile)) {
      for (direction in cier_flag_directions()) {
        for (tie in cier_flag_ties()) {
          info <- paste(nm, direction, tie)
          got <- stability_jaccard(x, fn, direction, tie, B = 25L, seed = 4L)
          want <- ref_stability(x, fn, direction, tie, B = 25L, seed = 4L)
          expect_identical(got$proceed, want$proceed, info = info)
          expect_identical(got$diagnostics$status, want$status, info = info)
          expect_equal(got$diagnostics$mean_jaccard, want$mean_jaccard, info = info)
          expect_identical(got$diagnostics$n_flag, want$n_flag, info = info)
        }
      }
    }
  }
})

test_that("a stable cut licenses and a noisy one does not", {
  # The behavioural layer: the same rule reproduces respondent for respondent on a large
  # sample and does not on a small one, which is the whole of what the gate is for.
  # Measured mean Jaccard for the 95th percentile on a clean normal bulk: .67 at n = 40,
  # .75 at n = 120, .95 at n = 4000 -- so the 0.7 default sits inside that range rather
  # than at one end of it.
  big <- withr::with_seed(6L, rnorm(4000L))
  small <- withr::with_seed(6L, rnorm(40L))
  expect_true(stability_jaccard(big, cut_quantile, B = 40L, seed = 1L)$proceed)
  expect_false(stability_jaccard(small, cut_quantile, B = 40L, seed = 1L)$proceed)
  # min_jaccard is the dial, and it has no literature behind it beyond Hennig's rule of
  # thumb for a different object -- which is why it is an argument.
  expect_true(stability_jaccard(small, cut_quantile, B = 40L, min_jaccard = 0,
                                seed = 1L)$proceed)
})

test_that("an empty full-sample flag set has nothing to reproduce", {
  # Otherwise `proceed` would track only how often a subsample also flagged nobody, and
  # license a do-nothing cut on the strength of its own emptiness.
  x <- withr::with_seed(3L, rnorm(200L))
  got <- stability_jaccard(x, function(v, d) max(v) + 1, B = 5L, seed = 1L)
  expect_false(got$proceed)
  expect_identical(got$diagnostics$status, "no_flags")
  # And a selector that abstains on the full sample is the same answer, differently named.
  abstains <- stability_jaccard(x, function(v, d) NA_real_, B = 5L, seed = 1L)
  expect_identical(abstains$diagnostics$status, "no_cutoff")
})

test_that("an abstaining subsample scores zero rather than being dropped", {
  # Half the draws abstain, so the mean Jaccard is roughly halved -- an abstention is a
  # disagreement about who is flagged, not a missing observation.
  x <- withr::with_seed(8L, rnorm(400L))
  every_other <- local({
    i <- 0L
    function(v, d) {
      i <<- i + 1L
      if (i %% 2L == 0L) NA_real_ else cut_quantile(v, d)
    }
  })
  got <- stability_jaccard(x, every_other, cutoff = cut_quantile(x, "upper"),
                           B = 20L, seed = 1L)
  expect_equal(got$diagnostics$abstain_rate, 0.5)
  expect_lt(got$diagnostics$mean_jaccard, 0.55)
})

test_that("the caller's supplied cutoff is used, and the RNG stream is restored", {
  x <- withr::with_seed(9L, rnorm(300L))
  supplied <- stability_jaccard(x, cut_quantile, cutoff = cut_quantile(x, "upper"),
                                B = 15L, seed = 2L)
  expect_identical(supplied, stability_jaccard(x, cut_quantile, B = 15L, seed = 2L))
  set.seed(31L)
  before <- .Random.seed
  invisible(stability_jaccard(x, cut_quantile, B = 15L, seed = 2L))
  expect_identical(.Random.seed, before)
})

test_that("the kernel is pure: no condition, and the same diagnostic keys everywhere", {
  keys <- c("n_used", "B", "frac", "min_jaccard", "mean_jaccard", "cutoff_sd",
            "abstain_rate", "n_flag", "status")
  cases <- list(numeric(0), as.numeric(1:10), withr::with_seed(2L, rnorm(200L)))
  for (x in cases) {
    expect_silent(got <- stability_jaccard(x, cut_quantile, B = 5L, seed = 1L))
    expect_identical(names(got), c("proceed", "diagnostics"))
    expect_identical(names(got$diagnostics), keys)
    expect_false(is.na(got$proceed))
  }
  # Under twenty scores the subsamples are too small for a selector to fit, so the gate
  # declines rather than measuring selectors' abstention rates.
  expect_identical(
    stability_jaccard(as.numeric(1:19), cut_quantile, B = 5L)$diagnostics$status,
    "too_few_scores"
  )
})
