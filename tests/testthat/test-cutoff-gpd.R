# The generalised-Pareto tail cut (Coles 2001, ch. 4), selector id "gpd".
#
# Trust model, two layers. ref-gpd-coles-2001.R writes the GP log-likelihood out from the
# density and maximises it with its own optimiser, and evaluates the return level from the
# formula -- calling no extreme-value package. The return-level map is exact and is pinned
# at tolerance 0 at given parameters; the maximum likelihood is an independent optimisation
# of the same likelihood, so the fitted shape and scale are checked to optimiser tolerance.
# Same file shape as test-cutoff-adjbox.R.

source(test_path("..", "reference", "ref-gpd-coles-2001.R"))

gpd_samples <- function(n) {
  list(right_skewed = stats::rexp(n, rate = 3),
       normal = stats::rnorm(n),
       heavy = stats::rt(n, df = 3),
       shifted = 500 + 10 * stats::rlnorm(n))
}

# ---- the return-level algebra, exactly --------------------------------------

test_that("the return level is the one Coles's formula gives, at tolerance 0", {
  # The half cier owns: given a threshold, an exceedance rate and a fitted pair, the level
  # is fixed arithmetic. Both branches, since the shape -> 0 limit is a separate formula.
  for (shape in c(-0.4, -0.15, 0.25, 0.8)) {
    got <- gpd_level(u = 2, zeta_u = 0.1, shape = shape, scale = 1.5, share = 0.01)
    expect_identical(got, ref_gpd_level(2, 0.1, shape, 1.5, 0.01),
                     info = paste("shape", shape))
  }
  # At a shape inside the kernel's zero window both take the exponential branch.
  expect_identical(gpd_level(2, 0.1, 1e-9, 1.5, 0.01),
                   ref_gpd_level(2, 0.1, 1e-9, 1.5, 0.01))
  # A negative shape bounds the tail: the level can never pass u - scale / shape.
  expect_lt(gpd_level(2, 0.1, -0.5, 1.5, 1e-9), 2 + 1.5 / 0.5)
})

# ---- the kernel against the oracle -----------------------------------------

test_that("gpd_return_level reproduces an independent fit of the same likelihood", {
  skip_if_not_installed("evd")
  set.seed(20260803L)
  regular <- 0L
  # 120 is below the exceedance floor at u_prob = 0.90 (a 10% tail of twelve), so it
  # exercises the abstention half of the contract; the other two resolve.
  for (n in c(120L, 200L, 400L)) {
    samples <- gpd_samples(n)
    for (nm in names(samples)) {
      for (direction in cier_flag_directions()) {
        got <- gpd_return_level(samples[[nm]], direction)
        want <- ref_gpd_cutoff(samples[[nm]], direction)
        info <- paste(n, nm, direction)
        expect_identical(got$status, want$status, info = info)
        # Only where the MLE is regular. At a shape of -0.5 or below the likelihood has no
        # interior maximum to agree on -- see the oracle's DOMAIN note -- so two optimisers
        # legitimately stop in different places and comparing them checks nothing.
        if (identical(got$status, "ok") && got$diagnostics$shape > -0.5) {
          regular <- regular + 1L
          # Two optimisers on one likelihood agree to optimiser tolerance, not to the
          # digit. The scale of the answer is the score scale, so the check is relative.
          expect_equal(got$cutoff, want$value, tolerance = 1e-3, info = info)
        }
      }
    }
  }
  # ... and the regular region is most of what resolves, so the loop is not vacuous.
  expect_gte(regular, 10L)
})

test_that("the fitted tail is the tail, not the whole sample", {
  # The one thing a wrong wiring would get wrong most quietly: fitting the GPD to every
  # score instead of to the exceedances. The oracle fits the exceedances over the same u.
  skip_if_not_installed("evd")
  set.seed(6L)
  x <- stats::rexp(500L, rate = 2)
  u <- as.numeric(stats::quantile(x, 0.90, names = FALSE, type = 7L))
  got <- gpd_return_level(x)
  want <- ref_gpd_fit(x, u)
  expect_identical(got$diagnostics$n_exc, want$n_exc)
  expect_identical(got$diagnostics$u, u)
  expect_equal(got$diagnostics$shape, want$shape, tolerance = 1e-3)
  expect_equal(got$diagnostics$scale, want$scale, tolerance = 1e-3)
  # An exponential sample has shape ~ 0, which is the branch the formula switches on.
  expect_lt(abs(got$diagnostics$shape), 0.25)
})

test_that("the exceedance rate makes share an overall probability", {
  # zeta_u is what turns a probability measured inside the fitted tail into one measured
  # over the sample -- without it `share` would not be comparable with a percentile.
  skip_if_not_installed("evd")
  set.seed(7L)
  x <- stats::rexp(4000L, rate = 1)
  got <- gpd_return_level(x, share = 0.01)
  expect_identical(got$diagnostics$zeta_u, got$diagnostics$n_exc / 4000L)
  # ... and the realised flag share lands on the budget that was asked for.
  expect_lt(abs(mean(x >= got$cutoff) - 0.01), 0.004)
})

test_that("u_prob moves the whole answer, which is the rule's documented weakness", {
  skip_if_not_installed("evd")
  set.seed(8L)
  x <- stats::rlnorm(1000L)
  cuts <- vapply(c(0.75, 0.85, 0.90, 0.95),
                 function(u) gpd_return_level(x, u_prob = u)$cutoff, numeric(1L))
  expect_false(any(duplicated(cuts)))
  # A higher threshold leaves fewer exceedances to fit.
  expect_gt(gpd_return_level(x, u_prob = 0.75)$diagnostics$n_exc,
            gpd_return_level(x, u_prob = 0.95)$diagnostics$n_exc)
})

test_that("the lower tail is the upper tail of the reflected scores", {
  skip_if_not_installed("evd")
  set.seed(9L)
  x <- stats::rexp(300L, rate = 2)
  low <- gpd_return_level(-x, "lower")
  high <- gpd_return_level(x, "upper")
  expect_identical(low$cutoff, -high$cutoff)
  expect_identical(low$diagnostics$u, -high$diagnostics$u)
  # The fitted pair describes the suspicious tail as fitted, so it is unreflected.
  expect_identical(low$diagnostics$shape, high$diagnostics$shape)
})

# ---- the abstentions --------------------------------------------------------

test_that("gpd_return_level abstains on every documented cause", {
  skip_if_not_installed("evd")
  set.seed(10L)
  expect_identical(gpd_return_level(stats::rnorm(49L))$status, "too_few_scores")
  expect_identical(gpd_return_level(rep(3, 200L))$status, "constant_scores")
  # Fifty scores clear the sample floor but leave a 10% tail of five.
  expect_identical(gpd_return_level(stats::rnorm(100L))$status, "too_few_exceedances")
  # A tie mass ON the threshold is excluded from the exceedances, so a discrete score can
  # leave too few of them at an n where a continuous one would have plenty.
  tied <- c(rep(0, 60L), rep(1, 100L), 2:11)
  expect_identical(gpd_return_level(tied)$status, "too_few_exceedances")
  expect_identical(gpd_return_level(tied)$diagnostics$n_exc, 10L)
  # A budget wider than the modelled tail: 0.15 against a 10% exceedance region.
  wide <- gpd_return_level(stats::rnorm(500L), share = 0.15)
  expect_identical(wide$status, "share_above_threshold")
  expect_identical(wide$cutoff, NA_real_)
  # ... and both quantities that caused it are reported beside the refusal: the share
  # asked for and the exceedance rate it outran.
  expect_false(is.na(wide$diagnostics$u))
  expect_identical(wide$diagnostics$share, 0.15)
  expect_lt(wide$diagnostics$zeta_u, 0.15)
  # The study-side original clamps this case to `u` and returns it as a fitted cutoff;
  # cier returns NA, so no respondent is recorded as evaluated by a tail that never fitted.
  expect_identical(apply_flag(stats::rnorm(5L), wide$cutoff, "upper"), rep(NA, 5L))
})

test_that("a fit that cannot produce a level abstains rather than returning one", {
  skip_if_not_installed("evd")
  # An engine error and a non-finite level are both `fit_failed`; the first is forced by
  # replacing the engine call, since a natural sample that breaks fpot is not reproducible.
  local_mocked_bindings(fpot = function(...) stop("no"), .package = "evd")
  broken <- gpd_return_level(stats::rexp(300L))
  expect_identical(broken$status, "fit_failed")
  expect_identical(broken$cutoff, NA_real_)
  # The threshold and the exceedance count survive: they were computed before the fit.
  expect_false(is.na(broken$diagnostics$u))
  expect_false(is.na(broken$diagnostics$n_exc))
})

test_that("gpd_return_level drops non-finite scores before the quantile", {
  skip_if_not_installed("evd")
  set.seed(11L)
  clean <- stats::rexp(300L)
  messy <- c(NA, clean[1:100], NaN, clean[101:300], Inf, -Inf)
  expect_identical(gpd_return_level(messy)$cutoff, gpd_return_level(clean)$cutoff)
  expect_identical(gpd_return_level(messy)$diagnostics$n_used, 300L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("gpd_return_level is pure and reports the same diagnostic keys everywhere", {
  skip_if_not_installed("evd")
  set.seed(12L)
  results <- list(gpd_return_level(stats::rnorm(20L)),
                  gpd_return_level(rep(3, 200L)),
                  gpd_return_level(stats::rnorm(500L), share = 0.15),
                  gpd_return_level(stats::rexp(300L)))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "share", "u_prob", "u", "n_exc", "zeta_u", "shape",
                       "scale"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(stats::rnorm(20L), rep(3, 200L), stats::rexp(300L),
                      stats::rt(200L, df = 3))) {
    expect_no_condition(gpd_return_level(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_gpd_cutoff warns with the declared status on each abstention", {
  skip_if_not_installed("evd")
  set.seed(13L)
  cases <- list(too_few_scores = stats::rnorm(20L),
                constant_scores = rep(3, 200L),
                too_few_exceedances = c(rep(0, 60L), rep(1, 100L), 2:11),
                share_above_threshold = stats::rnorm(500L))
  shares <- list(too_few_scores = 0.01, constant_scores = 0.01,
                 too_few_exceedances = 0.01, share_above_threshold = 0.15)
  for (status in names(cases)) {
    expect_warning(res <- resolve_gpd_cutoff(cases[[status]], share = shares[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(resolve_gpd_cutoff(cases[[status]], share = shares[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("gpd cuts either tail through a spec, and records share as its level", {
  skip_if_not_installed("evd")
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("gpd")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("gpd")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "gpd")
    expect_identical(out$cutoff_rate, 0.01)   # a budget, and recorded as one
    expect_identical(out$grid, NA_character_) # walks no curve
    expect_identical(out$cutoff, resolve_gpd_cutoff(out$value, out$direction))
  }
  expect_identical(cier_cutoff("gpd", u_prob = 0.8)$params$u_prob, 0.8)
  expect_identical(cier_cutoff("gpd", share = 0.02)$rate, 0.02)
})

test_that("gpd's level is a budget, not an error rate -- measured", {
  # The claim the documentation makes: the tail is fitted to the observed scores, so the
  # level is a model-smoothed quantile of THIS sample and the realised share is the share
  # that was asked for, whatever the shape of the bulk.
  skip_if_not_installed("evd")
  skip_if_slow()
  skip_on_cran()
  set.seed(20260804L)
  realised <- function(gen) {
    shares <- vapply(seq_len(60L), function(i) {
      x <- gen(1000L)
      cut <- suppressWarnings(resolve_gpd_cutoff(x, "upper"))
      if (is.na(cut)) NA_real_ else mean(x >= cut)
    }, numeric(1L))
    mean(shares, na.rm = TRUE)
  }
  expect_lt(abs(realised(stats::rnorm) - 0.01), 0.004)
  expect_lt(abs(realised(stats::rlnorm) - 0.01), 0.004)
})

test_that("u_prob and share are validated as the different things they are", {
  expect_error(cier_cutoff("gpd", alpha = 0.01), class = "cier_error_input")
  expect_error(cier_cutoff("gpd", u_prob = 0), class = "cier_error_input")
  expect_error(cier_cutoff("gpd", u_prob = 1), class = "cier_error_input")
  expect_error(cier_cutoff("gpd", u_prob = c(0.8, 0.9)), class = "cier_error_input")
  expect_error(cier_cutoff("gpd", share = 0), class = "cier_error_input")
  # It walks no curve, so a grid is a knob it would have to ignore.
  expect_error(cier_cutoff("gpd", grid = "unique"), class = "cier_error_input")
})
