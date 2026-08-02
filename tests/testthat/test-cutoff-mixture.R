# The two-component normal-mixture crossover, selector id "mixture".
#
# Trust model: ref-mixture-em-crossover.R reaches the same fixed point through a
# responsibility matrix and a parameter-change stopping rule, then finds the cut by
# BISECTING for the point where the posterior of the high component is 0.5 -- never by
# forming the quadratic the kernel solves in closed form. So the fit is checked to
# tolerance (two stopping rules stop in different places) and the cut is checked twice:
# against the oracle's root, and against its own defining property. Same file shape as
# test-cutoff-mad.R.

source(test_path("..", "reference", "ref-mixture-em-crossover.R"))

# Drawn once under a local seed rather than reseeded per call: a fixture that calls
# set.seed() silently resets the stream of whatever test uses it.
mixture_samples <- withr::with_seed(20260802L, list(
  bimodal = c(stats::rnorm(180L), stats::rnorm(60L, 5)),
  lognormal = stats::rlnorm(300L),
  exponential = stats::rexp(250L, 2),
  contaminated = c(stats::rnorm(285L), stats::rnorm(15L, 4)),
  integer_scores = as.numeric(sample(0:20, 200L, replace = TRUE))
))

# A clean normal bulk the fit finds no crossover on. The state has to be searched for
# rather than constructed, so the search is BOUNDED: should the RNG stream ever shift, an
# unbounded loop would hang the suite instead of failing it.
bulk_without_crossover <- function(n = 600L, tries = 50L) {
  for (i in seq_len(tries)) {
    x <- stats::rnorm(n)
    if (identical(mixture_crossover(x)$status, "no_crossover")) {
      return(x)
    }
  }
  stop("no `no_crossover` sample in ", tries, " draws of n = ", n, call. = FALSE)
}

# ---- the kernel against the oracle ------------------------------------------

test_that("mixture_crossover reaches the oracle's fit and the oracle's root", {
  samples <- mixture_samples
  for (nm in names(samples)) {
    for (direction in cier_flag_directions()) {
      got <- mixture_crossover(samples[[nm]], direction)
      fit <- ref_mixture_em(samples[[nm]])
      info <- paste(nm, direction)
      expect_identical(got$status, "ok", info = info)
      for (par in c("pi_low", "mu_low", "mu_high", "sigma_low", "sigma_high")) {
        expect_equal(got$diagnostics[[par]], fit[[par]], tolerance = 1e-3,
                     info = paste(info, par))
      }
      expect_equal(got$cutoff, ref_mixture_crossover(fit, direction),
                   tolerance = 1e-4, info = info)
    }
  }
})

test_that("the cut is exactly where the posterior of the high component is 0.5", {
  # The defining property, asserted against the parameters the kernel itself reports: an
  # algebra slip in the closed-form quadratic -- a dropped log-variance term, a swapped
  # mixing weight -- moves the posterior off 0.5 and nothing else here would notice.
  samples <- mixture_samples
  for (nm in names(samples)) {
    d <- mixture_crossover(samples[[nm]])$diagnostics
    posterior <- ref_posterior_high(mixture_crossover(samples[[nm]])$cutoff,
                                    d$mu_low, d$mu_high, d$sigma_low, d$sigma_high,
                                    d$pi_low)
    expect_equal(posterior, 0.5, tolerance = 1e-8, info = nm)
  }
})

test_that("with two crossovers in range, direction picks the nearer component", {
  # A narrow component sitting inside a wide one puts both roots between the means, which
  # is the only case where the two tails disagree about which root to take.
  roots <- c(1, 4)
  expect_identical(mixture_pick_root(roots, 0, 5, "upper"), 4)
  expect_identical(mixture_pick_root(roots, 0, 5, "lower"), 1)
  # Out of range on both sides is no crossover at all, not a nearest-root fallback.
  expect_identical(mixture_pick_root(c(-2, 9), 0, 5, "upper"), NA_real_)
  expect_identical(mixture_pick_root(c(NA_real_, NA_real_), 0, 5, "upper"), NA_real_)
  expect_identical(mixture_pick_root(c(3, 3), 0, 5, "lower"), 3)
})

# ---- the abstentions --------------------------------------------------------

test_that("mixture_crossover abstains below ten scores and on constant scores", {
  expect_identical(mixture_crossover(as.numeric(1:9))$status, "too_few_scores")
  expect_identical(mixture_crossover(c(as.numeric(1:9), NA, Inf))$status,
                   "too_few_scores")
  constant <- mixture_crossover(rep(3, 40L))
  expect_identical(constant$status, "constant_scores")
  expect_identical(constant$diagnostics$mu_low, 3)
  # The study-side original returns all-FALSE flags here; cier returns NA, so nobody is
  # recorded as cleared by a rule that never ran.
  expect_identical(apply_flag(rep(3, 40L), constant$cutoff, "upper"), rep(NA, 40L))
})

test_that("an unsettled fit abstains rather than reporting where the sweeps ran out", {
  # cier returns NA where the study-side original returns a number: at max_iter the
  # crossover is a function of the iteration budget, not of the sample. One sweep is the
  # cheap way to reach the state; the cause names the budget it exhausted.
  set.seed(9L)
  x <- c(stats::rnorm(200L), stats::rnorm(60L, 5))
  stalled <- mixture_crossover(x, max_iter = 2L)
  expect_identical(stalled$status, "not_converged")
  expect_identical(stalled$cutoff, NA_real_)
  expect_identical(stalled$diagnostics$iter, 2L)
  # ... and the same fit converges when it is given room, so the abstention is about the
  # budget rather than about the data.
  expect_identical(mixture_crossover(x)$status, "ok")
  w <- tryCatch(resolve_mixture_cutoff(x, max_iter = 2L),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "not_converged")
  expect_match(conditionMessage(w), "did not converge in 2 sweeps")
})

test_that("no crossover between the fitted means abstains rather than substituting one", {
  # Also cier-only: the original falls back to the inter-mean midpoint, which is not the
  # crossover. The state is reached by exactly the samples that hold nothing to separate
  # -- a clean normal bulk -- and there the fallback would flag a fifth of a clean sample.
  set.seed(20260805L)
  seen <- vapply(seq_len(40L), function(i) {
    mixture_crossover(stats::rnorm(600L))$status
  }, character(1L))
  expect_true(any(seen == "no_crossover"))
  expect_true(mean(seen == "no_crossover") > 0.4)
  x <- bulk_without_crossover()
  out <- mixture_crossover(x)
  expect_identical(out$cutoff, NA_real_)
  # The fit is still reported -- it succeeded; it is the cut that does not exist.
  expect_false(is.na(out$diagnostics$mu_low))
  expect_identical(apply_flag(x, out$cutoff, "upper"), rep(NA, length(x)))
})

test_that("the fit cap is seeded, reproducible, and leaves the caller's stream alone", {
  set.seed(11L)
  x <- stats::rlnorm(3000L)
  set.seed(42L)
  before <- .Random.seed
  capped <- mixture_crossover(x, max_n = 500L, seed = 7L)
  # The contract every seeded path in the package holds to.
  expect_identical(.Random.seed, before)
  expect_identical(capped, mixture_crossover(x, max_n = 500L, seed = 7L))
  expect_false(identical(capped$cutoff, mixture_crossover(x, max_n = 500L,
                                                          seed = 8L)$cutoff))
  expect_identical(capped$diagnostics$n_fit, 500L)
  expect_identical(capped$diagnostics$n_used, 3000L)
  # A cap above the sample size is not a cap: same answer, and no draw at all.
  uncapped <- mixture_crossover(x)
  expect_identical(mixture_crossover(x, max_n = 5000L, seed = 7L), uncapped)
  expect_identical(uncapped$diagnostics$n_fit, 3000L)
  # ... and the cap really does move the cut, which is why it is off by default.
  expect_false(identical(capped$cutoff, uncapped$cutoff))
  constant_slice <- mixture_crossover(c(rep(2, 900L), 1, 3, 4, 5, 6, 7, 8, 9, 10, 11),
                                      max_n = 50L, seed = 1L)
  expect_identical(constant_slice$status, "constant_subsample")
  expect_identical(constant_slice$diagnostics$n_fit, 50L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("mixture_crossover is pure and reports the same keys on every path", {
  # The defect fixed on the way in: the study-side original returned 4, 6 or 12
  # diagnostic keys depending on which return path it took, contradicting its own stated
  # contract. Every path here reports the same ten.
  set.seed(13L)
  bulk <- bulk_without_crossover()
  results <- list(
    mixture_crossover(as.numeric(1:9)),
    mixture_crossover(rep(3, 40L)),
    mixture_crossover(c(rep(2, 900L), 1, 3, 4, 5, 6, 7, 8, 9, 10, 11),
                      max_n = 50L, seed = 1L),
    mixture_crossover(c(stats::rnorm(200L), stats::rnorm(60L, 5)), max_iter = 2L),
    mixture_crossover(bulk),
    mixture_crossover(c(stats::rnorm(180L), stats::rnorm(60L, 5)))
  )
  keys <- c("n_used", "n_fit", "pi_init", "pi_low", "mu_low", "mu_high",
            "sigma_low", "sigma_high", "iter", "loglik")
  statuses <- vapply(results, function(r) r$status, character(1L))
  expect_setequal(statuses, c("too_few_scores", "constant_scores",
                              "constant_subsample", "not_converged",
                              "no_crossover", "ok"))
  for (r in results) {
    expect_identical(names(r$diagnostics), keys, info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(as.numeric(1:9), rep(3, 40L), stats::rexp(80L))) {
    expect_no_condition(mixture_crossover(values))
  }
})

# ---- pi_low: an argument, not a buried constant ------------------------------

test_that("pi_low reaches the fit and is reported beside the weight it ended at", {
  # The second defect fixed on the way in. It is an INITIAL weight: the diagnostics carry
  # both what the fit started from and what it settled on, and the two differ.
  x <- mixture_samples$bimodal
  expect_identical(mixture_crossover(x)$diagnostics$pi_init, 0.8)
  expect_identical(mixture_crossover(x, pi_low = 0.5)$diagnostics$pi_init, 0.5)
  expect_false(identical(mixture_crossover(x)$diagnostics$pi_low, 0.8))
  # Where the scores hold two separable components the start does not move the answer...
  expect_equal(mixture_crossover(x, pi_low = 0.5)$cutoff,
               mixture_crossover(x, pi_low = 0.95)$cutoff, tolerance = 1e-6)
  expect_identical(cier_cutoff("mixture", pi_low = 0.5)$params$pi_low, 0.5)
})

test_that("pi_low moves the abstention rate on a bulk with nothing to separate", {
  # ... and where they do not, it moves how often the rule declines -- which is the whole
  # reason it must not be a constant nobody can see. Measured over 200 clean normal
  # samples at n = 1000: no crossover in 73% of them at pi_low = 0.5, 62% at 0.99.
  skip_if_slow()
  skip_on_cran()
  set.seed(20260806L)
  samples <- lapply(seq_len(120L), function(i) stats::rnorm(1000L))
  declined <- function(p) {
    mean(vapply(samples, function(x) {
      !identical(mixture_crossover(x, pi_low = p)$status, "ok")
    }, logical(1L)))
  }
  expect_gt(declined(0.5), declined(0.99))
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_mixture_cutoff warns with the declared status on each abstention", {
  set.seed(17L)
  bulk <- bulk_without_crossover()
  cases <- list(
    too_few_scores = list(as.numeric(1:9)),
    constant_scores = list(rep(3, 40L)),
    constant_subsample = list(c(rep(2, 900L), 1, 3, 4, 5, 6, 7, 8, 9, 10, 11),
                              max_n = 50L, seed = 1L),
    not_converged = list(c(stats::rnorm(200L), stats::rnorm(60L, 5)), max_iter = 2L),
    no_crossover = list(bulk)
  )
  for (status in names(cases)) {
    expect_warning(res <- do.call(resolve_mixture_cutoff, cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, NA_real_, info = status)
    w <- tryCatch(do.call(resolve_mixture_cutoff, cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
})

test_that("a crossover flagging a majority warns but still resolves", {
  # The crossover sits inside the bulk rather than out in the tail, so a majority flag
  # rate is a state this selector reaches on ordinary data -- diagnose it, do not abstain.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  expect_warning(cier_irv(resp, cutoff = cier_cutoff("mixture")),
                 class = "cier_warning_saturated_cutoff")
  out <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("mixture")))
  expect_false(is.na(out$cutoff))
  expect_gt(mean(out$flagged, na.rm = TRUE), 0.5)
})

test_that("mixture cuts either tail through a spec, and records its provenance", {
  resp <- as.matrix(bfi_careless[seq_len(300L), 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("mixture")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("mixture")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "mixture")
    expect_true(is.na(out$cutoff_rate))       # a crossover, not a rate
    expect_identical(out$grid, NA_character_) # walks no curve
    expect_identical(out$cutoff,
                     suppressWarnings(resolve_mixture_cutoff(out$value, out$direction)))
  }
})

test_that("mixture's knobs are validated, and none of them is a rate", {
  expect_error(cier_cutoff("mixture", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("mixture", alpha = 0.05), class = "cier_error_input")
  # A mixing weight is a probability and both ends are degenerate.
  expect_error(cier_cutoff("mixture", pi_low = 0), class = "cier_error_input")
  expect_error(cier_cutoff("mixture", pi_low = 1), class = "cier_error_input")
  # A relative tolerance at or above 1 is cleared by the first increment.
  expect_error(cier_cutoff("mixture", rel_tol = 1), class = "cier_error_input")
  expect_error(cier_cutoff("mixture", max_iter = 0), class = "cier_error_input")
  expect_error(cier_cutoff("mixture", seed = 1.5), class = "cier_error_input")
  # A cap below the kernel's own floor could only ever abstain.
  expect_error(cier_cutoff("mixture", max_n = 9), class = "cier_error_input")
  expect_error(cier_cutoff("mixture", grid = "unique"), class = "cier_error_input")
  expect_identical(cier_cutoff("mixture", max_n = 5000)$params$max_n, 5000)
  # `Inf` is the explicit spelling of the default "no cap", so it is accepted rather than
  # refused by a whole-number check whose own message names Inf as in range.
  expect_identical(cier_cutoff("mixture", max_n = Inf)$params$max_n, Inf)
  x <- withr::with_seed(31L, stats::rlnorm(400L))
  expect_identical(suppressWarnings(resolve_mixture_cutoff(x, max_n = Inf)),
                   suppressWarnings(resolve_mixture_cutoff(x)))
})

test_that("print announces a draw only for a spec that will actually take one", {
  # The default fits every score and touches no RNG, so announcing a seed would report a
  # draw that never happens.
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    plain <- paste(capture.output(print(cier_cutoff("mixture"))), collapse = " ")
    capped <- paste(capture.output(print(cier_cutoff("mixture", max_n = 5000L,
                                                     seed = 3L))), collapse = " ")
  })
  expect_false(grepl("Draws random numbers", plain, fixed = TRUE))
  expect_match(capped, "Draws random numbers", fixed = TRUE)
  # An explicit `Inf` cap is no cap, so it must not be announced as a draw either.
  uncapped <- withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    paste(capture.output(print(cier_cutoff("mixture", max_n = Inf))), collapse = " ")
  })
  expect_false(grepl("Draws random numbers", uncapped, fixed = TRUE))
  expect_match(capped, "Level: none", fixed = TRUE)
  # Same fail-loudly convention as the headline switch beside it.
  bad <- cier_cutoff("mixture")
  bad$method <- "percentile"
  expect_error(cutoff_spec_seed_line(bad), class = "cier_error_state")
})
