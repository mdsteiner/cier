# Tests for the gnormed score -- normed polytomous Guttman-error person-fit (Emons
# 2008; Molenaar 1991), computed in-package by the closed-form scorer
# (gnormed_scores) with an in-package nonparametric Monte-Carlo null cutoff.
#
# Trust model (INVERTED -- cier is now the implementation, not a PerFit bridge): the
# scorer is the in-package closed form, so the PRIMARY check is the INDEPENDENT
# closed-form oracle (ref_personfit_gnormed_poly: popularity-rank numerator +
# max-plus-knapsack denominator, never calling the kernel) at 1e-12. The PerFit
# cross-package parity confirms our EXACT score rounds to PerFit::Gnormed.poly's 4-dp
# output (round(got, 4) == PerFit, bytewise) and reduces to the dichotomous
# PerFit::Gnormed at Ncat = 2. The cutoff is the in-package Monte-Carlo null, which
# DELIBERATELY does not follow PerFit::cutoff's resample (that construction flags ~3x
# its nominal rate on careless-free data, measured); its
# MECHANISM is tested directly (model-conforming generation, bootstrap tail logic,
# seeded reproducibility), and the two constructions are checked to coincide only in
# the structureless limit where they must. Because Gnormed no longer needs a backend,
# the oracle-parity and edge tests run with or without PerFit; only the cross-package
# parity and that limit check skip when PerFit is absent.

source(test_path("..", "reference", "ref-personfit-niessen-2016.R"))

# poly_matrix() / poly_items() fixtures are shared with test-cier-ht.R via
# helper-personfit.R.

# Recode 1..ncat -> 0..(ncat-1) for a hand-built PerFit call.
zero_base <- function(m) {
  z <- m - 1L
  storage.mode(z) <- "integer"
  z
}

# ---- Independent oracle parity (1e-12) --------------------------------------
# The PRIMARY check now that cier owns the implementation: the scored value must
# equal the independent closed-form oracle. PerFit is not needed for these (the
# closed form is exact, where PerFit rounds to 4 dp).

test_that("the gnormed score equals the oracle on a complete matrix", {
  m <- poly_matrix(n = 60L, p = 12L, seed = 21L)
  items <- poly_items(12L)
  got <- value_of("cier_gnormed", m, items)
  ref <- ref_personfit_gnormed_poly(list(responses = m, items = items))
  expect_equal(got, ref, tolerance = 1e-12)
})

test_that("the gnormed score equals the oracle when rows carry NAs", {
  m <- poly_matrix(n = 60L, p = 12L, seed = 24L)
  m[2L, 3L] <- NA                   # one missing cell -> respondent excluded
  m[10L, ] <- NA                    # all-NA respondent -> excluded
  items <- poly_items(12L)
  got <- value_of("cier_gnormed", m, items)
  ref <- ref_personfit_gnormed_poly(list(responses = m, items = items))
  expect_equal(got, ref, tolerance = 1e-12)
  expect_true(is.na(got[[2L]]))
  expect_true(is.na(got[[10L]]))
})

test_that("gnormed reverse-scores keyed items (oracle parity, not a no-op)", {
  m <- poly_matrix(n = 60L, p = 12L, seed = 22L)
  rk <- rep(c(FALSE, TRUE), 6L)
  items <- poly_items(12L, reverse = rk)
  got <- value_of("cier_gnormed", m, items)
  ref <- ref_personfit_gnormed_poly(list(responses = m, items = items))
  expect_equal(got, ref, tolerance = 1e-12)
  # Reverse-scoring is not a no-op: ignoring the keying gives a different score.
  raw <- ref_personfit_gnormed_poly(list(responses = m, items = poly_items(12L)))
  expect_false(isTRUE(all.equal(got, raw)))
})

# ---- Cross-package parity: PerFit preprocessing + dichotomous reduction ------
# Our exact value rounds to PerFit's 4-dp output bytewise (the inverted trust model:
# PerFit is the cross-package oracle, no longer the runtime scorer).

test_that("the gnormed score rounds to a hand-built PerFit::Gnormed.poly call", {
  # Pins the bridge preprocessing (zero-basing to 0..(Ncat-1), persons-as-rows) and
  # that the exact closed form matches PerFit to its 4-dp output rounding. n != p so a
  # missing-transpose mutant returns the wrong length; a raw-1..k coding mutant shifts
  # every score. round(got, 4) == PerFit (already 4 dp) bytewise (tol 0).
  skip_if_not_installed("PerFit")
  m <- poly_matrix(n = 50L, p = 12L, seed = 7L)
  got <- value_of("cier_gnormed", m, poly_items(12L))
  invisible(utils::capture.output(
    fit <- PerFit::Gnormed.poly(matrix = zero_base(m), Ncat = 5L)
  ))
  ref <- as.numeric(fit$PFscores$PFscores)
  expect_equal(round(got, 4), ref, tolerance = 0)
})

test_that("the gnormed score reduces to the dichotomous PerFit::Gnormed at Ncat = 2", {
  skip_if_not_installed("PerFit")
  b <- poly_matrix(n = 80L, p = 12L, ncat = 2L, seed = 11L)
  got <- value_of("cier_gnormed", b, poly_items(12L, ncat = 2L))
  invisible(utils::capture.output(
    dich <- as.numeric(PerFit::Gnormed(zero_base(b))$PFscores$PFscores)
  ))
  ok <- is.finite(got) & is.finite(dich)
  expect_gt(sum(ok), 10L)
  # Our exact poly value at Ncat = 2 equals the dichotomous Gnormed; both round to the
  # same 4 dp, so round(got, 4) == dich bytewise.
  expect_lt(max(abs(round(got[ok], 4) - dich[ok])), 1e-9)
})

# ---- Monte-Carlo null engine (mechanism) ------------------------------------
# The cutoff value is stochastic, so the mechanism is pinned directly: the
# model-conforming generator (marginals and inter-item association) and the composer's
# determinism. These reuse the SHARED generator (personfit_model_fit /
# personfit_model_null_matrix / personfit_null_scores) that the Ht null also reuses; the
# bagged tail quantile it feeds is the general mc_null selector, tested in
# test-cutoff-mc-null.R.

# A two-block latent fixture: items 1-3 load one factor, items 4-6 an independent second
# one, so the block carries a known association structure to reproduce.
two_factor_block <- function(n = 400L, load = 0.9) {
  withr::with_seed(4L, {
    f <- stats::rnorm(n)
    g <- stats::rnorm(n)
    common <- cbind(f, f, f, g, g, g) * load
    y <- common + matrix(stats::rnorm(n * 6L), n, 6L) * sqrt(1 - load^2)
  })
  matrix(findInterval(as.vector(y), stats::qnorm(c(0.2, 0.4, 0.6, 0.8))), n, 6L)
}

test_that("the fitted null reproduces the block's item marginals", {
  # Two items with deliberately lopsided category mixes: the null's per-item category
  # proportions must track them (a uniform-draw mutant gives 0.5 / 0.5).
  z <- rbind(matrix(c(0L, 1L), 80L, 2L, byrow = TRUE),
             matrix(c(1L, 0L), 20L, 2L, byrow = TRUE))
  fit <- personfit_model_fit(z, ncat = 2L)
  null <- with_local_seed(2L, function() personfit_model_null_matrix(fit, 4000L))
  expect_identical(dim(null), c(4000L, 2L))
  expect_equal(mean(null[, 1L]), 0.2, tolerance = 0.05)
  expect_equal(mean(null[, 2L]), 0.8, tolerance = 0.05)
})

test_that("the fitted null carries the block's inter-item association", {
  # THE property the sum-score-conditional resample it replaced could not deliver: two
  # respondents with the same total differ systematically, because the items are
  # associated. The null must reproduce that -- within-block correlations high, across
  # the two independent factors near zero. A generator drawing each item independently
  # (the mutant) gives ~0 everywhere and under-disperses the person-fit statistic.
  z <- two_factor_block()
  fit <- personfit_model_fit(z, ncat = 5L)
  null <- with_local_seed(5L, function() personfit_model_null_matrix(fit, 4000L))
  r <- stats::cor(null)
  within <- c(r[1L, 2L], r[1L, 3L], r[2L, 3L], r[4L, 5L], r[4L, 6L], r[5L, 6L])
  between <- as.vector(r[1:3, 4:6])
  expect_gt(min(within), 0.5)
  expect_lt(max(abs(between)), 0.15)
  # And the observed block's own association is what is being reproduced, not invented.
  expect_gt(min(stats::cor(z)[1:3, 1:3][lower.tri(diag(3L))]), 0.5)
})

test_that("a wide response scale fits without leaking an untyped condition", {
  # Regression: accumulating counts / n across many categories can land a partial
  # cumulative proportion a few ulps ABOVE 1, and qnorm() past 1 is NaN -- which
  # findInterval() then rejects as an unsorted breakpoint vector with an untyped base-R
  # error, after an untyped "NaNs produced" warning has already escaped. Separately, an
  # empty TOP category divides a tiny density difference by zero, and an Inf left in
  # `means` reaches `probs * means^2` as 0 * Inf = NaN, making `kappa > 0` an NA that
  # aborts with "missing value where TRUE/FALSE needed". Ht documents wide scales as
  # supported, so both paths are reachable from the public API; the seeds below are
  # measured hits for each.
  items <- data.frame(reverse_keyed = rep(FALSE, 6L), max = 11L)
  # The fitted parameters themselves stay finite on a 101-point scale, where most
  # categories are unused and most thresholds are infinite.
  wide <- withr::with_seed(9L, {
    matrix(sample.int(101L, 80L * 8L, replace = TRUE) - 1L, 80L, 8L)
  })
  fit <- personfit_model_fit(wide, 101L)
  expect_false(anyNA(fit$loadings))
  expect_false(anyNA(fit$uniqueness))
  expect_true(all(fit$uniqueness > 0))
  expect_true(all(!is.na(fit$tau)))            # +-Inf is fine here, NaN is not
})

test_that("the fit invents no structure from sampling noise", {
  # Independent items: no eigenvalue clears the Marchenko-Pastur edge, so the fit keeps
  # zero factors and the null draws each item on its own. A mutant that always retains
  # k >= 1 would resimulate noise as a common factor and tighten the null.
  z <- withr::with_seed(6L, {
    matrix(sample.int(5L, 400L * 8L, replace = TRUE) - 1L, 400L, 8L)
  })
  fit <- personfit_model_fit(z, ncat = 5L)
  expect_identical(ncol(fit$loadings), 0L)
  null <- with_local_seed(7L, function() personfit_model_null_matrix(fit, 4000L))
  r <- stats::cor(null)
  expect_lt(max(abs(r[lower.tri(r)])), 0.1)
})

test_that("personfit_null_cutoff is seed-reproducible and scorer/tail driven", {
  # End-to-end engine determinism on a fixed block: same seed -> identical cutoff, and
  # the Gnormed (upper) null cutoff is a finite normed-Guttman value in [0, 1].
  m <- poly_matrix(n = 60L, p = 12L, seed = 5L)
  z <- zero_base(m)
  score <- function(null) gnormed_scores(null, 5L)
  run <- function() {
    personfit_null_cutoff(z, 5L, score, tail = "upper", perfect = "allowed",
                          level = 0.05)
  }
  c1 <- with_local_seed(9L, run)
  c2 <- with_local_seed(9L, run)
  expect_identical(c1, c2)
  expect_true(is.finite(c1) && c1 >= 0 && c1 <= 1)
})

test_that("the engine's perfect='excluded' branch runs on polytomous data", {
  # Dormant today (Gnormed is perfect-allowed); exercised here so the constant-row
  # exclusion (matrixStats::rowVars > 0, NOT PerFit's dichotomous rowSums %% p rule,
  # which would wrongly drop non-constant polytomous rows) is locked in for the future
  # Ht-null reuse. On 5-point data it must run without error -- confirming rowVars
  # handles the integer null and the branch does not over-prune to an empty matrix --
  # and return a finite normed-Guttman cutoff.
  m <- poly_matrix(n = 60L, p = 12L, seed = 5L)
  z <- zero_base(m)
  score <- function(null) gnormed_scores(null, 5L)
  cut <- with_local_seed(11L, function() {
    personfit_null_cutoff(z, 5L, score, tail = "upper", perfect = "excluded",
                          level = 0.05)
  })
  expect_true(is.finite(cut) && cut >= 0 && cut <= 1)
})

# ---- Edge cases -------------------------------------------------------------

test_that("fewer than three items abstains (recursive denominator needs >= 3)", {
  m <- poly_matrix(n = 40L, p = 2L, seed = 26L)
  expect_warning(out <- score_of("cier_gnormed", m, poly_items(2L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  # Length pins the full-length abstain vectors -- `all(is.na(numeric(0)))` is
  # vacuously TRUE, so a zero-length / scalar result would slip past; the index
  # must stay one row per respondent even when it abstains.
  expect_identical(length(out$value), 40L)
})


test_that("fewer than two complete respondents abstains", {
  m <- poly_matrix(n = 5L, p = 6L, seed = 27L)
  m[1:4, 1L] <- NA                  # only respondent 5 is complete
  expect_warning(out <- score_of("cier_gnormed", m, poly_items(6L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  expect_identical(length(out$value), 5L)
})


test_that("a single-respondent matrix abstains", {
  m <- poly_matrix(n = 1L, p = 5L, seed = 1L)
  expect_warning(out <- score_of("cier_gnormed", m, poly_items(5L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  expect_identical(length(out$value), 1L)
})


test_that("a response outside the declared scale is a plain input error, not a backend limit", {
  # The bridge zero-bases to 0..(Ncat - 1) and range-checks; a code above `max`
  # (or below `min`) is a contract violation, not silently coerced. check_responses
  # only rejects NaN/Inf, so this pins the bridge's own range guard. It is a PLAIN
  # cier_error_input, NOT a backend limit: an out-of-range value is a genuine data
  # defect that must keep propagating through the scoring verb, so the backend-limit
  # subclass (reserved for otherwise-valid data the kernel cannot score) must NOT
  # attach here -- a mutant tagging both zero-base branches alike would let the
  # screen swallow corrupt data.
  m <- poly_matrix(n = 10L, p = 6L, seed = 32L)
  m[1L, 1L] <- 6                    # exceeds max = 5
  err <- tryCatch(score_of("cier_gnormed", m, poly_items(6L)), error = function(e) e)
  expect_s3_class(err, "cier_error_input")
  expect_false(inherits(err, "cier_error_backend_limit"))
})


# ---- abstention / abort messages name the real cause ------------------------

test_that("a fractional (non-integer) response is a typed input error", {
  # check_responses() only rejects NaN/Inf; a fractional cell (e.g. averaged or
  # imputed) would otherwise be silently truncated by the integer cast before
  # scoring. The bridge catches it as a typed error -- no silent coercion.
  m <- poly_matrix(n = 30L, p = 6L, seed = 34L)
  m[1L, 1L] <- 2.5
  expect_error(score_of("cier_gnormed", m, poly_items(6L)), class = "cier_error_input")
})

# ---- Input validation -------------------------------------------------------

test_that("a non-matrix / non-numeric / non-finite payload is a typed input error", {
  expect_error(score_of("cier_gnormed", 1:10, poly_items(10L)), class = "cier_error_input")
  expect_error(score_of("cier_gnormed", matrix(letters[1:6], nrow = 2L), poly_items(3L)),
               class = "cier_error_input")
  bad <- poly_matrix(n = 6L, p = 6L)
  bad[1L, 1L] <- Inf
  expect_error(score_of("cier_gnormed", bad, poly_items(6L)), class = "cier_error_input")
})

test_that("malformed items (max) are typed input errors", {
  m <- poly_matrix(n = 10L, p = 6L)
  # max column absent
  expect_error(score_of("cier_gnormed", m, data.frame(reverse_keyed = rep(FALSE, 6L))),
               class = "cier_error_input")
  # NA max
  expect_error(score_of("cier_gnormed", m, data.frame(max = c(5, 5, 5, 5, 5, NA))),
               class = "cier_error_input")
  # fewer than two response options (max == min with the default min = 1)
  expect_error(score_of("cier_gnormed", m, data.frame(max = rep(1, 6L))),
               class = "cier_error_input")
  # wrong number of item rows
  expect_error(score_of("cier_gnormed", m, data.frame(max = rep(5, 3L))),
               class = "cier_error_input")
  # fractional and non-finite max are PLAIN input errors: although both also make
  # spans unequal, per-item validity is classified before homogeneity, so neither
  # may carry the backend-limit subclass (the screen must propagate, not skip).
  for (bad_max in list(c(5, 5, 5, 5, 5, 2.5), c(5, 5, 5, 5, 5, Inf))) {
    err <- tryCatch(score_of("cier_gnormed", m, data.frame(max = bad_max)),
                    error = function(e) e)
    expect_s3_class(err, "cier_error_input")
    expect_false(inherits(err, "cier_error_backend_limit"))
  }
})


test_that("a non-data.frame items or a non-integer min is a typed input error", {
  m <- poly_matrix(n = 10L, p = 6L)
  expect_error(score_of("cier_gnormed", m, "not a frame"), class = "cier_error_input")
  # `min` (the scale base) must be a finite whole number on every item.
  bad_min <- data.frame(max = 5L, min = c(1, 1, 1, 1, 1, 1.5))
  expect_error(score_of("cier_gnormed", m, bad_min), class = "cier_error_input")
})


# ---- missing reverse_keyed inform -------------------------------------------

test_that("cier_gnormed informs when items omits reverse_keyed", {
  # Known-good shape (spans 1..5 globally, so it scores rather than tripping the
  # unattained-extreme backend limit); only difference is absent reverse_keyed.
  m <- poly_matrix(n = 60L, p = 12L, seed = 11L)
  it <- data.frame(max = rep(5L, 12L))   # max on every item, but no reverse_keyed
  expect_message(suppressWarnings(score_of("cier_gnormed", m, it)),
                 class = "cier_message_forward_keyed")
})

# ---- Wholesale abstention, and its reason -----------------------------------

test_that("the too-few-items abstention names items, not respondents", {
  # The two wholesale causes must be told apart. With p < 3 but many complete
  # respondents nothing is wrong with the respondents -- there are just too few items --
  # so the recorded reason names items and carries the honest count.
  m <- poly_matrix(n = 40L, p = 2L, seed = 26L)
  out <- suppressWarnings(score_of("cier_gnormed", m, poly_items(2L)))
  expect_true(all(is.na(out$value)))
  expect_identical(out$reason[[1L]], "fewer than three items (2)")
  m1 <- poly_matrix(n = 40L, p = 1L, seed = 26L)
  out1 <- suppressWarnings(score_of("cier_gnormed", m1, poly_items(1L)))
  expect_identical(out1$reason[[1L]], "fewer than three items (1)")
})

test_that("the too-few-complete abstention names complete respondents, honest count", {
  # The complementary cause: enough items but only one complete respondent, and the
  # count is the real one rather than a hard-coded zero.
  m <- poly_matrix(n = 5L, p = 6L, seed = 27L)
  m[1:4, 1L] <- NA
  out <- suppressWarnings(score_of("cier_gnormed", m, poly_items(6L)))
  expect_identical(out$reason[[1L]], "fewer than two complete respondents (1)")
  m0 <- poly_matrix(n = 4L, p = 6L, seed = 50L)
  m0[, 1L] <- NA
  out0 <- suppressWarnings(score_of("cier_gnormed", m0, poly_items(6L)))
  expect_identical(out0$reason[[1L]], "fewer than two complete respondents (0)")
})

test_that("a wholesale abstention is warned once, naming the method and its cause", {
  m <- poly_matrix(n = 40L, p = 2L, seed = 26L)
  w <- expect_warning(score_of("cier_gnormed", m, poly_items(2L)),
                      class = "cier_warning_insufficient_items")
  expect_identical(cier_condition_data(w)$method, "cier_gnormed")
  expect_identical(unname(cier_condition_data(w)$reason), "fewer than three items (2)")
})

test_that("a sample not spanning the declared scale is an abstention, not an error", {
  # Otherwise-valid, sample-dependent data the closed form cannot score: every response
  # sits strictly inside a declared 1..5 scale, so the item-step popularities at the
  # extremes are undefined. The scoring verb records it with the backend's own reason
  # rather than aborting the call, exactly as a mixed lattice is recorded.
  withr::with_seed(33L, {
    m <- matrix(sample(2:4, 30L * 6L, replace = TRUE), nrow = 30L, ncol = 6L)
  })
  storage.mode(m) <- "double"
  out <- suppressWarnings(score_of("cier_gnormed", m, poly_items(6L)))
  expect_true(all(is.na(out$value)))
  expect_identical(
    out$reason[[1L]],
    "sample does not attain both scale extremes (every end category must be observed)"
  )
})

test_that("a mixed response lattice is an abstention with the backend's own reason", {
  m <- poly_matrix(n = 30L, p = 6L, seed = 31L)
  het <- poly_items(6L)
  het$max[[1L]] <- 7L
  out <- suppressWarnings(score_of("cier_gnormed", m, het))
  expect_true(all(is.na(out$value)))
  expect_identical(out$reason[[1L]], single_ncat_reason())
})

# ---- certification: what the index returns for a straightliner ---------------
#
# The panel's worst blind spot, and the one the abstention doctrine cannot catch: this
# index ANSWERS on a row that carries nothing for it to read, and the answer usually reads
# as care. What it answers is a property of the INSTRUMENT, so both halves are pinned here
# -- the battery on which the answer is exactly the best possible value, and the battery on
# which the same row is the most aberrant respondent in the sample. Certification marks the
# row either way, which is why the field does not hard-code a value.
#
# The scored row is the KEYED one, so which raw straightliners are constant depends on the
# share of reverse-keyed items and on which category was clicked. Both conditions are swept.

# Every column a cyclic shift of one uniform base vector: identical item marginals, so the
# item-step popularities are LAYERED (every first step more popular than every second, and
# so on) and a constant row inverts nothing. The marginals are symmetric about the midpoint,
# so reflecting any share of the items leaves them layered.
cert_layered <- function(n = 25L, p = 12L, ncat = 5L) {
  base <- rep(seq_len(ncat), length.out = n)
  vapply(seq_len(p), function(col) base[((seq_len(n) + col - 2L) %% n) + 1L], integer(n))
}

# The same base pushed to a different part of the scale item by item, so the step
# popularities interleave instead of layering.
cert_spread <- function(n = 25L, p = 12L, ncat = 5L) {
  base <- rep(seq_len(ncat), length.out = n)
  vapply(seq_len(p), function(col) {
    pmin(ncat, pmax(1L, base + ((col - 1L) %% ncat) - 2L))
  }, integer(n))
}

# `rho` is the share of reverse-keyed items; the rest are forward.
cert_items <- function(rho, p = 12L, ncat = 5L) {
  data.frame(scale = rep(c("a", "b"), length.out = p),
             reverse_keyed = seq_len(p) > round(p * (1 - rho)), max = ncat)
}

# The block with one straightliner at category `value` appended, scored, plus what the
# keying made of that row.
cert_case <- function(base, rho, value, p = 12L, ncat = 5L) {
  m <- rbind(base, rep(as.integer(value), p))
  items <- cert_items(rho, p, ncat)
  out <- suppressWarnings(suppressMessages(
    cier_score(m, items, methods = "cier_gnormed")
  ))
  keyed <- apply_split_half_keying(m, check_items_personfit(items, p))
  list(value = unname(out$value[nrow(m), 1L]), others = unname(out$value[-nrow(m), 1L]),
       certified = unname(out$certified[nrow(m), 1L]),
       keyed_constant = length(unique(keyed[nrow(m), ])) == 1L)
}

test_that("a constant keyed row scores the best possible value on a layered battery", {
  # Exactly 0, and 0 is the floor of the index. Swept over the two conditions that make the
  # KEYED row constant: no reverse-keyed items at any category, and the exact midpoint at
  # any keying balance including the even split.
  base <- cert_layered()
  for (value in 2:4) {
    got <- cert_case(base, rho = 0, value = value)
    expect_true(got$keyed_constant, info = as.character(value))
    expect_identical(got$value, 0, info = as.character(value))
    expect_true(got$certified, info = as.character(value))
    # Non-vacuous: the rest of the sample is scored, and scored well away from the floor.
    expect_gt(min(got$others), 0.3)
  }
  for (rho in c(0, 0.25, 0.5, 0.75, 1)) {
    got <- cert_case(base, rho = rho, value = 3L)
    expect_true(got$keyed_constant, info = as.character(rho))
    expect_identical(got$value, 0, info = as.character(rho))
    expect_true(got$certified, info = as.character(rho))
  }
})

test_that("the certified zero is error-free, not the empty-numerator zero", {
  # A row at the top or the bottom of the scale also returns 0, and that 0 is the 0/0 the
  # norming leaves when the denominator is empty -- a different fact, and not evidence that
  # the pattern was error-free. The claim above is made only at a NON-EXTREME total, and
  # this is what says the denominator was live there: another respondent with exactly the
  # same total score is scored well above the floor.
  base <- cert_layered()
  p <- 12L
  for (value in 2:4) {
    left <- (value - 1L) * p
    contrast <- rep(1L, p)                      # the same total, packed into fewer items
    for (i in seq_len(p)) {
      add <- min(4L, left)
      contrast[[i]] <- 1L + add
      left <- left - add
    }
    m <- rbind(base, rep(as.integer(value), p), contrast)
    out <- suppressWarnings(suppressMessages(
      cier_score(m, cert_items(0, p), methods = "cier_gnormed")
    ))
    expect_identical(sum(contrast), sum(rep(as.integer(value), p)),
                     info = as.character(value))
    expect_identical(unname(out$value[nrow(m) - 1L, 1L]), 0, info = as.character(value))
    expect_gt(out$value[nrow(m), 1L], 0.5)
  }
  # And the extreme categories, where the total IS empty or full: still 0, still certified,
  # and it says nothing about Guttman errors.
  for (value in c(1L, 5L)) {
    got <- cert_case(base, rho = 0, value = value)
    expect_identical(got$value, 0, info = as.character(value))
    expect_true(got$certified, info = as.character(value))
  }
})

test_that("an even keying split off the midpoint leaves the row uncertified", {
  # The keyed row is two-valued there, so it is not the case certification describes and
  # the index is reading something real. It is not uniformly aberrant either: at a category
  # one step off the midpoint it lands BELOW the sample, and only at the ends of the scale
  # does it become the most aberrant respondent. Asserting "strongly aberrant at an even
  # split" without the category condition would contradict the constant-row claim above.
  base <- cert_layered()
  for (value in c(2L, 4L)) {
    got <- cert_case(base, rho = 0.5, value = value)
    expect_false(got$keyed_constant, info = as.character(value))
    expect_false(got$certified, info = as.character(value))
    expect_gt(got$value, 0)
    expect_lt(got$value, min(got$others))
  }
  for (value in c(1L, 5L)) {
    got <- cert_case(base, rho = 0.5, value = value)
    expect_false(got$certified, info = as.character(value))
    expect_gt(got$value, max(got$others))       # the most aberrant respondent there
  }
})

test_that("on a battery whose item popularities spread, the same row is the most aberrant", {
  # THE CLAIM IS CONDITIONAL ON THE INSTRUMENT, which is why `certified` reports the row and
  # leaves the value to be looked at. Here the step popularities interleave, so the constant
  # row inverts them: it scores well above the floor while every other respondent in the
  # block is error-free.
  base <- cert_spread()
  for (value in 2:4) {
    got <- cert_case(base, rho = 0, value = value)
    expect_true(got$keyed_constant, info = as.character(value))
    expect_true(got$certified, info = as.character(value))
    expect_gt(got$value, 0.1)
    expect_identical(max(got$others), 0)        # it is the sample's ONLY aberrant row
  }
})

test_that("certification stops firing when the constant row is read before keying", {
  # Mutation: read the constant-row test off the RAW responses instead of the keyed ones.
  # At an even keying split a midpoint straightliner is constant both ways, so the mutation
  # is invisible there -- it shows up on a row that is constant raw and two-valued keyed,
  # which is the row certification must NOT claim.
  base <- cert_layered()
  m <- rbind(base, rep(2L, 12L))
  items <- cert_items(0.5, 12L)
  expect_length(unique(m[nrow(m), ]), 1L)       # constant raw
  keyed <- apply_split_half_keying(m, check_items_personfit(items, 12L))
  expect_gt(length(unique(keyed[nrow(m), ])), 1L)
  out <- suppressWarnings(suppressMessages(
    cier_score(m, items, methods = "cier_gnormed")
  ))
  expect_false(out$certified[nrow(m), 1L])
})
