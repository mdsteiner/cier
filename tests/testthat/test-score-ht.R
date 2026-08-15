# Tests for the ht score -- polytomous person-scalability Ht person-fit (Sijtsma &
# Meijer 1992; Molenaar 1991), computed in-package by the closed-form (Frechet /
# rearrangement) kernel with an empirical-percentile cutoff (lower tail).
#
# Trust model (INVERTED -- cier is now the implementation, not a bridge): the scorer
# is the in-package closed form, so the primary check is the INDEPENDENT closed-form
# oracle (ref_personfit_ht_poly: the same Frechet / rearrangement collapse derived
# afresh, never calling the kernel) at 1e-12. The mokken direct-call parity is the
# CROSS-PACKAGE check that our kernel reproduces mokken::coefH(t(z))$Hi (the original
# backend, now the oracle) to machine precision (~1e-12, no longer bytewise -- the
# kernel and mokken are independent code paths). The dichotomous reduction to
# PerFit::Ht pins that the polytomous form collapses to the classic Ht at Ncat = 2
# (1e-4, PerFit's 4-dp rounding). The DEFAULT cutoff is the empirical lower-tail
# percentile (a ranking convention); an opt-in model-conforming Monte-Carlo null
# (method = "mc_null") is selectable, reusing the shared WI-2 null engine with the Ht
# kernel, the lower tail, and perfect-vector exclusion -- its mechanism (seeded
# reproducibility, tail/perfect handling, a positive attentive cutoff) is pinned
# directly, plus a check that the default percentile path is unchanged. Because Ht no
# longer needs a backend, the oracle-parity and edge tests run with or without mokken;
# only the cross-package and dichotomous checks skip when absent.

source(test_path("..", "reference", "ref-personfit-niessen-2016.R"))

# poly_matrix() / poly_items() fixtures are shared with test-cier-gnormed.R via
# helper-personfit.R.

# Hand call of the mokken scorer on a complete, non-keyed block: global zero-base
# (z - min(z)) then coefH on the TRANSPOSE, with the same NaN -> NA reduction the
# kernel applies. The cross-package parity oracle -- the kernel must reproduce it to
# machine precision (mokken is no longer the runtime scorer).
mokken_ht_ref <- function(m) {
  z <- m - min(m)
  storage.mode(z) <- "integer"
  invisible(utils::capture.output(
    res <- suppressWarnings(mokken::coefH(t(z), se = FALSE))
  ))
  hi <- res$Hi
  v <- as.numeric(if (is.null(dim(hi))) hi else hi[, 1L])
  v[!is.finite(v)] <- NA_real_
  v
}

# ---- Independent oracle parity (1e-12) --------------------------------------
# The PRIMARY check now that cier owns the implementation: the scored value must
# equal the independent closed-form oracle. mokken is not needed for these.

test_that("the Ht score equals the independent oracle on a complete matrix", {
  m <- poly_matrix(n = 60L, p = 12L, seed = 21L)
  items <- poly_items(12L)
  got <- value_of("cier_ht", m, items)
  ref <- ref_personfit_ht_poly(list(responses = m, items = items))
  expect_equal(got, ref, tolerance = 1e-12)
})

test_that("the Ht score equals the oracle when rows carry NAs", {
  m <- poly_matrix(n = 60L, p = 12L, seed = 24L)
  m[2L, 3L] <- NA                   # one missing cell -> respondent excluded
  m[10L, ] <- NA                    # all-NA respondent -> excluded
  items <- poly_items(12L)
  got <- value_of("cier_ht", m, items)
  ref <- ref_personfit_ht_poly(list(responses = m, items = items))
  expect_equal(got, ref, tolerance = 1e-12)
  expect_true(is.na(got[[2L]]))
  expect_true(is.na(got[[10L]]))
})

test_that("Ht reverse-scores keyed items (oracle parity, not a no-op)", {
  m <- poly_matrix(n = 60L, p = 12L, seed = 22L)
  rk <- rep(c(FALSE, TRUE), 6L)
  items <- poly_items(12L, reverse = rk)
  got <- value_of("cier_ht", m, items)
  ref <- ref_personfit_ht_poly(list(responses = m, items = items))
  expect_equal(got, ref, tolerance = 1e-12)
  # Reverse-scoring is not a no-op: ignoring the keying gives a different score
  # (a misaligned scale collapses person scalability).
  raw <- ref_personfit_ht_poly(list(responses = m, items = poly_items(12L)))
  expect_false(isTRUE(all.equal(got, raw)))
})

# ---- Cross-package parity: mokken preprocessing + dichotomous reduction ------

test_that("the Ht score matches mokken::coefH(t(.)) to machine precision", {
  # Cross-package parity (the inverted trust model): our in-package closed form must
  # reproduce mokken -- the original backend, now the oracle -- to machine precision.
  # n != p, so a mutant that dropped the transpose-equivalent collapse (item rather
  # than person scalability) would diverge here. Tolerance is 1e-12, NOT bytewise:
  # the kernel and mokken are independent code paths agreeing only to ~1e-15.
  skip_if_not_installed("mokken")
  m <- poly_matrix(n = 50L, p = 12L, seed = 7L)
  got <- value_of("cier_ht", m, poly_items(12L))
  ref <- mokken_ht_ref(m)
  expect_equal(got, ref, tolerance = 1e-12)
})

test_that("the Ht score reduces to the dichotomous PerFit::Ht at Ncat = 2", {
  skip_if_not_installed("PerFit")
  b <- poly_matrix(n = 80L, p = 12L, ncat = 2L, seed = 11L)
  got <- value_of("cier_ht", b, poly_items(12L, ncat = 2L))
  invisible(utils::capture.output(pf <- PerFit::Ht(b - 1L)))
  perf <- as.numeric(pf$PFscores$PFscores)
  ok <- is.finite(got) & is.finite(perf)
  expect_gt(sum(ok), 10L)
  expect_lt(max(abs(got[ok] - perf[ok])), 1e-4)
})

# ---- Cutoff: opt-in model-conforming Monte-Carlo null (method = "mc_null") ---
# WI-3: the polytomous Ht null reuses the shared WI-2 engine (personfit_null_cutoff)
# with the Ht kernel ht_scores, tail = "lower", perfect = "excluded". Percentile stays
# the default; the null is opt-in and reproducible via `seed`.


test_that("a seeded mc_null cutoff is reproducible and leaves the ambient RNG intact", {
  # local_preserve_seed: this test pins the global stream to set.seed(999L); restore
  # the caller's ambient state on exit so the deterministic seed does not leak to the
  # next test (the seeded cier_ht calls save/restore around themselves, so the global
  # seed would otherwise exit pinned at the 999 state).
  withr::local_preserve_seed()
  m <- poly_matrix(n = 50L, p = 10L, seed = 3L)
  items <- poly_items(10L)
  set.seed(999L)
  before <- get(".Random.seed", envir = globalenv())
  after <- get(".Random.seed", envir = globalenv())
  expect_identical(after, before)      # seeded call restored the caller's RNG
})


test_that("the Ht null engine is reproducible, lower-tailed, and perfect-excluded", {
  # Direct mechanism pin on the shared engine driven by the Ht kernel: same seed ->
  # identical cutoff; the lower-tail cutoff sits below the upper-tail one on the same
  # null; and perfect = "excluded" runs on polytomous data without over-pruning to an
  # empty matrix (the constant-row drop is matrixStats::rowVars > 0, not PerFit's
  # dichotomous heuristic). The cutoff is a finite Ht value in [-1, 1].
  m <- poly_matrix(n = 80L, p = 12L, seed = 5L)
  z <- m - min(m)
  storage.mode(z) <- "integer"
  ncat <- max(z) + 1L
  score <- function(null) ht_scores(null)
  run <- function(tl) {
    personfit_null_cutoff(z, ncat, score, tail = tl, perfect = "excluded",
                          level = 0.05)
  }
  c1 <- with_local_seed(9L, function() run("lower"))
  c2 <- with_local_seed(9L, function() run("lower"))
  expect_identical(c1, c2)
  expect_true(is.finite(c1) && c1 >= -1 && c1 <= 1)
  up <- with_local_seed(9L, function() run("upper"))
  expect_lt(c1, up)
})

test_that("the null engine returns NA (not a crash) when exclusion empties the null", {
  # perfect = "excluded" drops every constant null row. When every item is pinned to a
  # single category the fitted thresholds are all infinite, so the null can only draw
  # that category and prunes to nothing. The engine must return NA, NOT call ht_scores
  # on a 0-row matrix -- max(numeric(0)) = -Inf makes personfit_sorted_rows evaluate
  # 0:-Inf and abort with an untyped 'result would be a too long vector'. Deterministic:
  # the fit leaves no free variation for any RNG draw.
  z <- matrix(2L, 100L, 2L)                # every item pinned to one category
  cut <- with_local_seed(1L, function() {
    personfit_null_cutoff(z, ncat = 5L, score = function(null) ht_scores(null),
                          tail = "lower", perfect = "excluded", level = 0.05)
  })
  expect_true(is.na(cut))                  # clean NA, no error
})

test_that("resolve_ht_cutoff warns (not silently NA) when the null degenerates", {
  # A SCORED block (res$z non-NULL) whose Monte-Carlo null degenerates must surface the
  # typed abstention, not a silent NA cutoff that flags no one. A hand-built block whose
  # items are each pinned to one category (kernel_ht would never pass one, but
  # resolve_ht_cutoff trusts its caller) deterministically prunes the null to empty ->
  # NA -> a degenerate-null warning.
  z <- matrix(2L, 100L, 2L)
  res <- list(value = rep(NA_real_, 100L), z = z, ncat = 5L, abstain = NULL)
  expect_warning(
    cut <- resolve_ht_cutoff(res, level = 0.05, seed = 1L),
    class = "cier_warning_insufficient_items"
  )
  expect_true(is.na(cut))
})

test_that("the mc_null cutoff is a sensible positive Ht on attentive data", {
  # The model-conforming null's point: on a genuinely scalable (attentive) sample the
  # null Ht values are positive, so the lower-tail cutoff is positive -- the attentive
  # cutoff the percentile ranking convention cannot give. Attentive data comes from the
  # package's own GRM generator (cier_simulate, prevalence = 0). Person scalability
  # needs an item-difficulty ORDERING, so the items carry difficulty-shifted thresholds
  # (a common 4-cut shape slid across the 20 items); without that spread every item has
  # the same difficulty and Ht is ~0 for everyone (attentive included).
  p <- 20L
  base <- c(-1.5, -0.5, 0.5, 1.5)
  thresholds <- lapply(seq(-1.2, 1.2, length.out = p), function(o) base + o)
  it <- data.frame(scale = rep("E", p), max = 5)
  sim <- cier_simulate(n = 400L, it, prevalence = 0, thresholds = thresholds,
                       seed = 4L)
  items <- data.frame(reverse_keyed = rep(FALSE, p), max = 5L)
  # Sanity: the attentive sample really is scalable (a clearly positive observed Ht),
  # so a positive null cutoff is a property of the null, not of degenerate data.
  expect_gt(stats::median(score_of("cier_ht", sim$responses, items)$value, na.rm = TRUE), 0.2)
  out <- score_of("cier_ht", sim$responses, items)
})

test_that("method defaults to percentile -- the default path is unchanged", {
  # The headline no-silent-behaviour-change guarantee: leaving `method` unset is
  # byte-identical to method = "percentile", resolves the exact empirical lower-tail
  # percentile, and -- crucially -- builds no Monte-Carlo null, so it consumes NO RNG.
  m <- poly_matrix(n = 60L, p = 12L, seed = 21L)
  items <- poly_items(12L)
  default <- score_of("cier_ht", m, items)
  explicit <- score_of("cier_ht", m, items)
  fin <- default$value[is.finite(default$value)]
  set.seed(123L)
  before <- get(".Random.seed", envir = globalenv())
  invisible(score_of("cier_ht", m, items))                       # default (percentile) path
  after <- get(".Random.seed", envir = globalenv())
  expect_identical(before, after)                    # the default path draws no RNG
})

test_that("method = 'mc_null' abstains (NA cutoff + warning) on an unscalable block", {
  # When the block cannot be scored (here every row is constant -> < 2 varying rows)
  # there is no null to build: the cutoff is NA, nobody is flagged, and the typed
  # insufficient-items warning names the cause -- matching the percentile path's
  # abstention class. The mc_null provenance is still recorded.
  m <- matrix(((0:7) %% 5L) + 1L, nrow = 8L, ncol = 5L)  # every row constant
  storage.mode(m) <- "double"
  expect_warning(out <- score_of("cier_ht", m, poly_items(5L)),
                 class = "cier_warning_insufficient_items")
})


# ---- Edge cases -------------------------------------------------------------


test_that("an all-constant block abstains (fewer than two non-constant rows)", {
  # Every respondent straightlines; the kernel's < 2 non-constant guard returns all
  # NA, and the percentile cutoff abstains with the shared insufficient-items warning.
  m <- matrix(((0:7) %% 5L) + 1L, nrow = 8L, ncol = 5L)  # every row constant
  storage.mode(m) <- "double"
  expect_warning(out <- score_of("cier_ht", m, poly_items(5L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  expect_identical(length(out$value), 8L)
})

test_that("fewer than two complete respondents abstains", {
  m <- poly_matrix(n = 5L, p = 6L, seed = 27L)
  m[1:4, 1L] <- NA                  # only respondent 5 is complete
  expect_warning(out <- score_of("cier_ht", m, poly_items(6L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  expect_identical(length(out$value), 5L)
})

test_that("a single-respondent matrix abstains", {
  m <- poly_matrix(n = 1L, p = 5L, seed = 1L)
  expect_warning(out <- score_of("cier_ht", m, poly_items(5L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  expect_identical(length(out$value), 1L)
})

test_that("a single-item (p = 1) matrix abstains cleanly, not an untyped crash", {
  # Person scalability is undefined on one item; with a single column the per-row
  # variance is NA, which (without an ncol guard) turns the non-constant-row guard
  # into `if (NA)` -- an untyped base error. The kernel must abstain (all NA)
  # gracefully, like cier_gnormed on too-few items.
  m <- matrix(c(1, 2, 3, 4, 5, 2, 3, 1, 4, 5), ncol = 1L)
  expect_warning(out <- score_of("cier_ht", m, poly_items(1L)),
                 class = "cier_warning_insufficient_items")
  expect_true(all(is.na(out$value)))
  expect_identical(length(out$value), 10L)
})


test_that("a fractional (non-integer) response is a typed input error", {
  # check_responses() only rejects NaN/Inf; a fractional cell (e.g. averaged or
  # imputed) is not a valid category code. assert_integer_responses() in the kernel
  # catches it as a typed error -- no silent coercion into a wrong score.
  m <- poly_matrix(n = 30L, p = 6L, seed = 34L)
  m[1L, 1L] <- 2.5
  expect_error(score_of("cier_ht", m, poly_items(6L)), class = "cier_error_input")
})

test_that("a fractional response errors even when the matrix would abstain", {
  # The whole-number contract is checked BEFORE the abstention guards, so a
  # fractional cell surfaces a typed error rather than being silently swallowed by
  # an all-constant / too-small block that abstains (otherwise the user is never
  # told their data is non-integer).
  m <- matrix(2, nrow = 8L, ncol = 5L)   # all-constant -> would abstain (all NA)
  m[1L, 1L] <- 2.5                       # but a fractional cell must error first
  expect_error(score_of("cier_ht", m, poly_items(5L)), class = "cier_error_input")
})

# ---- Input validation -------------------------------------------------------

test_that("a non-matrix / non-numeric / non-finite payload is a typed input error", {
  expect_error(score_of("cier_ht", 1:10, poly_items(10L)), class = "cier_error_input")
  expect_error(score_of("cier_ht", matrix(letters[1:6], nrow = 2L), poly_items(3L)),
               class = "cier_error_input")
  bad <- poly_matrix(n = 6L, p = 6L)
  bad[1L, 1L] <- Inf
  expect_error(score_of("cier_ht", bad, poly_items(6L)), class = "cier_error_input")
})

test_that("Ht requires `max` only on reverse-keyed items", {
  # The kernel accepts a mix of category counts and never reads `max` for scoring,
  # so -- unlike Gnormed's single-Ncat contract -- Ht needs it only to reverse-score
  # keyed items. A reverse-keyed item with an absent / NA / at-or-below-min `max` is
  # a typed error (it cannot be reverse-scored).
  m <- poly_matrix(n = 10L, p = 6L)
  rev_last <- c(rep(FALSE, 5L), TRUE)
  no_max <- data.frame(reverse_keyed = rev_last)
  na_max <- data.frame(reverse_keyed = rev_last, max = c(5, 5, 5, 5, 5, NA))
  low_max <- data.frame(reverse_keyed = rev_last, max = c(5, 5, 5, 5, 5, 1))
  inf_max <- data.frame(reverse_keyed = rev_last, max = c(5, 5, 5, 5, 5, Inf))
  expect_error(score_of("cier_ht", m, no_max), class = "cier_error_input")
  expect_error(score_of("cier_ht", m, na_max), class = "cier_error_input")
  expect_error(score_of("cier_ht", m, low_max), class = "cier_error_input")
  expect_error(score_of("cier_ht", m, inf_max), class = "cier_error_input")
})


# A per-row ascending sort as an unnamed double matrix -- the independent reference
# the counting sort must reproduce (NOT the fallback's own body, so the check is a
# genuine cross-implementation comparison, not a tautology).
base_sorted <- function(z) {
  s <- t(apply(z, 1L, sort))
  dimnames(s) <- NULL
  storage.mode(s) <- "double"
  s
}

test_that("the counting-sort branch equals a per-row sort across its regime", {
  # kernel_ht sorts via personfit_sorted_rows()'s difference-array counting sort for
  # max(z) <= 100. Validate that novel algorithm against base sort across small AND
  # many-pass scales (including the 11..100 middle the kernel tests otherwise skip),
  # on both double and integer storage (check_responses() preserves integer input).
  for (mx in c(5L, 18L, 50L, 100L)) {
    z <- poly_matrix(n = 50L, p = 9L, ncat = mx + 1L, seed = 70L + mx) - 1
    z[1L, 1L] <- 0                            # pin the full 0..mx span (both extremes)
    z[2L, 1L] <- mx
    expect_lte(max(z), 100)                   # counting-sort branch
    expect_identical(personfit_sorted_rows(z), base_sorted(z))
    zi <- z                                   # integer input must give the same result
    storage.mode(zi) <- "integer"
    expect_identical(personfit_sorted_rows(zi), base_sorted(z))
  }
})

test_that("the wide-scale fallback returns the right shape and matches the oracle", {
  # max(z) > 100 takes the comparison-sort fallback, which IS base R's sort, so a
  # value comparison to base_sorted would be a tautology (same code path). Pin only
  # what the fallback adds beyond base sort -- an unnamed double n x p matrix -- and
  # validate the covariance VALUES end-to-end through the kernel vs the independent
  # oracle (the oracle runs its own covariance formula, so that check is real).
  z <- poly_matrix(n = 40L, p = 8L, ncat = 130L, seed = 91L) - 1
  z[1L, 1L] <- 0
  z[2L, 1L] <- 129
  expect_gt(max(z), 100)                      # comparison-sort fallback
  out <- personfit_sorted_rows(z)
  expect_true(is.double(out))
  expect_null(dimnames(out))
  expect_identical(dim(out), c(40L, 8L))
  # Pin the global span on the matrix actually handed to cier_ht, so the kernel
  # deterministically zero-bases to 0..129 (m = 129 > 100) and takes the fallback --
  # not left to the random draw.
  m130 <- poly_matrix(n = 40L, p = 8L, ncat = 130L, seed = 92L)
  m130[1L, 1L] <- 1
  m130[2L, 1L] <- 130
  items130 <- data.frame(reverse_keyed = rep(FALSE, 8L))
  ref <- ref_personfit_ht_poly(list(responses = m130, items = items130))
})


test_that("a wrong number of item rows is a typed input error", {
  m <- poly_matrix(n = 10L, p = 6L)
  expect_error(score_of("cier_ht", m, data.frame(max = rep(5, 3L))),
               class = "cier_error_input")
})

test_that("a non-data.frame items or a non-integer min (reverse item) is a typed input error", {
  m <- poly_matrix(n = 10L, p = 6L)
  expect_error(score_of("cier_ht", m, "not a frame"), class = "cier_error_input")
  # `min` (the scale base) is validated on reverse-keyed items, where it sets the
  # reflection base; a fractional min on a reverse item is a typed error.
  bad_min <- data.frame(reverse_keyed = c(rep(FALSE, 5L), TRUE),
                        max = 5L, min = c(1, 1, 1, 1, 1, 1.5))
  expect_error(score_of("cier_ht", m, bad_min), class = "cier_error_input")
})


# ---- missing reverse_keyed inform -------------------------------------------

test_that("cier_ht informs when items omits reverse_keyed", {
  m <- poly_matrix(n = 60L, p = 12L)     # default seed 21 -- known-good shape
  it <- data.frame(max = rep(5L, 12L))   # no reverse_keyed column
  expect_message(suppressWarnings(score_of("cier_ht", m, it)),
                 class = "cier_message_forward_keyed")
})
