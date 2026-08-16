# The Monte-Carlo-null selector (selector id "mc_null"): the general rule the person-fit
# indices' private null cutoff became.
#
# Trust model: ref-mc-null-bootstrap.R writes the bagged tail quantile the slow, obvious
# way -- one resample at a time -- where the production kernel draws a chunk of resamples
# into one matrix. Under the same seed the two must agree at tolerance 0, which pins the
# draw ORDER the chunked path relies on. It never calls the production kernel. Same file
# shape as test-cutoff-conformal.R.
#
# The generator that feeds this selector on the person-fit indices stays with them, and is
# tested in test-cier-gnormed.R / test-cier-ht.R; what is tested here is the seam and the
# rule.

source(test_path("..", "reference", "ref-mc-null-bootstrap.R"))

mc_null_samples <- local({
  set.seed(20260803L)
  list(
    continuous = rnorm(400L),
    right_skewed = rexp(250L, rate = 3),
    # A discrete null with a heavy tie mass -- what a bounded index simulates.
    discrete = as.numeric(sample(1:8, 300L, replace = TRUE)),
    with_non_finite = c(rnorm(120L), NA, NaN, Inf, -Inf),
    # The pruned-null edge: one score left, which must still be resampled by index. The
    # value is >= 1 on purpose -- that is what makes sample()'s length-1 convenience
    # behaviour (draw from seq_len(x)) fire, so this cell fails on any implementation,
    # kernel or oracle, that resamples the vector instead of its indices.
    single = 3.5
  )
})

# ---- the kernel against the oracle ------------------------------------------

test_that("mc_null_threshold matches the oracle, both tails and several levels", {
  for (nm in names(mc_null_samples)) {
    nulls <- mc_null_samples[[nm]]
    for (direction in cier_flag_directions()) {
      for (alpha in c(0.01, 0.05, 0.20)) {
        got <- with_local_seed(11L, function() {
          mc_null_threshold(nulls, direction, alpha, breps = 200L)
        })
        want <- with_local_seed(11L, function() {
          ref_mc_null_threshold(nulls, direction, alpha, breps = 200L)
        })
        info <- paste(nm, direction, alpha)
        expect_identical(got$cutoff, want$value, info = info)
        expect_identical(got$status, want$status, info = info)
        expect_identical(got$diagnostics$m_null, want$m_null, info = info)
      }
    }
  }
})

test_that("only the finite null scores are cut against", {
  # NA / NaN / +-Inf are dropped before the resample, so a null carrying them gives the
  # same cutoff as the same null without them -- and reports the smaller count. A mutant
  # keeping Inf returns Inf as the upper cutoff and flags nobody.
  clean <- mc_null_samples$with_non_finite[is.finite(mc_null_samples$with_non_finite)]
  with_junk <- with_local_seed(2L, function() {
    mc_null_threshold(mc_null_samples$with_non_finite, "upper", 0.05, breps = 200L)
  })
  without <- with_local_seed(2L, function() {
    mc_null_threshold(clean, "upper", 0.05, breps = 200L)
  })
  expect_identical(with_junk$cutoff, without$cutoff)
  expect_identical(with_junk$diagnostics$m_null, length(clean))
})

test_that("the cutoff moves with the level, in the direction of the tail", {
  # alpha is a nominal tail mass on the NULL: a wider alpha moves the cut inward from
  # either end -- down on an upper tail, up on a lower one. Seed-fixed, so only alpha
  # differs. A mutant reading 1 - alpha on both tails inverts one of the two.
  nulls <- mc_null_samples$continuous
  cut <- function(direction, alpha) {
    with_local_seed(4L, function() {
      mc_null_threshold(nulls, direction, alpha, breps = 200L)$cutoff
    })
  }
  expect_gt(cut("upper", 0.01), cut("upper", 0.10))
  expect_lt(cut("lower", 0.01), cut("lower", 0.10))
  # And the two tails straddle the null: the upper cut sits above the lower one.
  expect_gt(cut("upper", 0.05), cut("lower", 0.05))
})

# ---- the bagging ------------------------------------------------------------

test_that("the bootstrap tail cutoff flips with the tail direction", {
  # On a fixed null vector the upper tail takes the 1 - alpha quantile, the lower tail
  # the alpha quantile. With alpha = 0.05 on 1..100 these straddle the distribution: the
  # upper cutoff sits near 95, the lower near 5.
  pfs <- as.numeric(1:100)
  up <- with_local_seed(3L, function() bootstrap_tail_cutoff(pfs, "upper", 0.05))
  lo <- with_local_seed(3L, function() bootstrap_tail_cutoff(pfs, "lower", 0.05))
  expect_gt(up, 80)
  expect_lt(lo, 20)
  expect_gt(up, lo)
})

test_that("bootstrap tail cutoff chunking preserves seeded output", {
  pfs <- as.numeric(1:100)
  unchunked <- with_local_seed(4L, function() {
    bootstrap_tail_cutoff(pfs, "upper", 0.05, breps = 101L,
                          chunk_cells = 1e6)
  })
  chunked <- with_local_seed(4L, function() {
    bootstrap_tail_cutoff(pfs, "upper", 0.05, breps = 101L,
                          chunk_cells = 300L)
  })
  expect_identical(chunked, unchunked)
})

# ---- abstention -------------------------------------------------------------

test_that("a null with no finite score abstains rather than cutting", {
  for (nulls in list(numeric(0L), c(NA_real_, NaN, Inf, -Inf))) {
    result <- mc_null_threshold(nulls, "upper", 0.05)
    expect_identical(result$status, "no_null")
    expect_identical(result$cutoff, NA_real_)
    expect_identical(result$diagnostics$m_null, 0L)
  }
})

test_that("the resolver turns that status into the package's typed abstention", {
  expect_warning(
    cutoff <- resolve_mc_null_cutoff(c(NA_real_, Inf), "upper", alpha = 0.05),
    class = "cier_warning_insufficient_items"
  )
  expect_identical(cutoff$cutoff, NA_real_)
  cond <- tryCatch(resolve_mc_null_cutoff(numeric(0L), "upper", alpha = 0.05),
                   cier_warning_insufficient_items = function(w) w)
  expect_identical(cond$data$status, "no_null")
  expect_identical(cond$data$n_used, 0L)
  expect_identical(cond$data$n_required, 1L)
  # An NA cutoff evaluates nobody, so every flag is NA -- never FALSE.
  expect_identical(apply_flag(c(1, 2, 3), NA_real_, "upper"), rep(NA, 3L))
})

test_that("the status is in the declared vocabulary and on the registry row", {
  expect_true("no_null" %in% cier_cutoff_statuses())
  row <- cier_cutoff_spec_row("mc_null")
  expect_true("no_null" %in% split_registry_field(row$abstains))
  # The null is the INDEX's to simulate, so the selector cuts from a reference sample the
  # index generates -- the registry validator turns that input kind into "no value-only
  # resolver", so the spec resolves through the owning index's bridge.
  expect_identical(row$input, "calibration")
  expect_identical(row$rate_arg, "alpha")
})

# ---- the seam with the person-fit generator ---------------------------------

test_that("the person-fit bridge is the generator plus this selector, exactly", {
  # The refactor's contract: personfit_null_cutoff() draws and scores a null, then hands
  # it to the general selector. Composing the two halves by hand under the same seed must
  # reproduce the bridge bit-for-bit -- if it does not, the person-fit indices are no
  # longer cutting with the registered rule.
  m <- poly_matrix(n = 60L, p = 12L, seed = 5L)
  z <- m - min(m)
  storage.mode(z) <- "integer"
  for (cfg in list(list(score = function(null) gnormed_scores(null, 5L),
                        tail = "upper", perfect = "allowed"),
                   list(score = function(null) ht_scores(null),
                        tail = "lower", perfect = "excluded"))) {
    bridged <- with_local_seed(13L, function() {
      personfit_null_cutoff(z, 5L, cfg$score, tail = cfg$tail, perfect = cfg$perfect,
                            level = 0.05)
    })
    composed <- with_local_seed(13L, function() {
      nulls <- personfit_null_scores(z, 5L, cfg$score, perfect = cfg$perfect)
      mc_null_threshold(nulls, cfg$tail, alpha = 0.05)$cutoff
    })
    expect_identical(bridged, composed, info = cfg$tail)
    expect_true(is.finite(bridged))
  }
})

test_that("a degenerate null is the index's abstention, not the selector's", {
  # Perfect-vector exclusion can empty the null (every item pinned to one category), and
  # that is a fact about the SAMPLE the null was fitted to. The generator signals it with
  # NULL and stays silent, so the index names it in its own vocabulary
  # (warn_ht_abstention's `degenerate_null`) and the selector's generic `no_null` warning
  # is never also emitted for the same cause.
  z <- matrix(2L, 100L, 2L)
  nulls <- with_local_seed(1L, function() {
    personfit_null_scores(z, ncat = 5L, score = function(null) ht_scores(null),
                          perfect = "excluded")
  })
  expect_null(nulls)
  expect_no_warning(
    cut <- with_local_seed(1L, function() {
      personfit_null_cutoff(z, ncat = 5L, score = function(null) ht_scores(null),
                            tail = "lower", perfect = "excluded", level = 0.05)
    })
  )
  expect_identical(cut, NA_real_)
})
