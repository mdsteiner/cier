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

# ---- reachability through the public verbs -----------------------------------

mcn_fixture <- function(null_reps = 0L, n = 200L, p = 20L) {
  items <- data.frame(scale = rep(c("A", "B", "C", "D"), each = p / 4L),
                      reverse_keyed = rep(c(FALSE, FALSE, FALSE, TRUE), length.out = p),
                      max = 5L, stringsAsFactors = FALSE)
  responses <- withr::with_seed(11L, matrix(sample.int(5L, n * p, TRUE), n, p))
  control <- if (null_reps > 0L) {
    list(cier_gnormed = list(null_reps = null_reps),
         cier_ht = list(null_reps = null_reps))
  } else {
    list()
  }
  suppressWarnings(suppressMessages(
    cier_score(responses, items, methods = c("cier_gnormed", "cier_ht"),
               seed = 1L, control = control)
  ))
}

test_that("mc_null is refused with an actionable reason when no null was asked for", {
  # The refusal is the whole reachability contract: this selector needs a reference sample
  # only the owning index can simulate, so a record scored without one cannot be cut with it
  # -- and saying only "unavailable" would leave the caller with nothing to do about it.
  scores <- mcn_fixture()
  expect_null(scores$diagnostics$cier_gnormed$null_scores)
  resolved <- suppressWarnings(cier_find_cutoff(scores))
  expect_identical(sum(resolved$cutoffs$selector == "mc_null"), 0L)
  refused <- resolved$refusals[resolved$refusals$selector == "mc_null", ]
  expect_identical(nrow(refused), 2L)                   # one per person-fit column
  expect_match(refused$reason[[1L]], "null_reps", fixed = TRUE)
  # A REFUSAL, not an abstention: no row claims to have looked and declined.
  expect_false("mc_null" %in% resolved$cutoffs$selector)
})

test_that("asking for a null makes mc_null resolve for both person-fit indices", {
  scores <- mcn_fixture(null_reps = 300L)
  expect_length(scores$diagnostics$cier_gnormed$null_scores, 300L)
  resolved <- suppressWarnings(cier_find_cutoff(scores, method = "mc_null", seed = 99L))
  rows <- resolved$cutoffs
  expect_setequal(rows$column, c("cier_gnormed", "cier_ht"))
  expect_true(all(rows$status == "ok"))
  expect_false(anyNA(rows$cutoff))
  # Each cuts the tail its own index registers, not one shared direction.
  expect_identical(rows$direction[rows$column == "cier_gnormed"], "upper")
  expect_identical(rows$direction[rows$column == "cier_ht"], "lower")
  # Its level is a calibrated alpha, and the promise says so rather than calling it a budget.
  expect_identical(unique(rows$rate_arg), "alpha")
  expect_match(rows$promises[[1L]], "CALIBRATED LEVEL", fixed = TRUE)
  expect_false(any(grepl("review budget", rows$promises, fixed = TRUE)))
  # And the flags follow from it like any other cut.
  flags <- suppressWarnings(cier_flag(scores, resolved, selector = "mc_null", kappa = 1L))
  expect_s3_class(flags, "cier_flags")
})

test_that("the mc_null cutoff is seeded in the cutting layer, per column", {
  scores <- mcn_fixture(null_reps = 300L)
  cut <- function(seed) {
    suppressWarnings(cier_find_cutoff(scores, method = "mc_null", seed = seed))$cutoffs
  }
  first <- cut(7L)
  expect_identical(cut(7L)$cutoff, first$cutoff)
  # The bagged quantile is a genuine resample, so a different seed moves it -- which is why
  # the layer needs a seed at all.
  expect_false(identical(cut(8L)$cutoff, first$cutoff))
  # Unseeded it still resolves, and it moves: stated rather than silently reproducible.
  expect_false(identical(cut(NULL)$cutoff, cut(NULL)$cutoff))
  # ONE COLUMN'S CUTOFF DOES NOT DEPEND ON WHICH OTHERS WERE ASKED FOR.
  #
  # ASSERTED ON THE SECOND COLUMN, WHICH IS THE ONLY ONE THAT CAN FAIL. Dropping a column
  # shifts every LATER column's position, so a check on cier_gnormed -- column 1 in the
  # paired call and column 1 alone -- passes under a positional key and proves nothing. That
  # is how an index-keyed substream survived its own test: cier_ht moved from -0.0308 to
  # -0.0299 when cier_gnormed was dropped, while the gnormed check stayed green.
  ht_alone <- suppressWarnings(suppressMessages(
    cier_score(withr::with_seed(11L, matrix(sample.int(5L, 200L * 20L, TRUE), 200L, 20L)),
               data.frame(scale = rep(c("A", "B", "C", "D"), each = 5L),
                          reverse_keyed = rep(c(FALSE, FALSE, FALSE, TRUE), 5L),
                          max = 5L, stringsAsFactors = FALSE),
               methods = "cier_ht", seed = 1L,
               control = list(cier_ht = list(null_reps = 300L)))
  ))
  solo <- suppressWarnings(cier_find_cutoff(ht_alone, method = "mc_null", seed = 7L))
  expect_equal(solo$cutoffs$cutoff, first$cutoff[first$column == "cier_ht"])
})

test_that("the null travels as data, and the score record still carries no cutoff", {
  # The record gains a reference DISTRIBUTION, never a threshold: the same null answers at
  # any alpha the caller later names, and nothing in the record pre-empts that choice.
  scores <- mcn_fixture(null_reps = 300L)
  expect_true(is.numeric(scores$diagnostics$cier_gnormed$null_scores))
  expect_false(any(grepl("cutoff", names(scores), fixed = TRUE)))
  expect_false(any(grepl("cutoff", names(scores$diagnostics$cier_gnormed), fixed = TRUE)))
  loose <- suppressWarnings(
    cier_find_cutoff(scores, method = "mc_null", alpha = 0.2, seed = 5L)
  )$cutoffs
  tight <- suppressWarnings(
    cier_find_cutoff(scores, method = "mc_null", alpha = 0.01, seed = 5L)
  )$cutoffs
  # A looser alpha cuts further in and flags more, from one simulation.
  g <- function(rows) rows$n_flagged[rows$column == "cier_gnormed"]
  expect_gt(g(loose), g(tight))
})
