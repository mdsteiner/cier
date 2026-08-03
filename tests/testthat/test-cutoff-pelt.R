# The PELT changepoint cut (Killick, Fearnhead & Eckley 2012), selector id "pelt".
#
# Trust model, two layers. ref-pelt-killick-2012.R solves the paper's own objective by
# unpruned optimal partitioning, calling nothing from the changepoint package. Under
# "SIC" / "BIC" the pruned search is exact, so the two must agree EXACTLY and the test says
# so. Under the default "MBIC" they need not: the segment-length term breaks PELT's pruning
# inequality, so the check there is the inequality that survives -- the engine can never
# score better than the exact optimum on its own objective. Same file shape as
# test-cutoff-max-gap.R.

source(test_path("..", "reference", "ref-pelt-killick-2012.R"))

pelt_samples <- function(n_bulk = 150L, n_tail = 15L, shift = 3.5) {
  list(two_group = c(stats::rnorm(n_bulk), stats::rnorm(n_tail, shift)),
       skewed = stats::rlnorm(n_bulk + n_tail),
       plain = stats::rnorm(n_bulk + n_tail))
}

# ---- the kernel against the oracle -----------------------------------------

test_that("pelt_break is the exact segmentation where PELT is exact", {
  skip_if_not_installed("changepoint")
  set.seed(20260803L)
  for (i in seq_len(8L)) {
    samples <- pelt_samples()
    for (nm in names(samples)) {
      for (direction in cier_flag_directions()) {
        got <- pelt_break(samples[[nm]], direction, penalty = "SIC")
        want <- ref_pelt_cutoff(samples[[nm]], direction, penalty = "SIC")
        info <- paste(i, nm, direction)
        expect_identical(got$status, want$status, info = info)
        expect_identical(got$cutoff, want$value, info = info)
      }
    }
  }
})

test_that("every offered penalty actually runs, and SIC and BIC are one penalty", {
  # The vocabulary is a promise about what the engine accepts, so each entry has to reach
  # it: a spec-construction check alone would ship a penalty name cpt.mean rejects.
  skip_if_not_installed("changepoint")
  set.seed(3L)
  x <- c(stats::rnorm(200L), stats::rnorm(20L, 4))
  for (penalty in cier_cutoff_penalties()) {
    got <- pelt_break(x, penalty = penalty)
    expect_identical(got$status, "ok", info = penalty)
    expect_identical(got$diagnostics$penalty, penalty, info = penalty)
    # Each is exact against the oracle's reading of the same criterion, except MBIC --
    # whose pruning is a heuristic and is checked by inequality in its own test above.
    if (!identical(penalty, "MBIC")) {
      expect_identical(got$cutoff, ref_pelt_cutoff(x, penalty = penalty)$value,
                       info = penalty)
    }
  }
  expect_identical(pelt_break(x, penalty = "SIC")$cutoff,
                   pelt_break(x, penalty = "BIC")$cutoff)
})

test_that("the pruned MBIC search never beats the exact optimum on its own objective", {
  # The documented finding: MBIC's log(segment length) term breaks PELT's pruning
  # inequality, so the search is a heuristic under it. What must still hold is the
  # direction -- a pruned search cannot find something the exhaustive one missed.
  skip_if_not_installed("changepoint")
  set.seed(20260805L)
  worse <- 0L
  for (i in seq_len(10L)) {
    x <- sort(c(stats::rnorm(200L), stats::rnorm(20L, 4)))
    n <- length(x)
    z <- (x - mean(x)) / stats::sd(x)
    rule <- ref_pelt_penalty("MBIC", n)
    exact <- ref_pelt_partition(z, rule$beta, minseglen = 5L, mbic = TRUE)
    engine <- changepoint::cpts(
      changepoint::cpt.mean(z, method = "PELT", penalty = "MBIC", minseglen = 5L)
    )
    engine_obj <- ref_pelt_objective(z, engine, rule$beta, TRUE)
    exact_obj <- ref_pelt_objective(z, exact$cpts, rule$beta, TRUE)
    expect_gte(engine_obj, exact_obj - 1e-8, label = paste("sample", i))
    if (engine_obj > exact_obj + 1e-8) worse <- worse + 1L
  }
  # ... and it really does fall short sometimes, so the inequality above is not vacuous
  # and the exactness claim is reserved for SIC on purpose.
  expect_gt(worse, 0L)
})

# ---- scale equivariance, the reason cier standardises -----------------------

test_that("the cut is equivariant under rescaling, which the raw engine is not", {
  skip_if_not_installed("changepoint")
  set.seed(4L)
  x <- c(stats::rnorm(300L), stats::rnorm(30L, 4))
  base <- pelt_break(x)$cutoff
  for (k in c(0.01, 5, 100, 1000)) {
    expect_equal(pelt_break(k * x)$cutoff, k * base, info = paste("x", k))
  }
  # Shifting moves the cut by the shift and nothing else.
  expect_equal(pelt_break(x + 500)$cutoff, base + 500)
  # The raw engine is not equivariant, which is what the standardisation is for: the same
  # sorted scores segment differently at a different scale.
  sorted <- sort(x)
  raw <- function(k) {
    length(changepoint::cpts(
      changepoint::cpt.mean(k * sorted, method = "PELT", penalty = "MBIC",
                            minseglen = 5L)
    ))
  }
  expect_false(identical(raw(1), raw(100)))
})

test_that("the cut is an observed score on the walked curve", {
  skip_if_not_installed("changepoint")
  set.seed(5L)
  x <- c(stats::rnorm(300L), stats::rnorm(30L, 4))
  for (grid in cier_cutoff_grids()) {
    got <- pelt_break(x, grid = grid, n_grid = 60L)
    expect_true(got$cutoff %in% x, info = grid)
  }
})

# ---- direction and the grid -------------------------------------------------

test_that("upper takes the last shift and lower the first", {
  skip_if_not_installed("changepoint")
  set.seed(6L)
  x <- c(stats::rnorm(40L, -4), stats::rnorm(200L), stats::rnorm(40L, 4))
  up <- pelt_break(x, "upper")
  down <- pelt_break(x, "lower")
  expect_gt(up$cutoff, stats::median(x))
  expect_lt(down$cutoff, stats::median(x))
  expect_gt(up$diagnostics$cpt, down$diagnostics$cpt)
  expect_identical(up$diagnostics$n_cpts, down$diagnostics$n_cpts)
})

test_that("the grid decides which curve is segmented, and is recorded", {
  skip_if_not_installed("changepoint")
  set.seed(7L)
  x <- c(stats::rnorm(400L), stats::rnorm(40L, 4))
  all_scores <- pelt_break(x, grid = "all")
  thinned <- pelt_break(x, grid = "thin", n_grid = 40L)
  expect_identical(all_scores$diagnostics$grid, "all")
  expect_identical(all_scores$diagnostics$n_grid, 440L)
  expect_identical(thinned$diagnostics$n_grid, 40L)
  expect_false(identical(all_scores$cutoff, thinned$cutoff))
})

# ---- the abstentions --------------------------------------------------------

test_that("pelt_break abstains on every documented cause", {
  skip_if_not_installed("changepoint")
  expect_identical(pelt_break(as.numeric(1:9))$status, "too_few_scores")
  # The floor is 2 * minseglen and not a constant, so the same nine scores clear it at a
  # shorter minimum segment.
  expect_false(identical(pelt_break(as.numeric(1:9), minseglen = 3L)$status,
                         "too_few_scores"))
  expect_identical(pelt_break(rep(3, 40L))$status, "constant_scores")
  expect_identical(pelt_break(rep(c(1, 2, 3), each = 20L), grid = "unique")$status,
                   "too_few_grid_points")
  # An overflowing sum of squares leaves nothing to standardise by -- the same fixture
  # otsu declares `non_finite_variance` on.
  expect_identical(pelt_break(c(rep(-1e200, 10L), rep(1e200, 10L)))$status,
                   "non_finite_variance")
  # One homogeneous run: an evenly spaced curve has a trend but no mean SHIFT, and at
  # twelve points no split pays for itself at MBIC's penalty.
  flat <- pelt_break(as.numeric(1:12), penalty = "MBIC")
  expect_identical(flat$status, "no_changepoint")
  expect_identical(flat$cutoff, NA_real_)
  expect_identical(flat$diagnostics$n_cpts, 0L)
  # The study-side original returns all-FALSE flags on every one of these; cier returns NA.
  expect_identical(apply_flag(as.numeric(1:9), pelt_break(as.numeric(1:9))$cutoff,
                              "upper"),
                   rep(NA, 9L))
})

test_that("pelt_break drops non-finite scores before sorting", {
  skip_if_not_installed("changepoint")
  set.seed(8L)
  clean <- c(stats::rnorm(200L), stats::rnorm(20L, 4))
  messy <- c(NA, clean[1:100], NaN, clean[101:220], Inf, -Inf)
  expect_identical(pelt_break(messy)$cutoff, pelt_break(clean)$cutoff)
  expect_identical(pelt_break(messy)$diagnostics$n_used, 220L)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("pelt_break is pure and reports the same diagnostic keys on every path", {
  skip_if_not_installed("changepoint")
  set.seed(9L)
  results <- list(pelt_break(as.numeric(1:9)), pelt_break(rep(3, 40L)),
                  pelt_break(rep(c(1, 2, 3), each = 20L), grid = "unique"),
                  pelt_break(as.numeric(1:12)),
                  pelt_break(c(stats::rnorm(200L), stats::rnorm(20L, 4))))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "penalty", "minseglen", "n_cpts", "cpt", "grid",
                       "n_grid"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (values in list(as.numeric(1:9), rep(3, 40L), as.numeric(1:12),
                      c(stats::rnorm(200L), stats::rnorm(20L, 4)))) {
    expect_no_condition(pelt_break(values))
  }
})

# ---- the resolver and the spec path -----------------------------------------

test_that("resolve_pelt_cutoff warns with the declared status on each abstention", {
  skip_if_not_installed("changepoint")
  cases <- list(too_few_scores = as.numeric(1:9),
                constant_scores = rep(3, 40L),
                non_finite_variance = c(rep(-1e200, 10L), rep(1e200, 10L)),
                no_changepoint = as.numeric(1:12))
  for (status in names(cases)) {
    expect_warning(res <- resolve_pelt_cutoff(cases[[status]]),
                   class = "cier_warning_insufficient_items", info = status)
    expect_identical(res, abstain_record(), info = status)
    w <- tryCatch(resolve_pelt_cutoff(cases[[status]]),
                  cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status)
  }
  # The grid cause carries the grid's point count, not the sample's.
  w <- tryCatch(resolve_pelt_cutoff(rep(c(1, 2, 3), each = 20L), grid = "unique"),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "too_few_grid_points")
  expect_identical(cier_condition_data(w)$n_used, 3L)
})

test_that("pelt cuts either tail through a spec, and records its realised grid", {
  skip_if_not_installed("changepoint")
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  upper <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("pelt")))
  lower <- suppressWarnings(cier_irv(resp, cutoff = cier_cutoff("pelt")))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "pelt")
    expect_true(is.na(out$cutoff_rate))     # a penalised fit, not a rate
    expect_identical(out$grid, "all")
    expect_identical(out$n_grid, sum(is.finite(out$value)))
  }
  expect_identical(cier_cutoff("pelt", penalty = "SIC")$params$penalty, "SIC")
  expect_identical(cier_cutoff("pelt", minseglen = 20L)$params$minseglen, 20L)
})

test_that("pelt reads the same bend as the other three curve rules", {
  # The claim ?cier_cutoff makes: on a sorted vector this is a knee detector with extra
  # steps, so running it beside chord / kneedle / triangle is a sensitivity to how the
  # bend is scored rather than a fourth line of evidence. All four cut the upper tail of
  # the same Laz.R scores, and all four land in the same region of it.
  skip_if_not_installed("changepoint")
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  cuts <- vapply(c("chord", "kneedle", "triangle", "pelt"), function(m) {
    suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff(m)))$cutoff
  }, numeric(1L))
  expect_false(anyNA(cuts))
  lz <- suppressWarnings(cier_lazr(resp, cutoff = "none"))$value
  shares <- vapply(cuts, function(cut) mean(lz >= cut, na.rm = TRUE), numeric(1L))
  # Every one of them lands in the upper tail, and they disagree by a factor of two --
  # which is the point: one question asked four ways.
  expect_true(all(shares > 0.05 & shares < 0.20))
  expect_gt(max(shares) / min(shares), 1.5)
})

test_that("the penalty vocabulary is closed, and the knobs are not rates", {
  expect_error(cier_cutoff("pelt", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("pelt", alpha = 0.05), class = "cier_error_input")
  # Only penalties that fix their own value: "Manual" and "Asymptotic" need one supplied,
  # and CROPS returns a range rather than a segmentation.
  expect_error(cier_cutoff("pelt", penalty = "Manual"), class = "cier_error_input")
  expect_error(cier_cutoff("pelt", penalty = "CROPS"), class = "cier_error_input")
  expect_no_error(cier_cutoff("pelt", penalty = "Hannan-Quinn"))
  expect_error(cier_cutoff("pelt", minseglen = 0), class = "cier_error_input")
  expect_error(cier_cutoff("pelt", minseglen = 2.5), class = "cier_error_input")
  # It walks a curve, so it takes a grid -- and its floor is two default segments.
  expect_identical(cier_cutoff("pelt", grid = "thin", n_grid = 10L)$n_grid, 10L)
  expect_error(cier_cutoff("pelt", grid = "thin", n_grid = 9L),
               class = "cier_error_input")
})

test_that("the grid floor tracks minseglen rather than the registry's default", {
  # The floor exists so a spec cannot ask for a grid its own selector could only ever
  # abstain on. pelt's needs depend on `minseglen`, so a static 10 would let
  # minseglen = 20 through at n_grid = 15 -- a spec whose only possible answer is
  # too_few_grid_points.
  expect_error(cier_cutoff("pelt", minseglen = 20L, grid = "thin", n_grid = 15L),
               class = "cier_error_input")
  expect_identical(
    cier_cutoff("pelt", minseglen = 20L, grid = "thin", n_grid = 40L)$n_grid, 40L
  )
  # ... and it never drops BELOW the registry floor: a short minseglen still needs the ten
  # points the rule is declared on.
  expect_error(cier_cutoff("pelt", minseglen = 2L, grid = "thin", n_grid = 4L),
               class = "cier_error_input")
  # A pathological minseglen must not overflow the floor to NA -- the comparison would
  # then be neither TRUE nor FALSE.
  expect_error(cier_cutoff("pelt", minseglen = 2e9, grid = "thin", n_grid = 100L),
               class = "cier_error_input")
})

test_that("a pathological minseglen abstains without leaking an overflow warning", {
  # The abstention message reports 2 * minseglen, which as an INTEGER product goes NA
  # above ~1.07e9 and emits "NAs produced by integer overflow" from inside a warning.
  skip_if_not_installed("changepoint")
  got <- pelt_break(as.numeric(1:100), minseglen = 2e9)
  expect_identical(got$status, "too_few_scores")
  cause <- expect_no_warning(pelt_abstention_cause("too_few_scores", got$diagnostics))
  expect_false(is.na(cause$count$n_required))
  expect_false(grepl("NA", cause$reason, fixed = TRUE))
})
