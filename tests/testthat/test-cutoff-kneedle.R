# The Kneedle knee detector (Satopaa et al. 2011), selector id "kneedle".
#
# Trust model: ref-kneedle-satopaa-2011.R re-derives the algorithm from the paper and
# never calls the production kernel, so it is the pin; tolerance 0, since kernel and
# oracle do byte-identical float ops. There is no CRAN parity partner (the only R
# implementation is GitHub-only), so the oracle is the sole external check -- oracle-only
# trust, like PR / RPR. `spar` is PINNED in every comparison: the GCV default is chosen
# from the data and its optimum is not reproducible across BLAS builds, so a test that
# leaves it unset is pinning a number it does not control.
#
# One test file per selector, mirroring R/cutoff-<selector>.R. The blocks below are the
# shape every later selector session copies: kernel vs oracle, kernel vs the rule it must
# NOT be, each abstention, the purity and uniform-diagnostics contracts, then the
# resolver's warnings and the spec path onto a real index.

source(test_path("..", "reference", "ref-kneedle-satopaa-2011.R"))
source(test_path("..", "reference", "ref-chord-biemann-2025.R"))

# The Laz.R shape: a 90-respondent careful bulk (0.20..0.50) plus a 10-respondent
# careless spike (0.90..1.00). Deterministic, no RNG.
kneedle_fixture <- function() {
  c(seq(0.20, 0.50, length.out = 90L), seq(0.90, 1.00, length.out = 10L))
}

# ---- the kernel against the oracle ------------------------------------------

test_that("kneedle_knee matches the oracle byte-for-byte, both curve readings", {
  set.seed(20260802L)
  samples <- list(
    right_skewed = rexp(120L, rate = 4),
    normal = rnorm(200L),
    bulk_and_spike = kneedle_fixture(),
    integer_scores = as.numeric(sample(0:44, 150L, replace = TRUE))
  )
  for (nm in names(samples)) {
    for (curve in cier_cutoff_curves()) {
      got <- kneedle_knee(samples[[nm]], spar = 0.15, curve = curve)
      want <- ref_kneedle(samples[[nm]], spar = 0.15, curve = curve)
      info <- paste(nm, curve)
      expect_identical(got$cutoff, want$value, info = info)
      expect_identical(got$status == "ok", want$status == "ok", info = info)
      expect_identical(got$diagnostics$knee_index, want$knee_index, info = info)
    }
  }
})

test_that("kneedle_knee finds the analytic knee of the concave reference case", {
  # y = sqrt(x) on the unit square: the difference curve sqrt(x) - x is maximised at
  # x = 1/4, where y = 1/2, so on a 201-point grid the knee is index 51 and the value is
  # exactly 0.5. The paper's own orientation (concave, no reflection), derived
  # analytically rather than from the oracle.
  sq <- sqrt(seq(0, 1, length.out = 201L))
  knee <- kneedle_knee(sq, spar = 0.05, curve = "concave")
  expect_identical(knee$diagnostics$knee_index, 51L)
  expect_equal(knee$cutoff, 0.5, tolerance = 1e-8)
})

test_that("kneedle_knee stops at the FIRST clearing maximum, not the global one", {
  # The whole difference from chord. On the bulk/spike fixture the chord's global argmin
  # sits at the top of the bulk (0.5, flagging 11) and the Kneedle walk stops inside the
  # spike (0.956, flagging 5). A mutant taking the global extremum lands on the chord's
  # answer and dies here.
  v <- kneedle_fixture()
  knee <- kneedle_knee(v, spar = 0.05)
  expect_identical(knee$status, "ok")
  expect_identical(chord_knee(v), 0.5)
  expect_gt(knee$cutoff, chord_knee(v))
  expect_gt(sum(v >= chord_knee(v)), sum(v >= knee$cutoff))
  # More than one candidate was on the table, so "first" is a real choice here.
  expect_gt(knee$diagnostics$n_local_maxima, 1L)
})

test_that("kneedle_knee declines on a straight line, where chord always cuts", {
  # The structural difference, not a numerical one: a straight line has no knee. The
  # chord rule still returns its argmin (the minimum, so it flags everyone); the Kneedle
  # walk finds nothing clearing its margin and abstains. Robust to `spar` -- a spline
  # through a straight line is a straight line.
  line <- as.numeric(1:50)
  expect_identical(kneedle_knee(line)$status, "no_knee")
  expect_identical(kneedle_knee(line)$cutoff, NA_real_)
  expect_identical(chord_knee(line), 1)
  # The margin floor is what makes this hold at every sensitivity: at S = 0 the unfloored
  # margin is 0, and the ~1e-16 IEEE noise of the difference curve would clear it.
  expect_identical(kneedle_knee(line, S = 0)$status, "no_knee")
})

# ---- the two tuning knobs ---------------------------------------------------

test_that("the sensitivity S gates the walk (a bigger drop is demanded)", {
  # S scales the margin a local maximum must be undercut by, so raising it skips
  # candidates a smaller S accepted: on the bulk/spike fixture S = 1 stops in the spike
  # and S = 8 walks on to the bulk. A mutant ignoring S returns the same knee for both.
  v <- kneedle_fixture()
  expect_gt(kneedle_knee(v, S = 1, spar = 0.05)$cutoff, 0.9)
  expect_lt(kneedle_knee(v, S = 8, spar = 0.05)$cutoff, 0.5)
})

test_that("spar moves the knee, which is why every comparison pins it", {
  # Measured on the bulk/spike fixture: the knee crosses from inside the careless spike
  # to inside the careful bulk between spar 0.15 and 0.20, and the GCV default lands at
  # 0.105. A test leaving `spar` unset is pinning a number it does not control.
  v <- kneedle_fixture()
  expect_gt(kneedle_knee(v, spar = 0.05)$cutoff, 0.9)
  expect_lt(kneedle_knee(v, spar = 1.00)$cutoff, 0.5)
  # The bandwidth actually used is reported back, which is the only way to know what the
  # GCV search chose.
  expect_equal(kneedle_knee(v, spar = 0.05)$diagnostics$spar, 0.05)
  expect_equal(kneedle_knee(v)$diagnostics$spar, 0.105, tolerance = 1e-2)
})

test_that("a spar heavy enough to flatten the spline reports no knee", {
  # A flat curve has no knee -- the honest answer, and what keeps the normalisation off
  # 0 / 0. Reachable: spar = 5 flattens an exponential sample to a constant.
  flat <- kneedle_knee(sort(stats::qexp(seq(0.01, 0.99, length.out = 60L))), spar = 5)
  expect_identical(flat$status, "no_knee")
  expect_identical(flat$cutoff, NA_real_)
})

# ---- the grid: which curve the rule reads -----------------------------------

test_that("the grid changes the knee, and the realised grid is recorded", {
  v <- kneedle_fixture()
  all_scores <- kneedle_knee(v, spar = 0.05, grid = "all")
  thinned <- kneedle_knee(v, spar = 0.05, grid = "thin", n_grid = 20L)
  expect_identical(all_scores$diagnostics$n_grid, 100L)
  expect_identical(thinned$diagnostics$n_grid, 20L)
  # Same rule, same data, same sensitivity -- a different curve, a different knee.
  expect_false(identical(all_scores$cutoff, thinned$cutoff))
  # The cutoff is always a point of the grid, so it is always an observed score.
  expect_true(all_scores$cutoff %in% v)
  expect_true(thinned$cutoff %in% v)
})

# ---- the abstentions --------------------------------------------------------

test_that("kneedle_knee abstains below four scores, four grid points, or any spread", {
  # Four, not chord's three: the smoothing spline needs four distinct x, and smoothing is
  # step 1 of the algorithm rather than an option.
  expect_identical(kneedle_knee(c(1, 2, 3))$status, "too_few_scores")
  expect_identical(kneedle_knee(c(1, 2, NA, 3, Inf, NaN))$status, "too_few_scores")
  expect_identical(kneedle_knee(rep(0.42, 50L))$status, "constant_scores")
  # Three distinct values leave a three-point "unique" curve -- one short.
  expect_identical(kneedle_knee(rep(c(1, 2, 3), each = 20L), grid = "unique")$status,
                   "too_few_grid_points")
  # Every abstention returns NA, never a number that could be flagged against.
  for (status in list(c(1, 2, 3), rep(0.42, 50L))) {
    expect_identical(kneedle_knee(status)$cutoff, NA_real_)
  }
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("kneedle_knee is pure: no condition on any return path", {
  # The contract the whole selector layer rests on -- a kernel a gate or a sensitivity
  # sweep can call in a loop without a handler. smooth.spline()'s own GCV warnings are
  # swallowed inside it for the same reason.
  paths <- list(c(1, 2, 3), rep(0.42, 50L), rep(c(1, 2, 3), each = 20L),
                as.numeric(1:50), kneedle_fixture())
  for (values in paths) {
    expect_no_condition(kneedle_knee(values, grid = "unique"))
  }
})

test_that("kneedle_knee reports the same diagnostic keys on every path", {
  # The uniform-key-set contract: a runner can rbind the diagnostics of a whole sweep,
  # and a key that appears only on the success path is a key nobody can rely on.
  results <- list(
    kneedle_knee(c(1, 2, 3)),
    kneedle_knee(rep(0.42, 50L)),
    kneedle_knee(rep(c(1, 2, 3), each = 20L), grid = "unique"),
    kneedle_knee(as.numeric(1:50)),
    kneedle_knee(kneedle_fixture(), spar = 0.05)
  )
  keys <- c("n_used", "S", "spar", "curve", "knee_index", "n_local_maxima",
            "grid", "n_grid")
  for (r in results) {
    expect_identical(names(r$diagnostics), keys, info = r$status)
  }
  # ... and it never returns flags: only apply_flag() produces those.
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
})

test_that("kneedle_knee is deterministic (no RNG, no jitter)", {
  v <- withr::with_seed(11L, rexp(80L))
  expect_identical(kneedle_knee(v, spar = 0.2), kneedle_knee(v, spar = 0.2))
  # A seeded call must not touch the caller's stream either.
  set.seed(4L)
  before <- .Random.seed
  invisible(kneedle_knee(v))
  expect_identical(.Random.seed, before)
})

# ---- the resolver: warnings, records, provenance ----------------------------

test_that("resolve_kneedle_cutoff warns and records no grid on every abstention", {
  # Every declared status, none special-cased: the grid abstention is the one whose
  # counts are computed differently, so leaving it out of the loop is what would hide a
  # payload bug in exactly the branch most likely to have one.
  cases <- list(
    too_few_scores = list(values = c(1, 2, 3)),
    constant_scores = list(values = rep(0.42, 50L)),
    too_few_grid_points = list(values = rep(c(1, 2, 3), each = 20L),
                               grid = "unique"),
    no_knee = list(values = as.numeric(1:50))
  )
  for (status in names(cases)) {
    args <- cases[[status]]
    call_it <- function() {
      do.call(resolve_kneedle_cutoff, stats::setNames(args, c("value",
                                                              names(args)[-1L])))
    }
    expect_warning(res <- call_it(), class = "cier_warning_insufficient_items",
                   info = status)
    expect_identical(res$cutoff, NA_real_, info = status)
    # Nothing was resolved, so there is no realised grid to stand behind -- even where
    # the kernel did walk one before giving up.
    expect_identical(res$grid, NA_character_, info = status)
    expect_identical(res$n_grid, NA_integer_, info = status)
    w <- tryCatch(call_it(), cier_warning_insufficient_items = function(w) w)
    expect_identical(cier_condition_data(w)$status, status, info = status)
  }
})

test_that("an abstention's counts are counts of the thing it abstained on", {
  # cier_screen() renders these as "(n_used available, n_required needed)", so the two
  # have to be the same quantity. The grid abstention is about POINTS: reporting the 60
  # finite scores beside a 4-point requirement reads as "60 available, 4 needed".
  w <- tryCatch(resolve_kneedle_cutoff(rep(c(1, 2, 3), each = 20L), grid = "unique"),
                cier_warning_insufficient_items = function(w) w)
  data <- cier_condition_data(w)
  expect_identical(data$n_used, 3L)             # the points the unique grid realised
  expect_identical(data$n_required, 4L)
  expect_identical(data$grid, "unique")
  expect_lt(data$n_used, data$n_required)
  # The score floor, by contrast, counts scores.
  scores <- tryCatch(resolve_kneedle_cutoff(c(1, 2, 3)),
                     cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(scores)$n_used, 3L)
  expect_identical(cier_condition_data(scores)$n_required, 4L)
})

test_that("a flattened spline is told apart from a walk that found nothing", {
  # Both abstain as "no_knee", but the fix differs: a smaller `spar` against a smaller
  # `S`. Advising `S` on a curve with no bend left sends the user round a loop that
  # cannot terminate.
  flat <- kneedle_knee(sort(stats::qexp(seq(0.01, 0.99, length.out = 60L))), spar = 5)
  walked <- kneedle_knee(as.numeric(1:50))
  expect_identical(flat$status, "no_knee")
  expect_identical(walked$status, "no_knee")
  # Zero candidates, not an unreported NA -- the diagnostics carry the distinction.
  expect_identical(flat$diagnostics$n_local_maxima, 0L)
  expect_false(is.na(walked$diagnostics$n_local_maxima))
  msg <- function(values, ...) {
    w <- tryCatch(resolve_kneedle_cutoff(values, ...),
                  cier_warning_insufficient_items = function(w) w)
    gsub("\\s+", " ", cli::ansi_strip(rlang::cnd_message(w)))
  }
  expect_match(msg(sort(stats::qexp(seq(0.01, 0.99, length.out = 60L))), spar = 5),
               "smaller `spar`", fixed = TRUE)
  expect_match(msg(as.numeric(1:50)), "lower `S`", fixed = TRUE)
})

test_that("a grid below the selector's own point floor is refused up front", {
  # kneedle's smoothing spline needs four points where chord needs three, so the shared
  # floor of three would build a kneedle spec that can only ever abstain.
  expect_error(cier_cutoff("kneedle", grid = "thin", n_grid = 3L),
               class = "cier_error_input")
  expect_identical(cier_cutoff("kneedle", grid = "thin", n_grid = 4L)$n_grid, 4L)
  # ... and chord keeps its own, lower floor.
  expect_identical(cier_cutoff("chord", grid = "thin", n_grid = 3L)$n_grid, 3L)
})

test_that("the no-knee warning says the sample has no break, not that cier failed", {
  # The reason phrase is what cier_screen() prints in $unresolved, so it is the sentence
  # a user actually reads when the rule declines.
  w <- tryCatch(resolve_kneedle_cutoff(as.numeric(1:50)),
                cier_warning_insufficient_items = function(w) w)
  msg <- gsub("\\s+", " ", cli::ansi_strip(rlang::cnd_message(w)))
  expect_match(msg, "no knee clears the sensitivity margin", fixed = TRUE)
  expect_match(msg, "finding about the sample", fixed = TRUE)
  expect_identical(cier_condition_data(w)$reason,
                   "no knee clears the sensitivity margin")
})

test_that("resolve_kneedle_cutoff warns but resolves when the knee flags a majority", {
  # Shared with chord: a knee at or below the careful bulk of a bimodal sample flags a
  # majority. It must WARN and still resolve -- a genuinely low-quality panel should
  # still be flagged.
  v <- c(rep(0.30, 30L), seq(0.7, 1.0, length.out = 10L))
  expect_warning(res <- resolve_kneedle_cutoff(v, spar = 0.05),
                 class = "cier_warning_saturated_cutoff")
  expect_false(is.na(res$cutoff))
  expect_gt(mean(v >= res$cutoff), 0.5)
  w <- tryCatch(resolve_kneedle_cutoff(v, spar = 0.05),
                cier_warning_saturated_cutoff = function(w) w)
  msg <- gsub("\\s+", " ", cli::ansi_strip(rlang::cnd_message(w)))
  expect_match(msg, "The Kneedle knee", fixed = TRUE)
})

test_that("kneedle cuts a real index through a spec, recording grid and provenance", {
  resp <- as.matrix(bfi_careless[seq_len(200L), 1:44])
  storage.mode(resp) <- "double"
  out <- suppressWarnings(
    cier_lazr(resp, cutoff = cier_cutoff("kneedle", spar = 0.05, grid = "unique"))
  )
  expect_identical(out$cutoff_method, "kneedle")
  expect_true(is.na(out$cutoff_rate))            # the rule reads a shape, not a level
  expect_identical(out$grid, "unique")
  expect_identical(out$n_grid, length(unique(out$value[is.finite(out$value)])))
  # The spec path reaches the same number as the resolver called directly.
  direct <- suppressWarnings(
    resolve_kneedle_cutoff(out$value, spar = 0.05, grid = "unique")
  )
  expect_identical(out$cutoff, direct$cutoff)
  expect_identical(out$flagged,
                   apply_flag(out$value, out$cutoff, "upper", out$tie))
})

test_that("kneedle is refused on a lower-tail index, and its knobs are validated", {
  resp <- as.matrix(bfi_careless[seq_len(60L), 1:44])
  storage.mode(resp) <- "double"
  # Declared an upper-tail rule, like chord: on the lower tail the knee would sit at the
  # far end of the curve from the respondents being flagged.
  expect_error(cier_irv(resp, cutoff = cier_cutoff("kneedle")),
               class = "cier_error_input")
  # A negative sensitivity would invert the rule; an unknown curve shape is not a shape.
  expect_error(cier_cutoff("kneedle", S = -1), class = "cier_error_input")
  expect_error(cier_cutoff("kneedle", curve = "wiggly"), class = "cier_error_input")
  expect_error(cier_cutoff("kneedle", spar = Inf), class = "cier_error_input")
  # ... and a level of any name, since the rule reads the shape of the scores.
  expect_error(cier_cutoff("kneedle", share = 0.05), class = "cier_error_input")
  expect_identical(cier_cutoff("kneedle", S = 2)$params$S, 2)
})
