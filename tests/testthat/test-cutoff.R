# Cutoff resolution (resolve_cutoff) and flag application (apply_flag). The percentile / chi-square
# reference is base R itself (stats::quantile / stats::qchisq), asserted inline.

# ---- resolve_cutoff: percentile + the NO-FLIP guard --------------------------

test_that("percentile cutoff applies exactly one direction flip (NO-FLIP)", {
  x <- as.numeric(1:100)
  q_lo <- as.numeric(stats::quantile(x, 0.05, names = FALSE, type = 7L))
  q_hi <- as.numeric(stats::quantile(x, 0.95, names = FALSE, type = 7L))

  # lower flags the low tail -> probs = share; upper flags the high tail ->
  # probs = 1 - share (the 0.95 analogue). The registry stores these literal
  # directional quantiles, so the kernel must flip ONCE here, never twice.
  expect_identical(resolve_cutoff(x, "lower", share = 0.05), q_lo)
  expect_identical(resolve_cutoff(x, "upper", share = 0.05), q_hi)

  # Exactly one flip: upper != lower at the same share. A missing-flip mutant
  # returns q_lo for both; a double-flip mutant returns q_lo for upper. Either
  # collapses this inequality.
  expect_false(identical(resolve_cutoff(x, "upper", share = 0.05),
                         resolve_cutoff(x, "lower", share = 0.05)))

  # The flip lives only in the value; a non-default share still maps cleanly.
  expect_identical(resolve_cutoff(x, "upper", share = 0.10),
                   as.numeric(stats::quantile(x, 0.90, names = FALSE, type = 7L)))
  expect_identical(resolve_cutoff(x, "lower", share = 0.01),
                   as.numeric(stats::quantile(x, 0.01, names = FALSE, type = 7L)))
})

test_that("every percentile method default stores the share (0.05), direction-agnostic", {
  specs <- cier_method_specs()
  pct <- specs[specs$default_cutoff_method == "percentile", , drop = FALSE]
  expect_gt(nrow(pct), 0L)
  # The method spec stores the tail mass (share), NOT the post-flip quantile, so a
  # lower-tail index and an upper-tail index both store 0.05; resolve_cutoff
  # applies the single direction flip.
  expect_equal(pct$default_cutoff_value, rep(0.05, nrow(pct)))

  # Fed that one share with the row's direction, the cutoff lands on the correct
  # tail: lower -> q05, upper -> q95. (Guards the inversion an upper index would
  # suffer if its method default were passed through the flip as if it were the
  # post-flip 0.95 quantile.)
  x <- as.numeric(1:100)
  q05 <- as.numeric(stats::quantile(x, 0.05, names = FALSE, type = 7L))
  q95 <- as.numeric(stats::quantile(x, 0.95, names = FALSE, type = 7L))
  for (i in seq_len(nrow(pct))) {
    got <- resolve_cutoff(x, pct$flag_direction[i],
                          share = pct$default_cutoff_value[i])
    want <- if (identical(pct$flag_direction[i], "upper")) q95 else q05
    expect_identical(got, want, info = pct$method[i])
  }
})

# ---- resolve_cutoff: chi-square ---------------------------------------------

test_that("chisq cutoff equals qchisq(1 - alpha, df)", {
  expect_identical(resolve_cutoff(method = "chisq", df = 44),
                   as.numeric(stats::qchisq(1 - 0.001, df = 44)))
  expect_identical(resolve_cutoff(method = "chisq", df = 10, alpha = 0.01),
                   as.numeric(stats::qchisq(1 - 0.01, df = 10)))
})

# resolve_cutoff() is an internal resolver that trusts its inputs (df, alpha, method, direction,
# share). The public wrappers validate the user rate / cutoff first -- cier_irv() rejects share
# outside (0, 1), cier_mahalanobis() rejects alpha outside (0, 1) -- so input-error cases are
# tested there.

# ---- resolve_cutoff: fixed ---------------------------------------------------

test_that("fixed cutoff returns the supplied value verbatim (no n_items)", {
  # A literal threshold (e.g. an absolute score cutoff) passes through unchanged.
  expect_identical(resolve_cutoff(method = "fixed", value = 22), 22)
  expect_identical(resolve_cutoff(method = "fixed", value = 3.5), 3.5)
})

test_that("fixed cutoff scales by the item count when n_items is given (fraction)", {
  # The fraction path (longstring's `frac`): ceiling(value * n_items).
  expect_identical(resolve_cutoff(method = "fixed", value = 0.5, n_items = 10), 5)
  expect_identical(resolve_cutoff(method = "fixed", value = 0.25, n_items = 8), 2)
  expect_identical(resolve_cutoff(method = "fixed", value = 1, n_items = 8), 8)
})

test_that("the fraction path is robust to floating-point error (no ceiling bump)", {
  # 0.28 * 25 == 7.0000000000000009 in IEEE-754; ceiling must still give 7, not 8. Likewise
  # 0.56 * 25 == 14.000...; both are off-by-one footguns if the product is not rounded first.
  expect_identical(resolve_cutoff(method = "fixed", value = 0.28, n_items = 25), 7)
  expect_identical(resolve_cutoff(method = "fixed", value = 0.56, n_items = 25), 14)
  # A genuine fraction still rounds up: 0.21 * 25 = 5.25 -> 6.
  expect_identical(resolve_cutoff(method = "fixed", value = 0.21, n_items = 25), 6)
})

test_that("an unknown cutoff method is a typed state error, not a silent percentile", {
  # resolve_cutoff() handles only the value-only methods (percentile / fixed / chisq). A
  # null-referenced method like "mc_null" (Gnormed) is resolved at its bridge from the
  # scored response block and must NOT fall through to percentile -- that mis-resolves
  # a registry-driven caller.
  expect_error(resolve_cutoff(values = 1:10, method = "mc_null"),
               class = "cier_error_state")
})

# ---- resolve_cutoff: abstention + edges -------------------------------------

test_that("percentile abstains (NA + typed warning) when no finite values", {
  expect_warning(
    res <- resolve_cutoff(rep(NA_real_, 5L), "lower", share = 0.05),
    class = "cier_warning_insufficient_items"
  )
  expect_identical(res, NA_real_)
  expect_warning(resolve_cutoff(numeric(0), "upper"),
                 class = "cier_warning_insufficient_items")
})

test_that("percentile drops NaN/Inf before the quantile", {
  x <- c(1, 2, 3, 4, Inf, NaN, NA)
  finite <- c(1, 2, 3, 4)
  expect_identical(
    resolve_cutoff(x, "lower", share = 0.25),
    as.numeric(stats::quantile(finite, 0.25, names = FALSE, type = 7L))
  )
})

# ---- resolve_cutoff: degeneracy guards (constant, small-n, saturation) -------
# A percentile cutoff is meaningless on a degenerate distribution. Three guards in the order
# small-n -> constant -> saturation (mutually exclusive). The chord resolver abstains on
# the same degeneracy; these align the percentile path. Expectations are re-derived by hand (the
# threshold ceiling(1/share) and quantile order statistics), never by calling the resolver.

test_that("percentile abstains below ceiling(1/share) finite scores", {
  # The 5%-tail cutoff is undefined until at least ceiling(1/0.05) = 20 scores exist; 19 abstains,
  # 20 resolves. (A single finite value flagging a perfect score -- the old behaviour -- is wrong.)
  expect_warning(res <- resolve_cutoff(as.numeric(1:19), "upper", share = 0.05),
                 class = "cier_warning_insufficient_items")
  expect_identical(res, NA_real_)
  # n = 20 clears the threshold and resolves to the hand-computed 95th percentile.
  expect_identical(resolve_cutoff(as.numeric(1:20), "upper", share = 0.05),
                   as.numeric(stats::quantile(1:20, 0.95, names = FALSE,
                                              type = 7L)))      # = 19.05
  # ...silently: the interior quantile must not trip the saturation warning.
  expect_no_warning(resolve_cutoff(as.numeric(1:20), "upper", share = 0.05))
  # The threshold scales with share: 1/0.10 -> 10, 1/0.01 -> 100. Both directions.
  expect_warning(resolve_cutoff(as.numeric(1:9), "upper", share = 0.10),
                 class = "cier_warning_insufficient_items")
  expect_identical(resolve_cutoff(as.numeric(1:10), "lower", share = 0.10),
                   as.numeric(stats::quantile(1:10, 0.10, names = FALSE,
                                              type = 7L)))
  expect_warning(resolve_cutoff(as.numeric(1:99), "lower", share = 0.01),
                 class = "cier_warning_insufficient_items")
  expect_identical(resolve_cutoff(as.numeric(1:100), "lower", share = 0.01),
                   as.numeric(stats::quantile(1:100, 0.01, names = FALSE,
                                              type = 7L)))
})

test_that("the threshold is ceiling(1/share), not floor (non-integer reciprocal)", {
  # share = 0.03 -> 1/share = 33.33..; ceiling = 34. n = 33 must abstain (a floor=33 mutant resolves
  # it); n = 34 resolves. The {0.05, 0.10, 0.01} fixtures all have an integer reciprocal, so this
  # is the only test that separates the two.
  expect_warning(res <- resolve_cutoff(as.numeric(1:33), "upper", share = 0.03),
                 class = "cier_warning_insufficient_items")
  expect_identical(res, NA_real_)
  expect_identical(resolve_cutoff(as.numeric(1:34), "upper", share = 0.03),
                   as.numeric(stats::quantile(1:34, 0.97, names = FALSE,
                                              type = 7L)))
})

test_that("small-n guard counts finite scores, not total length (NA padding does not lift it)", {
  # 19 finite values padded with 10 NAs: total length 29 (>= 20) but finite count 19 (< 20). A
  # mutant comparing length(values) to min_n would resolve; the spec counts finite scores only.
  padded <- c(as.numeric(1:19), rep(NA_real_, 10L))
  expect_warning(res <- resolve_cutoff(padded, "upper", share = 0.05),
                 class = "cier_warning_insufficient_items")
  expect_identical(res, NA_real_)
})

test_that("a single finite value (was 5/7) now abstains, both directions", {
  # Pinned change from the earlier behaviour (deliberately replaces the old `-> 5` / `-> 7` pin):
  # one finite value, or ten, is below the 20-score floor at share = 0.05.
  expect_warning(res1 <- resolve_cutoff(c(5, NA), "lower", share = 0.05),
                 class = "cier_warning_insufficient_items")
  expect_identical(res1, NA_real_)
  expect_warning(res2 <- resolve_cutoff(rep(7, 10L), "upper", share = 0.05),
                 class = "cier_warning_insufficient_items")
  expect_identical(res2, NA_real_)
})

test_that("a constant distribution abstains even above the small-n floor", {
  # 25 finite values clears the small-n floor (>= 20), isolating the constant guard: a high/low
  # quantile of a constant equals that constant, so the cutoff flags EVERY respondent (upper:
  # cutoff <= min; lower: cutoff >= max). Abstain, do not flag 100%. Both directions.
  expect_warning(up <- resolve_cutoff(rep(7, 25L), "upper", share = 0.05),
                 class = "cier_warning_insufficient_items")
  expect_identical(up, NA_real_)
  expect_warning(lo <- resolve_cutoff(rep(7, 25L), "lower", share = 0.05),
                 class = "cier_warning_insufficient_items")
  expect_identical(lo, NA_real_)
})

test_that("the constant guard fires as insufficient_items, never the saturation warning", {
  # Ordering guard: a wholly-constant input is the all-tie case (constant), not a partial tie mass
  # (saturation). It must raise insufficient_items and abstain, NOT saturated_cutoff. (A
  # guard-ordering mutant would resolve + warn saturated.)
  seen <- new.env()
  seen$classes <- character(0)
  withCallingHandlers(
    res <- resolve_cutoff(rep(2, 30L), "upper", share = 0.05),
    warning = function(w) {
      seen$classes <- c(seen$classes, class(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(res, NA_real_)
  expect_true("cier_warning_insufficient_items" %in% seen$classes)
  expect_false("cier_warning_saturated_cutoff" %in% seen$classes)
})

test_that("a partial tie mass at the extreme warns but resolves the cutoff", {
  # Upper: 5 of 40 values tie at the maximum (100), > 5%, so the 95th percentile lands ON the max.
  # The cutoff IS resolvable (finite), but flagging >= it flags the whole 12.5% tie mass -- more
  # than share. Warn, do not abstain.
  up_vals <- c(as.numeric(1:35), rep(100, 5L))                # n = 40
  expect_warning(cut_up <- resolve_cutoff(up_vals, "upper", share = 0.05),
                 class = "cier_warning_saturated_cutoff")
  expect_identical(cut_up, 100)                               # == max, finite
  expect_identical(cut_up,
                   as.numeric(stats::quantile(up_vals, 0.95, names = FALSE,
                                              type = 7L)))
  # Lower mirror: 5 of 40 tie at the minimum (0); the 5th percentile lands on min.
  lo_vals <- c(rep(0, 5L), as.numeric(1:35))                  # n = 40
  expect_warning(cut_lo <- resolve_cutoff(lo_vals, "lower", share = 0.05),
                 class = "cier_warning_saturated_cutoff")
  expect_identical(cut_lo, 0)                                 # == min, finite
})

test_that("healthy continuous data resolves silently (no saturation warning)", {
  # Continuous scores with no tie at the extreme: the quantile interpolates strictly inside the
  # range, so neither the constant nor the saturation guard fires.
  vals <- withr::with_seed(20260612L, stats::runif(60L))
  expect_no_warning(out <- resolve_cutoff(vals, "upper", share = 0.05))
  expect_false(is.na(out))
  expect_gt(out, min(vals))
  expect_lt(out, max(vals))
})

# ---- apply_flag --------------------------------------------------------------

test_that("apply_flag flags the correct tail and includes ties at the cutoff", {
  v <- c(1, 5, 10, NA)
  expect_identical(apply_flag(v, cutoff = 5, direction = "upper"),
                   c(FALSE, TRUE, TRUE, NA))
  expect_identical(apply_flag(v, cutoff = 5, direction = "lower"),
                   c(TRUE, TRUE, FALSE, NA))
})

test_that("apply_flag abstains on an NA cutoff AND on an unscored respondent", {
  v <- c(1, 5, NA, 10)
  # An NA cutoff evaluated nobody, so every flag is NA -- an all-FALSE vector would be
  # indistinguishable from "evaluated everyone, flagged nobody".
  expect_identical(apply_flag(v, cutoff = NA_real_, direction = "upper"),
                   rep(NA, 4L))
  # The same doctrine per respondent: the index abstained on the third, so the rule did
  # not clear them -- it never saw them. FALSE there is the substitution the abstention
  # contract exists to prevent, and the combination rule counts the difference.
  expect_identical(apply_flag(v, cutoff = 5, direction = "upper")[[3L]], NA)
})

test_that("apply_flag's tie rule decides the respondent sitting ON the cutoff", {
  # The only respondents the two comparators disagree about are the ties, in either
  # direction; everyone else must be flagged identically.
  v <- c(1, 5, 10, NA)
  expect_identical(apply_flag(v, cutoff = 5, direction = "upper", tie = "strict"),
                   c(FALSE, FALSE, TRUE, NA))
  expect_identical(apply_flag(v, cutoff = 5, direction = "lower", tie = "strict"),
                   c(TRUE, FALSE, FALSE, NA))
  # "inclusive" is the default, so an unnamed call must not have changed.
  expect_identical(apply_flag(v, cutoff = 5, direction = "upper"),
                   apply_flag(v, cutoff = 5, direction = "upper",
                              tie = "inclusive"))
})

test_that("apply_flag rejects an invalid direction or tie (silent inversion guard)", {
  expect_error(apply_flag(c(1, 2), cutoff = 1, direction = "sideways"),
               class = "cier_error_input")
  expect_error(apply_flag(c(1, 2), cutoff = 1, direction = "upper", tie = "loose"),
               class = "cier_error_input")
})

# ---- chord: the Laz.R cutoff ShinyCR deploys (Biemann et al. 2025) -----------
# The independent oracle (ref_chord) re-derives the maximum-distance-to-chord knee and never calls
# the production kernel; oracle-only trust, tolerance 0 (kernel and oracle do byte-identical float
# ops). cier ships only the convex + increasing case (high Laz.R = careless = upper tail).

source(test_path("..", "reference", "ref-chord-biemann-2025.R"))

test_that("chord_knee equals a hand-computed knee (independent of the oracle)", {
  # Sorted v = c(0, 0, 0, 0, 1, 2, 5, 9), n = 8. x = (0:7)/7; y = v / 9. The deviations y - x are
  # 0, -.143, -.286, -.429, -.460, -.492, -.302, 0, so the most-negative (the convex knee) is
  # index 6 -> value 2. Computed by hand, so a mutant drifting the normalisation, argmin, or sort
  # fails here even if it still matches the oracle.
  expect_identical(chord_knee(c(9, 0, 5, 0, 2, 0, 1, 0))$cutoff, 2)   # unsorted input
})

test_that("chord_knee matches the oracle byte-for-byte on a right-skewed sample", {
  vals <- withr::with_seed(20260611L, sort(rexp(80L, rate = 4)))
  expect_identical(chord_knee(vals)$cutoff,
                   ref_chord(vals, "convex", "increasing")$value)
})

test_that("chord_knee matches the oracle on a smooth convex curve (x^2)", {
  vals <- (seq(0, 1, length.out = 500L))^2
  expect_identical(chord_knee(vals)$cutoff,
                   ref_chord(vals, "convex", "increasing")$value)
  # Analytic knee of y = x^2 on [0, 1] sits at x = 0.5 -> value 0.25.
  expect_lt(abs(chord_knee(vals)$cutoff - 0.25), 0.01)
})

test_that("chord_knee lands at the bulk/tail boundary, not in the bulk or tail", {
  # A moderate bulk (40 values 0.30..0.34) then a sharp careless spike (10 values 0.90..1.00). The
  # convex knee sits at the top of the bulk / start of the gap -- at or above every bulk value and
  # strictly below the spike -- so flagging at/above it isolates the careless cluster, never the
  # whole bulk and never nobody. The knee equals max(bulk) exactly here (verified), so pin `>=` not
  # `>`; an argmax / inverted-knee mutant lands at min(bulk) and fails.
  bulk <- seq(0.30, 0.34, length.out = 40L)
  tail <- seq(0.90, 1.00, length.out = 10L)
  knee <- chord_knee(c(bulk, tail))$cutoff
  expect_gte(knee, max(bulk))                            # at/above the bulk
  expect_lt(knee, min(tail))                             # strictly below the spike
})

test_that("chord_knee pins the (i-1)/(n-1) normalisation (off-by-one guard)", {
  # A convex increasing curve with an INTERIOR knee at index 4 -> value 4.591 (verified in R). The
  # (i-1)/n off-by-one moves the argmin to the left endpoint (2.287) and the concave/argmax mutant
  # gives 3.484, so this fixture kills the normalisation off-by-one that every smooth / right-skewed
  # parity fixture is degenerate against. (The i/(n-1) variant uniformly shifts the x-axis: it can
  # never change the argmin, so it is an equivalent mutant needing no fixture.)
  v <- c(2.287, 3.484, 4.178, 4.591, 5.561, 6.509, 7.257)
  expect_identical(chord_knee(v)$cutoff, ref_chord(v, "convex", "increasing")$value)
  expect_identical(chord_knee(v)$cutoff, 4.591)
})

test_that("chord reports its realised DEPTH, continuously, beside the cut", {
  # Family 4's calibration quantity. The source paper supplies no threshold on the depth,
  # so cier reports the number and registers no rule on it -- any threshold there would be
  # cier's own. What is asserted is that the number means what it says: the maximum
  # distance BELOW the chord in the normalised unit square, 0 on a straight line and
  # larger the sharper the bend.
  line <- as.numeric(1:50)
  expect_equal(chord_knee(line)$depth, 0)
  # A bulk with a detached tail bends hard; a gentle ramp barely bends. The ordering is the
  # property, not the values.
  sharp <- c(rep(0.3, 40L), seq(0.9, 1, length.out = 10L))
  gentle <- seq(0, 1, length.out = 50L)^1.2
  expect_gt(chord_knee(sharp)$depth, chord_knee(gentle)$depth)
  expect_gt(chord_knee(gentle)$depth, 0)
  # Bounded by construction: both axes are normalised to [0, 1], so the distance cannot
  # exceed 1 and cannot be negative.
  for (v in list(line, sharp, gentle, c(1, 1, 1, 1, 99))) {
    depth <- chord_knee(v)$depth
    expect_gte(depth, 0)
    expect_lte(depth, 1)
  }
  # The depth reaches the record, beside the cutoff and the grid it was read off.
  resolved <- suppressWarnings(resolve_chord_cutoff(sharp))
  expect_equal(resolved$diagnostics$depth, chord_knee(sharp)$depth)
  expect_identical(resolved$diagnostics$grid, "all")
  # Its index is a position on the GRID that was walked, and the cutoff is the score there.
  expect_identical(sort(sharp)[[chord_knee(sharp)$knee_index]], chord_knee(sharp)$cutoff)
})

test_that("chord cannot decline, and kneedle at the published S = 1 can", {
  # The contrast family 4's promise rests on, asserted rather than described: chord takes a
  # global argmin so its no-cut rate is 0 BY CONSTRUCTION, and keeping both is what makes
  # "how often does a shape rule decline on clean data?" answerable with chord pinned at 0.
  curves <- list(as.numeric(1:60), sort(withr::with_seed(7L, rexp(60L))),
                 c(rep(0.3, 40L), seq(0.9, 1, length.out = 20L)),
                 sort(withr::with_seed(8L, rnorm(60L))))
  for (v in curves) {
    expect_identical(suppressWarnings(resolve_chord_cutoff(v))$diagnostics$n_used, 60L)
    expect_false(is.na(suppressWarnings(resolve_chord_cutoff(v))$cutoff))
  }
  # S is Satopaa et al.'s published default and is NOT calibrated here; the kernel's own
  # default is that number.
  expect_identical(formals(kneedle_knee)$S, 1)
  expect_identical(kneedle_knee(as.numeric(1:60), S = 1)$status, "no_knee")
})

# resolve_chord_cutoff returns the record form -- list(cutoff, grid, n_grid) -- because a
# knee is only defined relative to the curve it was read off. Most assertions here are
# about the number it resolved; the realised grid has its own block below.
chord_cutoff <- function(...) resolve_chord_cutoff(...)$cutoff

test_that("resolve_chord_cutoff drops non-finite values, then matches the kernel", {
  value <- c(NA_real_, 0.1, 0.2, NaN, 0.3, 0.4, Inf, 0.5, 0.95)
  finite <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.95)
  expect_identical(chord_cutoff(value), chord_knee(finite)$cutoff)
})

test_that("resolve_chord_cutoff abstains (NA + warning) below three finite values", {
  expect_warning(res <- resolve_chord_cutoff(c(0.4, 0.9, NA, Inf)),
                 class = "cier_warning_insufficient_items")
  expect_identical(res$cutoff, NA_real_)
  # Nothing was walked, so there is no realised grid to report either.
  expect_identical(res$grid, NA_character_)
  expect_identical(res$n_grid, NA_integer_)
  expect_warning(resolve_chord_cutoff(rep(NA_real_, 5L)),
                 class = "cier_warning_insufficient_items")
})

test_that("resolve_chord_cutoff abstains on a constant distribution (no knee)", {
  # A deliberate deviation from the predecessor (which returned the constant value, flagging
  # everyone): a knee is undefined on a degenerate distribution, so the cutoff abstains.
  expect_warning(res <- resolve_chord_cutoff(rep(0.42, 50L)),
                 class = "cier_warning_insufficient_items")
  expect_identical(res$cutoff, NA_real_)
})

test_that("resolve_chord_cutoff is deterministic (no RNG, no jitter)", {
  vals <- withr::with_seed(11L, sort(rexp(60L)))
  expect_identical(resolve_chord_cutoff(vals), resolve_chord_cutoff(vals))
})

test_that("the chord knee differs from the share=0.05 percentile (a distinct rule)", {
  # A 40-point bulk at 0.30 then a graded 20-point ramp 0.50..1.00. The knee sits at the bulk/ramp
  # boundary (~0.3-0.5); the 95th percentile sits high in the ramp (~0.92). Different cutoff rules,
  # so a mutant aliasing chord to the percentile cannot survive: the knee is strictly the lower.
  # The knee lands on the bulk (0.30), flagging 100% -- a saturation warning (the diagnostic under
  # test below); muffled here, where only the cutoff is asserted.
  v <- c(rep(0.30, 40L), seq(0.50, 1.00, length.out = 20L))
  expect_lt(suppressWarnings(chord_cutoff(v)),
            resolve_cutoff(v, "upper", share = 0.05))
})

# ---- chord is NOT Satopaa's Kneedle (the attribution the rename records) -----
# Biemann et al. name their rule after Satopaa et al. (2011), and cier followed them. They are
# different procedures: Satopaa smooths, walks the LOCAL MAXIMA of the difference curve in order,
# and declares a knee only when the curve drops a sensitivity margin below one of them -- so it can
# stop at the first candidate, or find none. ref-kneedle-satopaa-2011.R implements that algorithm
# and has no production counterpart yet; these two tests are what stops the labels drifting back
# together.

source(test_path("..", "reference", "ref-kneedle-satopaa-2011.R"))

test_that("chord_knee and Satopaa's Kneedle cut a right-skewed sample differently", {
  # The Laz.R shape: a 90-respondent careful bulk (0.20..0.50) plus a 10-respondent careless spike
  # (0.90..1.00). The chord's global argmin sits at the top of the bulk (0.50, flagging 11); the
  # Kneedle walk stops inside the spike (0.956, flagging 5). Deterministic, no RNG -- and `spar` is
  # PINNED, not left to smooth.spline's GCV: this fixture crosses from the spike to the bulk between
  # spar 0.15 (knee 0.933) and 0.20 (knee 0.497), and GCV lands at 0.105, so a GCV optimum that
  # differs on another BLAS would invert the comparison. Counts are asserted as inequalities for the
  # same reason.
  v <- c(seq(0.20, 0.50, length.out = 90L), seq(0.90, 1.00, length.out = 10L))
  chord <- chord_knee(v)$cutoff
  kneedle <- ref_kneedle(v, spar = 0.05, curve = "convex")
  expect_identical(chord, ref_chord(v, "convex", "increasing")$value)  # chord_knee IS the chord
  expect_identical(kneedle$status, "ok")                              # ... and Kneedle found one
  expect_gt(kneedle$value, chord)                                     # ... at a higher score
  expect_gt(sum(v >= chord), sum(v >= kneedle$value))                 # cutting a wider tail
})

test_that("Satopaa's Kneedle can report no knee where the chord always returns a point", {
  # A straight line has no knee at all. The chord rule still returns its argmin (the minimum, so it
  # flags everyone); Kneedle's threshold walk finds no local maximum to clear and abstains. This is
  # the structural difference, not a numerical one. Robust to `spar`: a spline through a straight
  # line is a straight line, so any spurious local maximum is float noise, orders below the
  # S / (n - 1) margin it would have to clear.
  v <- as.numeric(1:50)
  expect_identical(chord_knee(v)$cutoff, 1)
  expect_identical(ref_kneedle(v, curve = "convex")$status, "no_knee")
})

# The oracle is the pin for the real Kneedle selector (port plan Phase 3 Wave A), so its own
# arguments need coverage before that selector exists -- an untested transcription error would
# surface as "the implementation disagrees with the oracle", and the standing rule then blames the
# implementation. These three cover the reference case and both tuning knobs.

test_that("Satopaa's Kneedle finds the analytic knee of the concave reference case", {
  # y = sqrt(x) on the unit square. The difference curve sqrt(x) - x is maximised at x = 1/4, where
  # y = 1/2 -- so on a 201-point grid the knee is index 51 and the value is exactly 0.5. This is the
  # paper's own reference orientation (concave, no reflection), derived analytically rather than
  # from the oracle.
  sq <- sqrt(seq(0, 1, length.out = 201L))
  knee <- ref_kneedle(sq, spar = 0.05, curve = "concave")
  expect_identical(knee$knee_index, 51L)
  expect_equal(knee$value, 0.5, tolerance = 1e-8)
})

test_that("the sensitivity S gates the walk (a bigger drop is demanded)", {
  # S scales the margin a local maximum must be undercut by, so raising it makes the walk skip
  # candidates it previously accepted. On the bulk/spike fixture S = 1 stops in the spike (0.956)
  # and S = 8 walks on to the bulk (0.487). A mutant ignoring S returns the same knee for both.
  v <- c(seq(0.20, 0.50, length.out = 90L), seq(0.90, 1.00, length.out = 10L))
  lenient <- ref_kneedle(v, S = 1, spar = 0.05, curve = "convex")$value
  strict <- ref_kneedle(v, S = 8, spar = 0.05, curve = "convex")$value
  expect_gt(lenient, 0.9)
  expect_lt(strict, 0.5)
})

test_that("spar changes the knee, which is why comparisons must pin it", {
  # The measurement the oracle header records, asserted rather than only written down: the same data
  # at two smoothing bandwidths gives knees on opposite sides of the bulk/spike gap. A test that
  # leaves `spar` to GCV is pinning a number it does not control.
  v <- c(seq(0.20, 0.50, length.out = 90L), seq(0.90, 1.00, length.out = 10L))
  expect_gt(ref_kneedle(v, spar = 0.05, curve = "convex")$value, 0.9)
  expect_lt(ref_kneedle(v, spar = 1.00, curve = "convex")$value, 0.5)
})

# ---- chord saturation diagnostic (the knee flags a majority) ----------------
# The percentile path surfaces an over-target realised rate (the saturation guard); the chord
# path did not. When the resolved knee would flag > 50% of scored respondents -- a strongly
# bimodal sample whose knee sits at/below the careful bulk -- resolve_chord_cutoff() now WARNS
# (reusing cier_warning_saturated_cutoff) but still RESOLVES the knee. It does NOT abstain: a
# true-majority low-quality panel should still be flagged. The realised rate is over the finite
# scores only, as mean(finite >= knee) (apply_flag's `>=`).

test_that("resolve_chord_cutoff warns but resolves when the knee flags a majority", {
  # A bottom plateau at 0.30 places the convex knee ON the plateau (knee = 0.30 = min), so flagging
  # >= it flags 100%. The flags-everyone case must still RESOLVE (warn, do not abstain), unlike the
  # percentile constant-guard abstain. mean(v >= 0.30) = 1.0 (warn); mean(v > 0.30) = 0.4 (< 0.5),
  # so a strict-`>` rate mutant would not warn here and dies on the expect_warning.
  v <- c(rep(0.30, 6L), 0.7, 0.8, 0.9, 1.0)
  expect_warning(res <- chord_cutoff(v),
                 class = "cier_warning_saturated_cutoff")
  expect_identical(res, 0.30)                                        # resolves to the knee
  expect_identical(res, ref_chord(v, "convex", "increasing")$value)  # independent oracle
  expect_false(is.na(res))                                           # NOT an abstention
  expect_gt(mean(v >= res), 0.5)                                     # the realised majority
})

test_that("resolve_chord_cutoff does not warn at exactly 50% flagged (strict > 0.5)", {
  # A convex curve whose knee flags exactly 5 / 10 = 50%. The strict `> 0.5` rule must NOT warn
  # here; a `>= 0.5` mutant would. (A symmetric split is not saturation -- the chord reading is
  # doing exactly its job.)
  v <- c(0, 1, 2, 3, 4, 5, 20, 40, 70, 110)
  knee <- ref_chord(v, "convex", "increasing")$value
  expect_identical(knee, 5)
  expect_identical(mean(v >= knee), 0.5)                              # exactly half
  expect_no_warning(res <- chord_cutoff(v),
                    class = "cier_warning_saturated_cutoff")
  expect_identical(res, 5)                                            # still resolves
})

test_that("resolve_chord_cutoff warns when the knee flags just over half (60%)", {
  # The threshold is at 50%, not some higher share: a knee flagging 6 / 10 = 60% warns. With the
  # boundary test above this pins the cut at (50%, 60%], killing a too-high threshold mutant
  # (e.g. `> 0.65`).
  v <- c(0, 1, 2, 3, 8, 30, 55, 85, 120, 160)
  knee <- ref_chord(v, "convex", "increasing")$value
  expect_identical(knee, 8)
  expect_identical(mean(v >= knee), 0.6)
  expect_warning(res <- chord_cutoff(v),
                 class = "cier_warning_saturated_cutoff")
  expect_identical(res, 8)
  # Pin the count / percent arithmetic on a NON-100% share: a hardcoded "100%" or a mis-rounded
  # percent would survive the all-flagged plateau message test alone.
  w <- tryCatch(resolve_chord_cutoff(v),
                cier_warning_saturated_cutoff = function(w) w)
  msg <- gsub("\\s+", " ", cli::ansi_strip(rlang::cnd_message(w)))
  expect_match(msg, "(8)", fixed = TRUE)             # the knee value reported
  expect_match(msg, "6 of 10 scored", fixed = TRUE)  # count over the finite scores
  expect_match(msg, "60%", fixed = TRUE)             # percent of scored respondents
})

test_that("chord saturation counts through the comparator that will do the flagging", {
  # A tie mass ON the knee is exactly what saturates the cutoff, so the diagnostic has to
  # ask the same question apply_flag() will. The plateau puts the knee at 0.30: inclusive
  # flags 10 / 10, strict flags 4 / 10. Assuming `>=` would warn "more than half" about a
  # majority the strict comparator never flags.
  v <- c(rep(0.30, 6L), 0.7, 0.8, 0.9, 1.0)
  expect_identical(mean(v >= 0.30), 1)
  expect_identical(mean(v > 0.30), 0.4)
  expect_warning(inclusive <- resolve_chord_cutoff(v, tie = "inclusive"),
                 class = "cier_warning_saturated_cutoff")
  expect_no_warning(strict <- resolve_chord_cutoff(v, tie = "strict"),
                    class = "cier_warning_saturated_cutoff")
  # The knee itself does not move -- only the count reported beside it.
  expect_identical(strict$cutoff, inclusive$cutoff)
  expect_identical(strict$cutoff, 0.30)
  # The count in the message is the comparator's, not a hardcoded `>=`.
  w <- tryCatch(resolve_chord_cutoff(v, tie = "inclusive"),
                cier_warning_saturated_cutoff = function(w) w)
  expect_identical(cier_condition_data(w)$n_flagged, 10L)
  # ... and the dispatch bundle carries the comparator down from a spec, so the spec
  # spelling reaches the same diagnostic as a direct call.
  expect_no_warning(
    resolve_cutoff_record(v, "upper", method = "chord", tie = "strict"),
    class = "cier_warning_saturated_cutoff"
  )
  expect_warning(
    resolve_cutoff_record(v, "upper", method = "chord", tie = "inclusive"),
    class = "cier_warning_saturated_cutoff"
  )
})

test_that("chord saturation reports finite-score counts and points to share", {
  # The realised rate / count is over the FINITE scores only: non-finite values are dropped before
  # both the elbow and the rate. With two non-finite values prepended to the 10-value plateau, the
  # message must read "10 of 10" (scored count), not "10 of 12" (vector length). The wording reports
  # count + percent and steers to the percentile `share` cutoff.
  v <- c(NA_real_, Inf, rep(0.30, 6L), 0.7, 0.8, 0.9, 1.0)
  w <- tryCatch(resolve_chord_cutoff(v),
                cier_warning_saturated_cutoff = function(w) w)
  msg <- gsub("\\s+", " ", cli::ansi_strip(rlang::cnd_message(w)))
  expect_match(msg, "10 of 10 scored", fixed = TRUE)   # finite-only denominator
  expect_match(msg, "100%", fixed = TRUE)              # the realised majority
  expect_match(msg, "more than half", fixed = TRUE)
  expect_match(msg, "share", fixed = TRUE)               # the remedy
})

test_that("saturation_pct never reports 100% unless every scored respondent is flagged", {
  # round(100 * n_flagged / n_scored) would show "100%" for 999 / 1000 (99.9%), contradicting the
  # "999 of 1000" count beside it; the display reaches 100 ONLY when n_flagged == n_scored. Exact
  # mid-shares round normally.
  expect_identical(saturation_pct(10L, 10L), 100)      # everyone -> 100%
  expect_identical(saturation_pct(6L, 10L), 60)        # exact half-plus -> 60%
  expect_identical(saturation_pct(999L, 1000L), 99)    # 99.9% -> 99%, never 100%
  expect_identical(saturation_pct(199L, 200L), 99)     # 99.5% rounds to 100 -> capped
})

# ---- the evaluation grid: a curve rule is under-specified without one -------
# A knee is read off a CURVE, and which curve is a choice the published recommendations
# never make. On one public 874,434-respondent Big Five sample the chord method ranges
# 5.85% to 13.5% of respondents flagged, and Kneedle 0.20% to 6.54%, by grid choice alone.
# So the grid is an argument with a declared default, and the grid actually walked is
# recorded on the index -- not reconstructed from the call.

test_that("curve_grid returns the three declared curves, always a subset of the input", {
  sorted <- c(1, 1, 1, 2, 2, 3, 4, 5, 9)
  expect_identical(curve_grid(sorted, "all", NA_integer_), sorted)
  expect_identical(curve_grid(sorted, "unique", NA_integer_), c(1, 2, 3, 4, 5, 9))
  # Thinning is in the RANK domain: evenly spaced positions, both endpoints kept.
  expect_identical(curve_grid(sorted, "thin", 3L), c(1, 2, 9))
  # Ranks, not values: a thinned grid can repeat a value where the curve is flat.
  expect_identical(curve_grid(sorted, "thin", 5L), c(1, 1, 2, 4, 9))
  # A request wider than the data keeps every rank rather than padding it.
  expect_identical(curve_grid(sorted, "thin", 2000L), sorted)
  for (g in cier_cutoff_grids()) {
    points <- curve_grid(sorted, g, 5L)
    expect_true(all(points %in% sorted), info = g)
    expect_false(is.unsorted(points), info = g)
  }
  # The switch must stay exhaustive over cier_cutoff_grids(). Falling through returns
  # NULL, which the caller's point-count guard would read as an empty curve and report as
  # a degenerate SAMPLE -- naming the wrong cause for a grid nobody implemented.
  expect_error(curve_grid(sorted, "coarse", 5L), class = "cier_error_state")
  expect_error(resolve_chord_cutoff(c(1, 2, 3, 4, 9), "coarse"),
               class = "cier_error_state")
  # A malformed grid must not be quietly swapped for the default either: defaulting
  # anything that is merely "not a set scalar" would answer a question nobody asked.
  expect_error(curve_grid(sorted, c("all", "unique"), 5L), class = "cier_error_state")
  expect_error(resolve_chord_cutoff(c(1, 2, 3, 4, 9), c("all", "unique")),
               class = "cier_error_state")
  # ... while the two genuine "unset" spellings DO take the declared default.
  expect_identical(suppressWarnings(resolve_chord_cutoff(c(1, 2, 3, 4, 9), NULL))$grid,
                   "all")
  expect_identical(
    suppressWarnings(resolve_chord_cutoff(c(1, 2, 3, 4, 9), NA_character_))$grid, "all"
  )
})

test_that("the grid moves the chord cutoff, and the realised one is recorded", {
  # Two tied plateaus then a graded ramp. On "all" the plateaus dominate the x axis and
  # the knee sits on the upper one; collapsing them to a point each re-spaces the curve
  # and the knee drops to the lower one. Same rule, same data, different cutoff.
  v <- c(rep(0.2, 60L), rep(0.25, 30L), seq(0.3, 1, length.out = 20L))
  all_grid <- suppressWarnings(resolve_chord_cutoff(v, "all"))
  uniq <- suppressWarnings(resolve_chord_cutoff(v, "unique"))
  thin <- suppressWarnings(resolve_chord_cutoff(v, "thin", 10L))
  expect_identical(all_grid$cutoff, 0.25)
  expect_identical(uniq$cutoff, 0.2)
  expect_identical(all_grid$grid, "all")
  expect_identical(all_grid$n_grid, 110L)
  expect_identical(uniq$grid, "unique")
  expect_identical(uniq$n_grid, 22L)          # 90 tied scores collapse to two
  expect_identical(thin$grid, "thin")
  expect_identical(thin$n_grid, 10L)
  # Whichever curve was walked, the cutoff is an observed score -- so apply_flag() is
  # comparing respondents against a value one of them actually has.
  for (r in list(all_grid, uniq, thin)) {
    expect_true(r$cutoff %in% v)
  }
})

test_that("the default grid is 'all', so no existing chord cutoff moved", {
  v <- c(rep(0.2, 30L), seq(0.3, 1, length.out = 20L))
  expect_identical(suppressWarnings(resolve_chord_cutoff(v)),
                   suppressWarnings(resolve_chord_cutoff(v, "all")))
  # ... and "all" is the plain kernel on every finite score, the pre-grid behaviour.
  expect_identical(suppressWarnings(resolve_chord_cutoff(v))$cutoff, chord_knee(v)$cutoff)
})

test_that("a grid that leaves under three points abstains rather than flagging everyone", {
  # Two distinct values put both unique-grid points ON the chord, so the argmin is the
  # first of them -- the sample minimum, which flags the whole sample. That is a
  # degenerate answer, not a knee, and the abstention status names the cause.
  v <- rep(c(1, 2), each = 25L)
  expect_identical(suppressWarnings(resolve_chord_cutoff(v, "all"))$cutoff, 1)
  w <- tryCatch(resolve_chord_cutoff(v, "unique"),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "too_few_grid_points")
  expect_identical(suppressWarnings(resolve_chord_cutoff(v, "unique"))$cutoff, NA_real_)
})

# ---- the abstention prose reaches the user intact ---------------------------

test_that("no abstention message carries a stray line-continuation backslash", {
  # A `hint` / `reason` is interpolated into the warning as a VALUE, and cli processes its
  # trailing-backslash line continuation only in a FORMAT string. A hint written with one
  # therefore reached the user with a literal "\" mid-sentence -- which every multi-line
  # hint in the package did until it was found here. cli collapses the newline and the
  # indentation on its own, so the continuations are simply gone; this keeps them gone.
  causes <- list(kneedle = kneedle_abstention_cause, mad = mad_abstention_cause,
                 adjbox = adjbox_abstention_cause,
                 conformal = conformal_abstention_cause,
                 max_gap = max_gap_abstention_cause)
  # Extend the fixture, not the loop: the selectors that warn inline build their message in
  # the resolver and have no cause function -- percentile and chord in R/cutoff.R, and
  # mc_null at the person-fit bridge that owns it.
  specs <- cier_cutoff_specs()
  inline <- c("percentile", "chord", "mc_null")
  # Three statuses belong to a MODULE rather than to a selector, and every carrier declares
  # them without spelling any: the eligibility module owns the support refusal across every
  # R-SUPPORT carrier, and the two vetoes in spec_resolve() own the out-of-range withdrawal
  # (across the selectors whose threshold is imported) and the evaluated-nobody withdrawal
  # (across every selector at all). All three are checked once, below.
  module_owned <- c("insufficient_support_resolution",
                    "threshold_outside_attainable_range", "no_finite_values")
  own_causes <- vapply(strsplit(specs$abstains, ";", fixed = TRUE),
                       function(s) length(setdiff(s[nzchar(s)], module_owned)) > 0L,
                       logical(1L))
  with_causes <- specs$method[own_causes & specs$user_selectable &
                                !specs$method %in% inline]
  expect_setequal(with_causes, names(causes))
  # Both module-owned causes, checked here rather than looked for in the cause functions
  # that (correctly) do not spell them.
  expect_false(grepl("\\",
                     support_abstention_cause(
                       support_resolution(as.numeric(1:8))$diagnostics
                     )$hint,
                     fixed = TRUE))
  out_of_range <- attainable_abstention_cause(
    80.8, list(min = 1, max = 12, basis = "a run cannot exceed the 12 scored items"),
    "upper"
  )
  expect_false(grepl("\\", out_of_range$hint, fixed = TRUE))
  expect_false(grepl("\\", out_of_range$reason, fixed = TRUE))
  unscored <- unscored_abstention_cause()
  expect_false(grepl("\\", unscored$hint, fixed = TRUE))
  expect_false(grepl("\\", unscored$reason, fixed = TRUE))
  # One diagnostics list carrying every key any cause function reads.
  diagnostics <- list(n_used = 40L, grid = "unique", n_grid = 3L, alpha = 0.05,
                      m_calib = 10L, m_required = 99L)
  for (method in names(causes)) {
    statuses <- split_registry_field(specs$abstains[specs$method == method])
    for (status in setdiff(statuses, module_owned)) {
      cause <- causes[[method]](status, diagnostics)
      # End to end, exactly as the user reads it.
      w <- tryCatch(
        warn_selector_abstention(method, cause, status, rlang::current_env()),
        cier_warning_insufficient_items = function(w) w
      )
      expect_false(grepl("\\", conditionMessage(w), fixed = TRUE),
                   label = paste(method, status))
    }
  }
})

test_that("a rule that evaluated nobody reports no burden, not a burden of zero", {
  # THE VALUE-BLIND SELECTORS ARE THE ONES THAT NEEDED THIS. A rule reading the scores has
  # already abstained on an all-NA column in its own vocabulary; a published threshold, a
  # literal or a chi-square quantile resolves a perfectly good number, is applied to a column
  # of NA, and would report zero flagged out of zero scored -- arithmetically the same as
  # "the threshold cleared everybody". It is not hypothetical: on a `lost` administration
  # order the whole sequence family is NA, which is the study's own registered arm.
  items <- data.frame(scale = rep(c("A", "B"), each = 6L), reverse_keyed = FALSE, max = 5L)
  x <- withr::with_seed(3L, matrix(sample.int(5L, 80L * 12L, TRUE), 80L, 12L))
  scores <- suppressWarnings(suppressMessages(
    cier_score(cier_prepare(x, items, order = "lost"),
               methods = c("cier_longstring", "cier_irv"), seed = 1L)
  ))
  expect_true(all(is.na(scores$value[, "cier_longstring"])))

  resolved <- suppressWarnings(cier_find_cutoff(scores))
  empty <- resolved$cutoffs[resolved$cutoffs$column == "cier_longstring", ]
  expect_gt(nrow(empty), 0L)
  expect_true(all(is.na(empty$cutoff)))
  expect_true(all(is.na(empty$n_flagged)))
  expect_true(all(is.na(empty$n_tied)))
  expect_false(any(empty$status == "ok"))
  # `fixed` reads no scores, so it is the one that would otherwise have resolved.
  fixed_row <- empty[empty$selector == "fixed", ]
  expect_identical(fixed_row$status, "no_finite_values")
  expect_match(fixed_row$reason, "no respondent was scored")

  # The scored column beside it is untouched: this withdraws a cut, it does not disable one.
  scored_col <- resolved$cutoffs[resolved$cutoffs$column == "cier_irv", ]
  expect_true(any(scored_col$status == "ok"))
  expect_false(anyNA(scored_col$n_flagged[scored_col$status == "ok"]))
})
