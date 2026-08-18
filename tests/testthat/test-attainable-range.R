# The attainable range, and the two answers a cutoff outside it gets.
#
# The failure this module exists for is not an abstention and is not an error: a rule
# resolves a number the statistic cannot reach, flags nobody, and reports a healthy status.
# An IMPORTED threshold there must turn its zero into an NA -- a FALSE says the rule looked
# and cleared everybody, which is the one thing that did not happen. A fence built from
# these very scores must keep its zero and be MARKED, because there the rule did look; what
# is asserted is that the two never trade places.

ar_items <- function(j, k = 5L) {
  data.frame(scale = rep(c("a", "b"), length.out = j), reverse_keyed = FALSE, max = k,
             stringsAsFactors = FALSE)
}

# The bundled BFI with its own five scales and its keying (helper-score.R): the widest
# battery the package ships, and the one that puts a registered range on ten score columns
# at once.
ar_bfi_items <- bfi_items

# A tie-heavy right-skewed longest-string score: a careful bulk with short runs and a few
# straightliners. The shape the medcouple saturates on.
ar_responses <- function(n = 120L, j = 30L, k = 5L, n_flat = 4L, seed = 20260817L) {
  responses <- withr::with_seed(seed, {
    t(vapply(seq_len(n), function(i) {
      as.numeric(sample.int(k, j, replace = TRUE))
    }, numeric(j)))
  })
  responses[seq_len(n_flat), ] <- 3
  colnames(responses) <- paste0("i", seq_len(j))
  responses
}

# ---- the ranges themselves ---------------------------------------------------

test_that("max LongString's bound is J on a gapless sequence, and tighter with gaps", {
  j <- 12L
  responses <- ar_responses(n = 20L, j = j)
  gapless <- attainable_range("cier_longstring", list(responses = responses, k = j))
  expect_identical(gapless$min, 1)
  expect_identical(gapless$max, as.numeric(j))
  expect_match(gapless$basis, "cannot exceed the 12 scored items")

  # A caller who leaves administered slots unclaimed gets the tighter bound, and is told
  # what it is. This is NOT the live bound on a gapless sequence: computing the tighter one
  # and reporting the looser would abstain on thresholds no respondent could reach.
  gapped <- responses
  gapped[, c(5L, 9L)] <- NA_real_
  tight <- attainable_range("cier_longstring", list(responses = gapped, k = j))
  expect_identical(tight$max, 4)                 # the longest unbroken stretch is 5..8 -> 4
  expect_match(tight$basis, "longest unbroken stretch")
})

test_that("the complete-matrix shortcut agrees with the sweep it skips", {
  # longest_run_available() returns ncol() without sweeping when nothing is missing. The
  # two must not be allowed to drift: every veto decision on a LongString column rides on
  # which of them answered.
  shapes <- list(matrix(1, 1L, 1L), matrix(1, 5L, 1L), matrix(1, 1L, 7L),
                 matrix(seq_len(60L), 6L, 10L), matrix(3, 40L, 25L))
  for (m in shapes) {
    expect_identical(longest_run_available(m), max(longest_present_run(m)),
                     info = paste(dim(m), collapse = "x"))
  }
  # And on a gapped matrix the shortcut does not fire, so the sweep's answer stands.
  gapped <- matrix(1, 4L, 8L)
  gapped[, 3L] <- NA_real_
  expect_identical(longest_run_available(gapped), 5L)
  expect_identical(longest_run_available(gapped), max(longest_present_run(gapped)))
  # A run breaks where kernel_longstring() breaks it, which is what makes the bound a
  # bound: a straightliner over the gapped matrix scores exactly it.
  expect_identical(max(kernel_longstring(gapped)),
                   as.numeric(longest_run_available(gapped)))
})

test_that("a range is withdrawn rather than guessed where its inputs are unreadable", {
  j <- 6L
  # No row answered two items, so IRV has no defined SD anywhere and nothing to bound.
  short <- matrix(NA_real_, 4L, j)
  short[, 1L] <- 3
  expect_null(attainable_range("cier_irv", list(responses = short, items = NULL, k = j)))
  # A constant block has a zero span, which is a bound of zero rather than no bound: every
  # score is 0 and a cut above it is genuinely out of reach.
  flat <- attainable_range("cier_irv", list(responses = matrix(3, 5L, j), items = NULL,
                                            k = j))
  expect_identical(flat$max, 0)
  # A declared `min` that does not line up with these items is ignored, exactly as a
  # mis-sized `max` is -- it describes a different block.
  d <- list(responses = matrix(c(1, 5), 4L, j),
            items = data.frame(max = rep(5L, j), min = 1L), k = j)
  expect_equal(attainable_range("cier_irv", d)$max,
               attainable_range("cier_irv", list(responses = d$responses, items = NULL,
                                                 k = j))$max)
})

test_that("the LongString bound is the MAXIMUM over respondents, never a mean", {
  # A threshold is unattainable only if NO respondent could have reached it, so a mean
  # would abstain on thresholds some respondents do reach. Here one respondent answered
  # everything and the rest answered a short prefix: the bound is the long row's.
  responses <- matrix(1, nrow = 10L, ncol = 20L)
  responses[-1L, 6:20] <- NA_real_
  range <- attainable_range("cier_longstring", list(responses = responses, k = 20L))
  expect_identical(range$max, 20)
  # The mean over respondents would be 6.4, which is less than a third of it.
  expect_lt(mean(c(20, rep(5, 9))), range$max)
})

test_that("IRV's bound is fixed by the lattice and by the SHORTEST answered row", {
  # max SD of J values in an interval of width `span`, split as evenly as the row allows:
  # span * sqrt(m (J - m) / (J (J - 1))) at m = floor(J / 2). Decreasing in J, so the
  # maximum over respondents sits at the shortest row.
  j <- 10L
  responses <- matrix(3, nrow = 5L, ncol = j)
  d <- list(responses = responses, items = ar_items(j, k = 5L), k = j)
  expected <- 4 * sqrt(5 * 5 / (10 * 9))
  expect_equal(attainable_range("cier_irv", d)$max, expected)
  expect_identical(attainable_range("cier_irv", d)$min, 0)
  # A row answering only two items can reach a wider SD than a full row can, and the bound
  # follows it.
  responses[1L, 3:j] <- NA_real_
  wider <- attainable_range("cier_irv", list(responses = responses,
                                             items = ar_items(j, k = 5L), k = j))
  expect_equal(wider$max, 4 * sqrt(1 * 1 / (2 * 1)))
  expect_gt(wider$max, expected)
  # No declared lattice: the observed span stands in, so the bound is still exact on data
  # that used the whole scale and conservative on data that did not.
  bare <- attainable_range("cier_irv", list(responses = matrix(c(1, 5), 4L, j),
                                            items = NULL, k = j))
  expect_equal(bare$max, 4 * sqrt(5 * 5 / (10 * 9)))
  # A DECLARED LATTICE MAY NEVER NARROW THE SPAN BELOW WHAT THE DATA SHOW. `min` defaults
  # to 1, so a zero-based coding declaring only `max` would otherwise register a ceiling
  # beneath scores the sample produced -- and every upper-tail rule would abstain saying
  # nobody could reach a cut dozens of them exceeded.
  zero_based <- matrix(rep(c(0, 4), length.out = 4L * j), nrow = 4L)
  narrowed <- list(responses = zero_based,
                   items = data.frame(scale = "a", reverse_keyed = FALSE,
                                      max = rep(4L, j), stringsAsFactors = FALSE),
                   k = j)
  expect_gte(attainable_range("cier_irv", narrowed)$max,
             max(matrixStats::rowSds(zero_based)))
})

test_that("classical Mahalanobis's bound is (n - 1)^2 / n, and only on complete data", {
  d <- list(responses = matrix(0, nrow = 250L, ncol = 20L), k = 20L)
  expect_identical(attainable_range("cier_mahalanobis", d)$max, 249^2 / 250)
  # One arithmetic: the ceiling reported beside the score IS the attainable maximum.
  scores <- suppressWarnings(cier_score(bfi_careless[1:120, 1:44], ar_items(44L),
                                        methods = "cier_mahalanobis"))
  dg <- scores$diagnostics[["cier_mahalanobis"]]
  expect_identical(dg$attainable$max, dg$max_possible)
  # THE IDENTITY IS THE COMPLETE-DATA ESTIMATOR'S. The kernel estimates the covariance
  # pairwise and zero-fills the centred missing cells, and the observed distances then run
  # past the closed form -- so an incomplete block registers NO range, rather than one that
  # would withdraw cuts sitting inside the scores the same record reports.
  gappy <- d
  gappy$responses[1L, 1L] <- NA_real_
  expect_null(attainable_range("cier_mahalanobis", gappy))
  responses <- bfi_careless[1:120, 1:44]
  responses[1L, 1L] <- NA
  incomplete <- suppressWarnings(cier_score(responses, ar_items(44L),
                                            methods = "cier_mahalanobis"))
  expect_null(incomplete$diagnostics[["cier_mahalanobis"]]$attainable)
  expect_false(is.null(incomplete$diagnostics[["cier_mahalanobis"]]$max_possible))
})

test_that("every shipped index registers a bound, and an unregistered one is not checked", {
  # All fourteen have one now, so the roll-call is the test: an index quietly dropping off
  # this list is a check that stopped running, which is exactly the silence the module
  # exists to prevent.
  expect_setequal(names(.cier_attainable_ranges), cier_method_specs()$method)
  # An index with no row is simply not checked, which is what a later addition inherits
  # until it earns one.
  expect_null(attainable_range("cier_not_an_index",
                               list(responses = matrix(1, 5L, 5L), k = 5L)))
  # And a registered index whose inputs are unreadable withholds rather than guesses: nobody
  # has a score, so the selector's own too-few-scores abstention is the more specific advice.
  empty <- list(responses = matrix(NA_real_, 4L, 6L), items = NULL, k = 6L)
  expect_null(attainable_range("cier_longstring", empty))
  expect_null(attainable_range("cier_irv", empty))
  expect_null(attainable_range("cier_page_time",
                               c(empty, list(page_seconds = matrix(NA_real_, 4L, 3L)))))
})

test_that("the timing pair is bounded on the end its own tail is cut at", {
  # TOTAL TIME IS CUT ON THE LOW TAIL, so the floor is the operative bound and the ceiling is
  # honestly infinite -- nothing caps how long a respondent may take. Both are true
  # statements, and `Inf` is never compared against because no rule cuts the upper tail here.
  total <- attainable_range("cier_total_time", list(seconds = c(10, 20, 30)))
  expect_identical(total$min, 0)
  expect_identical(total$max, Inf)
  expect_true(cutoff_is_attainable(1, total, "lower"))
  expect_false(cutoff_is_attainable(-376.9, total, "lower"))

  # RAPID PAGES IS A COUNT over the respondent's own TIMED pages, so the ceiling is the most
  # pages anybody was timed on -- never the width of the matrix, since a page nobody was
  # timed on is a page nobody could have raced.
  pages <- matrix(5, 4L, 6L)
  pages[, 6L] <- NA_real_                        # a page nobody was timed on
  pages[1L, 5L] <- NA_real_
  page <- attainable_range("cier_page_time", list(page_seconds = pages))
  expect_identical(page$min, 0)
  expect_identical(page$max, 5)
  expect_match(page$basis, "5 timed pages")
  # And the kernel cannot exceed it: every page rapid still scores the timed count.
  expect_identical(max(kernel_page_time(pages, rep(1L, 6L), min_seconds = 99)), page$max)
})

test_that("a lower fence below zero seconds is marked rather than reported healthy", {
  # THE DEFECT THE TIMING ROWS WERE REGISTERED FOR, end to end. Completion times are
  # right-skewed, so median - 3.5 MAD lands hundreds of seconds below zero; before the floor
  # was registered that fence resolved with `status = "ok"` and a burden of zero, which
  # reads as a sample holding nobody suspiciously fast.
  n <- 200L
  seconds <- withr::with_seed(20260818L, round(exp(rnorm(n, log(420), 0.55)), 1))
  responses <- ar_responses(n = n, j = 12L)
  scores <- suppressWarnings(suppressMessages(
    cier_score(responses, ar_items(12L), methods = "cier_total_time", seconds = seconds)
  ))
  expect_identical(scores$diagnostics[[1L]]$attainable$min, 0)
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "mad"))
  expect_lt(cuts$cutoffs$cutoff, 0)
  expect_identical(cuts$cutoffs$status, "fence_beyond_support")
  expect_identical(cuts$cutoffs$n_flagged, 0L)
  # A time cannot be negative, so every respondent was evaluated and cleared -- FALSE, not
  # NA, which is what separates this from an imported threshold nobody could reach.
  flags <- suppressWarnings(cier_flag(scores, cuts, selector = "mad"))
  expect_true(all(flags$flag %in% FALSE))
  # And the cut a sample CAN reach still resolves, so the rule is about reachability.
  reachable <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("literal", value = min(seconds) + 1))
  )
  expect_identical(reachable$cutoffs$status, "ok")
  expect_gt(reachable$cutoffs$n_flagged, 0L)
})

test_that("the correlation-valued indices carry the interval their arithmetic fixes", {
  # These bounds read no inputs, so they are the same at every scoring unit and on every
  # block -- and every one of them must be EXACT, or the veto withdraws cuts respondents
  # reached. The empty block is passed deliberately: a bound that needed the data would
  # fall over on it.
  empty <- list(responses = matrix(NA_real_, 2L, 2L), items = NULL, k = 2L)
  signed <- c("cier_psychsyn", "cier_psychant", "cier_person_total", "cier_even_odd",
              "cier_personal_reliability", "cier_ht")
  for (m in signed) {
    range <- attainable_range(m, empty)
    expect_identical(c(range$min, range$max), c(-1, 1), info = m)
    expect_true(nzchar(range$basis), info = m)
  }
  # Autocorrelation reports the largest ABSOLUTE lag correlation, Gnormed a ratio of
  # non-negative position sums, and Laz.R a count-weighted average of probabilities, so all
  # three floor at zero rather than at -1.
  for (m in c("cier_autocorrelation", "cier_gnormed", "cier_lazr")) {
    expect_identical(c(attainable_range(m, empty)$min,
                       attainable_range(m, empty)$max), c(0, 1), info = m)
  }
})

test_that("Laz.R's ceiling is 1, attained exactly, and its floor is only a containment", {
  # THE CEILING IS WHY THE ROW EXISTS. Any deterministic walk puts every one of a row's
  # transition counts in a single cell, so it scores exactly 1 -- a straightliner is the
  # degenerate case and a fixed repeating cycle the interesting one. It must be BIT-exact,
  # because a cut sitting on the ceiling has to stay attainable.
  lazr_one <- function(v) kernel_lazr(matrix(v, nrow = 1L))$value
  expect_identical(lazr_one(rep(3, 40L)), 1)
  expect_identical(lazr_one(rep(c(1, 2, 3), length.out = 40L)), 1)
  expect_identical(lazr_one(rep(c(1, 5), length.out = 41L)), 1)

  # THE FLOOR IS NOT THE MINIMUM, and that is why zero is registered rather than 1 / s. The
  # 1 / s floor is reached only by a walk taking every ordered pair of anchors equally often,
  # which needs (J - 1) to be a whole multiple of s^2. Here s = 3 and J = 10 is that length,
  # so the walk reaches 1 / 3 exactly -- and one item longer, it cannot.
  euler3 <- c(1, 1, 2, 1, 3, 2, 2, 3, 3, 1)          # every ordered pair of 1:3 once
  expect_identical(lazr_one(euler3), 1 / 3)
  expect_gt(min(vapply(seq_len(400L), function(i) {
    withr::with_seed(i, lazr_one(sample.int(3L, 11L, replace = TRUE)))
  }, numeric(1L)), na.rm = TRUE), 1 / 3)
})

test_that("no correlation-valued index ever scores outside its registered bound", {
  # WHAT MAKES THE BOUND EXACT RATHER THAN MERELY TRUE OF THE DEFINITION. Every one of
  # these is computed as a masked sum of cross-products, which drifts a few ulp past the
  # interval on a collinear row unless it is clamped -- and a percentile cut lands on
  # exactly such a value whenever a block of rows sits at the extreme, so an unclamped
  # score would have the veto withdraw a cut the sample demonstrably produced.
  j <- 12L
  items <- data.frame(scale = rep(c("a", "b", "c"), each = 4L), reverse_keyed = FALSE,
                      min = 1L, max = 5L, stringsAsFactors = FALSE)
  responses <- ar_responses(n = 40L, j = j)
  responses[1:6, ] <- rep(c(1, 5), length.out = j)   # collinear pairs, |r| = 1 exactly
  responses[7:10, ] <- 3
  survey <- suppressWarnings(suppressMessages(
    cier_score(responses, items, methods = c("cier_even_odd", "cier_personal_reliability",
                                             "cier_autocorrelation"))
  ))
  scale <- suppressWarnings(suppressMessages(
    cier_score(responses, items, by = "scale",
               methods = c("cier_psychsyn", "cier_psychant", "cier_person_total"),
               control = list(cier_psychsyn = list(critical_r = 0.1),
                              cier_psychant = list(critical_r = 0.1)))
  ))
  for (scores in list(survey, scale)) {
    for (i in seq_along(scores$diagnostics)) {
      range <- scores$diagnostics[[i]]$attainable
      values <- scores$value[, i]
      values <- values[!is.na(values)]
      expect_true(all(values >= range$min & values <= range$max),
                  info = colnames(scores$value)[[i]])
    }
  }
  # And the clamp is what does it, NA-preserving, so an abstention still abstains.
  expect_identical(clamp_correlation(c(-1 - 1e-15, 0.5, 1 + 1e-15, NA_real_)),
                   c(-1, 0.5, 1, NA_real_))
  # THE HAZARD THAT FIXES THE CLAMP'S PLACE IN EVERY KERNEL: it maps an infinity onto a
  # PERFECT correlation. A zero denominator -- the variance terms are pmax()-clamped to
  # exactly zero while the numerator keeps its cancellation residue -- must therefore reach
  # each kernel's `!is.finite` guard before the clamp does, or an undefined score becomes
  # the most extreme one the index can report.
  expect_identical(clamp_correlation(c(Inf, -Inf)), c(1, -1))
  for (kernel in list(kernel_person_total, function(x) kernel_psychsyn(x, 0.1, "syn"))) {
    flat <- matrix(3, 6L, 8L)
    expect_true(all(is.na(suppressWarnings(kernel(flat))$value)))
  }
})

# ---- the veto ----------------------------------------------------------------

test_that("a data-driven fence outside the range resolves, marked rather than withdrawn", {
  # THE CASE THE ABSTENTION DOCTRINE COULD NOT CATCH, on real bundled data: IRV is bounded
  # above by the response lattice, and at the paper's own default width both robust fences
  # land past that bound. The fence was built from these respondents' own scores, so the
  # rule did measure every one of them; what it may not do is report the resulting zero as
  # an ordinary "ok".
  scores <- suppressWarnings(cier_score(bfi_careless[, 1:44], ar_items(44L),
                                        methods = "cier_irv"))
  values <- scores$value[, 1L]
  bound <- scores$diagnostics[[1L]]$attainable$max
  fence <- mad_fence(values, "upper")$cutoff
  expect_gt(fence, bound)
  expect_identical(sum(values >= fence, na.rm = TRUE), 0L)

  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "mad"))
  at <- which(cuts$cutoffs$direction == "upper")
  upper <- cuts$cutoffs[at, , drop = FALSE]
  expect_identical(upper$status, "fence_beyond_support")
  expect_identical(upper$cutoff, fence)
  # Resolved, so no reason and a real burden -- of zero, which is the whole point.
  expect_identical(upper$reason, NA_character_)
  expect_identical(upper$n_flagged, 0L)
  # The realised multiplier is the finding, so it is beside the fence rather than only in
  # the message -- and a MARKED fence needs it more than a withdrawn one, since its row
  # otherwise reads as a rule that looked at everybody and found nothing.
  dg <- cuts$diagnostics[[at]]
  expect_identical(dg$range_max, bound)
  expect_equal(dg$range_multiple, fence / bound)
  # The mad fence's own diagnostics survive the marking.
  expect_false(is.na(dg$median) || is.na(dg$mad))
  # And the flags are FALSE, not NA: everybody scored was evaluated against it.
  flags <- suppressWarnings(cier_flag(scores, cuts, selector = "mad"))
  expect_true(all(flags$flag %in% FALSE))
  expect_identical(sum(!is.na(values)), nrow(bfi_careless))
})

test_that("a published threshold longer than the instrument abstains", {
  # A LongString cut-off longer than the block it is applied to is arithmetically
  # unreachable, so the rule abstains rather than silently returning zero flags. Family 1
  # needed an abstention vocabulary before it had anywhere to say so.
  j <- 8L
  responses <- ar_responses(n = 60L, j = j)
  scores <- suppressWarnings(cier_score(responses, ar_items(j),
                                        methods = "cier_longstring"))
  cuts <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("literal", value = 12))
  )
  expect_identical(cuts$cutoffs$status, "threshold_outside_attainable_range")
  expect_identical(cuts$cutoffs$cutoff, NA_real_)
  # A threshold the instrument CAN reach still cuts, so the rule is about reachability and
  # not about family 1.
  reachable <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("literal", value = 5))
  )
  expect_identical(reachable$cutoffs$status, "ok")
  expect_identical(reachable$cutoffs$cutoff, 5)
})

test_that("the bound is the SCORING UNIT's, so a scale cell is not the survey's", {
  # A two-item scale makes thresholds unreachable that the whole instrument reaches
  # easily, which is what registering per (index, scoring unit, design) is for: a
  # survey-level bound inherited by a scale cell abstains on nothing and is wrong in the
  # direction that hides the failure.
  j <- 8L
  responses <- ar_responses(n = 60L, j = j)
  items <- data.frame(scale = rep(c("s1", "s2", "s3", "s4"), each = 2L),
                      reverse_keyed = FALSE, max = 5L, stringsAsFactors = FALSE)
  survey <- suppressWarnings(cier_score(responses, items, methods = "cier_irv"))
  per_scale <- suppressWarnings(cier_score(responses, items, methods = "cier_irv",
                                           by = "scale"))
  scale_max <- vapply(per_scale$diagnostics, function(d) d$attainable$max, numeric(1L))
  # Two items can reach a WIDER SD than eight can, which is why the bound cannot be
  # inherited in either direction.
  expect_true(all(scale_max > survey$diagnostics[[1L]]$attainable$max))
  expect_equal(unname(scale_max), rep(4 * sqrt(1 * 1 / (2 * 1)), length(scale_max)))
  expect_true(all(vapply(per_scale$diagnostics,
                         function(d) grepl("2 items", d$attainable$basis), logical(1L))))
})

test_that("the veto asks about the THRESHOLD, never about the comparator", {
  range <- list(min = 1, max = 12, basis = "a run cannot exceed the 12 scored items")
  # A cut sitting exactly ON the ceiling is a cut respondents reach. Whether the strict
  # comparator then flags them is a different question, and one the record already answers
  # as `n_flagged` beside `n_tied` -- folding it in here withdrew cuts the sample
  # demonstrably attained, and hit `conformal` hardest, since its comparator is forced
  # strict and its order statistic lands on the ceiling routinely on a bounded index.
  expect_true(cutoff_is_attainable(12, range, "upper"))
  expect_true(cutoff_is_attainable(1, range, "lower"))
  expect_false(cutoff_is_attainable(12.5, range, "upper"))
  expect_false(cutoff_is_attainable(0.5, range, "lower"))
  # A NON-FINITE cutoff passes untouched, and the two cases are different answers:
  # NA is an abstention some other rule already made, and +/-Inf is conformal's
  # `alpha_unattainable` -- everybody evaluated, nobody flagged, which is a decision.
  expect_true(cutoff_is_attainable(NA_real_, range, "upper"))
  expect_true(cutoff_is_attainable(Inf, range, "upper"))
  expect_true(cutoff_is_attainable(-Inf, range, "lower"))
  expect_true(cutoff_is_attainable(99, NULL, "upper"))
})

test_that("a strict cut on the ceiling resolves, and reports its tie mass", {
  # The package's own documented tie example: a 2.5% budget puts the longest-string cut on
  # the scale maximum, where 18 perfect straightliners sit exactly. `strict` flags nobody
  # -- a finding about the sample -- and must not be reported as a threshold nobody could
  # have reached.
  scores <- suppressWarnings(cier_score(bfi_careless[, 1:44], ar_items(44L),
                                        methods = "cier_longstring"))
  expect_identical(scores$diagnostics[[1L]]$attainable$max, 44)
  strict <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("percentile", share = 0.025,
                                                  tie = "strict"))
  )
  expect_identical(strict$cutoffs$status, "ok")
  expect_identical(strict$cutoffs$cutoff, 44)
  expect_identical(strict$cutoffs$n_flagged, 0L)
  expect_identical(strict$cutoffs$n_tied, 18L)
  # And the inclusive cut on the same scores flags the tie block, which is the contrast
  # the two comparators exist to make visible.
  inclusive <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("percentile", share = 0.025))
  )
  expect_identical(inclusive$cutoffs$n_flagged, 18L)
})

test_that("conformal's flags-nobody DECISION survives the veto", {
  # `alpha_unattainable` resolves a +/-Inf cutoff that flags nobody and evaluates
  # everybody. It is deliberately absent from cier_cutoff_statuses() for that reason, and
  # withdrawing it would make the one non-abstaining "flags nobody" outcome in the package
  # indistinguishable from an abstention.
  scores <- suppressWarnings(cier_score(bfi_careless[, 1:44], ar_items(44L),
                                        methods = "cier_longstring"))
  calib <- scores$value[1:40, 1L]
  cuts <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("conformal", alpha = 0.01,
                                                  calib = calib))
  )
  expect_identical(cuts$cutoffs$status, "alpha_unattainable")
  expect_identical(cuts$cutoffs$cutoff, Inf)
  expect_identical(cuts$cutoffs$n_flagged, 0L)
  flags <- cier_flag(scores, cuts)
  # Everybody was EVALUATED, so the flags are FALSE and not NA -- the mirror image of the
  # substitution this module exists to prevent.
  expect_true(all(flags$flag %in% FALSE))
})

test_that("the multiplier is reported only where it means something", {
  range <- list(min = 0, max = 12, basis = "b")
  expect_equal(attainable_multiple(80.8, range, "upper"), 80.8 / 12)
  # A lower cut against a zero minimum has no ratio to report, so the two numbers are the
  # honest form and the message says so instead.
  expect_identical(attainable_multiple(-0.5, range, "lower"), NA_real_)
  expect_identical(attainable_multiple(5, list(min = 0, max = 0, basis = "b"), "upper"),
                   NA_real_)
  expect_match(attainable_abstention_cause(80.8, range, "upper")$reason,
               "x the attainable maximum of 12")
  expect_match(attainable_abstention_cause(-0.5, range, "lower")$reason,
               "past an attainable minimum of 0")
  # Both answers report the same arithmetic in the same words, so a withdrawn cut and a
  # marked one cannot be read as different findings about the same distance.
  expect_match(fence_beyond_support_cause(80.8, range, "upper")$finding,
               "x the attainable maximum of 12")
  expect_null(fence_beyond_support_cause(80.8, range, "upper")$reason)
})

test_that("no registered range excludes a score its own column produced", {
  # THE ONE CHECK THAT CATCHES A WRONG BOUND, over the whole battery at both resolutions. A
  # bound may be wider than any respondent reaches -- that only declines to fire -- but a
  # bound TIGHTER than the observed scores would withdraw or mark cuts the sample
  # demonstrably attained, and every registered row has to be safe from that at once.
  items <- ar_bfi_items()
  for (by in c("survey", "scale")) {
    scores <- suppressWarnings(suppressMessages(
      cier_score(bfi_careless[, 1:44], items, by = by, seed = 1)
    ))
    registered <- 0L
    for (i in seq_along(scores$diagnostics)) {
      range <- scores$diagnostics[[i]]$attainable
      if (is.null(range)) next
      registered <- registered + 1L
      values <- scores$value[, i]
      values <- values[!is.na(values)]
      column <- colnames(scores$value)[[i]]
      expect_true(range$min <= range$max, info = column)
      if (length(values) == 0L) next
      expect_gte(min(values), range$min)
      expect_lte(max(values), range$max)
    }
    expect_gt(registered, 0L)
  }
})

test_that("a fence beyond support flags nobody, which is what its hint promises", {
  # The marker RESOLVES the cut, and the warning it carries tells the reader that none of
  # the respondents could have been flagged. That sentence is only true while the bound is
  # right, so the burden it promises is asserted rather than assumed: under a bound too
  # tight the cut would be real, the flags would be real, and the hint would be a lie.
  items <- ar_bfi_items()
  scores <- suppressWarnings(suppressMessages(
    cier_score(bfi_careless[, 1:44], items, seed = 1)
  ))
  rows <- as.data.frame(suppressWarnings(cier_find_cutoff(scores)))
  marked <- rows[rows$status == "fence_beyond_support", , drop = FALSE]
  expect_gt(nrow(marked), 0L)
  expect_true(all(marked$n_flagged == 0L))
  expect_true(all(marked$n_tied == 0L))
  expect_true(all(is.finite(marked$cutoff)))
  expect_true(all(is.na(marked$reason)))
  # And every marked row came from a rule that reads these scores; an imported threshold
  # there is withdrawn instead.
  expect_true(all(!range_veto_abstains(marked$family)))
})

test_that("the marker rides on the public record, not only in the printed prose", {
  # The study reports whether a threshold lies beyond attainable support beside the
  # realised burden, so it has to be a value on the flat frame rather than a sentence.
  scores <- suppressWarnings(cier_score(bfi_careless[, 1:44], ar_items(44L),
                                        methods = "cier_irv"))
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "mad"))
  flat <- as.data.frame(cuts)
  beyond <- flat$status == "fence_beyond_support"
  expect_true(any(beyond))
  # Beside the burden, and the burden is a real zero rather than an NA.
  expect_true(all(flat$n_flagged[beyond] == 0L))
  expect_true(all(is.finite(flat$cutoff[beyond])))
  # The bound it passed is machine-readable too, one diagnostics entry per row.
  expect_identical(length(cuts$diagnostics), nrow(flat))
  for (i in which(beyond)) {
    expect_false(is.na(cuts$diagnostics[[i]]$range_max))
    expect_true(nzchar(cuts$diagnostics[[i]]$range_basis))
  }
})

test_that("a fence below -1 on a correlation index is caught, not called healthy", {
  # The gap the ranges close: psychsyn and person-total are within-person correlations
  # bounded by [-1, 1], and MAD resolves lower fences below -1 on both. With no range
  # registered those rows reported `status = "ok"`, no reason and a zero burden over a few
  # hundred scored respondents -- exactly the failure the veto exists to prevent.
  items <- data.frame(scale = rep(c("s1", "s2", "s3", "s4"), each = 11L),
                      reverse_keyed = FALSE, min = 1L, max = 5L, stringsAsFactors = FALSE)
  scores <- suppressWarnings(suppressMessages(
    cier_score(bfi_careless[, 1:44], items, by = "scale",
               methods = c("cier_psychsyn", "cier_person_total"),
               control = list(cier_psychsyn = list(critical_r = 0.3)))
  ))
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "mad"))
  flat <- as.data.frame(cuts)
  below <- flat$cutoff < -1
  expect_true(any(below))
  expect_true(all(flat$status[below] == "fence_beyond_support"))
  expect_true(all(flat$n_flagged[below] == 0L))
  for (i in which(below)) {
    expect_identical(cuts$diagnostics[[i]]$range_min, -1)
  }
})

test_that("the out-of-range abstention is declared by exactly the selectors that make it", {
  # A row advertising a decline it cannot make is the same wrong answer as a row omitting
  # one it can. The veto is applied in ONE place over every resolved cutoff, but it only
  # WITHDRAWS for a threshold imported from outside this sample, so the vocabulary follows
  # the family rather than covering every row.
  specs <- cier_cutoff_specs()
  declared <- vapply(strsplit(specs$abstains, ";", fixed = TRUE),
                     function(s) "threshold_outside_attainable_range" %in% s, logical(1L))
  expect_identical(specs$method[declared],
                   c("fixed", "chisq", "mc_null", "conformal", "literal"))
  expect_identical(declared, range_veto_abstains(specs$family))
  expect_true("threshold_outside_attainable_range" %in% cier_cutoff_statuses())
  # The marker is NOT in that vocabulary: it resolves a cutoff everybody was evaluated
  # against, so listing it would make a decision indistinguishable from an abstention --
  # the same reason conformal's unattainable alpha is absent.
  expect_false("fence_beyond_support" %in% cier_cutoff_statuses())
})

test_that("the veto's branch is keyed on the family, and defaults to abstaining", {
  # Stated as the families that RESOLVE, so a family added later inherits the abstention:
  # an imported threshold is the case the veto was built for, and defaulting a new family
  # to the marker would let exactly that case through unannounced.
  expect_false(range_veto_abstains("robust_tail"))
  expect_false(range_veto_abstains("review_budget"))
  expect_false(range_veto_abstains("shape_gap"))
  expect_true(range_veto_abstains("conventional"))
  expect_true(range_veto_abstains("calibrated"))
  expect_true(range_veto_abstains("a_family_nobody_has_declared_yet"))
  # And the names are the registry's own: a renamed family would otherwise send every
  # selector silently back to abstaining, which is safe but is not the rule written here.
  expect_true(all(.cier_sample_referenced_families %in% cier_cutoff_families()))
})

test_that("a conformal cut off another sample's scores abstains, being an import", {
  # The selector whose cut is an order statistic of the CALIBRATION sample and not of the
  # scores being cut, so a bank taken on a longer instrument reaches past what this one
  # can. It is a number from elsewhere, so it withdraws exactly as a published one does.
  long <- suppressWarnings(cier_score(bfi_careless[, 1:44], ar_items(44L),
                                      methods = "cier_longstring"))
  short <- suppressWarnings(cier_score(bfi_careless[, 1:8], ar_items(8L),
                                       methods = "cier_longstring"))
  expect_identical(short$diagnostics[[1L]]$attainable$max, 8)
  cuts <- suppressWarnings(cier_find_cutoff(
    short, method = cier_cutoff("conformal", alpha = 0.02, calib = long$value[, 1L])
  ))
  expect_identical(cuts$cutoffs$status, "threshold_outside_attainable_range")
  expect_identical(cuts$cutoffs$cutoff, NA_real_)
})
