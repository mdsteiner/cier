# The attainable range, and the abstention a cutoff outside it makes.
#
# The failure this module exists for is not an abstention and is not an error: a rule
# resolves a number the statistic cannot reach, flags nobody, and reports a healthy status.
# So most of what is asserted here is that the ZERO turns into an NA -- a FALSE there says
# the rule looked and cleared everybody, which is the one thing that did not happen.

ar_items <- function(j, k = 5L) {
  data.frame(scale = rep(c("a", "b"), length.out = j), reverse_keyed = FALSE, max = k,
             stringsAsFactors = FALSE)
}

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

test_that("an index with no exact bound registers none, and is not checked", {
  # A loose bound is worse than none: it turns "this rule flagged nobody" into "this rule
  # was not asked", which is the same substitution in the other direction.
  expect_null(attainable_range("cier_person_total",
                               list(responses = matrix(1, 5L, 5L), k = 5L)))
  expect_null(attainable_range("cier_lazr", list(responses = matrix(1, 5L, 5L), k = 5L)))
  # And a block nobody answered has no bound either: nobody has a score, so the selector's
  # own too-few-scores abstention is the more specific advice.
  empty <- list(responses = matrix(NA_real_, 4L, 6L), items = NULL, k = 6L)
  expect_null(attainable_range("cier_longstring", empty))
  expect_null(attainable_range("cier_irv", empty))
})

# ---- the veto ----------------------------------------------------------------

test_that("a data-driven fence outside the range abstains rather than flagging nobody", {
  # THE CASE THE ABSTENTION DOCTRINE COULD NOT CATCH, on real bundled data: IRV is bounded
  # above by the response lattice, and at the paper's own default width both robust fences
  # land past that bound. Before this rule they resolved, reported `status = "ok"` and
  # flagged nobody -- a wrong answer wearing a healthy status.
  scores <- suppressWarnings(cier_score(bfi_careless[, 1:44], ar_items(44L),
                                        methods = "cier_irv"))
  values <- scores$value[, 1L]
  bound <- scores$diagnostics[[1L]]$attainable$max
  fence <- mad_fence(values, "upper")$cutoff
  expect_gt(fence, bound)
  expect_identical(sum(values >= fence, na.rm = TRUE), 0L)

  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "mad"))
  upper <- cuts$cutoffs[cuts$cutoffs$direction == "upper", , drop = FALSE]
  expect_identical(upper$status, "threshold_outside_attainable_range")
  expect_identical(upper$cutoff, NA_real_)
  expect_match(upper$reason, "outside the attainable range")
  # The realised multiplier is the finding, so it is beside the fence rather than only in
  # the message.
  dg <- cuts$diagnostics[[which(cuts$cutoffs$direction == "upper")]]
  expect_identical(dg$range_max, bound)
  expect_equal(dg$range_multiple, fence / bound)
  # And the flags are NA, not FALSE: nobody was evaluated.
  flags <- cier_flag(scores, cuts)
  expect_true(all(is.na(flags$flag)))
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
})

test_that("every selector declares the out-of-range abstention it can be made to raise", {
  # The veto is applied in ONE place over every resolved cutoff, so the vocabulary has to
  # cover every row rather than the conventional ones alone -- confining it to family 1 was
  # the mistake this module corrects.
  specs <- cier_cutoff_specs()
  declared <- vapply(strsplit(specs$abstains, ";", fixed = TRUE),
                     function(s) "threshold_outside_attainable_range" %in% s, logical(1L))
  expect_true(all(declared))
  expect_true("threshold_outside_attainable_range" %in% cier_cutoff_statuses())
})
