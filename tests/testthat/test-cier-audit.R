# Tests for cier_audit() -- the design record printed before anything is computed.
#
# Trust model. The audit computes nothing new: it is (1) ARITHMETIC ON THE DESIGN, checked
# against ref-design-fingerprint.R, which counts every quantity the other way round; and
# (2) TWO DERIVATIONS THE PACKAGE ALREADY OWNS, re-used rather than restated -- the payload
# skip reason cier_screen() records, and R/eligibility.R's structural rules. So the tests
# that matter most are the ones asserting the audit CANNOT disagree with either: a screen's
# `$skipped` is exactly the audit's payload and backend-limit rows, and a cell the audit
# calls ineligible is a cut the cutoff layer withdraws.
#
# The three-valued `eligible` is the other contract: NA is "undecided", not "no". Two of
# the four rules read the scores, which do not exist when a design is audited.

source(test_path("..", "reference", "ref-design-fingerprint.R"))

# 44 five-point BFI items in five keyed scales -- the bundled sample, which is also the
# fixture the documented longest-string finding is measured on.
audit_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L,
             stringsAsFactors = FALSE)
}

audit_responses <- function(rows = seq_len(394L)) {
  m <- as.matrix(bfi_careless[rows, 1:44])
  storage.mode(m) <- "double"
  m
}

# A {5,9} mixed battery over four scales -- the condition four of the fifteen study
# datasets are in (kay_s2, kay_s5, osp_dass, peer_2022).
mixed_items <- function() {
  data.frame(scale = rep(c("A", "B", "C", "D"), each = 11L),
             reverse_keyed = rep(c(FALSE, TRUE), times = 22L),
             max = c(rep(5L, 20L), rep(9L, 24L)), stringsAsFactors = FALSE)
}

mixed_responses <- function(n = 200L) {
  withr::with_seed(20260804L, {
    m <- cbind(matrix(sample.int(5L, n * 20L, replace = TRUE), n, 20L),
               matrix(sample.int(9L, n * 24L, replace = TRUE), n, 24L))
  })
  storage.mode(m) <- "double"
  m
}

# ---- schema ------------------------------------------------------------------

test_that("cier_audit returns a cier_design with the pinned schema", {
  design <- cier_audit(audit_responses(), audit_items())
  expect_s3_class(design, "cier_design")
  expect_identical(names(design), c("fingerprint", "indices", "cells", "budgets"))
  expect_identical(
    names(design$indices),
    c("index", "computable", "cause", "reason", "order_sensitive", "lattice", "note",
      "n_scored", "n_distinct", "n_upper", "mad")
  )
  expect_identical(names(design$cells),
                   c("index", "selector", "eligible", "status", "rule"))
  expect_identical(names(design$budgets), c("share", "n_required", "resolvable"))
  # Every index appears exactly once, in registry order, and every vocabulary holds.
  expect_identical(design$indices$index, cier_method_specs()$method)
  expect_true(all(design$indices$cause %in% cier_design_causes()))
  expect_true(all(design$indices$lattice %in% cier_lattice_exposures()))
  expect_true(all(design$cells$status %in%
                    c(cier_eligibility_statuses(), "not_evaluated")))
  expect_true(all(design$cells$rule[!is.na(design$cells$rule)] %in%
                    cier_eligibility_rules()))
  # `computable` and `cause` are one fact stated twice; they must never come apart.
  expect_identical(design$indices$computable, design$indices$cause == "ok")
})

# ---- the fingerprint against the oracle --------------------------------------

test_that("the fingerprint counts what the oracle counts, the other way round", {
  cases <- list(
    bundled = list(responses = audit_responses(), items = audit_items()),
    mixed = list(responses = mixed_responses(), items = mixed_items()),
    no_items = list(responses = audit_responses(1:120), items = NULL)
  )
  # A design with holes in it, including a respondent who answered nothing and an item
  # nobody answered -- the two counts a "share missing" alone cannot report.
  holed <- audit_responses(1:60)
  holed[3L, ] <- NA
  holed[, 7L] <- NA
  holed[10:20, 2L] <- NA
  cases$holed <- list(responses = holed, items = audit_items())
  for (nm in names(cases)) {
    fp <- cier_audit(cases[[nm]]$responses, cases[[nm]]$items)$fingerprint
    want <- ref_missing(cases[[nm]]$responses)
    for (key in names(want)) {
      expect_identical(as.integer(fp[[key]]), as.integer(want[[key]]),
                       info = paste(nm, key))
    }
    expect_identical(fp$n, nrow(cases[[nm]]$responses), info = nm)
    expect_identical(fp$k, ncol(cases[[nm]]$responses), info = nm)
    expect_identical(fp$categories, ref_categories(cases[[nm]]$items, fp$k), info = nm)
    expect_identical(fp$mixed_lattice, ref_mixed_lattice(cases[[nm]]$items, fp$k),
                     info = nm)
    # The oracle SEARCHES a 1e-5 grid where the fingerprint uses the closed form, so it
    # can only place the answer to the grid step.
    expect_lt(abs(fp$min_share - ref_min_share(fp$n)), 1e-5, label = nm)
  }
})

test_that("the review budgets resolve exactly where an order statistic exists", {
  for (n in c(1L, 9L, 10L, 11L, 39L, 40L, 41L, 99L, 100L, 101L, 394L)) {
    budgets <- design_budgets(n)
    expect_identical(budgets$share, cier_review_budgets(), info = n)
    expect_identical(budgets$resolvable,
                     vapply(budgets$share, function(s) ref_budget_resolvable(n, s),
                            logical(1L)),
                     info = n)
  }
  # And the count the table reports is the count the resolver abstains on -- one
  # arithmetic, so a budget the audit calls resolvable is one that cuts.
  for (share in cier_review_budgets()) {
    n_required <- design_budgets(1L)$n_required[design_budgets(1L)$share == share]
    scores <- as.numeric(seq_len(n_required))
    expect_false(is.na(suppressWarnings(
      resolve_percentile_cutoff(scores, "upper", share, rlang::current_env())
    )), info = share)
    expect_true(is.na(suppressWarnings(
      resolve_percentile_cutoff(scores[-1L], "upper", share, rlang::current_env())
    )), info = share)
  }
})

test_that("an undeclared response lattice is unknown, not homogeneous", {
  # The distinction the whole mixed-lattice report rests on. `items` without `max` says
  # nothing about the battery's formats, and reporting FALSE there would promote silence
  # into a declaration of homogeneity.
  responses <- mixed_responses()
  bare <- data.frame(scale = rep(c("A", "B", "C", "D"), each = 11L),
                     stringsAsFactors = FALSE)
  fp <- cier_audit(responses, bare)$fingerprint
  expect_true(is.na(fp$mixed_lattice))
  expect_null(fp$categories)
  # The observed spans are offered instead, and they are a floor rather than a reading.
  expect_equal(fp$observed_lattice, c(5, 9))
  expect_true(isTRUE(cier_audit(responses, mixed_items())$fingerprint$mixed_lattice))
  expect_false(cier_audit(audit_responses(), audit_items())$fingerprint$mixed_lattice)
})

test_that("administration order is reported, never inferred", {
  responses <- audit_responses(1:60)
  items <- audit_items()
  fp <- cier_audit(responses, items)$fingerprint
  expect_false(fp$order_known)
  expect_true(is.na(fp$order_matches_columns))
  items$order <- seq_len(44L)
  fp <- cier_audit(responses, items)$fingerprint
  expect_true(fp$order_known)
  expect_true(fp$order_matches_columns)
  # The case worth catching: an order that contradicts the column order. cier scores the
  # columns either way, so the audit is the only thing that can say so.
  items$order <- rev(seq_len(44L))
  fp <- cier_audit(responses, items)$fingerprint
  expect_true(fp$order_known)
  expect_false(fp$order_matches_columns)
  # A column recording nothing is a typed error, not a column quietly ignored.
  items$order <- rep(1L, 44L)
  expect_error(cier_audit(responses, items), class = "cier_error_input")
  items$order <- seq_len(44L) + 0.5
  expect_error(cier_audit(responses, items), class = "cier_error_input")
  # Exactly the three sequence-reading indices declare the dependence.
  specs <- cier_method_specs()
  expect_setequal(specs$method[specs$order_sensitive],
                  c("cier_longstring", "cier_autocorrelation", "cier_lazr"))
})

# ---- per-index computability -------------------------------------------------

test_that("an absent payload is the only reason the default battery cannot run", {
  design <- cier_audit(audit_responses(), audit_items())
  out <- design$indices[!design$indices$computable, , drop = FALSE]
  expect_identical(out$index,
                   c("cier_total_time", "cier_page_time", "cier_attention"))
  expect_true(all(out$cause == "payload"))
  # Supplying a payload makes its index computable, and nothing else moves.
  with_times <- cier_audit(audit_responses(), audit_items(),
                           seconds = rep(300, 394L))
  expect_true(with_times$indices$computable[
    with_times$indices$index == "cier_total_time"
  ])
  expect_identical(sum(with_times$indices$computable),
                   sum(design$indices$computable) + 1L)
})

test_that("the three kinds of obstacle are told apart, because they are fixed differently", {
  # A payload nobody supplied.
  bare <- cier_audit(audit_responses())
  expect_identical(bare$indices$cause[bare$indices$index == "cier_gnormed"], "payload")
  # A backend that can read the metadata and still cannot score it.
  mixed <- cier_audit(mixed_responses(), mixed_items())
  gnormed <- mixed$indices[mixed$indices$index == "cier_gnormed", , drop = FALSE]
  expect_identical(gnormed$cause, "backend_limit")
  expect_identical(gnormed$reason, single_ncat_reason())
  # A metadata frame that cannot serve the index. cier_screen() does NOT skip these -- the
  # index's typed error surfaces -- which is why they carry their own cause.
  one_scale <- audit_items()
  one_scale$scale <- "only"
  design <- cier_audit(audit_responses(1:60), one_scale)
  blocked <- design$indices[design$indices$cause == "metadata", , drop = FALSE]
  expect_setequal(blocked$index,
                  c("cier_even_odd", "cier_personal_reliability"))
  expect_error(
    suppressWarnings(suppressMessages(
      cier_screen(audit_responses(1:60), one_scale, methods = "cier_even_odd")
    )),
    class = "cier_error_input"
  )
})

test_that("the scale-count obstacle names exactly the indices that raise on one scale", {
  # cier_methods_requiring_scales() is a two-row list rather than a registry column, so it
  # is pinned behaviourally: every metadata index is run against a one-scale frame, and the
  # ones that raise must be exactly the ones the audit blocks.
  responses <- audit_responses(1:60)
  one_scale <- audit_items()
  one_scale$scale <- "only"
  raised <- vapply(cier_methods_requiring_items(), function(method) {
    out <- tryCatch(
      suppressWarnings(suppressMessages(
        do.call(method, list(responses, one_scale, cutoff = "none"))
      )),
      cier_error = function(e) e
    )
    inherits(out, "cier_error")
  }, logical(1L))
  expect_setequal(names(raised)[raised], cier_methods_requiring_scales())
})

test_that("a design-level skip never pre-empts an error the index would raise", {
  # The invariant behind the three causes: `backend_limit` lets cier_screen() skip an index
  # BEFORE it runs, so anything the audit reads to reach that verdict must be data the
  # index's own validators would have accepted. Two ways to get that wrong, both regressions
  # once the screen stopped calling the index to find out.
  responses <- audit_responses(1:60)
  colnames(responses) <- names(bfi_careless)[1:44]
  mixed <- audit_items()
  mixed$max <- c(rep(5L, 22L), rep(9L, 22L))

  # (1) A `max` check_items_max_personfit() rejects (max < min + 1) must leave the lattice
  # UNKNOWN, or the audit reports Gnormed's mixed-battery refusal in place of the input
  # error that actually stops it.
  degenerate <- mixed
  degenerate$max[[1L]] <- 1L
  design <- cier_audit(responses, degenerate)
  expect_true(is.na(design$fingerprint$mixed_lattice))
  expect_identical(design$indices$cause[design$indices$index == "cier_gnormed"], "ok")
  expect_error(suppressWarnings(suppressMessages(
    cier_screen(responses, degenerate, methods = "cier_gnormed")
  )), class = "cier_error_input")

  # (2) A misaligned `items` frame is check_items_frame()'s error, and the audit must see
  # the frame as unusable rather than reading a lattice off it.
  misaligned <- mixed
  misaligned$item <- paste0("not_", names(bfi_careless)[1:44])
  design <- cier_audit(responses, misaligned)
  expect_identical(design$fingerprint$items, "unusable")
  expect_identical(design$indices$cause[design$indices$index == "cier_gnormed"],
                   "metadata")
  expect_error(suppressWarnings(suppressMessages(
    cier_screen(responses, misaligned, methods = "cier_gnormed")
  )), class = "cier_error_input")

  # And with an aligned frame the refusal is reported, which is the case the pair guards.
  aligned <- mixed
  aligned$item <- names(bfi_careless)[1:44]
  expect_identical(
    cier_audit(responses, aligned)$indices$cause[
      cier_audit(responses, aligned)$indices$index == "cier_gnormed"
    ],
    "backend_limit"
  )
})

test_that("a stray wide-range column neither warns nor vanishes from the report", {
  # `responses` is meant to hold option codes, but nothing stops a numeric id or epoch
  # column coming along. Reported in full and in double: coercing the span to integer would
  # warn on a success path and then drop the one column worth seeing.
  responses <- cbind(audit_responses(1:60),
                     seq(1, 3e9, length.out = 60L) %/% 1)
  design <- expect_no_warning(cier_audit(responses))
  observed <- design$fingerprint$observed_lattice
  expect_false(anyNA(observed))
  expect_gt(max(observed), .Machine$integer.max)
})

test_that("an items frame the audit cannot read is reported, not raised", {
  # The audit is a report: refusing to produce one because the metadata is malformed would
  # withhold the answer for the six matrix-only indices, which is exactly the answer a
  # caller with a broken `items` frame needs.
  responses <- audit_responses(1:60)
  for (bad in list(audit_items()[1:5, ], "nope", list(scale = "a"))) {
    design <- cier_audit(responses, bad)
    expect_identical(design$fingerprint$items, "unusable")
    expect_true(nzchar(design$fingerprint$items_reason))
    expect_true(all(design$indices$computable[design$indices$index %in%
                                                c("cier_irv", "cier_longstring")]))
    expect_true(all(design$indices$cause[design$indices$index ==
                                           "cier_even_odd"] == "metadata"))
  }
  # And the index validators still raise on it when they run.
  expect_error(cier_even_odd(responses, audit_items()[1:5, ]),
               class = "cier_error_input")
})

# ---- the mixed-lattice report ------------------------------------------------

test_that("mixed_lattice is per index, never a blanket abstention", {
  design <- cier_audit(mixed_responses(), mixed_items())
  exposure <- stats::setNames(design$indices$lattice, design$indices$index)
  # The four verdicts the study needs kept apart (study plan §D7.2). Only Gnormed refuses.
  expect_identical(exposure[["cier_longstring"]], "alphabet")
  expect_identical(exposure[["cier_irv"]], "weighted")
  expect_identical(exposure[["cier_lazr"]], "alphabet")
  expect_identical(exposure[["cier_mahalanobis"]], "none")
  expect_identical(exposure[["cier_gnormed"]], "refuses")
  expect_identical(sum(design$indices$lattice == "refuses"), 1L)
  # Every index but Gnormed is still computable, and the ones it bites carry a note saying
  # how. A note is not a refusal.
  still <- design$indices[design$indices$lattice != "refuses", , drop = FALSE]
  expect_true(all(still$computable | still$cause == "payload"))
  bitten <- design$indices[design$indices$lattice %in% c("weighted", "alphabet"), ]
  expect_false(anyNA(bitten$note))
  # On a homogeneous battery the column is a property of the index with no bearing here,
  # so no note is attached.
  expect_true(all(is.na(cier_audit(audit_responses(), audit_items())$indices$note)))
})

test_that("a note reaches the reader as prose, with no continuation leaking through", {
  # A note is rendered as a VALUE (cat, not cli), so a `\` line continuation would reach
  # the user as a literal backslash -- the failure mode every multi-line abstention hint in
  # the package had until 2026-08-03. Checked on both notes an index can carry.
  two_scale <- audit_items()
  two_scale$scale <- rep(c("A", "B"), each = 22L)
  design <- cier_audit(audit_responses(1:60), two_scale)
  note <- design$indices$note[design$indices$index == "cier_even_odd"]
  expect_match(note, "two scorable scale blocks")
  mixed <- cier_audit(mixed_responses(), mixed_items())$indices$note
  for (text in c(note, mixed[!is.na(mixed)])) {
    expect_false(grepl("\\", text, fixed = TRUE), info = text)
    expect_false(grepl("\n", text, fixed = TRUE), info = text)
  }
  # And the note is not a refusal: the index still runs, and warns for itself.
  expect_true(design$indices$computable[design$indices$index == "cier_even_odd"])
})

test_that("the lattice verdicts are what the kernels actually do", {
  # Measured, not asserted. On a {5,9} battery, per-item range standardisation is a
  # diagonal rescale: Mahalanobis is invariant to one and IRV is not.
  responses <- mixed_responses()
  rescaled <- responses %*% diag(rep(c(0.5, 3), c(20L, 24L)))
  expect_equal(kernel_mahalanobis(responses)$value,
               kernel_mahalanobis(rescaled)$value, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(kernel_irv(responses), kernel_irv(rescaled))))
  # And the exposure that matters most, which is not the extra weight but the LEVEL gap
  # between the blocks: a respondent choosing the same relative position on every item is
  # invariant on a homogeneous battery and is not on a mixed one, so the perfect
  # position-straightliner the index exists to catch acquires variability out of nothing.
  # (How far up the distribution that carries them is a property of the battery; the
  # measured figure for a realistic one is in ?cier_audit.)
  straight <- c(rep(3, 20L), rep(5, 24L))
  expect_identical(kernel_irv(matrix(straight[1:20], nrow = 1L))[[1L]], 0)
  expect_identical(kernel_irv(matrix(straight[21:44], nrow = 1L))[[1L]], 0)
  expect_gt(kernel_irv(matrix(straight, nrow = 1L))[[1L]], 0.9)
})

# ---- the cells ---------------------------------------------------------------

test_that("a cell needing the scores is undecided, never eligible, before they exist", {
  design <- cier_audit(audit_responses(), audit_items())
  cells <- design$cells
  # Only the computable indices have cells at all, and only the selectors that can cut
  # them -- a rule defined for the other tail is not a cell that exists.
  expect_setequal(unique(cells$index), design$indices$index[design$indices$computable])
  expect_false("chord" %in% cells$selector[cells$index == "cier_irv"])   # lower tail
  expect_false("chisq" %in% cells$selector[cells$index == "cier_irv"])   # index-bound
  # Every cell carrying a score-reading rule is NA, and every cell carrying none is TRUE.
  scoreless <- cells$rule %in% c("R-SUPPORT", "R-SCALE")
  expect_true(all(is.na(cells$eligible[scoreless])))
  expect_true(all(cells$eligible[is.na(cells$rule)]))
  expect_identical(unique(cells$status[is.na(cells$eligible)]), "not_evaluated")
})

test_that("scores decide the cells, and the longest string is the case that shows it", {
  # The finding the eligibility module exists to report, read off the audit: the same index
  # is ineligible for every shape rule on 120 respondents and eligible on all 394, while
  # the rank-based rules cut it either way.
  small <- cier_audit(audit_responses(1:120), audit_items(),
                      scores = list(cier_longstring =
                                      kernel_longstring(audit_responses(1:120))))
  full <- cier_audit(audit_responses(), audit_items(),
                     scores = list(cier_longstring =
                                     kernel_longstring(audit_responses())))
  pick <- function(design, selector) {
    cells <- design$cells
    cells$eligible[cells$index == "cier_longstring" & cells$selector == selector]
  }
  shape <- c("chord", "kneedle", "max_gap")
  for (selector in shape) {
    expect_false(pick(small, selector), info = selector)
    expect_true(pick(full, selector), info = selector)
  }
  expect_true(pick(small, "percentile"))
  expect_true(pick(full, "percentile"))
  # Conformal is undecided either way: its rule reads a calibration sample that lives on
  # the cier_cutoff() spec, not in the design.
  expect_true(is.na(pick(small, "conformal")))
  expect_true(is.na(pick(full, "conformal")))
  # The evidence behind the verdict is on the index row, and is the measured count.
  row <- small$indices[small$indices$index == "cier_longstring", , drop = FALSE]
  expect_identical(row$n_distinct, 15L)
  expect_lt(row$n_distinct, cier_support_floors()[["distinct"]])
  expect_identical(full$indices$n_distinct[full$indices$index == "cier_longstring"], 25L)
})

test_that("an audit-ineligible cell is a cut the cutoff layer withdraws", {
  # The invariant the whole module exists for, checked end to end rather than by reading
  # the registry: a cell the audit calls ineligible is one the wrapper declines to cut.
  #
  # The STATUS need not match the cell's. A selector's own abstention is more specific and
  # is better advice, so it wins where it fires first -- a curve selector finds too few
  # grid points, a robust fence a zero scale -- and only a selector that would otherwise
  # have resolved reports the rule. What must hold everywhere is the withdrawal itself,
  # and that the status is one the selector declares.
  responses <- audit_responses(1:120)
  design <- cier_audit(responses, audit_items(),
                       scores = list(cier_longstring = kernel_longstring(responses)))
  refused <- design$cells[design$cells$index == "cier_longstring" &
                            !is.na(design$cells$eligible) & !design$cells$eligible, ]
  expect_gt(nrow(refused), 0L)
  specs <- cier_cutoff_specs()
  seen <- character(0L)
  for (i in seq_len(nrow(refused))) {
    selector <- refused$selector[[i]]
    row <- specs[specs$method == selector, , drop = FALSE]
    # An engine-backed selector abstains `engine_unavailable` where its Suggests package
    # is absent, so those rows are checked only where the engine is installed.
    if (!is.na(row$engine) && !requireNamespace(row$engine, quietly = TRUE)) {
      next
    }
    warned <- tryCatch(cier_longstring(responses, cutoff = cier_cutoff(selector)),
                       cier_warning_insufficient_items = function(w) w)
    out <- suppressWarnings(cier_longstring(responses, cutoff = cier_cutoff(selector)))
    expect_true(is.na(out$cutoff), info = selector)
    expect_true(all(is.na(out$flagged)), info = selector)
    status <- cier_condition_data(warned)$status
    expect_true(status %in% split_registry_field(row$abstains), info = selector)
    seen <- c(seen, status)
  }
  # And the rule is demonstrably what withdrew them, not an incidental agreement with
  # selectors that would have declined anyway. Asserted as a share of what was refused
  # rather than as a count, so cutting a selector cannot silently weaken it.
  expect_gt(length(seen), 0L)
  expect_gt(sum(seen == "insufficient_support_resolution"), length(seen) / 2)
})

test_that("R-DIM rules out every Mahalanobis cell and still lets the index cut", {
  # The one rule that can fail before anything is scored, and the one whose failure is
  # deliberately not an abstention: it impugns the score, so the cut still happens.
  responses <- audit_responses(1:100)                    # n = 100, k = 44, so 5k = 220
  design <- cier_audit(responses, audit_items())
  cells <- design$cells[design$cells$index == "cier_mahalanobis", , drop = FALSE]
  expect_true(all(!cells$eligible))
  expect_true(all(cells$rule == "R-DIM"))
  expect_true(all(cells$status == "singular_or_illconditioned"))
  out <- suppressWarnings(cier_mahalanobis(responses))
  expect_false(is.na(out$cutoff))
  expect_false(anyNA(out$flagged))
  # And at n >= 5k the same cells come back undecided rather than refused.
  ok <- cier_audit(audit_responses(), audit_items())$cells
  ok <- ok[ok$index == "cier_mahalanobis", , drop = FALSE]
  expect_false(any(!is.na(ok$eligible) & !ok$eligible))
})

# ---- the screen wiring -------------------------------------------------------

test_that("a screen's skips are exactly the design's payload and backend-limit rows", {
  # The wiring the session exists for: one derivation, so `$skipped` and `$design` cannot
  # tell different stories about what ran.
  responses <- mixed_responses(120L)
  sc <- suppressWarnings(suppressMessages(
    cier_screen(responses, mixed_items(),
                methods = c("cier_irv", "cier_gnormed", "cier_ht", "cier_total_time"))
  ))
  design <- sc$design
  expected <- design$indices[design$indices$cause %in% c("payload", "backend_limit") &
                               design$indices$index %in%
                                 c("cier_irv", "cier_gnormed", "cier_ht",
                                   "cier_total_time"), , drop = FALSE]
  expect_setequal(sc$skipped$method, expected$index)
  expect_identical(sc$skipped$reason[match(expected$index, sc$skipped$method)],
                   expected$reason)
  # Gnormed is the backend limit, and the reason is the backend's own words.
  expect_identical(sc$skipped$reason[sc$skipped$method == "cier_gnormed"],
                   single_ncat_reason())
})

test_that("a screen leaves a design whose score-dependent cells are decided", {
  items <- audit_items()
  sc <- suppressWarnings(suppressMessages(
    cier_screen(audit_responses(), items, methods = c("cier_longstring", "cier_irv"),
                cutoff = "none")
  ))
  design <- sc$design
  expect_s3_class(design, "cier_design")
  # The two that ran have their evidence; the rest keep the NA an unscored index has.
  ran <- design$indices$index %in% c("cier_longstring", "cier_irv")
  expect_false(anyNA(design$indices$n_distinct[ran]))
  expect_true(all(is.na(design$indices$n_distinct[!ran & design$indices$computable &
                                                    design$indices$index !=
                                                      "cier_longstring"])))
  decided <- design$cells[design$cells$index %in% c("cier_longstring", "cier_irv"), ]
  expect_true(all(is.na(decided$eligible) == (decided$rule %in% "R-CALIB")))
  # A design taken off the screen is the design cier_audit() builds from the same inputs
  # plus those scores -- one object, two ways in.
  direct <- cier_audit(audit_responses(), items,
                       scores = lapply(sc$indices, function(ix) ix$value))
  expect_identical(direct$cells, design$cells)
  expect_identical(direct$indices, design$indices)
  expect_identical(direct$fingerprint, design$fingerprint)
})

test_that("cier_audit validates its inputs the way cier_screen does", {
  responses <- audit_responses(1:60)
  expect_error(cier_audit(matrix(letters[1:12], nrow = 3L)),
               class = "cier_error_input")
  expect_error(cier_audit(responses, audit_items(), seconds = rep(1, 5L)),
               class = "cier_error_input")
  expect_error(cier_audit(responses, audit_items(), checks = matrix(1, 60L, 2L)),
               class = "cier_error_input")
  expect_error(cier_audit(responses, audit_items(), scores = list(nope = rep(1, 60L))),
               class = "cier_error_input")
  expect_error(cier_audit(responses, audit_items(),
                          scores = list(cier_irv = rep(1, 5L))),
               class = "cier_error_input")
  expect_error(cier_audit(responses, audit_items(), scores = "nope"),
               class = "cier_error_input")
  # A screen that scored nothing carries no scores, which is an answer rather than a
  # malformed argument -- telling the caller to pass a cier_screen would be absurd when a
  # cier_screen is what they passed.
  empty <- suppressWarnings(suppressMessages(
    cier_screen(responses, methods = "cier_total_time")
  ))
  expect_length(empty$indices, 0L)
  design <- cier_audit(responses, audit_items(), scores = empty)
  expect_true(all(is.na(design$indices$n_scored)))
})

# ---- print -------------------------------------------------------------------

test_that("print reads the design in prose", {
  skip_on_cran()
  responses <- mixed_responses(120L)
  expect_snapshot(print(cier_audit(responses, mixed_items())))
  expect_snapshot(print(cier_audit(audit_responses(), audit_items())))
})

test_that("print reads the branches a complete, well-declared design never reaches", {
  # The two fixtures above are complete, unordered and fully declared, so five sections
  # render only their happy arm. Each of these carries its own sprintf pluralisation and
  # would otherwise regress silently.
  skip_on_cran()
  # An n too small for the first two review budgets, holes including a respondent who
  # answered nothing and an item nobody answered, and an `order` contradicting the columns.
  holed <- audit_responses(1:30)
  holed[3L, ] <- NA
  holed[, 7L] <- NA
  ordered <- audit_items()
  ordered$order <- rev(seq_len(44L))
  expect_snapshot(print(cier_audit(holed, ordered)))
  # An `items` frame the audit cannot read: the unusable line, the metadata reasons, and
  # the tail telling the reader the battery stops rather than shrinks.
  expect_snapshot(print(cier_audit(audit_responses(1:30), audit_items()[1:5, ])))
})

test_that("summary delegates to print", {
  skip_on_cran()
  design <- cier_audit(audit_responses(1:60), audit_items())
  expect_identical(capture.output(summary(design)), capture.output(print(design)))
})
