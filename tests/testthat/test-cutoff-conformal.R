# Split-conformal calibration (Vovk, Gammerman & Shafer 2005), selector id "conformal".
#
# Trust model: ref-conformal-vovk-2005.R derives the same decisions from the other end of
# the theory -- conformal p-values straight from the definition, and a threshold found by
# searching the distinct calibration values rather than by indexing a rank. It never calls
# the production kernel, so a divergence is attributable to the rank arithmetic. Tolerance
# 0. Same file shape as test-cutoff-mad.R.

source(test_path("..", "reference", "ref-conformal-vovk-2005.R"))

conformal_samples <- local({
  set.seed(20260802L)
  list(
    continuous = list(calib = rnorm(200L), values = c(rnorm(180L), rnorm(20L, 4))),
    right_skewed = list(calib = rexp(150L, rate = 3), values = rexp(120L, rate = 3)),
    # The cell the method is in the panel for: an integer score with a heavy tie mass.
    discrete = list(calib = as.numeric(sample(1:8, 120L, replace = TRUE)),
                    values = as.numeric(sample(1:8, 100L, replace = TRUE))),
    ties_at_max = list(calib = c(rep(44, 12L), sample(1:8, 88L, replace = TRUE)),
                       values = as.numeric(sample(c(1:8, 44), 60L, replace = TRUE))),
    with_missing = list(calib = c(rnorm(60L), NA, NaN, Inf, -Inf),
                        values = c(rnorm(40L), NA, Inf))
  )
})

# ---- the kernel against the oracle ------------------------------------------

test_that("conformal_threshold matches the oracle, both tails and several levels", {
  for (nm in names(conformal_samples)) {
    s <- conformal_samples[[nm]]
    for (direction in cier_flag_directions()) {
      for (alpha in c(0.01, 0.05, 0.10, 0.25)) {
        got <- conformal_threshold(s$values, s$calib, direction, alpha)
        want <- ref_conformal_threshold(s$calib, direction, alpha)
        info <- paste(nm, direction, alpha)
        expect_identical(got$cutoff, want$value, info = info)
        expect_identical(got$status, want$status, info = info)
        expect_identical(got$diagnostics$m_calib, want$m_calib, info = info)
      }
    }
  }
})

test_that("the threshold plus the strict comparator IS the conformal p-value rule", {
  # The two halves of the oracle cross-check each other: flagging `values > cutoff` must
  # select exactly the respondents whose conformal p-value is at most alpha. This is the
  # whole warrant for the strict comparator, so it is asserted rather than only written up.
  for (nm in names(conformal_samples)) {
    s <- conformal_samples[[nm]]
    for (direction in cier_flag_directions()) {
      for (alpha in c(0.02, 0.05, 0.20)) {
        got <- conformal_threshold(s$values, s$calib, direction, alpha)
        info <- paste(nm, direction, alpha)
        expect_identical(
          apply_flag(s$values, got$cutoff, direction, "strict"),
          ref_conformal_flagged(s$values, s$calib, direction, alpha),
          info = info
        )
      }
    }
  }
})

test_that("an inclusive comparator breaks the guarantee on a discrete score", {
  # Why `tie` is not the caller's to set. On an integer index a tie mass sits on the cut;
  # `>=` absorbs it and flags respondents whose conformal p-value is above alpha.
  calib <- as.numeric(rep(1:5, each = 24L))          # 120 scores, 5 atoms
  values <- as.numeric(rep(1:5, each = 20L))
  got <- conformal_threshold(values, calib, "upper", 0.05)
  want <- ref_conformal_flagged(values, calib, "upper", 0.05)
  expect_identical(apply_flag(values, got$cutoff, "upper", "strict"), want)
  loose <- apply_flag(values, got$cutoff, "upper", "inclusive")
  expect_false(identical(loose, want))
  # The 24 respondents tied at the cutoff carry p = 25/121 = .207, far above alpha.
  expect_identical(sum(loose) - sum(want), 20L)
  expect_gt(min(ref_conformal_pvalues(values[values == got$cutoff], calib, "upper")),
            0.05)
})

# ---- the finite-sample rank correction --------------------------------------

test_that("the realised calibration tail never exceeds alpha, and is tight", {
  # The correction the plain empirical quantile does not carry. Checked exhaustively on
  # distinct calibration scores rather than by simulation: the cutoff's own strict tail
  # must have mass <= alpha, and the next-smaller calibration score must fail that test --
  # so the rank is neither loose nor off by one.
  for (m in c(19L, 20L, 21L, 39L, 40L, 99L, 100L, 137L)) {
    calib <- as.numeric(seq_len(m))
    for (alpha in c(0.01, 0.05, 0.10, 0.20, 0.5)) {
      got <- conformal_threshold(calib, calib, "upper", alpha)
      info <- paste("m", m, "alpha", alpha)
      if (m < conformal_min_calib(alpha)) {
        expect_identical(got$status, "alpha_unattainable", info = info)
        next
      }
      expect_identical(got$status, "ok", info = info)
      expect_lte((1 + sum(calib > got$cutoff)) / (m + 1), alpha)
      expect_gt((1 + sum(calib > got$cutoff - 1)) / (m + 1), alpha)
    }
  }
})

test_that("conformal_min_calib is the smallest calibration size alpha is attainable at", {
  for (alpha in c(0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 1 / 3)) {
    m <- conformal_min_calib(alpha)
    expect_identical(conformal_threshold(1, as.numeric(seq_len(m)), "upper",
                                         alpha)$status, "ok",
                     info = paste(alpha, m))
    expect_identical(conformal_threshold(1, as.numeric(seq_len(m - 1L)), "upper",
                                         alpha)$status, "alpha_unattainable",
                     info = paste(alpha, m - 1L))
  }
  expect_identical(conformal_min_calib(0.05), 19)
  expect_identical(conformal_min_calib(0.01), 99)
  # A double, not an integer count: alpha is any number in (0, 1), and as.integer() on the
  # 1e10 scores a legal alpha = 1e-10 asks for is NA plus a base-R warning.
  expect_identical(conformal_min_calib(1e-10), 9999999999)
})

# ---- abstention vs decision -------------------------------------------------

test_that("no finite calibration score abstains, and abstention flags NA", {
  values <- as.numeric(1:20)
  for (calib in list(rep(NA_real_, 10L), numeric(0), c(Inf, -Inf, NaN))) {
    got <- conformal_threshold(values, calib, "upper", 0.05)
    expect_identical(got$status, "no_calibration")
    expect_identical(got$cutoff, NA_real_)
    # The study-side original returns all-FALSE here; cier returns NA, so nobody is
    # recorded as cleared by a rule that never ran.
    expect_identical(apply_flag(values, got$cutoff, "upper", "strict"),
                     rep(NA, 20L))
  }
})

test_that("an unattainable alpha is a cutoff that flags nobody, not an abstention", {
  # The distinction the selector turns on. +/-Inf honours the guarantee by flagging
  # nobody; NA would say nobody was evaluated, which is a different claim.
  values <- as.numeric(1:20)
  up <- conformal_threshold(values, as.numeric(1:10), "upper", 0.05)
  down <- conformal_threshold(values, as.numeric(1:10), "lower", 0.05)
  expect_identical(up$cutoff, Inf)
  expect_identical(down$cutoff, -Inf)
  expect_identical(up$status, "alpha_unattainable")
  expect_identical(apply_flag(values, up$cutoff, "upper", "strict"), rep(FALSE, 20L))
  expect_identical(apply_flag(values, down$cutoff, "lower", "strict"), rep(FALSE, 20L))
  # ... and it is not in the abstention vocabulary, which is what keeps the two apart.
  expect_false("alpha_unattainable" %in% cier_cutoff_statuses())
  expect_identical(up$diagnostics$m_required, 19)
})

# ---- the pure-kernel contract -----------------------------------------------

test_that("conformal_threshold is pure and reports the same keys on every path", {
  # One entry per status: no_calibration, alpha_unattainable, ok upper, ok lower. Purity
  # is asserted on EACH of them -- an abstaining or unattainable path is exactly where a
  # kernel is most likely to slip a condition out (a small alpha once overflowed
  # as.integer() inside the m_required diagnostic and warned from here).
  inputs <- list(numeric(0), as.numeric(1:10), as.numeric(1:200))
  upper <- lapply(inputs, function(cal) conformal_threshold(1:5, cal, "upper", 0.05))
  results <- c(upper,
               list(conformal_threshold(1:5, as.numeric(1:200), "lower", 0.05),
                    conformal_threshold(1:5, as.numeric(1:200), "upper", 1e-10)))
  for (r in results) {
    expect_identical(names(r$diagnostics),
                     c("n_used", "m_calib", "alpha", "rank_k", "m_required"),
                     info = r$status)
  }
  expect_identical(names(results[[1L]]), c("cutoff", "status", "diagnostics"))
  for (cal in inputs) {
    for (direction in cier_flag_directions()) {
      # An alpha of 1e-10 is legal and asks for 1e10 calibration scores; the required
      # count must stay a finite number rather than overflowing to NA.
      for (alpha in c(1e-10, 0.05, 0.9)) {
        expect_no_condition(conformal_threshold(1:5, cal, direction, alpha))
        expect_false(is.na(conformal_threshold(1:5, cal, direction,
                                               alpha)$diagnostics$m_required))
      }
    }
  }
})

# ---- the resolver -----------------------------------------------------------

test_that("the resolver warns once per outcome, with distinct condition classes", {
  values <- as.numeric(1:20)
  expect_warning(res <- resolve_conformal_cutoff(values, "upper", 0.05, numeric(0)),
                 class = "cier_warning_insufficient_items")
  expect_identical(res, NA_real_)
  w <- tryCatch(resolve_conformal_cutoff(values, "upper", 0.05, numeric(0)),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "no_calibration")
  # The unattainable case carries its OWN class: it is not an unresolved cutoff, and
  # cier_screen() muffles insufficient_items into $unresolved.
  expect_warning(inf <- resolve_conformal_cutoff(values, "upper", 0.05,
                                                 as.numeric(1:10)),
                 class = "cier_warning_unattainable_alpha")
  expect_identical(inf, Inf)
  u <- tryCatch(resolve_conformal_cutoff(values, "upper", 0.05, as.numeric(1:10)),
                cier_warning_unattainable_alpha = function(w) w)
  expect_identical(cier_condition_data(u)$m_required, 19)
  expect_null(cier_condition_data(u)$reason)      # not an $unresolved line
  # A resolved cut is silent -- including the majority case, where the shape selectors
  # warn. Conformal reads the calibration sample, so a majority rate is a finding.
  expect_no_condition(resolve_conformal_cutoff(as.numeric(1:100), "upper", 0.05,
                                               as.numeric(1:30)))
  expect_lt(resolve_conformal_cutoff(as.numeric(1:100), "upper", 0.05,
                                     as.numeric(1:30)), 50)
})

test_that("the resolver defaults alpha and drops non-finite calibration scores", {
  calib <- c(rnorm(60L), NA, NaN, Inf)
  expect_identical(resolve_conformal_cutoff(as.numeric(1:10), "upper", NULL, calib),
                   resolve_conformal_cutoff(as.numeric(1:10), "upper", 0.05,
                                            calib[is.finite(calib)]))
})

# ---- the spec path ----------------------------------------------------------

test_that("conformal cuts either tail through a spec, and records its provenance", {
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  calib_ls <- cier_longstring(resp[1:200, ], cutoff = "none")$value
  calib_irv <- cier_irv(resp[1:200, ], cutoff = "none")$value
  upper <- cier_longstring(resp[201:394, ],
                           cutoff = cier_cutoff("conformal", calib = calib_ls))
  lower <- cier_irv(resp[201:394, ],
                    cutoff = cier_cutoff("conformal", calib = calib_irv))
  for (out in list(upper, lower)) {
    expect_identical(out$cutoff_method, "conformal")
    expect_identical(out$cutoff_rate, 0.05)     # a calibrated level, not a share
    expect_identical(out$tie, "strict")         # forced, and recorded beside the flags
    expect_identical(out$grid, NA_character_)   # walks no curve
  }
  expect_identical(upper$cutoff,
                   conformal_threshold(upper$value, calib_ls, "upper", 0.05)$cutoff)
  expect_identical(lower$cutoff,
                   conformal_threshold(lower$value, calib_irv, "lower", 0.05)$cutoff)
  # The cutoff comes from the calibration sample alone: cutting a different sample with
  # the same spec cannot move it.
  other <- cier_longstring(resp[201:300, ],
                           cutoff = cier_cutoff("conformal", calib = calib_ls))
  expect_identical(other$cutoff, upper$cutoff)
})

test_that("an unattainable alpha reaches the index as a cutoff, not as unresolved", {
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  calib <- cier_longstring(resp[1:40, ], cutoff = "none")$value
  spec <- cier_cutoff("conformal", alpha = 0.01, calib = calib)
  expect_warning(out <- cier_longstring(resp[201:394, ], cutoff = spec),
                 class = "cier_warning_unattainable_alpha")
  expect_identical(out$cutoff, Inf)
  expect_false(anyNA(out$flagged))               # everyone was evaluated
  expect_identical(sum(out$flagged), 0L)
  expect_false(is_score_only(out))
  expect_null(no_cutoff_cause(out))              # NOT "cutoff unresolved"
  txt <- withr::with_options(list(cli.width = 200, cli.unicode = FALSE),
                             paste(capture.output(print(out)), collapse = " "))
  expect_match(txt, "Cutoff: Inf -- no finite score reaches it", fixed = TRUE)
  expect_match(txt, "split-conformal calibration (alpha = 0.01)", fixed = TRUE)
})

test_that("conformal and a percentile at the same level are near-identical sets", {
  # The comparison a reviewer will ask for, asserted rather than only documented: on a
  # continuous score the two rules select almost the same respondents, and what conformal
  # adds is the rank correction and the comparator rather than a different cut.
  set.seed(11L)
  calib <- rnorm(1000L)
  values <- rnorm(1000L)
  a <- apply_flag(values, conformal_threshold(values, calib, "upper", 0.05)$cutoff,
                  "upper", "strict")
  b <- apply_flag(values, resolve_percentile_cutoff(values, "upper", 0.05, NULL),
                  "upper", "inclusive")
  jaccard <- sum(a & b) / sum(a | b)
  expect_gt(jaccard, 0.8)
  expect_false(identical(a, b))
})

# ---- what the spec constructor refuses --------------------------------------

test_that("a conformal spec cannot be built without calibration scores", {
  err <- expect_error(cier_cutoff("conformal"), class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "calib")
  # `calib` is data, and a character vector would make every is.finite() FALSE and reach
  # the kernel as a silent "no calibration" rather than as the typing mistake it is.
  expect_error(cier_cutoff("conformal", calib = c("a", "b")),
               class = "cier_error_input")
  expect_error(cier_cutoff("conformal", calib = numeric(0)),
               class = "cier_error_input")
  # A numeric ARRAY is no more a score vector than a matrix is.
  expect_error(cier_cutoff("conformal", calib = matrix(1:20, nrow = 4L)),
               class = "cier_error_input")
  expect_error(cier_cutoff("conformal", calib = array(1:24, c(2L, 3L, 4L))),
               class = "cier_error_input")
  # NAs are legal: a calibration sample can hold respondents the index abstained on.
  expect_length(cier_cutoff("conformal", calib = c(1, NA, 3))$params$calib, 3L)
})

test_that("conformal's comparator and its refusal of a gate are not overridable", {
  calib <- as.numeric(1:100)
  expect_identical(cier_cutoff("conformal", calib = calib)$tie, "strict")
  expect_identical(cier_cutoff("conformal", calib = calib, tie = "strict")$tie,
                   "strict")
  err <- expect_error(cier_cutoff("conformal", calib = calib, tie = "inclusive"),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "tie")
  # Permanent, not not-yet-implemented: a shape gate reads the scores being cut, which is
  # exactly the exchangeability the guarantee rests on.
  gate_err <- expect_error(cier_cutoff("conformal", calib = calib, gate = TRUE),
                           class = "cier_error_input")
  expect_match(conditionMessage(gate_err), "must never be gated")
  expect_false(cier_cutoff("conformal", calib = calib, gate = FALSE)$gate)
  # It is a calibrated level, so `share` is refused under the package's naming rule.
  expect_error(cier_cutoff("conformal", calib = calib, share = 0.05),
               class = "cier_error_input")
  expect_error(cier_cutoff("conformal", calib = calib, grid = "unique"),
               class = "cier_error_input")
})

test_that("the registry encodes the calibration input, the tie and the gate ban", {
  row <- cier_cutoff_spec_row("conformal")
  expect_identical(row$input, "values_calib")
  expect_identical(row$forced_tie, "strict")
  expect_true(row$gate_forbidden)
  expect_false(row$gateable)
  expect_identical(row$eligibility, "R-CALIB")
  expect_identical(cier_cutoff_required_params(row), "calib")
  # The invariants the registry validates, each broken once.
  specs <- cier_cutoff_specs()
  bad <- specs
  bad$gateable[bad$method == "conformal"] <- TRUE
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
  bad2 <- specs
  bad2$forced_tie[bad2$method == "conformal"] <- "loose"
  expect_error(validate_cier_cutoff_specs(bad2), class = "cier_error_state")
  bad3 <- specs
  bad3$required[bad3$method == "mad"] <- "calib"
  expect_error(validate_cier_cutoff_specs(bad3), class = "cier_error_state")
})

test_that("print names the calibration set by size and the fixed comparator", {
  txt <- withr::with_options(
    list(cli.width = 200, cli.unicode = FALSE),
    paste(capture.output(print(cier_cutoff("conformal", calib = as.numeric(1:250)))),
          collapse = " ")
  )
  expect_match(txt, "Method: conformal", fixed = TRUE)
  expect_match(txt, "alpha = 0.05", fixed = TRUE)
  expect_match(txt, "calibrated level", fixed = TRUE)
  # A thousand calibration scores would bury every other line, so it prints the size.
  expect_match(txt, "Set: calib = <250 scores>.", fixed = TRUE)
  expect_match(txt, "strict (fixed -- the rule is only valid with it)", fixed = TRUE)
})

# ---- one index per spec -----------------------------------------------------

test_that("a conformal spec cuts one index, never the battery", {
  resp <- as.matrix(bfi_careless[seq_len(120L), 1:44])
  storage.mode(resp) <- "double"
  nm <- names(bfi_careless)[1:44]
  items <- data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
                      reverse_keyed = grepl("_R$", nm), max = 5L,
                      stringsAsFactors = FALSE)
  set.seed(4L)
  spec <- cier_cutoff("conformal", calib = as.numeric(sample(1:8, 100L,
                                                             replace = TRUE)))
  # Calibration scores live on ONE index's scale, so a battery-wide spec is refused for
  # the same reason a bare threshold is -- and refused before any index runs.
  err <- expect_error(
    cier_screen(resp, items, methods = "cier_longstring", cutoff = spec),
    class = "cier_error_input"
  )
  expect_match(conditionMessage(err), "one index's scale")
  # Through `control` it is exactly one index's rule, and the rest keep their own.
  out <- suppressMessages(suppressWarnings(
    cier_screen(resp, items, methods = c("cier_longstring", "cier_irv"), seed = 1,
                control = list(cier_longstring = list(cutoff = spec)))
  ))
  expect_identical(out$indices$cier_longstring$cutoff_method, "conformal")
  expect_identical(out$indices$cier_irv$cutoff_method, "percentile")
  expect_identical(nrow(out$unresolved), 0L)
})
