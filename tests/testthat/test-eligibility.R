# The eligibility module: the four frozen structural rules of study plan §D4, and the
# (index x selector) matrix they imply.
#
# Trust model. ref-eligibility-d4.R re-derives each rule from the plan's own statement and
# calls neither the production predicates nor the base functions they lean on for the
# quantities that decide a verdict -- so it pins which median, which quantile convention,
# and (for R-CALIB) which of two algebraically equal conditions. The matrix at the bottom
# is a DELIVERABLE rather than an implementation detail: it is the table the study reports,
# so it is written out cell by cell and compared, not recomputed from the same code that
# produced it.
#
# Same file shape as the selector tests: kernels against the oracle, each rule's boundary,
# the vocabularies and their one invariant, then the module end to end on real indices.

source(test_path("..", "reference", "ref-eligibility-d4.R"))

# n = 150 respondents on 42 five-point items in three keyed scales, 20 % careless, with
# page times and three attention checks -- one call that scores every one of the fifteen
# indices. The point of the fixture is the SPREAD of supports it produces: longest string
# takes 10 distinct values on it (the study corpus measures 8 to 45), where every
# continuous index takes 128 or more (the corpus measures 317 to 2477).
eligibility_items <- function() {
  data.frame(scale = rep(c("E", "A", "C"), each = 14L),
             reverse_keyed = rep(c(FALSE, TRUE), times = 21L), max = 5L,
             stringsAsFactors = FALSE)
}

# Memoised: the fixture is seeded, so the four blocks below cannot see different scores,
# and scoring fifteen indices (person-fit Monte-Carlo nulls included) four times per suite
# run buys nothing.
.eligibility_cache <- new.env(parent = emptyenv())

eligibility_scores <- function() {
  if (is.null(.eligibility_cache$scores)) {
    items <- eligibility_items()
    sim <- cier_simulate(n = 150L, items = items, prevalence = 0.2,
                         items_per_page = 6L, n_checks = 3L, seed = 20260803L)
    screen <- suppressWarnings(suppressMessages(cier_screen(
      sim$responses, items, methods = cier_method_specs()$method,
      seconds = sim$seconds, page_seconds = sim$page_seconds,
      items_per_page = sim$items_per_page, checks = sim$checks, pass = sim$pass,
      cutoff = "none"
    )))
    .eligibility_cache$scores <- lapply(screen$indices, function(i) i$value)
  }
  .eligibility_cache$scores
}

# ---- the rule kernels against the oracle ------------------------------------

test_that("support_resolution matches the oracle on every shape of support", {
  set.seed(20260803L)
  samples <- list(
    continuous = stats::rnorm(300L),
    small_continuous = stats::rnorm(40L),
    lattice_8 = as.numeric(sample.int(8L, 300L, replace = TRUE)),
    lattice_25 = as.numeric(sample.int(25L, 300L, replace = TRUE)),
    # 24 distinct values, but a mode holding two thirds of the sample: the distinct clause
    # passes and the decile clause is what decides.
    heavy_mode = c(rep(3, 200L), as.numeric(4:26), stats::rnorm(77L, 30)),
    with_missing = c(rep(NA_real_, 20L), stats::rnorm(200L), Inf, -Inf),
    empty = numeric(0)
  )
  for (nm in names(samples)) {
    got <- support_resolution(samples[[nm]])
    want <- ref_support(samples[[nm]])
    expect_identical(got$eligible, want$eligible, info = nm)
    expect_identical(got$diagnostics$n_distinct, want$n_distinct, info = nm)
    expect_identical(got$diagnostics$n_upper, want$n_upper, info = nm)
  }
})

test_that("scale_nondegeneracy matches the oracle, MAD for MAD", {
  set.seed(20260803L)
  samples <- list(
    continuous = stats::rnorm(200L),
    constant = rep(4, 50L),
    # More than half tied at the median, but the hinges apart: the corner a zero-IQR test
    # misses, and where the medcouple saturates.
    tied_median = c(rep(3, 12L), 4, 4, 5, 6, 7, 8, 9, 12),
    integer_scores = as.numeric(sample.int(5L, 200L, replace = TRUE)),
    empty = numeric(0)
  )
  for (nm in names(samples)) {
    got <- scale_nondegeneracy(samples[[nm]])
    want <- ref_scale(samples[[nm]])
    expect_identical(got$eligible, want$eligible, info = nm)
    expect_equal(got$diagnostics$mad, want$mad, info = nm)
  }
})

test_that("calibration_attainability agrees with the rank form over an alpha grid", {
  # The two conditions -- rank_k <= m (the oracle) and m >= ceiling(1/alpha) - 1 (the
  # production helper conformal_threshold() also reads) -- are algebraically the same.
  # Walking the grid checks the algebra, including where 1/alpha lands a hair off an
  # integer in IEEE arithmetic.
  for (alpha in c(0.001, 0.01, 0.02, 0.025, 0.05, 0.1, 0.2, 1 / 3, 0.5)) {
    for (m in c(0L, 1L, 5L, 19L, 20L, 38L, 39L, 40L, 99L, 100L, 1000L)) {
      got <- calibration_attainability(m, alpha)
      expect_identical(got$eligible, ref_calib(m, alpha)$eligible,
                       info = paste(alpha, m))
    }
  }
  # §D4's own number: alpha = .025 needs 39 calibration scores and no fewer.
  expect_false(calibration_attainability(38L, 0.025)$eligible)
  expect_true(calibration_attainability(39L, 0.025)$eligible)
})

test_that("dimension_adequacy is the 5k rule and reports what was needed", {
  expect_identical(dimension_adequacy(200L, 40L)$eligible, TRUE)
  expect_identical(dimension_adequacy(199L, 40L)$eligible, FALSE)
  expect_identical(dimension_adequacy(199L, 40L)$diagnostics$n_required, 200)
  expect_identical(dimension_adequacy(200L, 40L)$eligible, ref_dim(200L, 40L)$eligible)
  # §D4's motivating case: Mahalanobis on 94 items is rank-deficient at n = 200.
  expect_false(dimension_adequacy(200L, 94L)$eligible)
})

# ---- the boundaries ---------------------------------------------------------

test_that("R-SUPPORT's two clauses bind at exactly 20 distinct and exactly 10 above", {
  # The distinct clause, held at a sample size the decile clause cannot fail.
  at_20 <- c(as.numeric(1:20), rep(20, 180L))
  at_19 <- c(as.numeric(1:19), rep(19, 181L))
  expect_true(support_resolution(at_20)$eligible)
  expect_false(support_resolution(at_19)$eligible)
  # The decile clause, held at a distinct count the first clause cannot fail. On a
  # continuous score `#{x >= q90}` reaches 10 at n = 91 and not below it, which is the n
  # floor this clause amounts to -- stated here rather than left to be discovered.
  expect_identical(support_resolution(as.numeric(1:91))$diagnostics$n_upper, 10L)
  expect_identical(support_resolution(as.numeric(1:90))$diagnostics$n_upper, 9L)
  expect_true(support_resolution(as.numeric(1:91))$eligible)
  expect_false(support_resolution(as.numeric(1:90))$eligible)
})

test_that("R-SCALE is exactly MAD > 0, and is weaker than a zero-IQR test", {
  expect_false(scale_nondegeneracy(rep(2, 40L))$eligible)
  expect_false(scale_nondegeneracy(c(rep(3, 30L), 1, 2, 9, 10))$eligible)
  expect_true(scale_nondegeneracy(as.numeric(1:40))$eligible)
  # A zero interquartile range puts both hinges on the median, so more than half the mass
  # is tied there and the MAD is zero too: IQR = 0 implies MAD = 0, one way only.
  set.seed(20260803L)
  for (i in seq_len(2000L)) {
    v <- sample.int(5L, sample(5:40, 1L), replace = TRUE,
                    prob = c(0.6, 0.1, 0.1, 0.1, 0.1))
    hinges <- stats::fivenum(v)
    if (hinges[[4L]] - hinges[[2L]] == 0) {
      expect_false(scale_nondegeneracy(v)$eligible, info = paste(v, collapse = " "))
    }
  }
  # The other direction, which is why the rule is the MAD and not the hinges: here the
  # box has width, the medcouple saturates at 1, and the fence it scales runs to 80.8 on
  # a score whose maximum is 12.
  tied <- c(rep(3, 12L), 4, 4, 5, 6, 7, 8, 9, 12)
  expect_gt(diff(stats::fivenum(tied)[c(2L, 4L)]), 0)
  expect_false(scale_nondegeneracy(tied)$eligible)
})

# ---- the vocabularies and their one invariant -------------------------------

test_that("a rule reports its own status, and NA means the rule did not run", {
  expect_identical(support_resolution(as.numeric(1:200))$status, "ok")
  expect_identical(support_resolution(rep(1, 200L))$status,
                   "insufficient_support_resolution")
  expect_identical(scale_nondegeneracy(rep(1, 200L))$status, "zero_scale")
  expect_identical(calibration_attainability(5L, 0.001)$status, "alpha_unattainable")
  expect_identical(dimension_adequacy(10L, 40L)$status, "singular_or_illconditioned")
  # A rule whose input was not supplied returns the absence of a verdict, never a no --
  # the same doctrine `flagged = NA` and a gate's NA licence enforce one layer down.
  for (verdict in list(support_resolution(), scale_nondegeneracy(),
                       calibration_attainability(), dimension_adequacy())) {
    expect_true(is.na(verdict$eligible))
    expect_identical(verdict$status, "not_evaluated")
  }
  expect_true(all(vapply(cier_eligibility_rules(),
                         function(r) eligibility_verdict(r, FALSE)$status,
                         character(1L)) %in% cier_eligibility_statuses()))
})

test_that("first_ineligible takes the first refusal and steps over an unrun rule", {
  rules <- cell_eligibility_rules(index = "cier_mahalanobis", selector = "conformal")
  expect_identical(rules, c("R-CALIB", "R-DIM"))
  verdicts <- eligibility_verdicts(rules, n = 150L, k = 42L)
  # R-CALIB was not evaluated (no calibration sample), so the refusal is R-DIM's rather
  # than an NA masquerading as one.
  expect_true(is.na(verdicts[["R-CALIB"]]$eligible))
  expect_identical(first_ineligible(verdicts)$rule, "R-DIM")
  expect_null(first_ineligible(eligibility_verdicts("R-DIM", n = 300L, k = 42L)))
})

test_that("an unknown eligibility rule is a typed state error, not a silent pass", {
  expect_error(eligibility_verdicts("R-VIBES"), class = "cier_error_state")
  bad <- cier_cutoff_specs()
  bad$eligibility[[1L]] <- "R-VIBES"
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
  bad_method <- cier_method_specs()
  bad_method$eligibility[[1L]] <- "R-VIBES"
  expect_error(validate_cier_method_specs(bad_method), class = "cier_error_state")
})

test_that("a rule's status is a cutoff abstention exactly when failing it abstains", {
  # The registry validator's own invariant, from the outside. R-SUPPORT and R-SCALE
  # withdraw a cut and so appear in the selector's `abstains`; R-CALIB resolves +/-Inf and
  # R-DIM is reported by the design audit, so neither may.
  specs <- cier_cutoff_specs()
  for (i in seq_len(nrow(specs))) {
    for (rule in split_registry_field(specs$eligibility[[i]])) {
      status <- .cier_eligibility_status[[rule]]
      expect_identical(status %in% split_registry_field(specs$abstains[[i]]),
                       status %in% cier_cutoff_statuses(),
                       info = paste(specs$method[[i]], rule))
    }
  }
  # And the registry refuses a row that declares a rule without the abstention it implies.
  bad <- specs
  bad$abstains[[which(bad$method == "kneedle")]] <- "too_few_scores"
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
})

# ---- which rule binds which selector comes from the registry ----------------

test_that("a cell's rules are the union of the index's and the selector's", {
  # No hard-coded table anywhere: both halves are read off their registry, and §D4's
  # matrix is the product of the two.
  expect_identical(cell_eligibility_rules(selector = "kneedle"), "R-SUPPORT")
  expect_identical(cell_eligibility_rules(selector = "mad"), "R-SCALE")
  expect_identical(cell_eligibility_rules(selector = "locfdr"),
                   c("R-SUPPORT", "R-SCALE"))
  expect_identical(cell_eligibility_rules(selector = "conformal"), "R-CALIB")
  expect_identical(cell_eligibility_rules(selector = "percentile"), character(0))
  expect_identical(cell_eligibility_rules(index = "cier_mahalanobis"), "R-DIM")
  expect_identical(cell_eligibility_rules(index = "cier_irv"), character(0))
  expect_identical(
    cell_eligibility_rules(index = "cier_mahalanobis", selector = "locfdr"),
    c("R-SUPPORT", "R-SCALE", "R-DIM")
  )
  # Frozen order, whatever order the registries name them in, and no rule twice.
  expect_identical(cell_eligibility_rules(index = "cier_mahalanobis",
                                          selector = "kneedle"),
                   c("R-SUPPORT", "R-DIM"))
  # Only Mahalanobis reads a covariance, so only Mahalanobis carries R-DIM.
  specs <- cier_method_specs()
  expect_identical(specs$method[nzchar(specs$eligibility)], "cier_mahalanobis")
  # The rank-domain selectors carry no support rule -- the whole reason conformal survives
  # a discrete score.
  cutoffs <- cier_cutoff_specs()
  carries <- cutoffs$method[grepl("R-SUPPORT", cutoffs$eligibility, fixed = TRUE)]
  expect_false(any(c("percentile", "conformal", "mad", "adjbox") %in% carries))
  # And the cutoff layer enforces exactly the rules the enforcement map hands it, so a
  # rule cannot change hands without the veto following it.
  for (method in cutoffs$method) {
    row <- cutoffs[cutoffs$method == method, ]
    expect_identical(cell_enforced_rules(row),
                     intersect(split_registry_field(row$eligibility), "R-SUPPORT"),
                     info = method)
  }
})

# ---- the frozen (index x selector) matrix -----------------------------------

test_that("every index's rule verdicts on the discrete-support fixture are frozen", {
  # The empirical half of the matrix, and the only part of it that is a measurement. The
  # rest is derived from these three columns by the rules, so freezing them freezes the
  # matrix. n = 150 and k = 42, so 5k = 210 > n and Mahalanobis fails R-DIM.
  scores <- eligibility_scores()
  frozen <- rbind(
    c(index = "cier_longstring",           support = "FALSE", scale = "TRUE"),
    c(index = "cier_irv",                  support = "TRUE",  scale = "TRUE"),
    c(index = "cier_even_odd",             support = "TRUE",  scale = "TRUE"),
    c(index = "cier_personal_reliability", support = "TRUE",  scale = "TRUE"),
    # No synonym pair clears the default critical_r on this battery, so the index
    # abstains for everyone and there is no support and no scale to speak of.
    c(index = "cier_psychsyn",             support = "FALSE", scale = "FALSE"),
    c(index = "cier_psychant",             support = "FALSE", scale = "FALSE"),
    c(index = "cier_mahalanobis",          support = "TRUE",  scale = "TRUE"),
    c(index = "cier_person_total",         support = "TRUE",  scale = "TRUE"),
    c(index = "cier_gnormed",              support = "TRUE",  scale = "TRUE"),
    c(index = "cier_ht",                   support = "TRUE",  scale = "TRUE"),
    c(index = "cier_autocorrelation",      support = "TRUE",  scale = "TRUE"),
    c(index = "cier_lazr",                 support = "TRUE",  scale = "TRUE"),
    c(index = "cier_total_time",           support = "TRUE",  scale = "TRUE"),
    # A per-page mean over seven pages, and a count of failed checks out of three: both
    # are coarser than any rule that reads a shape can use.
    c(index = "cier_page_time",            support = "FALSE", scale = "FALSE"),
    c(index = "cier_attention",            support = "FALSE", scale = "FALSE")
  )
  expect_setequal(frozen[, "index"], cier_method_specs()$method)
  for (i in seq_len(nrow(frozen))) {
    row <- frozen[i, ]
    value <- scores[[row[["index"]]]]
    expect_identical(as.character(support_resolution(value)$eligible),
                     row[["support"]], info = row[["index"]])
    expect_identical(as.character(scale_nondegeneracy(value)$eligible),
                     row[["scale"]], info = row[["index"]])
  }
  # The measurement behind the headline: longest string takes single-digit distinct values
  # where every continuous index takes over a hundred.
  expect_lt(support_resolution(scores$cier_longstring)$diagnostics$n_distinct, 20L)
  for (index in c("cier_irv", "cier_lazr", "cier_mahalanobis", "cier_person_total")) {
    expect_gt(support_resolution(scores[[index]])$diagnostics$n_distinct, 100L)
  }
})

test_that("every (index x selector) cell matches the oracle's verdict", {
  # The whole matrix -- fifteen indices by every selector a user can name -- against a
  # composition of the rules that shares no code with the module.
  scores <- eligibility_scores()
  specs <- cier_cutoff_specs()
  selectors <- specs$method[specs$user_selectable]
  n <- length(scores$cier_irv)
  k <- nrow(eligibility_items())
  for (index in names(scores)) {
    for (selector in selectors) {
      rules <- cell_eligibility_rules(index = index, selector = selector)
      verdicts <- eligibility_verdicts(rules, values = scores[[index]], n = n, k = k)
      blocker <- first_ineligible(verdicts)
      got <- if (is.null(blocker)) "ok" else blocker$status
      want <- ref_cell_status(rules, values = scores[[index]], n = n, k = k)
      expect_identical(got, want, info = paste(index, selector))
    }
  }
})

test_that("study plan §D4's eligibility matrix is what the module produces", {
  # The deliverable, cell by cell, with the plan's own marks:
  #   "check"  eligible on a fixture of this kind
  #   "warn"   conditional -- the cell carries a rule whose verdict is a property of the
  #            data, so what is pinned is that the rule IS carried
  #   "cross"  ineligible by design -- no discrete-support data can make it well defined
  scores <- eligibility_scores()
  n <- length(scores$cier_irv)
  k <- nrow(eligibility_items())
  status_of <- function(index, selector) {
    rules <- cell_eligibility_rules(index = index, selector = selector)
    blocker <- first_ineligible(
      eligibility_verdicts(rules, values = scores[[index]], n = n, k = k)
    )
    if (is.null(blocker)) "ok" else blocker$status
  }
  selectors <- setdiff(colnames(REF_D4_MATRIX), "index")
  for (i in seq_len(nrow(REF_D4_MATRIX))) {
    row <- REF_D4_MATRIX[i, ]
    indices <- if (identical(row[["index"]], "continuous")) {
      REF_D4_CONTINUOUS
    } else {
      row[["index"]]
    }
    for (selector in selectors) {
      for (index in indices) {
        info <- paste(index, selector, row[[selector]])
        rules <- cell_eligibility_rules(index = index, selector = selector)
        switch(
          row[[selector]],
          check = expect_identical(status_of(index, selector), "ok", info = info),
          cross = expect_identical(status_of(index, selector),
                                   "insufficient_support_resolution", info = info),
          warn = expect_gt(length(rules), 0L)
        )
      }
    }
  }
  # The headline, stated once rather than left implicit in the marks above: on the SAME
  # scores the curvature and mixture selectors are ineligible and the rank-based one is
  # not. That contrast is the finding, so it is asserted rather than derived.
  expect_identical(status_of("cier_longstring", "kneedle"),
                   "insufficient_support_resolution")
  expect_identical(status_of("cier_longstring", "mixture"),
                   "insufficient_support_resolution")
  expect_identical(status_of("cier_longstring", "chord"),
                   "insufficient_support_resolution")
  expect_identical(status_of("cier_longstring", "conformal"), "ok")
  expect_identical(status_of("cier_longstring", "percentile"), "ok")
})

# ---- the module end to end --------------------------------------------------

test_that("a shape selector on a discrete index abstains, and says which rule", {
  # The user-facing form of the headline. bfi_careless longest string takes 15 distinct
  # values over its first 120 respondents and 25 over all 394, so the same index is
  # ineligible on one and eligible on the other -- which is the rule doing its job rather
  # than a property of the index.
  small <- bfi_careless[1:120, 1:44]
  w <- tryCatch(cier_longstring(small, cutoff = cier_cutoff("kneedle")),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "insufficient_support_resolution")
  out <- suppressWarnings(cier_longstring(small, cutoff = cier_cutoff("kneedle")))
  expect_true(is.na(out$cutoff))
  expect_true(all(is.na(out$flagged)))
  # The provenance survives the abstention: the index still records the rule it tried.
  expect_identical(out$cutoff_method, "kneedle")
  # Conformal on the same scores resolves, because its cutoff is a rank.
  calib <- kernel_longstring(as.matrix(bfi_careless[121:394, 1:44]))
  cut <- suppressWarnings(
    cier_longstring(small, cutoff = cier_cutoff("conformal", alpha = 0.05,
                                                calib = calib))
  )
  expect_false(is.na(cut$cutoff))
  expect_false(anyNA(cut$flagged))
  # And so does the review-budget percentile, for the same reason.
  expect_false(is.na(cier_longstring(small, cutoff = cier_cutoff("percentile"))$cutoff))
  # On the full sample the support clears the rule and the knee resolves.
  expect_false(is.na(suppressWarnings(
    cier_longstring(bfi_careless[, 1:44], cutoff = cier_cutoff("kneedle"))
  )$cutoff))
})

test_that("both spellings of the chord rule answer alike on a coarse score", {
  # cier_lazr's `cutoff_method = "chord"` predates the spec form; the two are one rule and
  # must not disagree about whether the scores can carry a knee.
  x <- as.matrix(bfi_careless[1:40, 1:44])
  storage.mode(x) <- "double"
  a <- suppressWarnings(cier_lazr(x, cutoff_method = "chord"))
  b <- suppressWarnings(cier_lazr(x, cutoff = cier_cutoff("chord")))
  expect_true(is.na(a$cutoff))
  expect_identical(a$cutoff, b$cutoff)
  w <- tryCatch(cier_lazr(x, cutoff_method = "chord"),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "insufficient_support_resolution")
})

test_that("the abstention names the clause that bound and counts it", {
  # Two clauses, two messages: the counts printed beside the reason have to be the pair
  # that actually failed, or they contradict the sentence they sit under.
  coarse <- support_abstention_cause(
    support_resolution(as.numeric(sample.int(8L, 300L, replace = TRUE)))$diagnostics
  )
  expect_match(coarse$reason, "distinct value")
  expect_identical(coarse$count$n_required, 20L)
  thin_tail <- support_abstention_cause(support_resolution(as.numeric(1:50))$diagnostics)
  expect_match(thin_tail$reason, "upper decile")
  expect_identical(thin_tail$count$n_required, 10L)
  expect_identical(thin_tail$count$n_used, 5L)
})

test_that("a gated shape selector is licensed on its own terms, not the subsample's", {
  # The stability gate re-cuts `frac` subsamples through the selector's resolver, and a
  # subsample is smaller than the sample by construction. Asking R-SUPPORT of each one
  # would fail its upper-decile clause on any n below twice the rule's floor and report
  # `unstable` for a cut that reproduced perfectly -- so the verdict is taken once, from
  # the scores the index produced. n = 150 here: the sample clears the rule, every
  # 75-score subsample does not.
  set.seed(1L)
  value <- c(stats::rnorm(135L), stats::rnorm(15L, 5))
  expect_true(support_resolution(value)$eligible)
  expect_false(support_resolution(value[seq(1L, 150L, by = 2L)])$eligible)
  row <- cier_method_spec("cier_lazr")
  spec_row <- cier_cutoff_spec_row("kneedle")
  resolve <- support_vetoed_resolver(
    function(v) {
      resolve_cutoff_record(values = v, direction = "upper", method = "kneedle",
                            params = list(spar = 0.2))
    },
    value, spec_row, rlang::current_env()
  )
  gate <- cier_gate(stages = "stability", B = 30L, seed = 1L)
  out <- suppressWarnings(gated_cutoff(value, "upper", gate, "inclusive", resolve, 0.05))
  expect_identical(out$gate$outcome, "ok")
  expect_true(out$gate$stability_proceed)
  expect_false(out$fallback_used)
  # An eligible cell is not wrapped at all, so the gate sees the selector's own resolver.
  expect_identical(out$cutoff,
                   suppressWarnings(resolve_cutoff_record(
                     values = value, direction = "upper", method = "kneedle",
                     params = list(spar = 0.2)
                   )$cutoff))
  # And an INELIGIBLE cell reaches the gate as an abstention, which the gated rule answers
  # with its documented percentile fallback rather than by licensing an artefact.
  coarse <- as.numeric(sample.int(8L, 150L, replace = TRUE))
  vetoed <- support_vetoed_resolver(
    function(v) {
      resolve_cutoff_record(values = v, direction = "upper", method = "kneedle",
                            params = list(spar = 0.2))
    },
    coarse, spec_row, rlang::current_env()
  )
  out2 <- suppressWarnings(gated_cutoff(coarse, "upper", gate, "inclusive", vetoed, 0.05))
  expect_identical(out2$gate$outcome, "selector_abstained")
  expect_true(out2$fallback_used)
  # The stability stage never ran, so no subsample was ever judged by the rule.
  expect_identical(out2$gate$stability, "not_requested")
  expect_identical(row$method, "cier_lazr")
})

test_that("a selector's own abstention outranks the support rule", {
  # The rule is the most general reason not to cut, so it must not take a more specific
  # one's place: "the scores are all equal" is both truer and better advice than "the
  # support is too coarse", whose hint -- cut a rank-based rule instead -- is wrong there.
  flat <- bfi_careless[1:120, 1:44]
  flat[] <- 3
  w <- tryCatch(cier_longstring(flat, cutoff = cier_cutoff("kneedle")),
                cier_warning_insufficient_items = function(w) w)
  expect_identical(cier_condition_data(w)$status, "constant_scores")
})

test_that("R-SCALE is one arithmetic: the fences abstain exactly where the rule fails", {
  # The module's predicate and the three kernels that carry R-SCALE cannot disagree,
  # because the kernels ask the predicate. Checked from the outside anyway, since that is
  # the property the single-sourcing exists to buy.
  skip_if_not_installed("robustbase")
  set.seed(20260803L)
  samples <- list(constant = rep(2, 40L),
                  tied_at_median = c(rep(3, 30L), 1, 2, 9, 10),
                  tied_hinges_apart = c(rep(3, 12L), 4, 4, 5, 6, 7, 8, 9, 12),
                  ramp = as.numeric(1:40),
                  normal_with_ties = c(stats::rnorm(200L), rep(0, 3L)))
  for (nm in names(samples)) {
    degenerate <- !scale_nondegeneracy(samples[[nm]])$eligible
    for (status in c(mad_fence(samples[[nm]])$status,
                     adjbox_fence(samples[[nm]])$status)) {
      # A fence resolves exactly when the rule holds. Which abstention it names is the
      # kernel's own business -- a constant vector is caught by adjbox's constant guard
      # first, which is the more specific cause and stays.
      expect_identical(identical(status, "ok"), !degenerate, info = nm)
      if (degenerate && !identical(nm, "constant")) {
        expect_identical(status, "zero_scale", info = nm)
      }
    }
  }
})

test_that("R-CALIB is one arithmetic: conformal resolves exactly where the rule holds", {
  # The rule predicts conformal's own existence check rather than adding a second one --
  # and when it fails, the answer is a +/-Inf cutoff that flags nobody, NOT an abstention.
  calib <- as.numeric(1:30)
  for (alpha in c(0.01, 0.025, 0.05, 0.2)) {
    attainable <- calibration_attainability(length(calib), alpha)$eligible
    got <- conformal_threshold(as.numeric(1:50), calib, "upper", alpha)
    expect_identical(!identical(got$status, "alpha_unattainable"), attainable,
                     info = alpha)
    if (!attainable) {
      expect_identical(got$cutoff, Inf, info = alpha)
    }
  }
  expect_false("alpha_unattainable" %in% cier_cutoff_statuses())
})

test_that("R-DIM is reported, never a reason to refuse a cutoff", {
  # An ill-conditioned covariance impugns the SCORE, and the cutoff layer is the wrong
  # place to say so: cier_mahalanobis() still scores and still cuts at n < 5k. The rule is
  # what a design audit reads, and S15's cier_audit() is where it surfaces.
  small <- bfi_careless[1:100, 1:44]                 # n = 100, k = 44, so 5k = 220 > n
  expect_false(dimension_adequacy(100L, 44L)$eligible)
  out <- suppressWarnings(cier_mahalanobis(small))
  expect_false(is.na(out$cutoff))
  expect_false(anyNA(out$flagged))
  expect_false("singular_or_illconditioned" %in% cier_cutoff_statuses())
})
