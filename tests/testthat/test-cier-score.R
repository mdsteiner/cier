# Tests for cier_score() and the `cier_scores` record.
#
# The per-method arithmetic is tested in test-score-*.R; this file tests the VERB: what
# it selects, how it routes each method's input, what it records for a respondent nobody
# could evaluate, and the record's own contract.

sc_items <- function(p = 44L) {
  nm <- names(bfi_careless)[seq_len(p)]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L)
}

sc_matrix <- function(rows = seq_len(120L), p = 44L) {
  x <- as.matrix(bfi_careless[rows, seq_len(p)])
  storage.mode(x) <- "double"
  dimnames(x) <- NULL
  x
}

sc_small <- function(n = 40L, p = 12L, seed = 3L) {
  withr::with_seed(seed, matrix(sample.int(5L, n * p, TRUE), n, p))
}

sc_small_items <- function(p = 12L) {
  data.frame(scale = rep(c("a", "b", "c"), each = p / 3L),
             reverse_keyed = rep(c(FALSE, TRUE), length.out = p), max = 5L)
}

quiet_score <- function(...) suppressWarnings(suppressMessages(cier_score(...)))

# ---- the record's contract --------------------------------------------------

test_that("the record is three parallel matrices plus a per-column frame", {
  out <- quiet_score(sc_matrix(), sc_items(), methods = c("cier_irv", "cier_longstring"))
  expect_s3_class(out, "cier_scores")
  expect_identical(dim(out$value), c(120L, 2L))
  expect_identical(dim(out$reason), dim(out$value))
  expect_identical(dim(out$certified), dim(out$value))
  expect_identical(colnames(out$value), c("cier_longstring", "cier_irv"))
  expect_identical(names(out$methods),
                   c("column", "method", "scale", "direction", "resolution", "n_items"))
  expect_identical(out$methods$column, colnames(out$value))
  expect_true(all(is.na(out$methods$scale)))          # survey resolution throughout
  # IRV is registered "both": the tail is the index's, and it has two.
  expect_identical(out$methods$direction, c("upper", "both"))
  expect_identical(out$methods$n_items, c(44L, 44L))
  expect_identical(out$by, "survey")
  expect_identical(nrow(out$refusals), 0L)
})

test_that("nothing in the record is a cutoff or a flag", {
  out <- quiet_score(sc_matrix(), sc_items(), methods = "cier_irv")
  expect_false(any(c("cutoff", "flagged", "flags", "votes") %in% names(out)))
})

test_that("an abstention is exactly an NA value carrying exactly one reason", {
  # The doctrine, asserted as the record's own invariant: a 0 or a FALSE can never stand
  # in for "could not be evaluated", because the only place abstention lives is `is.na`.
  x <- sc_matrix()
  x[3L, ] <- NA_real_
  out <- quiet_score(x, sc_items(), methods = c("cier_irv", "cier_person_total"))
  expect_identical(is.na(out$value), !is.na(out$reason))
  expect_true(is.na(out$value[3L, "cier_irv"]))
  expect_false(anyNA(out$certified))
})

test_that("the constructor refuses a record whose reasons and values disagree", {
  value <- matrix(c(1, NA), 1L, 2L, dimnames = list(NULL, c("a", "b")))
  reason <- matrix(NA_character_, 1L, 2L, dimnames = dimnames(value))
  certified <- matrix(FALSE, 1L, 2L, dimnames = dimnames(value))
  methods <- data.frame(column = c("a", "b"), method = c("a", "b"),
                        scale = NA_character_, direction = "upper",
                        resolution = "survey", n_items = 1L,
                        stringsAsFactors = FALSE)
  expect_error(new_cier_scores(value, reason, certified, methods, list()),
               class = "cier_error_state")
})

# ---- selecting the methods --------------------------------------------------

test_that("methods = NULL scores everything whose data is present, and no more", {
  bare <- quiet_score(sc_matrix())
  specs <- cier_method_specs()
  expect_setequal(colnames(bare$value), specs$method[specs$payload == "responses"])

  keyed <- quiet_score(sc_matrix(), sc_items())
  expect_setequal(colnames(keyed$value),
                  specs$method[specs$payload %in% c("responses", "items")])

  timed <- quiet_score(sc_matrix(), sc_items(), seconds = seq_len(120L) * 3)
  expect_true("cier_total_time" %in% colnames(timed$value))
  expect_false("cier_page_time" %in% colnames(timed$value))
})

test_that("an unknown method id is a typed error, an absent payload is not", {
  expect_error(cier_score(sc_matrix(), methods = "cier_nope"),
               class = "cier_error_input")
  expect_error(cier_score(sc_matrix(), methods = 1L), class = "cier_error_input")
  # Naming a payload-gated method without its payload records an abstention instead.
  out <- suppressWarnings(cier_score(sc_matrix(), methods = "cier_total_time"))
  expect_true(all(is.na(out$value)))
  expect_match(out$reason[[1L, 1L]], "completion times")
})

test_that("a payload supplied at scoring time beats the prepared object's report", {
  # cier_prepare() reports the payloads IT was shown; a caller may score with more, and
  # the timing methods must then run rather than inherit a stale "not supplied".
  prepared <- cier_prepare(sc_matrix(), sc_items())
  expect_false(prepared$indices$computable[prepared$indices$index == "cier_total_time"])
  out <- quiet_score(prepared, methods = "cier_total_time",
                     seconds = seq_len(120L) * 3)
  expect_false(anyNA(out$value))
})

# ---- x, items and the prepared object ---------------------------------------

test_that("a bare matrix and its prepared object score identically", {
  x <- sc_matrix()
  items <- sc_items()
  bare <- quiet_score(x, items, methods = c("cier_irv", "cier_even_odd"))
  prep <- quiet_score(cier_prepare(x, items), methods = c("cier_irv", "cier_even_odd"))
  expect_identical(prep$value, bare$value)
})

test_that("items alongside a prepared x is a typed error", {
  prepared <- cier_prepare(sc_matrix(), sc_items())
  expect_error(cier_score(prepared, sc_items()), class = "cier_error_input")
})

test_that("a stale prepared object is refused rather than silently scored", {
  prepared <- cier_prepare(sc_matrix(), sc_items())
  prepared$raw[1L, 1L] <- 1
  expect_error(cier_score(prepared, methods = "cier_irv"),
               class = "cier_error_stale_data")
})

# ---- routing the presented matrix -------------------------------------------

test_that("the sequence family scores the presented order, and nothing else does", {
  x <- sc_small(n = 30L, p = 12L)
  items <- sc_small_items()
  mask <- withr::with_seed(11L,
                           t(vapply(seq_len(30L), function(i) sample.int(12L),
                                    integer(12L))))
  # A seed so the resampled split-half answers identically in both runs; only the order
  # is allowed to differ between them.
  columns <- quiet_score(cier_prepare(x, items), seed = 4L)
  presented <- quiet_score(cier_prepare(x, items, order = mask), seed = 4L)
  specs <- cier_method_specs()
  for (m in intersect(colnames(columns$value), specs$method)) {
    same <- identical(columns$value[, m], presented$value[, m])
    expect_identical(same, !specs$order_sensitive[specs$method == m], info = m)
  }
})

test_that("`order` on the bare-matrix path reaches the sequence family", {
  # The bare-matrix path exists so a casual caller never meets cier_prepare(). Without an
  # `order` argument on it, a caller who HAS the order had no way to hand it over short of
  # preparing -- and the default is the identity, so the sequence family silently measured
  # runs in the stored column order instead of abstaining or being right. The scores below
  # must match the prepared route exactly, method for method.
  x <- sc_small(n = 30L, p = 12L)
  items <- sc_small_items()
  mask <- withr::with_seed(11L,
                           t(vapply(seq_len(30L), function(i) sample.int(12L),
                                    integer(12L))))
  prepared <- quiet_score(cier_prepare(x, items, order = mask), seed = 4L)
  bare <- quiet_score(x, items, order = mask, seed = 4L)
  expect_identical(bare$value, prepared$value)
  expect_identical(bare$reason, prepared$reason)
  # And it is the order that did it: omitting the argument gives the column-order answer,
  # which differs on exactly the order-sensitive methods.
  specs <- cier_method_specs()
  unordered <- quiet_score(x, items, seed = 4L)
  for (m in intersect(colnames(bare$value), specs$method)) {
    same <- identical(unordered$value[, m], bare$value[, m])
    expect_identical(same, !specs$order_sensitive[specs$method == m], info = m)
  }
  # "lost" travels too, so the abstention is reachable without preparing.
  lost <- quiet_score(x, items, order = "lost", seed = 4L)
  sensitive <- specs$method[specs$order_sensitive]
  for (m in intersect(colnames(lost$value), sensitive)) {
    expect_true(all(is.na(lost$value[, m])), info = m)
  }
  # A prepared object already carries one, so a second is the mistake it looks like.
  expect_error(cier_score(cier_prepare(x, items), order = mask),
               class = "cier_error_input")
})

test_that("a lost order withdraws the sequence family alone, with its reason", {
  x <- sc_small()
  items <- sc_small_items()
  out <- quiet_score(cier_prepare(x, items, order = "lost"))
  sensitive <- cier_method_specs()
  sensitive <- sensitive$method[sensitive$order_sensitive]
  for (m in intersect(colnames(out$value), sensitive)) {
    expect_true(all(is.na(out$value[, m])), info = m)
    expect_match(out$reason[[1L, m]], "randomised and not recorded", info = m)
  }
  expect_false(all(is.na(out$value[, "cier_irv"])))
})

test_that("incomplete coverage withdraws the sequence family for that respondent only", {
  x <- sc_small()
  items <- sc_small_items()
  pos <- matrix(rep(seq_len(12L), each = 40L), 40L, 12L)
  pos[1:3, 5L] <- NA_integer_
  out <- quiet_score(cier_prepare(x, items, order = pos),
                     methods = c("cier_longstring", "cier_irv"))
  expect_identical(is.na(out$value[, "cier_longstring"]),
                   c(rep(TRUE, 3L), rep(FALSE, 37L)))
  expect_match(out$reason[[1L, "cier_longstring"]], "only part of")
  expect_false(anyNA(out$value[, "cier_irv"]))
})

test_that("a parameter default resolves on the SCORED width, not the presented one", {
  # Two unscored items held slots 1 and 14, so the presented matrix is 14 wide while only
  # 12 columns are scored. The default lag set must not notice.
  x <- sc_small(n = 30L, p = 12L)
  items <- sc_small_items()
  pos <- matrix(rep(c(2:13), each = 30L), 30L, 12L)
  wide <- cier_prepare(x, items, order = list(position = pos, length = 14L))
  narrow <- cier_prepare(x, items, order = seq_len(12L))
  expect_identical(wide$design$order_length, 14L)
  a <- quiet_score(wide, methods = "cier_autocorrelation")
  b <- quiet_score(narrow, methods = "cier_autocorrelation")
  # The two differ only in the unclaimed slots, which break a lag pair rather than
  # changing which lags are evaluated: an explicit max_lag reproduces the narrow answer.
  expect_identical(
    quiet_score(wide, methods = "cier_autocorrelation",
                control = list(cier_autocorrelation = list(max_lag = 9L)))$value,
    a$value
  )
  expect_false(identical(a$value, b$value))
})

# ---- by = "scale" -----------------------------------------------------------

# Scale lengths spanning the range a real archived corpus administers -- 2 items to 43 --
# so the abstention floors are exercised where they actually bind rather than at one
# convenient length. 97 items over eight scales.
sc_lengths <- c(2L, 3L, 4L, 5L, 8L, 12L, 20L, 43L)

sc_wide <- function(n = 80L, lengths = sc_lengths, seed = 8L) {
  withr::with_seed(seed, matrix(sample.int(5L, n * sum(lengths), TRUE), n, sum(lengths)))
}

sc_wide_items <- function(lengths = sc_lengths, max = 5L) {
  data.frame(scale = rep(sprintf("s%02d", lengths), times = lengths),
             reverse_keyed = FALSE, max = max)
}

test_that("by = 'scale' gives one column per (method, scale), named and item-counted", {
  out <- quiet_score(sc_small(), sc_small_items(), by = "scale",
                     methods = c("cier_irv", "cier_gnormed"))
  expect_identical(out$by, "scale")
  expect_identical(out$methods$column,
                   c(paste0("cier_irv@", c("a", "b", "c")),
                     paste0("cier_gnormed@", c("a", "b", "c"))))
  expect_identical(out$methods$scale, rep(c("a", "b", "c"), 2L))
  expect_identical(unique(out$methods$resolution), "scale")
  expect_identical(out$methods$n_items, rep(4L, 6L))
  # Each column is the statistic over that scale's items alone, not the survey's.
  block <- quiet_score(sc_small()[, 1:4], methods = "cier_irv")
  expect_identical(unname(out$value[, "cier_irv@a"]), unname(block$value[, 1L]))
})

test_that("by = 'scale' with no scale map is a typed refusal naming the column", {
  # Never a fall-back: survey level would answer a question nobody asked, and one
  # undifferentiated "scale" would pool every unrelated item and call it a scale score.
  expect_error(cier_score(sc_small(), by = "scale"),
               class = "cier_error_no_scale_map")
  err <- tryCatch(cier_score(sc_small(), by = "scale"),
                  cier_error_no_scale_map = identity)
  expect_match(conditionMessage(err), "scale")
  expect_error(cier_score(sc_small(), sc_small_items(), by = "nope"),
               class = "cier_error_input")
})

test_that("every survey-resolution method refuses a within-scale call, from the registry", {
  out <- quiet_score(sc_small(), sc_small_items(), by = "scale")
  specs <- cier_method_specs()
  # The refused set is exactly the registry's survey rows -- read from the column rather
  # than named here, so an index that later joins either family cannot miss the refusal.
  scored <- specs$method[specs$payload %in% c("responses", "items")]
  expect_setequal(out$refusals$method,
                  intersect(scored, specs$method[specs$resolution == "survey"]))
  expect_true(all(c("cier_even_odd", "cier_personal_reliability", "cier_longstring",
                    "cier_lazr", "cier_autocorrelation") %in% out$refusals$method))
  # A refusal is not an abstention: it produces no column at all, so nothing in the record
  # can be read as "this index evaluated the scale and found nothing".
  expect_false(any(out$refusals$method %in% out$methods$method))
  expect_true(all(nzchar(out$refusals$reason)))
})

test_that("the refusal is logged rather than silently substituted", {
  expect_warning(cier_score(sc_small(), sc_small_items(), by = "scale",
                            methods = c("cier_personal_reliability", "cier_irv")),
                 class = "cier_warning_resolution_refused")
  # And the survey-level call raises nothing of the kind. Caught by CLASS rather than
  # asserted with expect_silent() inside suppressors, which would eat the very condition
  # the assertion is about and pass whatever happened.
  raised <- NULL
  withCallingHandlers(
    suppressMessages(suppressWarnings(
      cier_score(sc_small(), sc_small_items(), methods = c("cier_personal_reliability",
                                                           "cier_irv"))
    )),
    cier_warning_resolution_refused = function(w) raised <<- w
  )
  expect_null(raised)
})

test_that("a scale unit re-decides the response lattice instead of inheriting it", {
  # A battery mixing a 5-option block with a 7-option one is mixed at survey level, where
  # Gnormed refuses outright -- and single-format inside each of its own scales, where it
  # does not. The two-item scale is the honest half: the lattice comes back and the item
  # floor still bites, so the recovery is 2 of 3 rather than all of it.
  lengths <- c(a = 2L, b = 5L, c = 6L)
  maxima <- rep(c(5L, 5L, 7L), times = lengths)
  x <- withr::with_seed(4L, vapply(maxima, function(m) sample.int(m, 40L, TRUE),
                                   integer(40L)))
  items <- data.frame(scale = rep(names(lengths), times = lengths),
                      reverse_keyed = FALSE, max = maxima)
  survey <- quiet_score(x, items, methods = "cier_gnormed")
  expect_true(all(is.na(survey$value)))
  expect_identical(survey$reason[[1L, 1L]], single_ncat_reason())

  out <- quiet_score(x, items, by = "scale", methods = "cier_gnormed")
  expect_false(anyNA(out$value[, "cier_gnormed@b"]))
  expect_false(anyNA(out$value[, "cier_gnormed@c"]))
  expect_true(all(is.na(out$value[, "cier_gnormed@a"])))
  expect_match(out$reason[[1L, "cier_gnormed@a"]], "fewer than three items")
  expect_identical(out$recovered$method, "cier_gnormed")
  expect_identical(out$recovered$n_scored, 2L)
  expect_identical(out$recovered$n_scales, 3L)
})

test_that("structural degeneracy is visible per scale, with its reason", {
  # At the corpus's real scale lengths abstention is the MAJORITY of the record, so the
  # record must say which scale abstained and why rather than returning fewer columns.
  out <- quiet_score(sc_wide(), sc_wide_items(), by = "scale",
                     methods = c("cier_gnormed", "cier_ht", "cier_autocorrelation"))
  # The sequence member is refused outright; the two person-fit members are not.
  expect_identical(out$refusals$method, "cier_autocorrelation")
  expect_identical(sort(unique(out$methods$method)), c("cier_gnormed", "cier_ht"))
  expect_identical(nrow(out$methods), 2L * length(sc_lengths))
  # Every column exists, at every length, and the short ones carry a cause rather than
  # being dropped from the frame.
  expect_identical(out$methods$n_items[out$methods$method == "cier_ht"], sc_lengths)
  short <- out$methods$column[out$methods$n_items < 3L]
  expect_length(short, 2L)
  expect_true(all(is.na(out$value[, short])))
  expect_false(any(is.na(out$reason[, short])))
  expect_true(all(!is.na(out$value[, "cier_ht@s43"])))
  expect_match(out$reason[[1L, "cier_ht@s02"]], "fewer than three items")
  # Abstention and score alike come with the item count that decided them, so a reader
  # need not go back to `items` to tell a floor from a finding.
  df <- as.data.frame(out)
  at <- df$method == "cier_ht" & df$scale == "s02"
  expect_true(all(df$n_items[at] == 2L))
  expect_true(all(df$abstained[at]))
  expect_false(anyNA(df$n_items))
})

test_that("Mahalanobis's dimension floor is recomputed on the scale's own item count", {
  # The floor is n >= J + 2, and J is the SCORING UNIT's item count. Inherited from the
  # survey it would refuse facets that comfortably clear their own floor; taken per scale, the
  # same n scores the short blocks and abstains on the long one. Both halves are asserted,
  # because a floor that only ever abstains and a floor that never does look identical on a
  # record that carries just one shape.
  n <- 13L
  wide <- data.frame(scale = rep(c("A", "B"), each = 10L), reverse_keyed = FALSE, max = 5L,
                     stringsAsFactors = FALSE)
  narrow <- data.frame(scale = rep(c("A", "B", "C", "D"), each = 5L),
                       reverse_keyed = FALSE, max = 5L, stringsAsFactors = FALSE)
  responses <- withr::with_seed(9L, matrix(sample.int(5L, n * 20L, TRUE), n, 20L))

  # 10-item scales at n = 13: n - 1 = 12 > 10, so they clear it.
  ten <- quiet_score(responses, wide, by = "scale", methods = "cier_mahalanobis")
  expect_false(anyNA(ten$value))

  # The same n at survey level does NOT clear it (n - 1 = 12 <= 20), so the survey verdict
  # would have withdrawn every scale had it been inherited.
  survey <- quiet_score(responses, wide, methods = "cier_mahalanobis")
  expect_true(all(is.na(survey$value)))
  expect_match(survey$reason[[1L]], "underdetermined")

  # And the floor genuinely binds per scale where the scale is long enough to trip it:
  # 5-item facets at n = 6 have n - 1 = 5 <= 5.
  tight <- quiet_score(withr::with_seed(9L, matrix(sample.int(5L, 6L * 20L, TRUE), 6L, 20L)),
                       narrow, by = "scale", methods = "cier_mahalanobis")
  expect_true(all(is.na(tight$value)))
  expect_match(tight$reason[[1L]], "6 respondents for 5 items")
})

test_that("Ht abstains below three items instead of a two-item covariance ratio", {
  # At J = 2 every other panel member has already withdrawn, so an Ht value would be the
  # only number on the scale's record -- and it is a ratio over the single item pair, with
  # no scalability content in it.
  ht_items <- function(p) {
    data.frame(scale = rep("a", p), reverse_keyed = FALSE, max = 5L)
  }
  x <- withr::with_seed(6L, matrix(sample.int(5L, 30L * 2L, TRUE), 30L, 2L))
  out <- suppressWarnings(score_of("cier_ht", x, ht_items(2L)))
  expect_true(all(is.na(out$value)))
  expect_match(out$reason[[1L]], "fewer than three items")
  # Three items is the floor, not an outright refusal of short scales.
  y <- withr::with_seed(6L, matrix(sample.int(5L, 30L * 3L, TRUE), 30L, 3L))
  expect_false(all(is.na(suppressWarnings(score_of("cier_ht", y, ht_items(3L))$value))))
})

test_that("classical Mahalanobis carries its ceiling and realised n/J on every column", {
  out <- quiet_score(sc_wide(), sc_wide_items(), by = "scale",
                     methods = "cier_mahalanobis")
  for (i in which(colSums(!is.na(out$value)) > 0L)) {
    dg <- out$diagnostics[[i]]
    j <- out$methods$n_items[[i]]
    expect_identical(dg$n, 80L)
    expect_identical(dg$n_items, j)
    expect_equal(dg$max_possible, 79^2 / 80)
    expect_equal(dg$expected, j * 79 / 80)
    expect_equal(dg$usable_range, 79 / j)
    # The ceiling is a bound, not a guess: no observed D^2 may exceed it.
    expect_lte(dg$max_observed, dg$max_possible)
    expect_identical(dg$max_observed, max(out$value[, i], na.rm = TRUE))
  }
  # Per scale the range is wider than per survey at the same n -- which is the whole
  # argument for the scale unit, and is (n - 1) / J either way.
  survey <- quiet_score(sc_wide(), sc_wide_items(), methods = "cier_mahalanobis")
  expect_lt(survey$diagnostics[[1L]]$usable_range,
            min(vapply(out$diagnostics, function(d) d$usable_range, numeric(1L))))
})

test_that("Mahalanobis abstains at and below the dimension floor, and scores above it", {
  # n / J near and below 1 is a real archived shape -- one instrument administers 458
  # items to a clean pool of 342. That must be an abstention with a reason, never an error
  # and never a number.
  x <- withr::with_seed(2L, matrix(rnorm(30L * 40L), 30L, 40L))
  out <- suppressWarnings(score_of("cier_mahalanobis", x))
  expect_true(all(is.na(out$value)))
  expect_match(out$reason[[1L]], "underdetermined")
  expect_identical(out$diagnostics$max_observed, NA_real_)

  # THE BOUNDARY IS n = J + 1, AND IT IS THE ONE THAT HAD TO BE CAUGHT DELIBERATELY. The
  # sample covariance has rank min(n - 1, J), so n <= J is singular -- but n = J + 1 is the
  # first INVERTIBLE size, and there the algebra pins every respondent to the (n-1)^2/n
  # ceiling. That column is a constant at its own maximum: it separates nobody while reading
  # as every respondent being maximally aberrant, its MAD is 1e-14 rather than 0 so R-SCALE
  # passes it, and solve() succeeds so no covariance guard sees it. Reporting the ceiling
  # beside it (usable_range exactly 1x) makes it *findable* by a reader who checks, which is
  # not the same as not answering -- so the floor is now n >= J + 2 and the boundary
  # abstains with the requirement in its reason.
  expect_true(all(is.na(suppressWarnings(
    score_of("cier_mahalanobis", withr::with_seed(3L, matrix(rnorm(100L), 10L, 10L)))$value
  ))))
  edge <- suppressWarnings(
    score_of("cier_mahalanobis", withr::with_seed(3L, matrix(rnorm(110L), 11L, 10L)))
  )
  expect_true(all(is.na(edge$value)))
  expect_match(edge$reason[[1L]], "11 respondents for 10 items")
  expect_match(edge$reason[[1L]], "at least 12")
  # The ceiling arithmetic the saturation follows from is still pinned, since the abstention
  # is justified by it: (n-1)^2/n is what every respondent WOULD have scored there.
  expect_equal(mahalanobis_max(11L), 10^2 / 11)

  # J + 2 is the first scoring size, and it separates.
  wider <- score_of("cier_mahalanobis",
                    withr::with_seed(3L, matrix(rnorm(120L), 12L, 10L)))
  expect_false(anyNA(wider$value))
  expect_gt(stats::sd(wider$value), 0.1)
  expect_gt(wider$diagnostics$usable_range, 1)
})

test_that("a call whose every method is refused returns an empty record, not an error", {
  # A refusal is not an error the caller has to catch, so a call that leaves nothing to
  # score still returns a record -- with no columns, the refusal logged, and no pretence
  # that anything was evaluated.
  out <- suppressWarnings(cier_score(sc_small(), sc_small_items(), by = "scale",
                                     methods = c("cier_lazr", "cier_even_odd")))
  expect_s3_class(out, "cier_scores")
  expect_identical(dim(out$value), c(40L, 0L))
  expect_identical(nrow(out$methods), 0L)
  expect_identical(out$methods$column, character(0L))
  expect_identical(out$methods$resolution, character(0L))
  expect_identical(out$refusals$method, c("cier_even_odd", "cier_lazr"))
  expect_identical(nrow(as.data.frame(out)), 0L)
  expect_output(print(out), "Nothing was computed")
})

test_that("the items-to-columns alignment check still bites inside a scale", {
  # A scale unit hands a scorer a row subset of `items` beside a column subset of the
  # responses. The two are subset together, so a frame whose row identifiers do not line
  # up with the columns must still raise there rather than be quietly re-indexed into
  # agreement.
  x <- sc_small()
  colnames(x) <- sprintf("i%02d", seq_len(12L))
  items <- sc_small_items()
  items$item <- colnames(x)
  aligned <- quiet_score(x, items, by = "scale", methods = "cier_gnormed")
  expect_false(anyNA(aligned$value))
  items$item[6L] <- "wrong"
  # The demotion notice comes first (cier_prepare() cannot read the frame), the typed error
  # second (the index that needs it says so). Both, in that order, and neither instead of
  # the other.
  expect_warning(
    expect_error(cier_score(x, items, by = "scale", methods = "cier_gnormed"),
                 class = "cier_error_input"),
    class = "cier_warning_items_unusable"
  )
})

test_that("a control override for a refused method is an error, not a silent drop", {
  expect_error(
    cier_score(sc_small(), sc_small_items(), by = "scale",
               control = list(cier_personal_reliability = list(resample = FALSE))),
    class = "cier_error_input"
  )
})

# ---- control ----------------------------------------------------------------

test_that("control reaches the named method and only that one", {
  x <- sc_matrix()
  loose <- quiet_score(x, methods = "cier_psychsyn",
                       control = list(cier_psychsyn = list(critical_r = 0.4)))
  tight <- quiet_score(x, methods = "cier_psychsyn")
  expect_false(anyNA(loose$value[, 1L]) && all(is.na(loose$value[, 1L])))
  expect_true(all(is.na(tight$value[, 1L])))            # nothing clears 0.6 here
})

test_that("a malformed control is a typed error naming the offender", {
  x <- sc_matrix()
  expect_error(cier_score(x, methods = "cier_irv", control = "nope"),
               class = "cier_error_input")
  expect_error(cier_score(x, methods = "cier_irv", control = list(cier_irv = 1)),
               class = "cier_error_input")
  # An override for a method not being scored.
  expect_error(cier_score(x, methods = "cier_irv",
                          control = list(cier_lazr = list())),
               class = "cier_error_input")
  # An argument that method does not take.
  err <- tryCatch(cier_score(x, methods = "cier_irv",
                             control = list(cier_irv = list(nope = 1))),
                  cier_error_input = identity)
  expect_match(conditionMessage(err), "cier_irv")
})

test_that("every registry method has a scorer, and every scorer a registry row", {
  expect_setequal(names(.cier_scorers), cier_method_specs()$method)
  for (m in cier_method_specs()$method) {
    expect_true(is.function(method_scorer(m)), info = m)
  }
  expect_error(method_scorer("cier_nope"), class = "cier_error_state")
})

# ---- certification ----------------------------------------------------------

test_that("a constant keyed row is certified by Gnormed and by nothing else", {
  # The midpoint of an odd-category scale reflects onto itself, so a respondent who
  # clicked it throughout has a constant keyed row at any keying balance. Gnormed answers
  # for them anyway; the consistency family abstains and says so.
  x <- sc_small(n = 40L, p = 12L)
  x[1L, ] <- 3L
  items <- sc_small_items()
  out <- quiet_score(x, items)
  expect_true(out$certified[1L, "cier_gnormed"])
  expect_false(any(out$certified[-1L, "cier_gnormed"]))
  expect_false(any(out$certified[, colnames(out$certified) != "cier_gnormed"]))
  # And the contrast that makes it worth a field: it is SCORED, where the consistency
  # family declines to answer at all.
  expect_false(is.na(out$value[1L, "cier_gnormed"]))
  expect_true(is.na(out$value[1L, "cier_person_total"]))
  expect_true(is.na(out$value[1L, "cier_ht"]))
})

# ---- reproducibility --------------------------------------------------------

test_that("the same seed gives the same scores and restores the caller's stream", {
  x <- sc_matrix()
  items <- sc_items()
  set.seed(99L)
  before <- get(".Random.seed", envir = globalenv())
  a <- quiet_score(x, items, methods = "cier_personal_reliability", seed = 5L)
  after <- get(".Random.seed", envir = globalenv())
  expect_identical(before, after)
  b <- quiet_score(x, items, methods = "cier_personal_reliability", seed = 5L)
  expect_identical(a$value, b$value)
  c2 <- quiet_score(x, items, methods = "cier_personal_reliability", seed = 6L)
  expect_false(identical(a$value, c2$value))
})

test_that("a per-method seed in control wins over the spliced substream", {
  x <- sc_matrix()
  items <- sc_items()
  spliced <- quiet_score(x, items, methods = "cier_personal_reliability", seed = 5L)
  pinned <- quiet_score(x, items, methods = "cier_personal_reliability", seed = 5L,
                        control = list(cier_personal_reliability = list(seed = 5L)))
  expect_false(identical(spliced$value, pinned$value))
  again <- quiet_score(x, items, methods = "cier_personal_reliability", seed = 77L,
                       control = list(cier_personal_reliability = list(seed = 5L)))
  expect_identical(pinned$value, again$value)
})

# ---- reading the record -----------------------------------------------------

test_that("as.data.frame is the long form, one row per respondent per column", {
  out <- quiet_score(sc_matrix(), sc_items(), methods = c("cier_irv", "cier_longstring"))
  df <- as.data.frame(out)
  expect_identical(nrow(df), 240L)
  expect_identical(names(df), c("respondent", "method", "scale", "n_items", "value",
                                "abstained", "certified", "reason"))
  expect_identical(df$abstained, is.na(df$value))
  expect_identical(df$value[df$method == "cier_irv"], unname(out$value[, "cier_irv"]))
})

test_that("the abstention inventory counts every reason exactly once", {
  x <- sc_matrix()
  x[c(2L, 5L), ] <- NA_real_
  out <- quiet_score(x, sc_items(), methods = c("cier_irv", "cier_person_total"))
  inv <- scores_abstentions(out)
  expect_true(all(inv$n > 0L))
  for (m in unique(inv$column)) {
    expect_identical(sum(inv$n[inv$column == m]), sum(is.na(out$value[, m])))
  }
})

test_that("print and summary render the locked cli output", {
  x <- sc_matrix(seq_len(60L), p = 20L)
  items <- sc_items(20L)
  scores <- quiet_score(x, items,
                        methods = c("cier_longstring", "cier_irv", "cier_person_total",
                                    "cier_gnormed"))
  expect_snapshot(print(scores))
  expect_snapshot(summary(scores))
})

test_that("print says so when a method could evaluate nobody", {
  out <- suppressWarnings(cier_score(sc_matrix(), methods = "cier_psychsyn"))
  expect_snapshot(print(out))
})

test_that("print and summary render a scale record per method, not per column", {
  # Eight scales x three methods is twenty-four columns and most of them abstain, so the
  # locked output is the one designed for that: a scale count per method, the causes
  # collapsed to (method, cause), and Mahalanobis's ceiling beside every column it made.
  scores <- quiet_score(sc_wide(n = 40L), sc_wide_items(), by = "scale",
                        methods = c("cier_irv", "cier_ht", "cier_mahalanobis"))
  expect_snapshot(print(scores))
  expect_snapshot(summary(scores))
})

# ---- withdrawals that are properties of the instrument -----------------------

test_that("an undeclared item polarity withdraws the four keying indices, never aborts", {
  # `reverse_keyed = NA` is how an instrument with no authoritative key declares itself,
  # and the alternative -- calling every item forward-keyed -- writes a claim into the score
  # that nobody can stand behind. So the four indices that reflect reverse-keyed items
  # abstain with that as the reason, and the rest of the panel is scored as usual.
  items <- sc_items()
  items$reverse_keyed[[3L]] <- NA
  out <- quiet_score(sc_matrix(), items, seed = 1)
  keying <- c("cier_even_odd", "cier_personal_reliability", "cier_gnormed", "cier_ht")
  for (method in keying) {
    expect_true(all(is.na(out$value[, method])), info = method)
    expect_match(out$reason[[1L, method]], "item polarity not declared", info = method)
  }
  # Nothing else moved: the ten that do not key score exactly as they do on a full key.
  # Both calls are seeded, so the comparison holds when one of the ten later draws.
  full <- quiet_score(sc_matrix(), sc_items(), seed = 1)
  rest <- setdiff(colnames(out$value), keying)
  expect_identical(out$value[, rest], full$value[, rest])
})

test_that("the keyed and mixed-lattice withdrawals reach every layer alike", {
  items <- sc_items()
  items$reverse_keyed[[3L]] <- NA
  prepared <- cier_prepare(sc_matrix(), items)
  keying <- c("cier_even_odd", "cier_personal_reliability", "cier_gnormed", "cier_ht")
  rows <- prepared$indices[match(keying, prepared$indices$index), , drop = FALSE]
  expect_false(any(rows$computable))
  expect_identical(unique(rows$cause), "keying_unknown")
  # And the report does not offer a survey-level cut on a column nobody will score.
  expect_false(any(is.na(prepared$cells$scale) & prepared$cells$index %in% keying))
})

test_that("a scale unit re-decides an undeclared polarity instead of inheriting it", {
  # A key with a hole in one scale is still whole in the next, so the two scale-resolution
  # keying indices come back on the scales that carry no hole -- and the report says so with
  # the same cells the scorer fills.
  lengths <- c(a = 6L, b = 6L, c = 6L)
  x <- withr::with_seed(11L, matrix(sample.int(5L, 60L * 18L, TRUE), 60L, 18L))
  items <- data.frame(scale = rep(names(lengths), times = lengths),
                      reverse_keyed = rep(FALSE, 18L), max = 5L)
  items$reverse_keyed[[15L]] <- NA                       # inside scale c
  out <- quiet_score(x, items, by = "scale", methods = c("cier_gnormed", "cier_ht"))
  expect_false(anyNA(out$value[, "cier_gnormed@a"]))
  expect_false(anyNA(out$value[, "cier_gnormed@b"]))
  expect_true(all(is.na(out$value[, "cier_gnormed@c"])))
  expect_match(out$reason[[1L, "cier_ht@c"]], "item polarity not declared")
  expect_identical(out$recovered$n_scored, c(2L, 2L))
  cells <- cier_prepare(x, items)$cells
  expect_setequal(unique(cells$scale[cells$index == "cier_gnormed"]), c("a", "b"))
})

test_that("a mixed response lattice withdraws five indices at survey level only", {
  # Measured on the review's own shape: three six-item units at 5 / 5 / 9 options. The five
  # indices that pool raw values across items would each return a number here, and the
  # number is not the statistic they are registered as -- so no number is returned.
  lengths <- c(a = 6L, b = 6L, c = 6L)
  maxima <- rep(c(5L, 5L, 9L), times = lengths)
  x <- withr::with_seed(9L, vapply(maxima, function(m) sample.int(m, 80L, TRUE),
                                   integer(80L)))
  items <- data.frame(scale = rep(names(lengths), times = lengths),
                      reverse_keyed = FALSE, max = maxima)
  refusing <- c("cier_irv", "cier_even_odd", "cier_personal_reliability",
                "cier_person_total", "cier_gnormed")
  survey <- quiet_score(x, items, methods = refusing)
  for (method in refusing) {
    expect_true(all(is.na(survey$value[, method])), info = method)
    expect_match(survey$reason[[1L, method]], "mixed response-category counts",
                 info = method)
  }
  # Inside a common-width scale nothing is withdrawn: the two scale-resolution members
  # score every unit, and the survey-only pair is refused for its own reason, not this one.
  fine <- quiet_score(x, items, by = "scale",
                      methods = c("cier_irv", "cier_person_total", "cier_gnormed"))
  expect_false(anyNA(fine$value))
  expect_identical(nrow(fine$refusals), 0L)
})
