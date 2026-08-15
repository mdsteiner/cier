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
                   c("column", "method", "scale", "direction", "resolution"))
  expect_identical(out$methods$column, colnames(out$value))
  expect_true(all(is.na(out$methods$scale)))          # survey resolution throughout
  expect_identical(out$methods$direction, c("upper", "lower"))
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
                        resolution = "survey", stringsAsFactors = FALSE)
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
  expect_identical(names(df), c("respondent", "method", "scale", "value", "abstained",
                                "certified", "reason"))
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
