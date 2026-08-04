# Tests for cier_screen() -- the transparent flag-table combiner.
#
# An orchestrator, not a new statistic, so trust model is (1) INTERNAL PARITY:
# every index it runs is byte-identical to a direct call (no per-respondent value
# or flag altered), pinned expect_identical tol 0; and (2) the COMBINER (collapse
# correlated indices to one vote, count them, feed flag_agreement() right inputs),
# checked against the independent re-derivation in ref-screen-combiner.R. No
# cross-package partner: careless/psych/PerFit/mokken lack this combined screen.
#
# Headline contract the mutants target: even-odd + personal_reliability are ONE
# construct (shared method-spec `vote_group` = "consistency"), and longstring + irv
# likewise ("straightlining"), so each pair collapses to a single vote -- flagged-by-both
# counts once, an abstaining (NA) member adds FALSE, and agreement runs on the collapsed
# votes, not the raw per-index flags. The grouping is overridable per call
# (`vote_group = `), so the collapse must read the resolved map, never the registry.

source(test_path("..", "reference", "ref-screen-combiner.R"))

# A reproducible 1..5 Likert matrix (spans the scale so the person-fit backends
# can zero-base it).
screen_matrix <- function(n = 80L, p = 20L, seed = 1L) {
  withr::with_seed(seed, {
    m <- matrix(sample.int(5L, n * p, replace = TRUE), nrow = n, ncol = p)
  })
  storage.mode(m) <- "double"
  m
}

# Item metadata serving all four metadata indices: >= 2 scales + a reverse_keyed
# column (even-odd, PR) + a homogeneous max column (1-based; Gnormed, Ht).
# 4 scales x 5 items = 20 columns, alternating keys.
screen_items <- function(n_scales = 4L, per_scale = 5L, max = 5L,
                         reverse = NULL) {
  scale <- rep(paste0("s", seq_len(n_scales)), each = per_scale)
  if (is.null(reverse)) {
    reverse <- rep(c(FALSE, TRUE), length.out = length(scale))
  }
  data.frame(scale = scale, reverse_keyed = reverse, max = max,
             stringsAsFactors = FALSE)
}

# The six matrix-only and eight non-backend indices, in method-spec order (the
# order cier_screen() must emit).
matrix_methods <- function() {
  c("cier_longstring", "cier_irv", "cier_psychsyn", "cier_psychant",
    "cier_mahalanobis", "cier_person_total")
}
base_methods <- function() {
  c("cier_longstring", "cier_irv", "cier_even_odd",
    "cier_personal_reliability", "cier_psychsyn", "cier_psychant",
    "cier_mahalanobis", "cier_person_total")
}

# The three standalone payloads, aligned to an n-row response matrix: total times, page
# times over a `pages` item split (default two ten-item pages, covering a 20-column
# matrix), and two five-point attention checks. Deterministic, so a payload member
# inside the screen is comparable to a direct call.
screen_payloads <- function(n = 60L, pages = c(10L, 10L), seed = 12L) {
  np <- length(pages)
  withr::with_seed(seed, {
    list(seconds = stats::runif(n, 60, 600),
         page_seconds = matrix(stats::runif(np * n, 15, 120), nrow = n),
         items_per_page = pages,
         checks = matrix(sample.int(5L, 2L * n, replace = TRUE), nrow = n),
         pass = list(1:4, 1:4))
  })
}

q <- function(expr) suppressWarnings(expr)

# A clean fixture with enough scales that even-odd does not clump on the
# across-scale correlation: 10 scales x 3 items, 300 respondents.
clean_matrix <- function() screen_matrix(300L, 30L, 2024L)
clean_items <- function() screen_items(n_scales = 10L, per_scale = 3L)

# ---- Schema -----------------------------------------------------------------

test_that("cier_screen returns a cier_screen object with the pinned schema", {
  sc <- q(cier_screen(screen_matrix()))
  expect_s3_class(sc, "cier_screen")
  expect_type(sc, "list")
  expect_identical(
    names(sc),
    c("indices", "flags", "status", "vote_group", "votes", "evidence",
      "agreement", "skipped", "notes", "unresolved", "rule", "k", "methods",
      "n_respondents", "design")
  )
  # The design is the audit this screen was run against, with the cells that needed the
  # scores decided -- so a reader never has to reconcile two accounts of what could run.
  expect_s3_class(sc$design, "cier_design")
  expect_false(anyNA(sc$design$indices$n_scored[sc$design$indices$index %in% sc$methods]))
  expect_s3_class(sc$evidence, "data.frame")
  expect_identical(names(sc$evidence),
                   c("respondent", "n_eligible", "n_flagging", "n_abstained",
                     "status"))
  expect_identical(nrow(sc$evidence), 80L)
  expect_type(sc$evidence$n_eligible, "integer")
  expect_true(all(sc$evidence$status %in% cier_evidence_statuses()))
  # $status mirrors $flags cell for cell, in the same column order.
  expect_s3_class(sc$status, "data.frame")
  expect_identical(names(sc$status), names(sc$flags))
  expect_identical(nrow(sc$status), nrow(sc$flags))
  expect_true(all(as.matrix(sc$status) %in% cier_index_statuses()))
  expect_identical(sc$rule, "any")
  expect_identical(sc$k, 1L)
  expect_s3_class(sc$notes, "data.frame")
  expect_identical(names(sc$notes), c("method", "note"))
  expect_s3_class(sc$unresolved, "data.frame")
  expect_identical(names(sc$unresolved),
                   c("method", "reason", "n_used", "n_required"))
  # Double, not integer: a percentile n_required is ceiling(1 / share), which leaves the
  # integer range for a tiny share.
  expect_type(sc$unresolved$n_used, "double")
  expect_type(sc$unresolved$n_required, "double")
  expect_identical(sc$n_respondents, 80L)
  expect_s3_class(sc$flags, "data.frame")
  expect_s3_class(sc$votes, "data.frame")
  expect_s3_class(sc$skipped, "data.frame")
  expect_identical(names(sc$skipped), c("method", "reason"))
  # Every flag column is logical (NA allowed); every vote column is logical with
  # no NA (abstain collapsed to FALSE).
  expect_true(all(vapply(sc$flags, is.logical, logical(1L))))
  expect_true(all(vapply(sc$votes, is.logical, logical(1L))))
  expect_false(anyNA(as.matrix(sc$votes)))
})

test_that("as.data.frame.cier_screen returns a tidy long table", {
  x <- screen_matrix(40L, 20L, 2L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, methods = base_methods(),
                      control = list(cier_personal_reliability = list(seed = 1))))
  df <- as.data.frame(sc)
  expect_s3_class(df, "data.frame")
  expect_identical(names(df),
                   c("respondent", "method", "value", "flagged", "boundary",
                     "vote_group"))
  expect_identical(nrow(df), length(sc$indices) * 40L)
  expect_setequal(unique(df$method), names(sc$indices))
  # Cell content must match the source index object and the method-spec vote_group
  # (a wrong-index value or mis-labelled construct survives a names-only check).
  irv_rows <- df[df$method == "cier_irv", ]
  expect_identical(irv_rows$value, sc$indices$cier_irv$value)
  expect_identical(irv_rows$flagged, sc$indices$cier_irv$flagged)
  expect_identical(irv_rows$boundary, index_boundary(sc$indices$cier_irv))
  expect_true(all(irv_rows$vote_group == "straightlining"))
  expect_true(all(df$vote_group[df$method == "cier_even_odd"] == "consistency"))
  expect_true(all(df$vote_group[df$method == "cier_personal_reliability"] ==
                    "consistency"))
})

# ---- Orchestration parity (the oracle): screen == direct call, tol 0 --------

test_that("each matrix-only index in the screen is identical to a direct call", {
  x <- screen_matrix(80L, 20L, 1L)
  sc <- q(cier_screen(x))                       # items NULL -> the six matrix ones
  expect_identical(names(sc$indices), matrix_methods())
  for (m in matrix_methods()) {
    expect_identical(sc$indices[[m]], q(do.call(m, list(x))))
  }
})

test_that("metadata indices in the screen are identical to direct calls (seeded)", {
  x <- screen_matrix(80L, 20L, 4L)
  it <- screen_items()
  sc <- q(cier_screen(x, it,
                      control = list(cier_personal_reliability = list(seed = 1))))
  expect_identical(sc$indices$cier_even_odd, q(cier_even_odd(x, it)))
  expect_identical(sc$indices$cier_personal_reliability,
                   q(cier_personal_reliability(x, it, seed = 1)))
})

test_that("backend indices in the screen are identical to direct calls (seeded)", {
  skip_if_not_installed("PerFit")
  x <- screen_matrix(80L, 20L, 6L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, control = list(cier_gnormed = list(seed = 1))))
  expect_identical(sc$indices$cier_gnormed, q(cier_gnormed(x, it, seed = 1)))
  expect_identical(sc$indices$cier_ht, q(cier_ht(x, it)))
})

# ---- Selectability (off-select weaker votes; isolate RPR) -------------------

test_that("methods = a single index runs only that index (one vote)", {
  x <- screen_matrix(60L, 20L, 3L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, methods = "cier_personal_reliability",
                      control = list(cier_personal_reliability = list(seed = 1))))
  expect_identical(names(sc$indices), "cier_personal_reliability")
  expect_identical(ncol(sc$votes), 1L)
  expect_identical(colnames(sc$votes), "consistency")
  expect_identical(sc$agreement$agreement$k, 1L)
})

test_that("a method subset runs only those, in method-spec order", {
  x <- screen_matrix(40L, 20L, 7L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_longstring")))
  expect_identical(names(sc$indices), c("cier_longstring", "cier_irv"))
  expect_identical(sort(sc$methods), c("cier_irv", "cier_longstring"))
})

test_that("the default selection runs the ten-index battery and nothing else", {
  skip_if_not_installed("PerFit")
  x <- screen_matrix(60L, 20L, 8L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, control = list(cier_gnormed = list(seed = 1))))
  expect_identical(length(sc$indices), 10L)
  expect_identical(names(sc$indices), cier_default_screen_methods())
  expect_identical(nrow(sc$skipped), 0L)
  # Ten indices, EIGHT votes: two constructs are shared (consistency, straightlining).
  expect_identical(ncol(sc$votes), 8L)
  expect_identical(colnames(sc$votes),
                   c("straightlining", "consistency", "cier_psychsyn",
                     "cier_psychant", "cier_mahalanobis", "cier_person_total",
                     "cier_gnormed", "cier_ht"))
  # The five opt-in members ship screen_default = FALSE. The sequence pair needs no
  # payload, so ONLY an explicit `methods` can pull it in -- a payload never can.
  optin <- c("cier_autocorrelation", "cier_lazr", "cier_total_time",
             "cier_page_time", "cier_attention")
  expect_false(any(optin %in% names(sc$indices)))
  expect_false(any(optin %in% sc$skipped$method))
})

test_that("an unknown method id is a typed input error", {
  expect_error(cier_screen(screen_matrix(), methods = "cier_nope"),
               class = "cier_error_input")
})

# ---- Skip-with-reason -------------------------------------------------------

test_that("items = NULL skips the four metadata indices with a reason", {
  x <- screen_matrix(60L, 20L, 9L)
  sc <- q(cier_screen(x))
  expect_identical(names(sc$indices), matrix_methods())
  expect_setequal(sc$skipped$method,
                  c("cier_even_odd", "cier_personal_reliability",
                    "cier_gnormed", "cier_ht"))
  expect_true(all(grepl("item", sc$skipped$reason)))
  # A skipped index never appears in the flag table or the votes.
  expect_false(any(c("cier_even_odd", "cier_gnormed") %in% colnames(sc$flags)))
})

test_that("no backend skip: Gnormed and Ht both run in pure R", {
  x <- screen_matrix(40L, 20L, 10L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, control = list(cier_gnormed = list(seed = 1))))
  # Both person-fit indices score in pure R now, so neither has a runtime backend
  # gate and neither is skipped.
  expect_false("cier_gnormed" %in% sc$skipped$method)
  expect_false("cier_ht" %in% sc$skipped$method)
  expect_true(all(c("cier_gnormed", "cier_ht") %in% names(sc$indices)))
  expect_true(any(is.finite(sc$indices$cier_gnormed$value)))
  expect_true(any(is.finite(sc$indices$cier_ht$value)))
  # even-odd / PR need no backend, so they still run when items are present.
  expect_false(any(c("cier_even_odd", "cier_personal_reliability")
                   %in% sc$skipped$method))
  expect_true(all(c("cier_even_odd", "cier_personal_reliability")
                  %in% names(sc$indices)))
})

test_that("a wide (11-point) scale now scores Ht in the screen (ceiling lifted)", {
  # Ht previously raised cier_error_backend_limit above 10 categories and the screen
  # recorded it skipped. The in-package closed form has no ceiling: valid 11-point
  # data now SCORES Ht in the battery -- no skip. (The skip-instead-of-crash path for
  # a genuine backend limit is still covered by the Gnormed tests below.)
  x <- withr::with_seed(31L, {
    m <- matrix(sample.int(11L, 40L * 8L, replace = TRUE), nrow = 40L)
  })
  x[1L, 1L] <- 1   # both extremes present: the global range spans 1..11
  x[2L, 1L] <- 11
  storage.mode(x) <- "double"
  it <- data.frame(scale = rep(c("s1", "s2"), each = 4L),
                   reverse_keyed = FALSE, max = 11L,
                   stringsAsFactors = FALSE)
  sc <- q(cier_screen(x, it,
                      methods = c("cier_longstring", "cier_irv", "cier_ht")))
  expect_identical(names(sc$indices), c("cier_longstring", "cier_irv", "cier_ht"))
  expect_identical(nrow(sc$skipped), 0L)
  expect_true("cier_ht" %in% colnames(sc$flags))
  expect_true(any(is.finite(sc$indices$cier_ht$value)))
  # A malformed items frame is NOT scored away: it still propagates as an error.
  bad_items <- data.frame(scale = "s1", stringsAsFactors = FALSE)
  expect_error(cier_screen(x, bad_items, methods = "cier_ht"),
               class = "cier_error_input")
})

test_that("items = NULL gives the structural skip reason", {
  sc <- q(cier_screen(screen_matrix(20L, 20L, 11L)))
  expect_match(sc$skipped$reason[sc$skipped$method == "cier_gnormed"], "item")
  expect_match(sc$skipped$reason[sc$skipped$method == "cier_ht"], "item")
  # The four metadata indices skip; the six matrix indices still run.
  expect_setequal(sc$skipped$method,
                  c("cier_even_odd", "cier_personal_reliability",
                    "cier_gnormed", "cier_ht"))
  expect_identical(names(sc$indices), matrix_methods())
})

# ---- Payload-gated and opt-in members (timing, direct, sequence) ------------
#
# The battery a caller gets unasked is fixed at ten. The five other indices join it two
# ways and two ways only: a timing / attention payload pulls its own index in, and
# `methods` names the two sequence indices, which need no payload and so cannot signal
# intent any other way. Once in, a member is ordinary -- same $indices / $flags /
# $votes / $agreement / print / control path as the ten, checked here against a direct
# call rather than against a parallel code path.

test_that("supplying the payloads adds their indices as full members", {
  skip_if_not_installed("PerFit")
  x <- screen_matrix(60L, 20L, 21L)
  it <- screen_items()
  pl <- screen_payloads(60L)
  sc <- q(cier_screen(x, it, control = list(cier_gnormed = list(seed = 1)),
                      seconds = pl$seconds, page_seconds = pl$page_seconds,
                      items_per_page = pl$items_per_page,
                      checks = pl$checks, pass = pl$pass))
  expect_identical(length(sc$indices), 13L)
  added <- c("cier_total_time", "cier_page_time", "cier_attention")
  expect_true(all(added %in% names(sc$indices)))
  expect_identical(nrow(sc$skipped), 0L)
  # Ordinary members: flag table, collapsed votes, tidy frame and the agreement all
  # carry them (the timing pair as one vote).
  expect_true(all(added %in% colnames(sc$flags)))
  expect_true(all(c("timing", "cier_attention") %in% colnames(sc$votes)))
  expect_true(all(added %in% as.data.frame(sc)$method))
  expect_true(all(c("timing", "cier_attention") %in% sc$agreement$per_vote$vote))
  # The sequence indices need no payload, so they stayed out.
  expect_false(any(c("cier_autocorrelation", "cier_lazr") %in% names(sc$indices)))
})

test_that("each payload member is identical to a direct call", {
  x <- screen_matrix(60L, 20L, 22L)
  pl <- screen_payloads(60L)
  sc <- q(cier_screen(x, methods = c("cier_total_time", "cier_page_time",
                                     "cier_attention", "cier_autocorrelation",
                                     "cier_lazr"),
                      seconds = pl$seconds, page_seconds = pl$page_seconds,
                      items_per_page = pl$items_per_page,
                      checks = pl$checks, pass = pl$pass))
  expect_identical(sc$indices$cier_total_time, q(cier_total_time(pl$seconds)))
  expect_identical(sc$indices$cier_page_time,
                   q(cier_page_time(pl$page_seconds, pl$items_per_page)))
  expect_identical(sc$indices$cier_attention, q(cier_attention(pl$checks, pl$pass)))
  expect_identical(sc$indices$cier_autocorrelation, q(cier_autocorrelation(x)))
  expect_identical(sc$indices$cier_lazr, q(cier_lazr(x)))
})

test_that("one payload adds one index; the others stay out", {
  x <- screen_matrix(60L, 20L, 23L)
  pl <- screen_payloads(60L)
  sc <- q(cier_screen(x, seconds = pl$seconds))
  expect_true("cier_total_time" %in% names(sc$indices))
  expect_false(any(c("cier_page_time", "cier_attention") %in% names(sc$indices)))
  # Not selected at all, so not a skip either -- absent, not attempted.
  expect_false(any(c("cier_page_time", "cier_attention") %in% sc$skipped$method))
})

test_that("the sequence indices run only when `methods` names them", {
  x <- screen_matrix(60L, 20L, 24L)
  # They used to abort as "standalone"; naming them now runs them.
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_lazr")))
  expect_identical(names(sc$indices), c("cier_irv", "cier_lazr"))
  # One construct: irv and lazr collapse into the single straightlining vote.
  expect_identical(colnames(sc$votes), "straightlining")
})

test_that("a requested member without its payload is skipped with a reason", {
  x <- screen_matrix(40L, 20L, 25L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_total_time",
                                     "cier_page_time", "cier_attention")))
  expect_identical(names(sc$indices), "cier_irv")
  # Structure is pinned; the prose is not (the print snapshot owns the wording). Each
  # reason must still name the payload argument the caller has to supply, so a generic
  # "not run" would not pass.
  expect_identical(sc$skipped$method,
                   c("cier_total_time", "cier_page_time", "cier_attention"))
  expect_true(all(mapply(grepl, c("seconds", "page_seconds", "checks"),
                         sc$skipped$reason, MoreArgs = list(fixed = TRUE))))
})

test_that("the opt-in members honour their registry vote groups", {
  x <- screen_matrix(60L, 20L, 26L)
  pl <- screen_payloads(60L)
  sc <- q(cier_screen(x, methods = c("cier_longstring", "cier_irv",
                                     "cier_autocorrelation", "cier_lazr",
                                     "cier_total_time", "cier_page_time",
                                     "cier_attention"),
                      seconds = pl$seconds, page_seconds = pl$page_seconds,
                      items_per_page = pl$items_per_page,
                      checks = pl$checks, pass = pl$pass))
  # Seven indices, THREE votes: the four repetition measures are one construct, the
  # two timing measures another, and the attention check votes alone.
  expect_identical(ncol(sc$votes), 3L)
  expect_identical(colnames(sc$votes),
                   c("straightlining", "timing", "cier_attention"))
  expect_identical(
    unname(sc$vote_group[c("cier_autocorrelation", "cier_lazr",
                           "cier_total_time", "cier_page_time")]),
    c("straightlining", "straightlining", "timing", "timing")
  )
  # The fused votes are the members' OR, so a member's own flags never double-count.
  expect_identical(sc$votes$timing,
                   sc$flags$cier_total_time | sc$flags$cier_page_time)
})

test_that("a payload with the wrong respondent count is a typed input error", {
  x <- screen_matrix(40L, 20L, 27L)
  pl <- screen_payloads(40L)
  expect_error(cier_screen(x, seconds = pl$seconds[1:39]),
               class = "cier_error_input")
  expect_error(cier_screen(x, page_seconds = pl$page_seconds[1:39, , drop = FALSE],
                           items_per_page = pl$items_per_page),
               class = "cier_error_input")
  expect_error(cier_screen(x, checks = pl$checks[1:39, , drop = FALSE],
                           pass = pl$pass),
               class = "cier_error_input")
})

test_that("half a payload pair is a typed input error, not a silent skip", {
  x <- screen_matrix(40L, 20L, 28L)
  pl <- screen_payloads(40L)
  expect_error(cier_screen(x, page_seconds = pl$page_seconds),
               class = "cier_error_input")
  expect_error(cier_screen(x, items_per_page = pl$items_per_page),
               class = "cier_error_input")
  expect_error(cier_screen(x, checks = pl$checks), class = "cier_error_input")
  expect_error(cier_screen(x, pass = pl$pass), class = "cier_error_input")
})

test_that("control reaches a payload member and rejects its unknown arguments", {
  x <- screen_matrix(60L, 20L, 29L)
  pl <- screen_payloads(60L)
  sc <- q(cier_screen(x, seconds = pl$seconds,
                      control = list(cier_total_time = list(frac_median = 0.5))))
  expect_identical(sc$indices$cier_total_time,
                   q(cier_total_time(pl$seconds, frac_median = 0.5)))
  # `seconds` is the screen's to supply, so naming it in control is a typo, not an
  # override.
  expect_error(
    cier_screen(x, seconds = pl$seconds,
                control = list(cier_total_time = list(seconds = pl$seconds))),
    class = "cier_error_input"
  )
})

test_that("a battery-wide share reaches cier_total_time but yields to a rival knob", {
  x <- screen_matrix(60L, 20L, 30L)
  pl <- screen_payloads(60L)
  sc <- q(cier_screen(x, methods = "cier_total_time", share = 0.2,
                      seconds = pl$seconds))
  expect_identical(sc$indices$cier_total_time,
                   q(cier_total_time(pl$seconds, share = 0.2)))
  # frac_median sets the cutoff another way; splicing share alongside it would trip the
  # wrapper's mutually-exclusive guard instead of honouring the override.
  sc2 <- q(cier_screen(x, methods = "cier_total_time", share = 0.2,
                       seconds = pl$seconds,
                       control = list(cier_total_time = list(frac_median = 0.5))))
  expect_identical(sc2$indices$cier_total_time,
                   q(cier_total_time(pl$seconds, frac_median = 0.5)))
  # Same for the chord knee -- the third rival knob.
  sc3 <- q(cier_screen(x, methods = "cier_lazr", share = 0.2,
                       control = list(cier_lazr = list(cutoff_method = "chord"))))
  expect_identical(sc3$indices$cier_lazr, q(cier_lazr(x, cutoff_method = "chord")))
  # `cutoff_method = "percentile"` sets no cutoff, so it must NOT block the forward.
  sc4 <- q(cier_screen(x, methods = "cier_lazr", share = 0.2,
                       control = list(cier_lazr = list(cutoff_method = "percentile"))))
  expect_identical(sc4$indices$cier_lazr, q(cier_lazr(x, share = 0.2)))
})

# ---- Redundancy collapse (the headline; enforced + tested) ------------------

test_that("collapse_votes ORs members, maps NA -> FALSE, never double-counts", {
  flags <- data.frame(
    cier_even_odd             = c(TRUE,  FALSE, NA,    FALSE),
    cier_personal_reliability = c(FALSE, TRUE,  NA,    FALSE),
    cier_irv                  = c(FALSE, FALSE, TRUE,  NA),
    stringsAsFactors = FALSE
  )
  map <- c(cier_even_odd = "consistency",
           cier_personal_reliability = "consistency",
           cier_irv = "cier_irv")
  v <- collapse_votes(flags, map)
  # Two votes: the fused consistency construct and the standalone irv.
  expect_identical(colnames(v), c("consistency", "cier_irv"))
  # OR across members; an NA member contributes FALSE (rows 3-4 not flagged).
  expect_identical(v$consistency, c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(v$cier_irv, c(FALSE, FALSE, TRUE, FALSE))
  expect_false(anyNA(as.matrix(v)))
})

test_that("collapse_eligible is the twin of collapse_votes: a flag, not a TRUE flag", {
  flags <- data.frame(
    cier_even_odd             = c(TRUE,  FALSE, NA,    FALSE),
    cier_personal_reliability = c(FALSE, TRUE,  NA,    NA),
    cier_irv                  = c(FALSE, FALSE, TRUE,  NA),
    stringsAsFactors = FALSE
  )
  map <- c(cier_even_odd = "consistency",
           cier_personal_reliability = "consistency",
           cier_irv = "cier_irv")
  e <- collapse_eligible(flags, map)
  expect_identical(colnames(e), colnames(collapse_votes(flags, map)))
  # Row 3 is the case the vote table cannot express: both consistency members abstained,
  # so the group voted FALSE -- but it never ran, which is what this table says.
  expect_identical(e$consistency, c(TRUE, TRUE, FALSE, TRUE))
  expect_identical(e$cier_irv, c(TRUE, TRUE, TRUE, FALSE))
  # A vote that fires is by construction an eligible one (the invariant the k rule rests
  # on: n_flagging <= n_eligible, so `k` can never change who is flagged).
  expect_true(all(as.matrix(collapse_votes(flags, map)) <= as.matrix(e)))
})

test_that("a respondent flagged by BOTH consistency members counts once", {
  flags <- data.frame(cier_even_odd = TRUE, cier_personal_reliability = TRUE)
  map <- c(cier_even_odd = "consistency",
           cier_personal_reliability = "consistency")
  expect_identical(ref_screen_n_flags(collapse_votes(flags, map)), 1L)
})

test_that("vote columns stay in method-spec order regardless of the methods= order", {
  # collapse_votes derives group order from the flag columns (ran-methods order);
  # that equals method-spec order only because screen_resolve_methods re-imposes it
  # upstream. Pin the end-to-end property directly so a future refactor honouring
  # the user's methods= order cannot silently reorder the vote columns (the oracle
  # mirrors the same first-appearance rule and would move in lock-step, not catch).
  x <- screen_matrix(40L, 20L, 12L)
  sc <- q(cier_screen(x, methods = c("cier_person_total", "cier_irv",
                                     "cier_longstring")))
  expect_identical(names(sc$indices),
                   c("cier_longstring", "cier_irv", "cier_person_total"))
  expect_identical(colnames(sc$votes),
                   c("straightlining", "cier_person_total"))
})

test_that("end-to-end, the screen collapses longstring + irv to ONE vote", {
  # The S3 merge: the two range-compression indices flag near-identical people
  # (phi = 0.89 on bfi_careless), so counting them as two votes double-weights one
  # construct -- any straightliner would reach min_votes = 2 on this pair alone.
  x <- screen_matrix(80L, 20L, 12L)
  sc <- q(cier_screen(x, methods = c("cier_longstring", "cier_irv")))
  expect_identical(ncol(sc$votes), 1L)                # not two
  expect_identical(colnames(sc$votes), "straightlining")
  long <- q(cier_longstring(x))$flagged
  irv <- q(cier_irv(x))$flagged
  long[is.na(long)] <- FALSE
  irv[is.na(irv)] <- FALSE
  expect_identical(sc$votes$straightlining, long | irv)
  expect_gt(sum(sc$votes$straightlining), 0L)   # the OR is not vacuously all-FALSE
})

test_that("end-to-end, the screen collapses even-odd + PR to ONE vote", {
  x <- screen_matrix(80L, 20L, 12L)
  it <- screen_items()
  sc <- q(cier_screen(x, it,
                      methods = c("cier_even_odd", "cier_personal_reliability"),
                      control = list(cier_personal_reliability = list(seed = 1))))
  expect_identical(ncol(sc$votes), 1L)              # not two
  eo <- q(cier_even_odd(x, it))$flagged
  pr <- q(cier_personal_reliability(x, it, seed = 1))$flagged
  eo[is.na(eo)] <- FALSE
  pr[is.na(pr)] <- FALSE
  expect_identical(sc$votes$consistency, eo | pr)   # OR, NA -> FALSE
})

test_that("the construct count collapses the pair: votes count < raw flag count", {
  # Force BOTH consistency members to flag every scored respondent (cutoff = -1,
  # the minimum even-odd / PR value, flags the whole upper tail). A respondent then
  # carries TWO raw flags but ONE construct vote -- pinning the count to collapsed
  # votes, never rowSums(flags). A raw-count mutant gives 2 where it is 1.
  x <- screen_matrix(80L, 20L, 23L)
  it <- screen_items()
  sc <- q(cier_screen(
    x, it, methods = c("cier_even_odd", "cier_personal_reliability"),
    control = list(cier_even_odd = list(cutoff = -1),
                   cier_personal_reliability = list(cutoff = -1, seed = 1))
  ))
  fl <- as.matrix(sc$flags)
  fl[is.na(fl)] <- FALSE
  raw_count <- rowSums(fl)                          # up to 2 per respondent
  votes_count <- rowSums(sc$votes)                  # collapsed: at most 1 here
  both <- !is.na(sc$indices$cier_even_odd$value) &
    !is.na(sc$indices$cier_personal_reliability$value)
  expect_gt(sum(both), 0L)
  expect_true(all(votes_count[both] == 1L))         # one construct, not two
  expect_true(all(raw_count[both] == 2L))           # two raw flags
  expect_true(all(votes_count <= raw_count))        # collapse never inflates
})

# ---- Evidence denominators and the k_of_eligible rule -----------------------

test_that("the evidence denominators match the independent re-derivation", {
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, seed = 1))
  ref <- ref_screen_evidence(sc$flags, sc$vote_group, k = 1L)
  expect_identical(sc$evidence, ref)
  # The identity that makes the table readable at all.
  expect_true(all(sc$evidence$n_eligible + sc$evidence$n_abstained ==
                    ncol(sc$votes)))
  expect_identical(sc$evidence$n_flagging, ref_screen_n_flags(sc$votes))
  # Non-vacuous: this fixture really does have votes that could not fire for everyone
  # (the pair indices resolve no cutoff on it), and really does flag people.
  expect_gt(max(sc$evidence$n_abstained), 0L)
  expect_gt(sum(sc$evidence$status == "flagged"), 0L)
})

test_that("k_of_eligible refuses to clear a respondent it could not evaluate", {
  # A respondent seen by ONE vote: k = 2 cannot be applied to them, so they are neither
  # flagged nor cleared. Under "any" the same respondent is cleared -- the rule needed
  # one vote and got it. That difference is the whole point of the argument.
  flags <- data.frame(cier_irv = c(TRUE, FALSE, FALSE, NA),
                      cier_person_total = c(TRUE, FALSE, NA, NA),
                      stringsAsFactors = FALSE)
  map <- c(cier_irv = "cier_irv", cier_person_total = "cier_person_total")
  votes <- collapse_votes(flags, map)
  eligible <- collapse_eligible(flags, map)
  any_rule <- screen_evidence(votes, eligible, 1L)
  k2 <- screen_evidence(votes, eligible, 2L)
  expect_identical(any_rule$status,
                   c("flagged", "cleared", "cleared", "partial_evidence"))
  expect_identical(k2$status,
                   c("flagged", "cleared", "partial_evidence",
                     "partial_evidence"))
  # Row 3 is the headline: one eligible vote that did not fire. "any" calls it cleared
  # (one vote was asked for and one answered), k = 2 calls it not evaluable. Neither ever
  # calls it flagged. Row 2 -- both votes eligible, neither firing -- is cleared under
  # both, so k_of_eligible is not just relabelling everything it did not flag.
  expect_identical(k2$n_eligible[[3L]], 1L)
  expect_identical(k2$n_flagging[[3L]], 0L)
  expect_identical(k2$n_eligible[[2L]], 2L)
})

test_that("the rule changes what is cleared, never who is flagged", {
  x <- clean_matrix()
  it <- clean_items()
  sc_any <- q(cier_screen(x, it, seed = 1))
  sc_k <- q(cier_screen(x, it, seed = 1, rule = "k_of_eligible", k = 2))
  # Same battery, same flags, same votes -- only the verdict column moves.
  expect_identical(sc_k$flags, sc_any$flags)
  expect_identical(sc_k$votes, sc_any$votes)
  expect_identical(sc_k$status, sc_any$status)
  expect_identical(sc_k$evidence$n_eligible, sc_any$evidence$n_eligible)
  # n_flagging >= k implies n_eligible >= k, so the rule's flagged set is exactly the
  # min_votes = k set. A `k` that gated the flag as well would break this.
  expect_identical(which(sc_k$evidence$status == "flagged"),
                   cier_flagged_cases(sc_k, min_votes = 2L))
  expect_identical(which(sc_any$evidence$status == "flagged"),
                   cier_flagged_cases(sc_any, min_votes = 1L))
  # And it really is a stricter verdict, not a relabelling no-op.
  expect_lt(sum(sc_k$evidence$status == "flagged"),
            sum(sc_any$evidence$status == "flagged"))
})

test_that("k defaults to 2 and is a typed error under rule = 'any'", {
  x <- screen_matrix(60L, 20L, 5L)
  expect_identical(q(cier_screen(x, rule = "k_of_eligible"))$k, 2L)
  expect_identical(q(cier_screen(x, rule = "k_of_eligible", k = 3))$k, 3L)
  expect_identical(q(cier_screen(x))$rule, "any")
  # A `k` under "any" would be silently ignored; the package makes it an error.
  err <- expect_error(cier_screen(x, rule = "any", k = 2),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "k")
  expect_error(cier_screen(x, rule = "k_of_eligible", k = 0),
               class = "cier_error_input")
  expect_error(cier_screen(x, rule = "k_of_eligible", k = 1.5),
               class = "cier_error_input")
  expect_error(cier_screen(x, rule = "majority"), class = "cier_error_input")
})

test_that("a screen nobody could be evaluated by warns rather than reporting zero", {
  # Every selected index resolves no cutoff, so no vote is eligible for anyone. An empty
  # flagged set here is absent evidence, and silence would let it read as a clean sample.
  x <- screen_matrix(60L, 20L, 5L)
  w <- expect_warning(cier_screen(x, methods = "cier_psychsyn"),
                      class = "cier_warning_no_evidence")
  sc <- suppressWarnings(cier_screen(x, methods = "cier_psychsyn"))
  expect_true(all(sc$evidence$status == "partial_evidence"))
  expect_true(all(sc$evidence$n_eligible == 0L))
  expect_identical(cier_flagged_cases(sc, min_votes = 1L), integer(0L))
  expect_identical(cier_condition_data(w)$k, 1L)
  # Not fired on a screen that did evaluate people.
  expect_no_condition(q(cier_screen(x, methods = c("cier_irv", "cier_longstring"))),
                      class = "cier_warning_no_evidence")
})

test_that("print reports the evidence denominators", {
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, seed = 1, rule = "k_of_eligible", k = 2))
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    txt <- paste(capture.output(print(sc)), collapse = " ")
  })
  expect_match(txt, "Evidence per respondent:", fixed = TRUE)
  expect_match(txt, "Rule: k_of_eligible -- flagged at >= 2 of the votes", fixed = TRUE)
  expect_match(txt, "Votes able to evaluate:", fixed = TRUE)
  expect_match(txt, "partial evidence (not evaluable)", fixed = TRUE)
})

# ---- User-settable vote grouping --------------------------------------------

test_that("a vote_group map overrides the registry grouping", {
  # A researcher who judges the two person-fit statistics to be one construct can say
  # so; the collapse must read the resolved map, not the registry.
  x <- screen_matrix(60L, 20L, 51L)
  vg <- c(cier_longstring = "cier_longstring", cier_irv = "cier_irv",
          cier_mahalanobis = "outlier", cier_person_total = "outlier")
  sc <- q(cier_screen(x, methods = names(vg), vote_group = vg))
  expect_identical(colnames(sc$votes),
                   c("cier_longstring", "cier_irv", "outlier"))
  # The map reaches $vote_group and the tidy frame, not only the collapse.
  expect_identical(unname(sc$vote_group[["cier_mahalanobis"]]), "outlier")
  df <- as.data.frame(sc)
  expect_true(all(df$vote_group[df$method == "cier_person_total"] == "outlier"))
  # The un-collapse is pinned by the colnames above (longstring and irv vote alone
  # despite the registry fusing them); this pins the other direction -- the map's new
  # `outlier` group really ORs its two members.
  mah <- q(cier_mahalanobis(x))$flagged
  pt <- q(cier_person_total(x))$flagged
  mah[is.na(mah)] <- FALSE
  pt[is.na(pt)] <- FALSE
  expect_identical(sc$votes$outlier, mah | pt)
})

test_that("print tags each index with its resolved vote group", {
  x <- screen_matrix(40L, 20L, 52L)
  vg <- c(cier_longstring = "pattern", cier_irv = "pattern")
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(q(print(cier_screen(x, methods = names(vg),
                                              vote_group = vg))))
  })
  tagged <- out[grepl("cier_longstring|cier_irv", out)]
  # Count first: a filtered grepl assertion passes vacuously on an empty selection
  # (all(logical(0)) is TRUE), so a print that dropped the index lines would sail past.
  expect_identical(length(tagged), 2L)
  expect_true(all(grepl("[pattern]", tagged, fixed = TRUE)))
  # A singleton group named after its own method carries no tag (no noise).
  solo <- withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    capture.output(q(print(cier_screen(x, methods = "cier_mahalanobis"))))
  })
  untagged <- solo[grepl("cier_mahalanobis", solo)]
  expect_identical(length(untagged), 1L)
  expect_false(any(grepl("[", untagged, fixed = TRUE)))
})

test_that("an invalid vote_group map is a typed input error", {
  x <- screen_matrix(30L, 20L, 53L)
  run <- function(vg) {
    cier_screen(x, methods = c("cier_irv", "cier_longstring"), vote_group = vg)
  }
  # A selected method left out of the map would silently vote alone.
  expect_error(run(c(cier_irv = "a")), class = "cier_error_input")
  # A typo'd method id must not be accepted as a new group member.
  expect_error(run(c(cier_irv = "a", cier_longstring = "a", cier_nope = "a")),
               class = "cier_error_input")
  expect_error(run(list(cier_irv = "a", cier_longstring = "a")),
               class = "cier_error_input")
  expect_error(run(c(cier_irv = NA_character_, cier_longstring = "a")),
               class = "cier_error_input")
  expect_error(run(c(cier_irv = "", cier_longstring = "a")),
               class = "cier_error_input")
  expect_error(run(c("a", "b")), class = "cier_error_input")
  # An entry for a registered method that is not running is harmless.
  expect_no_error(q(run(c(cier_irv = "a", cier_longstring = "a",
                          cier_gnormed = "b"))))
})

# ---- Agreement wiring (collapsed votes + correct null_rate) ------------------

test_that("agreement runs on the collapsed votes with the right null_rate", {
  skip_if_not_installed("PerFit")
  x <- screen_matrix(120L, 20L, 13L)
  it <- screen_items()
  ctrl <- list(cier_personal_reliability = list(seed = 1),
               cier_gnormed = list(seed = 1))
  sc <- q(cier_screen(x, it, control = ctrl))
  ran <- names(sc$indices)

  direct <- list(
    cier_longstring = q(cier_longstring(x)),
    cier_irv = q(cier_irv(x)),
    cier_even_odd = q(cier_even_odd(x, it)),
    cier_personal_reliability = q(cier_personal_reliability(x, it, seed = 1)),
    cier_psychsyn = q(cier_psychsyn(x)),
    cier_psychant = q(cier_psychant(x)),
    cier_mahalanobis = q(cier_mahalanobis(x)),
    cier_person_total = q(cier_person_total(x)),
    cier_gnormed = q(cier_gnormed(x, it, seed = 1)),
    cier_ht = q(cier_ht(x, it))
  )[ran]
  flags_direct <- as.data.frame(lapply(direct, function(o) o$flagged),
                                check.names = FALSE)
  specs <- cier_method_specs()
  vg <- stats::setNames(specs$vote_group[match(ran, specs$method)], ran)
  votes_ref <- ref_collapse_votes(flags_direct, vg)
  # Pin the production collapse against the independent oracle directly (not only
  # via the agreement statistic): the two must agree vote-for-vote and on vote-group
  # order. Compared value-wise (unname(as.matrix())) so the pin tracks the collapse
  # spec, not data.frame row-name attributes.
  expect_identical(unname(as.matrix(sc$votes)), unname(as.matrix(votes_ref)))
  expect_identical(colnames(sc$votes), colnames(votes_ref))
  null_ref <- vapply(colnames(votes_ref), function(g) {
    members <- ran[vg[ran] == g]
    if (length(members) == 1L) {
      cm <- specs$default_cutoff_method[specs$method == members]
      if (cm %in% c("chisq", "mc_null")) {
        return(specs$default_cutoff_value[specs$method == members])
      }
    }
    NA_real_
  }, numeric(1L))

  # A vote every one of whose members resolved no cutoff never had a chance to fire,
  # so the agreement drops it. Derive the live set from the DIRECT index objects
  # (is.na(cutoff)), never from the screen's own $unresolved record.
  dead_ref <- names(direct)[vapply(direct, function(o) is.na(o$cutoff), logical(1L))]
  live_ref <- colnames(votes_ref)[vapply(colnames(votes_ref), function(g) {
    !all(ran[vg[ran] == g] %in% dead_ref)
  }, logical(1L))]
  expect_equal(sc$agreement,
               flag_agreement(as.matrix(votes_ref[, live_ref, drop = FALSE]),
                              null_rate = unname(null_ref[live_ref])))
})

test_that("only the null-referenced votes are marked informative", {
  skip_if_not_installed("PerFit")
  x <- screen_matrix(120L, 20L, 14L)
  it <- screen_items()
  sc <- q(cier_screen(x, it,
                      control = list(cier_personal_reliability = list(seed = 1),
                                     cier_gnormed = list(seed = 1))))
  pv <- sc$agreement$per_vote
  info <- stats::setNames(pv$informative, pv$vote)
  null <- stats::setNames(pv$null, pv$vote)
  expect_true(info[["cier_mahalanobis"]])
  expect_equal(null[["cier_mahalanobis"]], 0.001)
  expect_true(info[["cier_gnormed"]])
  expect_equal(null[["cier_gnormed"]], 0.05)
  # The percentile votes (incl. the all-percentile consistency collapse) are
  # tautological (NA null, not informative).
  expect_false(info[["consistency"]])
  expect_true(is.na(null[["consistency"]]))
  expect_false(info[["straightlining"]])
})

test_that("a literal cutoff override unhooks a vote's calibrated null", {
  # A null-referenced vote (mahalanobis) flagged on a literal `cutoff` no longer
  # targets a nominal rate, so its calibrated null must read NA / not informative,
  # not the registry's 0.001 (a fiction against an absolute D²).
  x <- screen_matrix(60L, 20L, 26L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_mahalanobis"),
                      control = list(cier_mahalanobis = list(cutoff = 60))))
  pv <- sc$agreement$per_vote
  row <- pv[pv$vote == "cier_mahalanobis", ]
  expect_true(is.na(row$null))
  expect_false(row$informative)
  # The default (no override) path still carries the chisq nominal.
  sc2 <- q(cier_screen(x, methods = c("cier_irv", "cier_mahalanobis")))
  pv2 <- sc2$agreement$per_vote
  expect_equal(pv2$null[pv2$vote == "cier_mahalanobis"], 0.001)
})

test_that("a method = 'mc_null' control override hooks cier_ht's calibrated null", {
  # WI-3: cier_ht opted into the Monte-Carlo null via control runs a genuinely
  # calibrated null, so its vote must read the nominal / informative -- NOT the
  # registry-default percentile's tautological NA. The null rate keys off the
  # EFFECTIVE method (registry default OR a control `method` override); a regression
  # that keys off the static registry method ("percentile" for cier_ht) marks the
  # deliberately-calibrated vote as non-informative.
  x <- screen_matrix(120L, 20L, 14L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, methods = c("cier_irv", "cier_ht"),
                      control = list(cier_ht = list(method = "mc_null", seed = 1))))
  row <- sc$agreement$per_vote[sc$agreement$per_vote$vote == "cier_ht", ]
  expect_true(row$informative)
  expect_equal(row$null, 0.05)               # the registry-default nominal
  # A non-default share on the override is honoured (not the registry 0.05).
  sc2 <- q(cier_screen(x, it, methods = c("cier_irv", "cier_ht"),
                       control = list(cier_ht = list(method = "mc_null",
                                                     share = 0.10, seed = 1))))
  pv2 <- sc2$agreement$per_vote
  expect_equal(pv2$null[pv2$vote == "cier_ht"], 0.10)
  # The default (no override) path stays the tautological percentile vote.
  sc3 <- q(cier_screen(x, it, methods = c("cier_irv", "cier_ht")))
  pv3 <- sc3$agreement$per_vote
  expect_true(is.na(pv3$null[pv3$vote == "cier_ht"]))
  expect_false(pv3$informative[pv3$vote == "cier_ht"])
})

# ---- Bad metadata propagates (it is NOT a structural skip) -------------------

test_that("malformed items for a selected metadata index propagate the error", {
  x <- screen_matrix(40L, 20L, 15L)
  # Only one scale -> even-odd's typed input error must surface, not a skip.
  one_scale <- data.frame(scale = rep("A", 20L), reverse_keyed = FALSE,
                          max = 5L)
  expect_error(cier_screen(x, one_scale, methods = "cier_even_odd"),
               class = "cier_error_input")
})

test_that("a heterogeneous span skips Gnormed with a reason; the battery survives", {
  # Accurate metadata for mixed-format data (five- and four-option items together)
  # hits the single-Ncat contract -- a backend limit, not a malformed frame --
  # so the screen records Gnormed skipped (mirroring the unattained-extreme sibling)
  # instead of aborting the battery. The 5-point block alone would zero-base
  # 1..5 -> 0..4; the data stays valid for every other index.
  skip_if_not_installed("PerFit")
  x <- screen_matrix(40L, 20L, 16L)
  x[, 11:20] <- pmin(x[, 11:20], 4)      # items 11-20 genuinely four-option
  het <- data.frame(scale = rep(c("A", "B"), each = 10L), reverse_keyed = FALSE,
                    max = c(rep(5L, 10L), rep(4L, 10L)))
  sc <- q(cier_screen(x, het, methods = c("cier_irv", "cier_gnormed")))
  expect_identical(names(sc$indices), "cier_irv")
  expect_identical(sc$skipped$method, "cier_gnormed")
  expect_match(sc$skipped$reason, "Ncat", fixed = TRUE)
  expect_identical(colnames(sc$flags), "cier_irv")
  # A MALFORMED gnormed frame (NA max on an item) is not a backend limit: it must
  # still propagate, so the skip path cannot over-broadly catch every metadata error.
  bad <- het
  bad$max[1L] <- NA
  expect_error(cier_screen(x, bad, methods = "cier_gnormed"),
               class = "cier_error_input")
})

test_that("an unattained scale extreme skips Gnormed with a reason; the battery survives", {
  # A valid sample whose responses never reach a declared extreme category (1..4 on
  # a declared 1..5 scale -- nobody picked the top option) leaves PerFit's item-step
  # popularities undefined: otherwise-valid data the backend cannot score
  # (sample-dependent, like the heterogeneous-span case), NOT a
  # metadata defect -- so the screen records Gnormed skipped-with-reason and every
  # OTHER index still runs, not a plain input error aborting the battery.
  # Items are all FORWARD-keyed on purpose: a reverse-keyed item reflects
  # (min + max) - x, mapping 1..4 to 5..2 and reintroducing the top category,
  # masking the unattained extreme this test pins.
  skip_if_not_installed("PerFit")
  x <- withr::with_seed(40L, {
    matrix(sample.int(4L, 60L * 20L, replace = TRUE), nrow = 60L, ncol = 20L)
  })
  x[1L, 1L] <- 1                    # bottom category present...
  x[1L, 2L] <- 4                    # ...top declared option (5) never occurs
  storage.mode(x) <- "double"
  it <- screen_items(reverse = rep(FALSE, 20L))   # declared max = 5; forward only
  sc <- q(cier_screen(x, it,
                      control = list(cier_personal_reliability = list(seed = 1))))
  # Gnormed is the ONLY skip; the other nine indices ran.
  expect_identical(sc$skipped$method, "cier_gnormed")
  expect_match(sc$skipped$reason, "scale extremes", fixed = TRUE)
  expect_identical(length(sc$indices), 9L)
  expect_false("cier_gnormed" %in% names(sc$indices))
  expect_false("cier_gnormed" %in% colnames(sc$flags))
  # The catch path leaves the flag table intact: the nine survivors reach it and Ht
  # actually SCORED -- pins genuine survival, not a mere listing. Ht scores fine on
  # the 1..4 data.
  expect_identical(ncol(sc$flags), 9L)
  expect_true("cier_ht" %in% colnames(sc$flags))
  expect_true(any(is.finite(sc$indices$cier_ht$value)))
  # An OUT-OF-RANGE Gnormed input (a value above the declared max) is a data defect,
  # not a backend limit: it must still PROPAGATE, never be silently skipped.
  x_oor <- x
  x_oor[1L, 1L] <- 99               # forward column 1; exceeds declared max = 5
  expect_error(cier_screen(x_oor, it, methods = "cier_gnormed"),
               class = "cier_error_input")
})

# ---- Control forwarding ------------------------------------------------------

test_that("a control override is forwarded to the index verbatim", {
  x <- screen_matrix(60L, 20L, 17L)
  sc <- q(cier_screen(x, methods = "cier_irv",
                      control = list(cier_irv = list(share = 0.10))))
  expect_identical(sc$indices$cier_irv, q(cier_irv(x, share = 0.10)))
})

test_that("a control seed makes the screen reproducible", {
  x <- screen_matrix(60L, 20L, 18L)
  it <- screen_items()
  args <- list(x, it, methods = "cier_personal_reliability",
               control = list(cier_personal_reliability = list(seed = 1)))
  v1 <- q(do.call(cier_screen, args))$indices$cier_personal_reliability$value
  v2 <- q(do.call(cier_screen, args))$indices$cier_personal_reliability$value
  expect_identical(v1, v2)
})

test_that("a control naming a non-selected method is a typed input error", {
  x <- screen_matrix(40L, 20L, 19L)
  expect_error(
    cier_screen(x, methods = "cier_irv",
                control = list(cier_longstring = list(frac = 0.6))),
    class = "cier_error_input"
  )
  expect_error(q(cier_screen(x, control = list(cier_nope = list()))),
               class = "cier_error_input")
})

# ---- Sane rate on a clean fixture (DoD) -------------------------------------

test_that("a clean sample flags a modest, sane rate", {
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, methods = base_methods(),
                      control = list(cier_personal_reliability = list(seed = 1))))
  n <- nrow(x)
  # No index flags anywhere near a majority -- an inverted cutoff (flag the wrong
  # tail) would flag ~95%. (colSums, not colMeans: an all-NA abstaining column --
  # psychsyn/psychant find no pairs on random data -- must read as 0, not NaN.)
  n_flagged <- colSums(as.matrix(sc$flags), na.rm = TRUE)
  expect_true(all(n_flagged < 0.40 * n))
  # A clean majority is flagged by NO construct, and almost everyone by at most
  # one -- a screen that flagged everyone (or never collapsed) would fail both.
  nf <- rowSums(sc$votes)
  expect_gt(mean(nf == 0L), 0.50)
  expect_gt(mean(nf <= 1L), 0.90)
  # On independent (clean) data the observed >= 2-vote agreement sits at the
  # independence baseline -- no spurious agreement excess.
  ag <- sc$agreement$agreement
  expect_lt(ag$observed[[2L]], ag$expected[[2L]] + 0.05)
})

test_that("on real contaminated data the votes concentrate above the baseline", {
  # The complement of the clean-sample test above, on the bundled REAL data:
  # bfi_careless carries a genuine careless subgroup and its flags CLUSTER on the same
  # respondents -- the observed >= 2-vote share sits above the no-alignment baseline.
  # Pinned as a DESCRIPTIVE property only: the prevalence = 0 test below shows the same
  # inequality with zero careless respondents, which is why nothing marks it.
  nm <- names(bfi_careless)[1:44]
  items <- data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
                      reverse_keyed = grepl("_R$", nm), max = 5L)
  sc <- q(cier_screen(bfi_careless[, 1:44], items, methods = base_methods(),
                      control = list(cier_personal_reliability = list(seed = 1))))
  ag <- sc$agreement$agreement
  expect_gt(ag$observed[[2L]], ag$expected[[2L]])
  expect_true(all(colMeans(as.matrix(sc$votes)) < 0.5))
})

test_that("a 100%-attentive sample raises no excess marker at any k", {
  # S3's headline finding, pinned as a regression. On a cier_simulate() sample with NO
  # careless respondents the observed >= 2-vote share still exceeds the no-alignment
  # baseline -- percentile cutoffs pin every vote's rate at share of this sample, so the
  # only free quantity is the overlap, and correlated indices always overlap. A marker
  # gated on that gap would fire here, on data where there is nothing to detect.
  items <- data.frame(scale = rep(c("E", "A", "C"), each = 8L),
                      reverse_keyed = rep(c(FALSE, TRUE), times = 12L), max = 5L)
  sim <- cier_simulate(n = 800L, items = items, prevalence = 0, seed = 4242L)
  sc <- q(cier_screen(sim$responses, items,
                      control = list(cier_personal_reliability = list(seed = 1),
                                     cier_gnormed = list(seed = 1))))
  ag <- sc$agreement$agreement
  # The condition the old marker was gated on holds on this careless-free sample...
  expect_gt(ag$observed[[2L]], ag$expected[[2L]])
  expect_lt(stats::pbinom(round(ag$observed[[2L]] * sc$n_respondents) - 1L,
                          sc$n_respondents, ag$expected[[2L]],
                          lower.tail = FALSE),
            0.05)
  # ...and nothing in the printed report claims it means carelessness.
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  expect_false(any(grepl("excess", out, fixed = TRUE)))
  expect_true(any(grepl("not by itself", out, fixed = TRUE)))
})

# ---- Edge cases -------------------------------------------------------------

test_that("when every selected index is skipped the screen is empty, not an error", {
  # Only metadata indices, no items -> all skip; no votes, no agreement, but a
  # well-formed (empty) object.
  sc <- q(cier_screen(screen_matrix(30L, 20L, 20L),
                      methods = c("cier_even_odd", "cier_gnormed")))
  expect_identical(length(sc$indices), 0L)
  expect_identical(nrow(sc$skipped), 2L)
  expect_identical(ncol(sc$votes), 0L)
  expect_null(sc$agreement)
  expect_identical(sc$n_respondents, 30L)
  # as.data.frame of an empty screen is a well-formed zero-row long table.
  df <- as.data.frame(sc)
  expect_identical(nrow(df), 0L)
  expect_identical(names(df),
                   c("respondent", "method", "value", "flagged", "boundary",
                     "vote_group"))
})

test_that("a single-respondent matrix screens without crashing", {
  sc <- q(cier_screen(screen_matrix(1L, 20L, 21L)))
  expect_s3_class(sc, "cier_screen")
  expect_identical(sc$n_respondents, 1L)
})

test_that("the screen muffles a fully-abstaining index's cutoff warning but records it", {
  # On random data psychsyn / psychant find no qualifying pairs -> score nobody.
  # The standalone index warns; the screen reports it in $flags / print ("0 / 0"),
  # so NO warning leaks from cier_screen(). The muffle is targeted
  # (cier_warning_insufficient_items only), not suppressWarnings.
  x <- screen_matrix(40L, 20L, 30L)
  expect_no_warning(sc <- cier_screen(x))
  # The abstention is still recorded transparently, not silently dropped.
  expect_true("cier_psychsyn" %in% names(sc$indices))
  expect_true(all(is.na(sc$indices$cier_psychsyn$value)))
  expect_true(all(is.na(sc$flags$cier_psychsyn)))
  # The behaviour change is scoped to the orchestrator: a direct call still warns.
  expect_warning(cier_psychsyn(x), class = "cier_warning_insufficient_items")
})

test_that("a non-matrix payload is a typed input error", {
  expect_error(cier_screen(1:10), class = "cier_error_input")
})

test_that("a malformed control argument is a typed input error", {
  x <- screen_matrix(20L, 20L, 22L)
  expect_error(cier_screen(x, methods = "cier_irv", control = "nope"),
               class = "cier_error_input")
  expect_error(cier_screen(x, methods = "cier_irv",
                           control = list(list(share = 0.1))),   # unnamed element
               class = "cier_error_input")
  expect_error(cier_screen(x, methods = "cier_irv",
                           control = list(cier_irv = "nope")), # entry not a list
               class = "cier_error_input")
})

test_that("duplicate control names are a typed input error", {
  x <- screen_matrix(20L, 20L, 22L)
  dup_outer <- list(cier_irv = list(share = 0.10),
                    cier_irv = list(share = 0.20))
  expect_error(cier_screen(x, methods = "cier_irv", control = dup_outer),
               class = "cier_error_input")

  dup_inner <- list(cier_irv = list(share = 0.10, share = 0.20))
  expect_error(cier_screen(x, methods = "cier_irv", control = dup_inner),
               class = "cier_error_input")
})

test_that("an unknown or unnamed control argument is a typed input error", {
  # A typo'd / unknown argument name is caught precisely (not an opaque do.call
  # failure), and an unnamed inner argument (would splice positionally) is rejected.
  x <- screen_matrix(20L, 20L, 23L)
  expect_error(cier_screen(x, methods = "cier_irv",
                           control = list(cier_irv = list(fp = 0.1))),  # typo
               class = "cier_error_input")
  expect_error(cier_screen(x, methods = "cier_irv",
                           control = list(cier_irv = list(0.1))),       # unnamed
               class = "cier_error_input")
  # A control entry naming a screen-managed positional (responses / items) must
  # error, not override the screen's own responses or collide on items.
  expect_error(cier_screen(x, methods = "cier_irv",
                           control = list(cier_irv = list(responses = x))),
               class = "cier_error_input")
  it <- screen_items()
  expect_error(cier_screen(x, it, methods = "cier_even_odd",
                           control = list(cier_even_odd = list(items = it))),
               class = "cier_error_input")
})

test_that("an NA-named or non-character control / methods argument is a typed error", {
  x <- screen_matrix(20L, 20L, 24L)
  expect_error(cier_screen(x, methods = 123L), class = "cier_error_input")
  # nzchar(NA) is TRUE, so the NA-named entry must be caught explicitly.
  expect_error(
    cier_screen(x, methods = "cier_irv",
                control = stats::setNames(list(list(share = 0.1)), NA_character_)),
    class = "cier_error_input"
  )
})

# ---- print values pinned independently (so the snapshots lock only format) --

test_that("print surfaces the skipped count and the skipped method names", {
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    out <- capture.output(q(print(cier_screen(screen_matrix(60L, 20L, 9L)))))
  })
  expect_true(any(grepl("Skipped: 4", out, fixed = TRUE)))
  for (m in c("cier_even_odd", "cier_personal_reliability",
              "cier_gnormed", "cier_ht")) {
    expect_true(any(grepl(m, out, fixed = TRUE)))
  }
})

test_that("print surfaces per-index counts and the agreement count from the fields", {
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, methods = base_methods(),
                      control = list(cier_personal_reliability = list(seed = 1))))
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  n <- sc$n_respondents
  # Each index's flagged count (from $flags) appears on the index's own line.
  for (m in names(sc$indices)) {
    n_flagged <- sum(sc$flags[[m]], na.rm = TRUE)
    line <- out[grepl(m, out, fixed = TRUE)]
    expect_true(any(grepl(paste0("\\b", n_flagged, "\\b"), line)))
  }
  # The agreement counts shown are sum(rowSums(votes) >= k), from the COLLAPSED
  # votes. A print recomputing from raw flags would differ at >= 2 (the consistency
  # pair). Pin the >= 1 and >= 2 counts to $agreement.
  obs_n <- round(sc$agreement$agreement$observed * n)
  expect_true(any(grepl(paste0("\\b", obs_n[[1L]], "\\b"), out)))
  expect_true(any(grepl(paste0("\\b", obs_n[[2L]], "\\b"), out)))
  # Sections are separated by blank lines (cli_verbatim would drop them; this pins
  # the separators actually render).
  expect_true(any(out == ""))
})

# ---- print snapshots (locked) -----------------------------------------------

test_that("print renders the locked cli summary (default battery)", {
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    sc <- q(cier_screen(clean_matrix(), clean_items(), methods = base_methods(),
                        control = list(cier_personal_reliability = list(seed = 1))))
    expect_snapshot(print(sc))
  })
})

test_that("print reports skipped methods with their reasons", {
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    sc <- q(cier_screen(screen_matrix(60L, 20L, 9L)))   # items NULL -> 4 skipped
    expect_snapshot(print(sc))
  })
})

test_that("print tags the opt-in members with their vote groups", {
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    # clean_matrix() is 300 x 30, so the page split must cover 30 items.
    pl <- screen_payloads(300L, pages = c(10L, 10L, 10L))
    sc <- q(cier_screen(
      clean_matrix(), clean_items(),
      methods = c(base_methods(), "cier_autocorrelation", "cier_lazr",
                  "cier_total_time", "cier_page_time", "cier_attention"),
      control = list(cier_personal_reliability = list(seed = 1)),
      seconds = pl$seconds, page_seconds = pl$page_seconds,
      items_per_page = pl$items_per_page, checks = pl$checks, pass = pl$pass
    ))
    expect_snapshot(print(sc))
  })
})

test_that("the agreement lines carry no excess marker, however large the gap", {
  # There is deliberately NO significance marker: the gap it would be gated on is
  # produced by 100%-attentive samples too (see the prevalence = 0 regression below),
  # so any marker keyed off observed-vs-baseline advertises index correlation as
  # carelessness. Even a 10x gap must print unmarked, and the caveat must be there.
  ag <- list(agreement = data.frame(
    k = 1:2,
    observed = c(0.10, 0.05),     # n = 60: counts 6 and 3
    expected = c(0.098, 0.005)    # k = 2 is a 10x gap, tail p ~ 0.0036
  ))
  lines <- screen_agreement_lines(ag, 60L)
  expect_false(any(grepl("excess", lines, fixed = TRUE)))
  expect_match(lines[[4L]], "3 / 60 (5.0%); baseline 0.5%", fixed = TRUE)
  expect_true(any(grepl("not by itself", lines, fixed = TRUE)))
  expect_true(any(grepl("?cier_screen", lines, fixed = TRUE)))
  # With ONE live vote no overlap is possible (observed == baseline by construction),
  # so the caveat is suppressed rather than warning about a gap that cannot exist.
  one <- list(agreement = data.frame(k = 1L, observed = 0.1, expected = 0.1))
  expect_false(any(grepl("not by itself", screen_agreement_lines(one, 60L),
                         fixed = TRUE)))
  expect_identical(length(screen_agreement_lines(one, 60L)), 3L)
})

test_that("a nonzero share that rounds below 0.1% prints as <0.1%, not 0.0%", {
  # A baseline printing "0.0%" beside an observed "0.3%" would self-contradict;
  # "<0.1%" removes that, while a genuine (unreachable) zero must still print "0.0%".
  ag <- list(agreement = data.frame(
    k        = 1:3,
    observed = c(1 / 300, 0, 0),
    expected = c(0.0004166667, 0, 7.2e-9)  # ~0.042%, an exact zero, ~7.2e-7%
  ))
  lines <- screen_agreement_lines(ag, 300L)
  # k = 1: observed rounds to 0.3%, the baseline rounds below 0.1% -- the row that
  # would read "0.3% vs 0.0%" reads "0.3% vs <0.1%".
  expect_match(lines[[3L]], "(0.3%); baseline <0.1%", fixed = TRUE)
  expect_false(grepl("baseline 0.0%", lines[[3L]], fixed = TRUE))
  # k = 2: a true zero baseline still prints "0.0%", never "<0.1%".
  expect_match(lines[[4L]], "baseline 0.0%", fixed = TRUE)
  expect_false(grepl("<0.1%", lines[[4L]], fixed = TRUE))
  # k = 3: a vanishingly small but nonzero baseline prints "<0.1%".
  expect_match(lines[[5L]], "baseline <0.1%", fixed = TRUE)
})

# ---- unknown method error ---------------------------------------------------

test_that("a genuinely unknown method is a typed error listing the known ids", {
  err <- tryCatch(
    cier_screen(screen_matrix(30L, 10L, 1L), methods = "cier_not_real"),
    error = function(e) e
  )
  expect_s3_class(err, "cier_error_input")
  msg <- gsub("\\s+", " ", rlang::cnd_message(err))
  expect_match(msg, "[Uu]nknown")
  expect_match(msg, "Screenable methods")
  expect_match(msg, "cier_irv")
})

test_that("every unknown id in a mixed request is named", {
  err <- tryCatch(
    cier_screen(screen_matrix(30L, 10L, 1L),
                methods = c("cier_lazr", "cier_not_real", "cier_also_not")),
    error = function(e) e
  )
  msg <- gsub("\\s+", " ", rlang::cnd_message(err))
  expect_match(msg, "cier_not_real")
  expect_match(msg, "cier_also_not")
})

# ---- missing reverse_keyed informs once at screen level ---------------------

test_that("cier_screen informs once (not per index) when items omits reverse_keyed", {
  x <- screen_matrix(80L, 20L, 7L)
  it <- data.frame(scale = rep(paste0("s", seq_len(4L)), each = 5L), max = 5L)
  counter <- new.env(parent = emptyenv())
  counter$n <- 0L
  withCallingHandlers(
    suppressWarnings(cier_screen(
      x, it,
      methods = c("cier_even_odd", "cier_personal_reliability"),
      control = list(cier_personal_reliability = list(seed = 1))
    )),
    cier_message_forward_keyed = function(m) {
      counter$n <- counter$n + 1L
      invokeRestart("muffleMessage")
    }
  )
  # Two keying indices run, but the inform fires once (per-index muffled, one
  # screen-level emission).
  expect_identical(counter$n, 1L)
})

test_that("cier_screen stays silent when reverse_keyed is declared", {
  x <- screen_matrix(80L, 20L, 7L)
  it <- screen_items(4L, 5L)            # carries reverse_keyed
  expect_no_message(
    suppressWarnings(cier_screen(
      x, it,
      methods = c("cier_even_odd", "cier_personal_reliability"),
      control = list(cier_personal_reliability = list(seed = 1))
    )),
    class = "cier_message_forward_keyed"
  )
})

# ---- battery-wide share -----------------------------------------------------

test_that("share forwards to the percentile family only, leaving the rest", {
  # The percentile-default indices pick up the battery share in their recorded
  # provenance rate; mahalanobis (chisq alpha), longstring (fixed fraction) and
  # gnormed (mc_null nominal) are on their own scales and hold.
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, methods = base_methods(), share = 0.10,
                      control = list(cier_personal_reliability = list(seed = 1))))
  percentile7 <- c("cier_irv", "cier_even_odd", "cier_personal_reliability",
                   "cier_psychsyn", "cier_psychant", "cier_person_total")
  for (m in intersect(percentile7, names(sc$indices))) {
    expect_identical(sc$indices[[m]]$cutoff_method, "percentile")
    expect_identical(sc$indices[[m]]$cutoff_rate, 0.10)
  }
  # Excluded from share forwarding: method and rate unchanged from the default.
  expect_identical(sc$indices$cier_mahalanobis$cutoff_method, "chisq")
  expect_identical(sc$indices$cier_mahalanobis$cutoff_rate, 0.001)
  expect_identical(sc$indices$cier_longstring$cutoff_method, "fixed_fraction")
  expect_identical(sc$indices$cier_longstring$cutoff_rate, 0.5)
})

test_that("share leaves cier_ht (percentile) moving but cier_gnormed (mc_null) fixed", {
  x <- screen_matrix(120L, 20L, 13L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, share = 0.10,
                      control = list(cier_personal_reliability = list(seed = 1),
                                     cier_gnormed = list(seed = 1))))
  expect_identical(sc$indices$cier_ht$cutoff_rate, 0.10)
  expect_identical(sc$indices$cier_gnormed$cutoff_method, "mc_null")
  expect_identical(sc$indices$cier_gnormed$cutoff_rate, 0.05)   # NOT 0.10
})

test_that("a per-index control share wins over the battery share", {
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, methods = c("cier_irv", "cier_person_total"),
                      share = 0.10, control = list(cier_irv = list(share = 0.20))))
  expect_identical(sc$indices$cier_irv$cutoff_rate, 0.20)         # control wins
  expect_identical(sc$indices$cier_person_total$cutoff_rate, 0.10)  # battery share
})

test_that("a per-index control cutoff blocks the battery share splice (no error)", {
  # share and cutoff are mutually exclusive in the wrapper; splicing the battery share
  # onto an index already carrying a literal cutoff would error, so the splice must
  # skip it. The literal override stands.
  x <- clean_matrix()
  sc <- q(cier_screen(x, methods = "cier_irv", share = 0.10,
                      control = list(cier_irv = list(cutoff = 0.5))))
  expect_identical(sc$indices$cier_irv$cutoff_method, "literal")
  expect_identical(sc$indices$cier_irv$cutoff, 0.5)
})

test_that("the battery share actually moves the realised flag count", {
  x <- clean_matrix()
  lo <- q(cier_screen(x, methods = "cier_irv", share = 0.01))
  hi <- q(cier_screen(x, methods = "cier_irv", share = 0.10))
  expect_gt(sum(hi$indices$cier_irv$flagged, na.rm = TRUE),
            sum(lo$indices$cier_irv$flagged, na.rm = TRUE))
})

test_that("an invalid battery share is a typed input error", {
  x <- screen_matrix(40L, 20L, 1L)
  expect_error(cier_screen(x, share = 1.5), class = "cier_error_input")
  expect_error(cier_screen(x, share = 0), class = "cier_error_input")
  expect_error(cier_screen(x, share = c(0.05, 0.1)), class = "cier_error_input")
  expect_error(cier_screen(x, share = "x"), class = "cier_error_input")
})

# ---- battery-wide seed ------------------------------------------------------

test_that("seed makes the whole battery reproducible", {
  x <- screen_matrix(120L, 20L, 13L)
  it <- screen_items()
  a <- q(cier_screen(x, it, seed = 1))
  b <- q(cier_screen(x, it, seed = 1))
  expect_identical(a$indices, b$indices)
  # Both stochastic members really do move with the seed, so the equality above is not
  # the trivial one.
  c2 <- q(cier_screen(x, it, seed = 2))
  expect_false(identical(a$indices$cier_gnormed$cutoff,
                         c2$indices$cier_gnormed$cutoff))
  expect_false(identical(a$indices$cier_personal_reliability$value,
                         c2$indices$cier_personal_reliability$value))
})

test_that("seed leaves the caller's .Random.seed byte-identical", {
  x <- screen_matrix(80L, 20L, 3L)
  it <- screen_items()
  withr::with_seed(99L, {
    before <- get(".Random.seed", envir = globalenv())
    invisible(q(cier_screen(x, it, seed = 1)))
    expect_identical(get(".Random.seed", envir = globalenv()), before)
  })
  # And when the caller had drawn nothing at all, none is left behind. with_preserve_seed
  # puts the run's stream back, so removing it here cannot leak into later tests
  # (mirrors test-rng.R).
  withr::with_preserve_seed({
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
    invisible(q(cier_screen(x, it, seed = 1)))
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  })
})

test_that("a per-index control seed wins over the battery seed", {
  x <- screen_matrix(120L, 20L, 13L)
  it <- screen_items()
  ctrl <- list(cier_gnormed = list(seed = 77))
  a <- q(cier_screen(x, it, seed = 1, control = ctrl))
  b <- q(cier_screen(x, it, seed = 2, control = ctrl))
  # Gnormed is pinned by its own seed across two different battery seeds ...
  expect_identical(a$indices$cier_gnormed$cutoff, b$indices$cier_gnormed$cutoff)
  # ... while the member without one still follows the battery seed.
  expect_false(identical(a$indices$cier_personal_reliability$value,
                         b$indices$cier_personal_reliability$value))
})

test_that("an ambient set.seed reproduces a screen with no seed argument", {
  x <- screen_matrix(80L, 20L, 3L)
  it <- screen_items()
  set.seed(5)
  a <- q(cier_screen(x, it))
  set.seed(5)
  b <- q(cier_screen(x, it))
  expect_identical(a$indices, b$indices)
})

test_that("an invalid battery seed is a typed input error", {
  x <- screen_matrix(40L, 20L, 1L)
  expect_error(cier_screen(x, seed = 1.5), class = "cier_error_input")
  expect_error(cier_screen(x, seed = c(1, 2)), class = "cier_error_input")
  expect_error(cier_screen(x, seed = "x"), class = "cier_error_input")
})

# ---- battery-wide score-only mode -------------------------------------------

test_that("cutoff = 'none' scores the battery and resolves no cutoff anywhere", {
  x <- screen_matrix(120L, 20L, 13L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, cutoff = "none"))
  base <- q(cier_screen(x, it, seed = 1))
  # Same members, same scores ...
  expect_identical(sc$methods, base$methods)
  for (m in names(sc$indices)) {
    expect_true(is_score_only(sc$indices[[m]]), info = m)
    if (!m %in% c("cier_personal_reliability", "cier_gnormed")) {
      expect_identical(sc$indices[[m]]$value, base$indices[[m]]$value, info = m)
    }
  }
  # ... no flags, no votes, no agreement, and nothing recorded as unresolved: the
  # cutoff was never asked for.
  expect_true(all(is.na(as.matrix(sc$flags))))
  expect_false(any(as.matrix(sc$votes)))
  expect_null(sc$agreement)
  expect_identical(nrow(sc$unresolved), 0L)
  expect_identical(cier_flagged_cases(sc, min_votes = 1L), integer(0L))
  expect_true(all(is.na(as.data.frame(sc)$flagged)))
})

test_that("the score-only screen prints 'scores only', never a 0.0% flag rate", {
  x <- screen_matrix(120L, 20L, 13L)
  it <- screen_items()
  sc <- q(cier_screen(x, it, cutoff = "none"))
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  txt <- paste(out, collapse = " ")
  expect_match(txt, "scores only", fixed = TRUE)
  expect_no_match(txt, "0.0%", fixed = TRUE)
  expect_no_match(txt, "cutoff unresolved", fixed = TRUE)
  # No agreement block: no vote could fire.
  expect_no_match(txt, "Cross-index agreement", fixed = TRUE)
  expect_length(grep("scores only", out, fixed = TRUE), length(sc$indices))
})

test_that("score-only is reachable per index through control, dropping only that vote", {
  x <- clean_matrix()
  it <- clean_items()
  sc <- q(cier_screen(x, it, methods = c("cier_irv", "cier_gnormed"),
                      control = list(cier_gnormed = list(cutoff = "none"))))
  expect_true(is_score_only(sc$indices$cier_gnormed))
  expect_false(is_score_only(sc$indices$cier_irv))
  # The dead vote leaves the agreement; the live one (irv's `straightlining`) stays.
  expect_identical(nrow(sc$agreement$per_vote), 1L)
  expect_identical(sc$agreement$per_vote$vote, "straightlining")
  expect_identical(nrow(sc$unresolved), 0L)
})

test_that("battery cutoff rejects a non-'none' value and every rival knob", {
  x <- screen_matrix(60L, 20L, 4L)
  it <- screen_items()
  expect_error(cier_screen(x, it, cutoff = 0.5), class = "cier_error_input")
  expect_error(cier_screen(x, it, cutoff = "auto"), class = "cier_error_input")
  expect_error(cier_screen(x, it, cutoff = "none", share = 0.1),
               class = "cier_error_input")
  # A per-index cutoff knob would leave half the battery flagging: named, not silently
  # honoured.
  err <- expect_error(
    cier_screen(x, it, cutoff = "none",
                control = list(cier_irv = list(share = 0.1))),
    class = "cier_error_input"
  )
  # By payload, not by prose: the message wording is free to change.
  expect_identical(cier_condition_data(err)$method, "cier_irv")
  expect_identical(cier_condition_data(err)$observed, "share")
  expect_error(cier_screen(x, it, cutoff = "none",
                           control = list(cier_lazr = list(cutoff_method = "chord"))),
               class = "cier_error_input")
  # cutoff_method = "percentile" sets no cutoff, so it is not a conflict.
  expect_no_error(q(cier_screen(
    x, it, methods = "cier_lazr", cutoff = "none",
    control = list(cier_lazr = list(cutoff_method = "percentile"))
  )))
})

# ---- no-pairs annotation ----------------------------------------------------

test_that("the screen captures the no-pairs reason in $notes", {
  # On random data psychsyn / psychant find no qualifying pairs at the default
  # critical_r = 0.6 -> score 0 / 0. The muffled actionable reason is captured in
  # $notes (method + a one-line explanation), still warning-free.
  x <- screen_matrix(40L, 20L, 30L)
  expect_no_warning(sc <- cier_screen(x))
  expect_s3_class(sc$notes, "data.frame")
  expect_setequal(sc$notes$method, c("cier_psychsyn", "cier_psychant"))
  syn <- sc$notes$note[sc$notes$method == "cier_psychsyn"]
  ant <- sc$notes$note[sc$notes$method == "cier_psychant"]
  expect_match(syn, "synonym")
  expect_match(syn, "critical_r = 0.6", fixed = TRUE)
  expect_match(syn, "cier_psychsyn_critval", fixed = TRUE)
  expect_match(ant, "antonym")
  expect_match(ant, "antonym = TRUE", fixed = TRUE)   # the tail-aware sweep hint
  # The strongest in-tail r is reported (a mutant omitting it or inserting the wrong
  # value must fail). Re-derive via the same pairing helpers the warning uses; the
  # VALUE travels through the captured payload into the note.
  cm <- pairing_cor(x)
  syn_strong <- format(round(strongest_pairing_cor(cm, antonym = FALSE), 3))
  ant_strong <- format(round(strongest_pairing_cor(cm, antonym = TRUE), 3))
  expect_match(syn, paste0("strongest in-tail r = ", syn_strong), fixed = TRUE)
  expect_match(ant, paste0("strongest in-tail r = ", ant_strong), fixed = TRUE)
})

test_that("$notes is empty when the pair indices find pairs (note-scoped to no-pairs)", {
  # Lower critical_r so synonym/antonym pairs qualify on the bundled BFI items ->
  # psychsyn/psychant score respondents, so NEITHER may appear in $notes. A mutant
  # noting whenever a pair index is present (regardless of pairs) must fail.
  nm <- names(bfi_careless)[1:44]
  resp <- bfi_careless[, 1:44]
  sc <- q(cier_screen(resp, methods = c("cier_psychsyn", "cier_psychant"),
                      control = list(cier_psychsyn = list(critical_r = 0.3),
                                     cier_psychant = list(critical_r = 0.3))))
  expect_false("cier_psychsyn" %in% sc$notes$method)
  expect_false("cier_psychant" %in% sc$notes$method)
})

test_that("$notes is empty when no pair index runs", {
  x <- screen_matrix(60L, 20L, 8L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_longstring")))
  expect_identical(nrow(sc$notes), 0L)
})

test_that("print marks ONLY the noted indices with * and lists the Notes section", {
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    out <- capture.output(q(print(cier_screen(screen_matrix(40L, 20L, 30L)))))
  })
  # The abstaining psychsyn line carries a trailing marker, and a Notes: section
  # appears with the actionable per-index explanation.
  syn_line <- out[grepl("cier_psychsyn", out, fixed = TRUE) &
                    grepl("-- / 0", out, fixed = TRUE)]
  expect_true(any(grepl("*", syn_line, fixed = TRUE)))
  expect_true(any(grepl("Notes:", out, fixed = TRUE)))
  expect_true(any(grepl("synonym", out, fixed = TRUE)))
  # A scored, un-noted index line must NOT carry the marker (a mark-every-line
  # mutant survives the positive check alone).
  irv_line <- out[grepl("cier_irv ", out, fixed = TRUE) &
                    grepl("/", out, fixed = TRUE)]
  expect_false(any(grepl("*", irv_line, fixed = TRUE)))
})

# ---- unresolved cutoffs ------------------------------------------------------

test_that("a percentile index that cannot cut the share tail is recorded, not '0 flagged'", {
  # share = 0.01 needs 100 finite scores; on 60 respondents every percentile index
  # resolves NO cutoff and flags nobody. That must never read as a measured 0% rate.
  x <- screen_matrix(60L, 20L, 41L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_longstring"), share = 0.01))
  expect_true(is.na(sc$indices$cier_irv$cutoff))
  expect_identical(sc$unresolved$method, "cier_irv")
  expect_match(sc$unresolved$reason, "finite scores")
  # The counts are machine-readable, not only rendered into the printed reason.
  expect_identical(sc$unresolved$n_used, 60)
  expect_identical(sc$unresolved$n_required, 100)
  # cier_longstring resolves a fixed cutoff, so it is NOT recorded.
  expect_false("cier_longstring" %in% sc$unresolved$method)
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  irv_line <- out[grepl("cier_irv ", out, fixed = TRUE)]
  expect_match(irv_line, "-- / 60 (cutoff unresolved)", fixed = TRUE)
  expect_false(any(grepl("0.0%", irv_line, fixed = TRUE)))
  # The reason reaches the reader under Notes, with both counts.
  note <- paste("* cier_irv: too few finite scores to cut the share tail",
                "(60 available, 100 needed)")
  expect_true(any(grepl(note, out, fixed = TRUE)))
  # No warning leaks -- the screen still owns the abstention narrative. Both indices,
  # not cier_irv alone: with only the unresolved one there is no live vote left, and the
  # screen rightly warns that nobody could be evaluated at all.
  expect_no_warning(cier_screen(x, methods = c("cier_irv", "cier_longstring"),
                                share = 0.01))
})

test_that("an unresolved index contributes NA flags but its vote stays FALSE", {
  # The seam the flag layer turns on: `$flags` must carry NA (nobody was evaluated,
  # never a FALSE that reads as "evaluated and cleared"), while `collapse_votes()`
  # maps that NA to FALSE so `$votes` stays NA-free. If the NA leaked into the votes,
  # rowSums() would return NA and every cier_flagged_cases() count would go missing.
  x <- screen_matrix(60L, 20L, 41L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_longstring"), share = 0.01))
  expect_identical(sc$unresolved$method, "cier_irv")
  expect_true(all(is.na(sc$flags$cier_irv)))
  expect_true(all(is.na(sc$indices$cier_irv$flagged)))
  # Positive control: the resolved member is NOT all-NA, so the assertion above is a
  # measured difference between the two indices, not an all-abstain no-op.
  expect_false(anyNA(sc$flags$cier_longstring))
  # The votes absorb the NA ...
  expect_false(anyNA(as.matrix(sc$votes)))
  expect_type(rowSums(as.matrix(sc$votes)), "double")
  expect_false(anyNA(rowSums(as.matrix(sc$votes))))
  # ... so the flagged-case counts are unaffected by the abstention.
  expect_false(anyNA(cier_flagged_cases(sc, min_votes = 1L)))
  # The tidy frame is self-describing: an na.rm mean is a rate over what was cut, and
  # the unresolved index contributes nothing to it rather than a spurious 0.
  df <- as.data.frame(sc)
  expect_true(all(is.na(df$flagged[df$method == "cier_irv"])))
  expect_true(is.nan(mean(df$flagged[df$method == "cier_irv"], na.rm = TRUE)))
})

test_that("an mc_null index that cannot resolve its cutoff is recorded the same way", {
  # cier_gnormed defaults to the Monte-Carlo null. With only one complete respondent
  # there is no block to build a null from, so its resolver returns NA -- a different
  # resolver from the percentile family, reached by the same is.na(cutoff) key.
  x <- screen_matrix(40L, 8L, 45L)
  x[-1L, 1L] <- NA
  it <- data.frame(scale = rep(c("s1", "s2"), each = 4L), reverse_keyed = FALSE,
                   max = 5L, stringsAsFactors = FALSE)
  sc <- q(cier_screen(x, it, methods = c("cier_longstring", "cier_gnormed")))
  expect_identical(sc$indices$cier_gnormed$cutoff_method, "mc_null")
  expect_true(is.na(sc$indices$cier_gnormed$cutoff))
  expect_identical(sc$unresolved$method, "cier_gnormed")
  expect_match(sc$unresolved$reason, "complete respondents")
  expect_identical(sc$unresolved$n_used, 1)
  expect_identical(sc$unresolved$n_required, 2)
})

test_that("a share whose required count exceeds the integer range stays warning-free", {
  # n_required is ceiling(1 / share): at share = 1e-10 that is 1e10, past
  # .Machine$integer.max. Coercing the count to integer would emit a base-R
  # "NAs introduced by coercion" warning THROUGH the screen and record NA.
  # cier_longstring rides along only to keep one vote live, so the silence asserted here
  # is about the integer coercion and not about the no-evidence warning.
  x <- screen_matrix(60L, 20L, 46L)
  expect_no_warning(
    sc <- cier_screen(x, methods = c("cier_irv", "cier_longstring"), share = 1e-10)
  )
  expect_identical(sc$unresolved$n_required, 1e10)
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  # The count clause still renders (no scientific notation, no dropped clause).
  expect_true(any(grepl("(60 available, 10000000000 needed)", out, fixed = TRUE)))
})

test_that("a vote that resolved no cutoff is dropped from the agreement", {
  # A vote nobody could receive is absent evidence, not evidence of attentiveness:
  # it must not enter the independence baseline. $votes keeps it (all FALSE), so
  # cier_flagged_cases() is unaffected.
  x <- screen_matrix(60L, 20L, 42L)
  sc <- q(cier_screen(x, methods = c("cier_longstring", "cier_mahalanobis",
                                     "cier_person_total"), share = 0.01))
  expect_setequal(sc$unresolved$method, "cier_person_total")
  expect_identical(ncol(sc$votes), 3L)                       # vote table intact
  expect_identical(colnames(sc$votes),
                   c("straightlining", "cier_mahalanobis", "cier_person_total"))
  expect_identical(sc$agreement$per_vote$vote,
                   c("straightlining", "cier_mahalanobis"))
  expect_identical(sc$agreement$agreement$k, 1:2)            # not 1:3
  # The surviving levels are unchanged by the drop (an all-FALSE vote contributes
  # nothing to the Poisson-binomial), so this is about honesty, not a moved number.
  expect_identical(cier_flagged_cases(sc, min_votes = 1L),
                   unname(which(sc$votes$straightlining |
                                  sc$votes$cier_mahalanobis)))
  # print says how many votes the baseline actually rests on.
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  expect_true(any(grepl("2 of 3 votes could evaluate anyone", out, fixed = TRUE)))
})

test_that("a multi-member vote is dropped only when EVERY member is unresolved", {
  # The other half of screen_live_votes' rule, and the case the default battery
  # now makes common: both consistency members are percentile indices, so share = 0.01 on
  # 60 respondents leaves the whole construct unresolved and the vote must go. An
  # any()-instead-of-all() mutant would additionally drop the live straightlining vote.
  x <- screen_matrix(60L, 20L, 47L)
  it <- screen_items()
  sc <- q(cier_screen(
    x, it, methods = c("cier_longstring", "cier_even_odd",
                       "cier_personal_reliability"), share = 0.01,
    control = list(cier_personal_reliability = list(seed = 1))
  ))
  expect_setequal(sc$unresolved$method,
                  c("cier_even_odd", "cier_personal_reliability"))
  expect_identical(colnames(sc$votes), c("straightlining", "consistency"))
  # longstring cuts a fixed fraction, so its group survives; consistency does not.
  expect_identical(sc$agreement$per_vote$vote, "straightlining")
  expect_identical(sc$agreement$agreement$k, 1L)
})

test_that("a vote that resolved a cutoff but evaluated nobody is dropped too", {
  # The case an index-cutoff-state rule misses: cier_mahalanobis cuts a chi-square tail,
  # which resolves whatever the scores are, so a singular covariance leaves it with a real
  # cutoff and an all-NA value vector. Its vote could not fire for one respondent, so it is
  # absent evidence exactly like an unresolved one -- and it must not reach the baseline
  # carrying a realised rate of 0.
  x <- cbind(matrix(rep(1:5, each = 8L), nrow = 8L), matrix(rep(1:5, each = 8L), nrow = 8L))
  storage.mode(x) <- "double"
  sc <- q(cier_screen(x, methods = c("cier_mahalanobis", "cier_longstring")))
  # It resolved a cutoff, so neither $unresolved nor score-only sees it ...
  expect_identical(nrow(sc$unresolved), 0L)
  expect_false(is.na(sc$indices$cier_mahalanobis$cutoff))
  expect_true(all(is.na(sc$indices$cier_mahalanobis$value)))
  expect_identical(unique(sc$status$cier_mahalanobis), "abstained")
  # ... but nobody was eligible for it, so it leaves the agreement.
  expect_identical(colnames(sc$votes), c("straightlining", "cier_mahalanobis"))
  expect_identical(sc$agreement$per_vote$vote, "straightlining")
  expect_true(all(sc$evidence$n_eligible <= 1L))
})

test_that("a multi-member vote survives when one member resolves a cutoff", {
  # even_odd + PR share the `consistency` vote. A literal cutoff on one member keeps
  # the vote live even though the other resolves none -- dropping keys off ALL members.
  x <- screen_matrix(60L, 20L, 43L)
  it <- screen_items()
  sc <- q(cier_screen(
    x, it, methods = c("cier_even_odd", "cier_personal_reliability"), share = 0.01,
    control = list(cier_even_odd = list(cutoff = 0.5))
  ))
  expect_identical(sc$unresolved$method, "cier_personal_reliability")
  expect_identical(sc$agreement$per_vote$vote, "consistency")
})

test_that("when no vote resolves a cutoff the agreement is NULL, not an error", {
  x <- screen_matrix(60L, 20L, 44L)
  sc <- q(cier_screen(x, methods = c("cier_irv", "cier_person_total"), share = 0.01))
  expect_identical(nrow(sc$unresolved), 2L)
  expect_null(sc$agreement)
  expect_identical(ncol(sc$votes), 2L)
  # print must still render a body -- a NULL agreement drops its whole section, so a
  # regression that swallowed the rest would be invisible to a conditions-only check.
  expect_no_warning(out <- capture.output(print(sc)))
  expect_true(any(grepl("cutoff unresolved", out, fixed = TRUE)))
  expect_false(any(grepl("Cross-index agreement", out, fixed = TRUE)))
})

test_that("the FIRST abstention cause is kept, not the last one raised", {
  # A pair index with no qualifying pairs raises the specific no-pairs warning, then the
  # generic percentile one. $unresolved must carry the actionable cause, never the
  # consequence -- so the capture is first-wins, not an unconditional overwrite.
  cap <- new.env(parent = emptyenv())
  cap$abstention <- NULL
  specific <- rlang::warning_cnd("cier_warning_no_pairs",
                                 message = "no pairs",
                                 data = list(reason = "no synonym pairs clear critical_r"))
  generic <- rlang::warning_cnd("cier_warning_insufficient_items",
                                message = "too few",
                                data = list(reason = "too few finite scores"))
  capture_abstention(cap, specific)
  capture_abstention(cap, generic)
  expect_identical(cap$abstention$reason, "no synonym pairs clear critical_r")
})

test_that("the chord abstention reports no required count", {
  # Its two causes share one warning: on the all-equal branch a required count of 3
  # would sit beside an n_used that already exceeds it and read as a contradiction.
  w <- tryCatch(resolve_chord_cutoff(rep(2, 500)), warning = identity)
  payload <- cier_condition_data(w)
  expect_identical(payload$n_used, 500L)
  expect_null(payload$n_required)
  expect_identical(screen_unresolved_note(payload$reason, 500, NA_real_),
                   payload$reason)
})

test_that("$unresolved is empty when every index resolves a cutoff", {
  x <- clean_matrix()
  sc <- q(cier_screen(x, methods = c("cier_longstring", "cier_irv",
                                     "cier_mahalanobis")))
  expect_identical(nrow(sc$unresolved), 0L)
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    out <- capture.output(print(sc))
  })
  expect_false(any(grepl("unresolved", out, fixed = TRUE)))
  expect_false(any(grepl("could evaluate anyone", out, fixed = TRUE)))
})

# ---- summary delegates to print ---------------------------------------------

test_that("summary.cier_screen prints the same body as print and returns invisibly", {
  sc <- q(cier_screen(screen_matrix(60L, 20L, 9L)))
  withr::with_options(list(cli.width = 80, cli.unicode = FALSE), {
    p <- capture.output(print(sc))
    s <- capture.output(summary(sc))
  })
  expect_identical(s, p)
  expect_identical(withVisible(summary(sc))$visible, FALSE)
})
