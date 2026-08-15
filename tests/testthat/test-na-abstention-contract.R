# The package-wide missing-data / abstention contract.
#
# The n = 1 / p = 1 / all-missing boundary is handled differently by each method (a
# friendly abstention or a typed error), but ONE safety property must hold uniformly:
# missing data must never manufacture a score anyone could act on. This file pins that
# contract once, across every method, so a future one cannot regress it:
#
#   1. An entirely-missing respondent scores NA and carries a reason -- never a 0, and
#      never a value the cutoff layer could cut. The same holds for a dead ITEM.
#   2. The n = 1 / p = 1 boundary always resolves to either a scored record or a TYPED
#      cier_error_input, never an opaque base-R error.
#   3. A CONSTANT (zero-variance) row -- what a straightliner produces -- scores NA on
#      every consistency-family method, and the NA carries exactly one reason.
#
# All three are read off the score record alone. What a cutoff then makes of an abstention
# is the cutoff layer's own contract and is pinned where that layer lives.
#
# (1) reconciles with the all-NA-matrix acceptance fix in test-checks.R: matrix(NA)
# abstains rather than erroring, and that abstention is never a score.

# ---- fixtures ---------------------------------------------------------------

# Real BFI responses (genuine within-scale correlations, so psychsyn / psychant find
# qualifying pairs -- the contract is then non-vacuous for the pair indices too) with
# one interior respondent set entirely missing.
abst_responses <- function(n = 80L, na_row = 5L) {
  resp <- as.matrix(bfi_careless[seq_len(n), 1:44])
  storage.mode(resp) <- "double"
  resp[na_row, ] <- NA_real_
  resp
}

abst_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L,
             stringsAsFactors = FALSE)
}

# Deterministic timing payloads (BFI has no per-page times), each with the same interior
# respondent (row / element 5) entirely missing.
abst_seconds <- function() {
  c(420, 412, 505, 388, NA, 401, 440, 415, 380, 460, 405, 390,
    430, 365, 480, 445, 398, 455, 425, 372, 95, 47, 88, 110)
}

abst_page_seconds <- function() {
  withr::with_seed(7, {
    m <- matrix(stats::runif(24L * 3L, 5, 60), nrow = 24L, ncol = 3L)
  })
  m[5L, ] <- NA_real_
  m
}

# A copy of the BFI fixture with one respondent answering every item identically -- the
# straightliner, whose row has zero variance but no missing cell at all.
abst_responses_flat <- function(n = 120L, flat_row = 7L, value = 3) {
  resp <- as.matrix(bfi_careless[seq_len(n), 1:44])
  storage.mode(resp) <- "double"
  resp[flat_row, ] <- value
  resp
}

# The indices whose statistic is a within-person correlation, hence undefined when the
# respondent's own responses have zero variance. They are the ones a straightliner
# silences -- and, under the OR / NA -> FALSE collapse, the ones that would otherwise cast
# a FALSE vote about the very people they should be loudest about. Split pinned, not
# asserted one-sided: an index leaving this set (silently computing a degenerate score on a
# flat row) is as much a regression as one joining it.
abst_consistency_family <- function() {
  c("cier_even_odd", "cier_personal_reliability", "cier_psychsyn",
    "cier_psychant", "cier_person_total", "cier_ht")
}

# A copy of the BFI fixture with one ITEM (column) entirely missing -- a dead item,
# the all-NA-column companion to the all-NA row above.
abst_responses_deadcol <- function(n = 80L, dead_col = 3L) {
  resp <- as.matrix(bfi_careless[seq_len(n), 1:44])
  storage.mode(resp) <- "double"
  resp[, dead_col] <- NA_real_
  resp
}

# The twelve response-matrix / items method thunks for given responses + items, each
# tagged with the optional Suggests backend it needs. Shared by the missing-row scenario
# (abst_runners), the dead-column scenario and the constant-row scenario, so all three
# reach the same method set. `critical_r` is the pair methods' threshold:
# NULL takes their default, and the constant-row scenario lowers it so the BFI yields
# qualifying pairs (at the 0.6 default those two abstain for everyone, which would make
# the flat row's abstention vacuous).
abst_matrix_runners <- function(resp, items, critical_r = NULL) {
  pair_args <- if (is.null(critical_r)) list() else list(critical_r = critical_r)
  runner <- function(id, control = list()) {
    list(id = id, fn = function() score_of(id, resp, items, control = control))
  }
  # Neither person-fit index carries a `needs`: both are pure R, so both always run.
  c(
    lapply(c("cier_longstring", "cier_irv", "cier_mahalanobis", "cier_person_total",
             "cier_autocorrelation", "cier_lazr", "cier_even_odd", "cier_gnormed",
             "cier_ht"), runner),
    list(runner("cier_psychsyn", pair_args),
         runner("cier_psychant", pair_args),
         runner("cier_personal_reliability", list(seed = 1)))
  )
}

# Every method as a thunk returning its scored column, tagged with the row that is
# entirely missing (na) and the optional Suggests backend it needs. The matrix / items
# methods share one all-missing-row matrix; the timing family brings its own payloads
# alongside it. Backend methods are filtered out (not skipped) when their package is
# absent, so the rest of the contract still runs.
abst_runners <- function() {
  resp  <- abst_responses(n = 24L)
  items <- abst_items()
  secs  <- abst_seconds()
  pgs   <- abst_page_seconds()
  ipp   <- c(5L, 6L, 4L)
  mat <- lapply(abst_matrix_runners(abst_responses(), items),
                function(r) c(r, list(na = 5L)))
  c(mat, list(
    list(id = "cier_total_time", na = 5L,
         fn = function() score_of("cier_total_time", resp, seconds = secs)),
    list(id = "cier_page_time", na = 5L,
         fn = function() {
           score_of("cier_page_time", resp, page_seconds = pgs, items_per_page = ipp)
         })
  ))
}

# Drop runners whose Suggests backend is not installed (keep the rest running).
abst_available <- function(runners) {
  Filter(function(r) {
    is.null(r$needs) || requireNamespace(r$needs, quietly = TRUE)
  }, runners)
}

# Run a thunk expected to abstain on a missing row, muffling the degenerate-input
# warnings every index legitimately raises here (saturated cutoff, insufficient
# items, no pairs, singular covariance, short battery) and the forward-keyed message.
run_quiet <- function(fn) {
  suppressMessages(suppressWarnings(fn()))
}

# The methods that legitimately score NOBODY on this clean-ish BFI fixture, so the
# "scores somebody" liveness control below does not apply to them: cier_psychant finds no
# antonym pairs at the default critical_r on BFI's positively-correlated items, so it
# abstains whole-sample. Every OTHER method scores most respondents, which makes "the NA
# row is the abstaining one" a non-vacuous claim and kills an "abstain always" regression
# that would otherwise pass the assertions vacuously.
abst_scores_nobody <- function() "cier_psychant"

# ---- 1. an entirely-missing respondent abstains, everywhere ------------------

test_that("a fully-missing respondent abstains with a reason on every method", {
  for (r in abst_available(abst_runners())) {
    out <- run_quiet(r$fn)
    # The all-missing respondent scores NA ...
    expect_true(is.na(out$value[r$na]), info = paste(r$id, "value[na] NA"))
    # ... carries exactly one reason for it, never a bare NA ...
    expect_false(is.na(out$reason[r$na]), info = paste(r$id, "reason[na] present"))
    # ... and is never certified: certification says the method ANSWERED on an
    # uninformative row, which an abstention is the opposite of.
    expect_false(out$certified[r$na], info = paste(r$id, "not certified"))
    # General invariant, the one this file exists for: every abstaining cell carries a
    # reason and every scored cell carries none, so missing data manufactures no score.
    expect_identical(is.na(out$value), !is.na(out$reason),
                     info = paste(r$id, "value / reason pairing"))
    # Liveness: for every method that scores on this fixture, most respondents ARE
    # scored -- so the NA-row abstention above is tested against a populated column.
    if (!(r$id %in% abst_scores_nobody())) {
      expect_gt(sum(!is.na(out$value)), 1L, label = paste(r$id, "scored count"))
    }
  }
})

# ---- 1b. a dead item (all-missing column) manufactures no score --------------

test_that("a dead item (all-missing column) abstains gracefully, never scores", {
  # The all-NA-column companion: one item is entirely missing. Every method must still
  # return a record (no crash, no opaque base-R error) -- several abstain wholesale
  # because the dead column breaks their complete-case / covariance requirement, which is
  # exactly the graceful path -- and no abstaining cell may lose its reason.
  resp <- abst_responses_deadcol()
  items <- abst_items()
  for (r in abst_available(abst_matrix_runners(resp, items))) {
    out <- run_quiet(r$fn)
    expect_s3_class(out$record, "cier_scores")
    expect_identical(is.na(out$value), !is.na(out$reason),
                     info = paste(r$id, "dead column keeps the pairing"))
  }
})

# ---- 4. the n = 1 / p = 1 boundary is always a typed condition ----------------

test_that("n = 1 and p = 1 resolve to a record or a typed cier error, never a crash", {
  items <- abst_items()
  one_row <- abst_responses()[1L, , drop = FALSE]
  one_col <- abst_responses()[, 1L, drop = FALSE]
  one_col_items <- items[1L, , drop = FALSE]
  for (m in cier_method_specs()$method[cier_method_specs()$payload != "seconds" &
                                         cier_method_specs()$payload != "page_seconds"]) {
    for (case in list(list(m = one_row, it = items, lab = "n = 1"),
                      list(m = one_col, it = one_col_items, lab = "p = 1"))) {
      out <- tryCatch(run_quiet(function() score_of(m, case$m, case$it)),
                      error = function(e) e)
      if (inherits(out, "error")) {
        # An opaque base-R error is the failure this pins: every refusal at the
        # boundary must be one cier raised on purpose.
        expect_s3_class(out, "cier_error_input")
      } else {
        expect_identical(is.na(out$value), !is.na(out$reason),
                         info = paste(m, case$lab))
      }
    }
  }
})


# ---- 5. a constant row abstains ----------------------------------------------

test_that("a constant row scores NA on every consistency-family index", {
  # The straightliner has NO missing data -- it answered every item, identically. The
  # consistency family is nonetheless undefined for them (zero within-person variance),
  # so it must return NA, never a computed score and never a FALSE flag.
  flat_row <- 7L
  resp <- abst_responses_flat(flat_row = flat_row)
  items <- abst_items()
  family <- abst_consistency_family()
  # critical_r = 0.4: at the 0.6 default the BFI yields no qualifying pair at all, so the
  # two pair indices would abstain for EVERYONE and the flat row's NA would prove nothing.
  seen_straightlining <- FALSE
  for (r in abst_available(abst_matrix_runners(resp, items, critical_r = 0.4))) {
    out <- run_quiet(r$fn)
    in_family <- r$id %in% family
    # NA score <=> consistency family, pinned on BOTH sides: an index leaving the family
    # (silently computing a degenerate score on a flat row) fails here too.
    expect_identical(is.na(out$value[flat_row]), in_family,
                     info = paste(r$id, "constant-row score"))
    # An abstention carries exactly one reason, and a scored respondent carries none:
    # this is the shape in which "could not be evaluated" survives to the cutoff layer,
    # where a 0 or a FALSE would read as "evaluated, not flagged".
    expect_identical(is.na(out$reason[flat_row]), !in_family,
                     info = paste(r$id, "constant-row reason"))
    if (identical(r$id, "cier_longstring")) {
      # Liveness: the straightlining family scores this respondent at the maximum run
      # length, so the abstentions above are the loud indices falling silent rather than
      # a fixture nobody can read.
      seen_straightlining <- identical(out$value[flat_row], as.numeric(ncol(resp)))
    }
  }
  expect_true(seen_straightlining)
})
