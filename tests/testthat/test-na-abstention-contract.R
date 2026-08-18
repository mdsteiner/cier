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
# The first three are read off the score record alone. Two sweeps follow them, because the
# same substitution can be made again at every layer below: an abstention must still be an
# abstention once it has been cut, collapsed into a component and combined into a verdict
# -- and the MIRROR of it, a cut the statistic could never have reached, is a FALSE
# standing in for "could not have been evaluated" that arrives from the other direction and
# that the doctrine cannot catch by itself. Each layer's own contract is pinned where that
# layer lives; what is swept here is the doctrine running the whole way through.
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

test_that("two respondents who abstained for different causes carry different reasons", {
  # THE PAIRING INVARIANT IS NOT ENOUGH ON ITS OWN. Every NA carrying A reason still lets
  # every NA carry the SAME reason, and abstention is reported BY cause -- so a straightliner
  # (zero within-person variance) and a two-item row (nothing to correlate over) must be
  # told apart on `$reason` alone, without going back to the matrix.
  resp <- abst_responses_flat(n = 120L, flat_row = 7L)
  resp[9L, -(1:2)] <- NA_real_                    # answered two items and stopped
  items <- abst_items()
  for (id in c("cier_even_odd", "cier_personal_reliability", "cier_person_total",
               "cier_ht")) {
    out <- run_quiet(function() {
      score_of(id, resp, items, control = if (id == "cier_personal_reliability") {
        list(seed = 1)
      } else {
        list()
      })
    })
    expect_true(is.na(out$value[[7L]]) && is.na(out$value[[9L]]), info = id)
    expect_false(identical(out$reason[[7L]], out$reason[[9L]]), info = id)
    # And neither is the dispatcher's generic backstop, which names no cause at all.
    expect_false(any(out$reason[c(7L, 9L)] == "no score for this respondent"), info = id)
  }
})

test_that("a per-respondent reason groups, so abstention counts by cause", {
  # The report a screening protocol needs is `table()` over a `$reason` column, which only
  # works if one cause is one string: a count spliced into the sentence would make every
  # respondent their own cause. Two straightliners must therefore be indistinguishable on
  # `$reason`, and a differently-sized shortfall must not split its own cause either.
  resp <- abst_responses_flat(n = 120L, flat_row = 7L)
  resp[8L, ] <- 4                                  # a second straightliner, another value
  resp[9L, -(1:2)] <- NA_real_                     # two answered items
  resp[10L, -(1:1)] <- NA_real_                    # one answered item
  out <- run_quiet(function() score_of("cier_person_total", resp, abst_items()))
  expect_identical(out$reason[[7L]], out$reason[[8L]])
  expect_identical(out$reason[[9L]], out$reason[[10L]])
  expect_false(any(grepl("[0-9]", out$reason[7:10])))
})

# ---- 6. the doctrine, swept the whole way to a verdict -----------------------
#
# Sections 1-5 read the score record. The substitution the doctrine forbids can be made
# again at every layer below it -- a cut that treats an unscored respondent as cleared, a
# component collapse that reads an abstaining member as a FALSE vote, a combination rule
# that divides by the components that happened to work. So the sweep below runs one record
# with real abstentions through EVERY resolved rule and EVERY combination rule and asserts
# the same thing at each: an NA stays an NA.

# The panel with its sequence family blinded, which is the state a data set is in whenever
# presentation was randomised and never exported: the three sequence indices abstain for
# everybody, and so does the antonym index at its own default. Two whole components
# therefore speak for nobody, while two others answer normally.
abst_blinded <- function(n = 120L) {
  prepared <- suppressMessages(
    cier_prepare(bfi_careless[seq_len(n), 1:44], abst_items(), order = "lost")
  )
  suppressWarnings(cier_score(
    prepared,
    methods = c("cier_longstring", "cier_lazr", "cier_autocorrelation", "cier_psychant",
                "cier_mahalanobis", "cier_person_total")
  ))
}

# Every selector the record resolved for EVERY column, which is what cier_flag() needs
# before it will fuse them.
abst_shared_selectors <- function(cuts, columns) {
  counts <- table(unique(cuts$cutoffs[, c("column", "selector")])$selector)
  names(counts)[counts == length(columns)]
}

test_that("no rule turns an abstention into a flag of FALSE, whatever cut it made", {
  scores <- abst_blinded()
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  columns <- colnames(scores$value)
  selectors <- abst_shared_selectors(cuts, columns)
  expect_gt(length(selectors), 0L)
  for (selector in selectors) {
    flags <- suppressWarnings(cier_flag(scores, cuts, selector = selector))
    rows <- cuts$cutoffs[cuts$cutoffs$selector == selector, , drop = FALSE]
    # Liveness, on both sides. Some cell was evaluated, or every assertion below compares
    # an all-NA matrix with an all-TRUE mask and the sweep proves nothing; and some fence
    # went unresolved, or the abstention half of it is never reached.
    expect_gt(sum(!is.na(flags$flag)), 0L, label = selector)
    expect_gt(sum(is.na(flags$columns$cutoff)), 0L, label = selector)
    for (column in columns) {
      cut <- rows$cutoff[rows$column == column]
      expect_length(cut, 1L)                   # every index here is one-sided, one fence
      # A cell is unevaluated when the respondent has no score OR when no cut was
      # resolved for the column. Both are NA, and neither is ever a FALSE.
      unevaluated <- unname(is.na(scores$value[, column])) | is.na(cut)
      expect_identical(unname(is.na(flags$flag[, column])), unevaluated,
                       info = paste(selector, column))
    }
    # A fence that resolved nothing clears nobody: the column is unevaluated end to end,
    # counted against the whole sample rather than against whoever happened to be scored.
    unresolved <- is.na(flags$columns$cutoff)
    expect_identical(flags$columns$n_cleared[unresolved],
                     rep(0L, sum(unresolved)), info = selector)
    expect_identical(flags$columns$n_unevaluated[unresolved],
                     rep(nrow(scores$value), sum(unresolved)), info = selector)
    # And the tail is named only where a flag was actually cast.
    expect_identical(as.vector(is.na(flags$tail)), !(flags$flag %in% TRUE))
  }
})

test_that("no combination rule reads an abstaining component as a vote against", {
  # Swept over every threshold the record admits and over the review budget, because the
  # two rules fail differently: kappa would clear a respondent whose unknowns could still
  # carry them over, and the budget would sweep them into the remainder to make the
  # workload add up.
  scores <- abst_blinded()
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
  base <- suppressWarnings(cier_flag(scores, cuts, selector = "percentile"))
  n_components <- ncol(base$votes)
  expect_gt(n_components, 2L)
  # The collapse itself, against its definition rather than against another collapse.
  for (g in colnames(base$votes)) {
    members <- base$flag[, base$columns$column[base$columns$component == g],
                         drop = FALSE]
    fired <- rowSums(members, na.rm = TRUE) > 0L
    silent <- rowSums(is.na(members)) > 0L
    expect_identical(base$votes[, g], ifelse(fired, TRUE, ifelse(silent, NA, FALSE)),
                     info = g)
  }
  rules <- c(lapply(seq_len(n_components), function(k) list(kappa = k)),
             lapply(c(0.01, 0.05, 0.2), function(s) list(rule = "joint", share = s)))
  for (spec in rules) {
    flags <- suppressWarnings(do.call(cier_flag, c(list(scores, cuts,
                                                        selector = "percentile"), spec)))
    ev <- flags$evidence
    # The denominator never shrinks: it is every component the record carries, for
    # everybody, however many of them could speak for this respondent.
    expect_identical(unique(ev$n_components), n_components)
    expect_identical(ev$n_positive, as.integer(rowSums(flags$votes, na.rm = TRUE)))
    expect_identical(ev$n_unresolved, as.integer(rowSums(is.na(flags$votes))))
    expect_identical(ev$n_resolved, ev$n_components - ev$n_unresolved)
    # Nobody is cleared whose unresolved components could have carried them over. This is
    # the whole substitution, one level up: `cleared` is a claim about evidence that was
    # LOOKED at, and an abstention is not that.
    cleared <- ev$verdict %in% FALSE
    optimistic <- ev$n_positive[cleared] + ev$n_unresolved[cleared]
    if (!is.null(spec$kappa)) {
      expect_true(all(optimistic < spec$kappa))
    } else if (any(ev$verdict %in% TRUE)) {
      # The budget's line sits inside the positives, so the count at the boundary is the
      # lowest one taken. A cleared respondent could not have reached it even if every
      # unresolved component of theirs had come back positive.
      expect_true(all(optimistic <= min(ev$n_positive[ev$verdict %in% TRUE])))
    } else {
      expect_true(all(ev$n_unresolved[cleared] == 0L))
    }
    expect_identical(is.na(ev$verdict), ev$status == "undetermined")
  }
})

test_that("a component nobody could evaluate is unresolved, never a zero", {
  # The state the panel is actually in here: two of its four components abstain for every
  # respondent. Neither may collapse to a negative vote, neither may leave the denominator,
  # and neither may be dropped from the ranking the review budget cuts on -- a count over
  # "the components that worked" is the shrinking denominator in another spelling.
  scores <- abst_blinded()
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
  flags <- suppressWarnings(cier_flag(scores, cuts, selector = "percentile", kappa = 1))
  n <- nrow(scores$value)
  dead <- flags$components$component[flags$components$n_unresolved == n]
  expect_setequal(dead, c("straightlining", "cier_psychant"))
  for (g in dead) {
    expect_true(all(is.na(flags$votes[, g])), info = g)
    expect_identical(flags$components$n_positive[flags$components$component == g], 0L)
  }
  # Present in the denominator, absent from the resolved count, and never a clearance.
  expect_identical(unique(flags$evidence$n_components),
                   nrow(flags$components))
  expect_true(all(flags$evidence$n_unresolved >= length(dead)))
  expect_identical(sum(flags$evidence$status == "cleared"), 0L)
  # The review budget ranks on the resolved count and reports how many were resolved, so a
  # respondent the dead components might have flagged is undetermined rather than cleared.
  joint <- suppressWarnings(cier_flag(scores, cuts, selector = "percentile",
                                      rule = "joint", share = 0.05))
  expect_true(all(joint$evidence$n_resolved <= nrow(flags$components) - length(dead)))
  expect_false(any(joint$evidence$verdict %in% FALSE))
})

test_that("the collapse fails the moment an abstaining member votes against", {
  # Mutation: read the dead components as negative votes -- the two-valued OR. Every count
  # still adds up, so nothing else in the record objects; what changes is that respondents
  # nobody could evaluate come back cleared.
  scores <- abst_blinded()
  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
  flags <- suppressWarnings(cier_flag(scores, cuts, selector = "percentile", kappa = 1))
  mutant <- flags$votes
  mutant[is.na(mutant)] <- FALSE
  verdict <- rowSums(mutant) >= 1L
  expect_gt(sum(!verdict), 0L)
  expect_identical(sum(flags$evidence$verdict %in% FALSE), 0L)
  expect_false(identical(verdict, flags$evidence$verdict))
})

# ---- 7. the mirror: a cut the statistic could not have reached ---------------
#
# The doctrine's other direction, and the one it cannot catch by itself. A rule that
# resolves a number outside the range the score can take flags nobody and reports a healthy
# status, so the zero is a property of the threshold rather than of the sample -- a FALSE
# standing in for "could not have been evaluated". Swept here rather than sampled, because
# a cutoff record resolves EVERY admissible rule by default and any of them can land there.

# A short battery in two-item scales. At scale resolution two items make almost every
# robust fence unreachable by construction, which is where this bites in practice. The
# responses follow the items frame rather than repeating its width, so the two cannot come
# apart.
abst_short_items <- function(scales = 4L) {
  data.frame(scale = rep(paste0("s", seq_len(scales)), each = 2L), reverse_keyed = FALSE,
             max = 5L, stringsAsFactors = FALSE)
}

abst_short_responses <- function(items = abst_short_items(), n = 120L) {
  j <- nrow(items)
  responses <- withr::with_seed(20260817L, {
    t(vapply(seq_len(n), function(i) as.numeric(sample.int(5L, j, TRUE)), numeric(j)))
  })
  responses[1:4, ] <- 3                        # a few straightliners, to skew the tail
  responses
}

# The two-item-scale IRV record the mirror bites on, scored once for the three tests that
# read it.
abst_short_scored <- function(by = "scale", methods = "cier_irv") {
  items <- abst_short_items()
  suppressWarnings(suppressMessages(
    cier_score(abst_short_responses(items), items, by = by, methods = methods)
  ))
}

test_that("every resolved cut outside its column's range is a fence, and says so", {
  # The sweep, over every admissible selector at both resolutions. A cut a respondent could
  # have produced is plain "ok". A cut they could not is answered by the selector's family:
  # only a fence built from these very scores may resolve, and when it does it carries the
  # marker and the bound rather than a healthy zero.
  for (by in c("survey", "scale")) {
    scores <- abst_short_scored(by, methods = c("cier_longstring", "cier_irv"))
    cuts <- suppressWarnings(cier_find_cutoff(scores))
    ranges <- lapply(scores$diagnostics, `[[`, "attainable")
    # Finite, so the one non-abstaining "flags nobody" outcome the package has -- a rule
    # that evaluated everybody at an infinite threshold -- is not read as an out-of-range
    # cut. It is a decision rather than a failure to reach one.
    resolved <- is.finite(cuts$cutoffs$cutoff)
    expect_gt(sum(resolved), 0L)
    marked <- 0L
    for (i in which(resolved)) {
      row <- cuts$cutoffs[i, ]
      range <- ranges[[row$column]]
      if (is.null(range)) next
      info <- paste(by, row$column, row$selector, row$direction)
      if (cutoff_is_attainable(row$cutoff, range, row$direction)) {
        expect_identical(row$status, "ok", info = info)
        next
      }
      marked <- marked + 1L
      expect_false(range_veto_abstains(row$family), info = info)
      expect_identical(row$status, "fence_beyond_support", info = info)
      # Resolved, so it carries no reason and a real burden -- of zero, because no
      # respondent could have reached it.
      expect_identical(row$reason, NA_character_, info = info)
      expect_identical(row$n_flagged, 0L, info = info)
      expect_false(is.na(cuts$diagnostics[[i]]$range_max), info = info)
    }
    expect_gt(marked, 0L)
  }
})

test_that("an imported threshold past the range still abstains, and clears nobody", {
  # The half of the veto that does not move. A published number this instrument cannot
  # reach never applied here, so the cutoff is withdrawn, the reason says why, and the
  # flags stay NA -- a FALSE would say the rule looked at the respondent.
  scores <- abst_short_scored(by = "survey", methods = "cier_longstring")
  bound <- scores$diagnostics[[1L]]$attainable$max
  cuts <- suppressWarnings(
    cier_find_cutoff(scores, method = cier_cutoff("literal", value = bound + 4))
  )
  expect_identical(cuts$cutoffs$status, "threshold_outside_attainable_range")
  expect_identical(cuts$cutoffs$cutoff, NA_real_)
  expect_identical(cuts$cutoffs$n_flagged, NA_integer_)
  expect_match(cuts$cutoffs$reason, "outside the attainable range")
  expect_false(is.na(cuts$diagnostics[[1L]]$range_max))
  flags <- suppressWarnings(cier_flag(scores, cuts, selector = "literal"))
  expect_true(all(is.na(flags$flag)))
})

test_that("a fence past a short scale's ceiling clears the scored and abstains on the rest", {
  # The case named: the adjusted boxplot and the MAD fence on a lattice-valued index at
  # scale resolution. Two items cap the attainable spread and both fences resolve above it.
  # The rule DID measure everyone it could, so a scored respondent is genuinely cleared --
  # and an unscored one is still NA, because that respondent has no value to compare.
  items <- abst_short_items()
  responses <- abst_short_responses(items)
  responses[5:8, ] <- NA_real_                 # nobody scores IRV on an unanswered row
  scores <- suppressWarnings(suppressMessages(
    cier_score(responses, items, by = "scale", methods = "cier_irv")
  ))
  scored <- !is.na(scores$value[, 1L])
  expect_true(any(scored) && any(!scored))
  for (selector in c("mad", "adjbox")) {
    cuts <- suppressWarnings(cier_find_cutoff(scores, method = selector))
    upper <- cuts$cutoffs[cuts$cutoffs$direction == "upper", , drop = FALSE]
    # One upper fence per scale, or `all()` over nothing reports the sweep as green.
    expect_identical(nrow(upper), length(unique(items$scale)), info = selector)
    expect_true(all(upper$status == "fence_beyond_support"), info = selector)
    expect_true(all(upper$n_flagged == 0L), info = selector)
    flags <- suppressWarnings(cier_flag(scores, cuts, selector = selector))
    at <- flags$columns$direction == "upper"
    fences <- flags$fences[, at, drop = FALSE]
    expect_true(all(fences[scored, ] %in% FALSE), info = selector)
    expect_true(all(is.na(fences[!scored, ])), info = selector)
    expect_identical(unique(flags$columns$n_cleared[at]), sum(scored), info = selector)
  }
})

test_that("the marked fence is the one that would otherwise report a healthy zero", {
  # Mutation: take the fence and read it as a bare number. It is finite, it flags nobody,
  # and nothing in the number says that no respondent could have tripped it -- which is
  # exactly the zero the marker exists to qualify.
  scores <- abst_short_scored()
  values <- scores$value[, 1L]
  bound <- scores$diagnostics[[1L]]$attainable$max
  fence <- mad_fence(values, "upper")$cutoff
  expect_gt(fence, bound)
  expect_identical(sum(values >= fence, na.rm = TRUE), 0L)
  expect_false(cutoff_is_attainable(fence, scores$diagnostics[[1L]]$attainable, "upper"))
})
