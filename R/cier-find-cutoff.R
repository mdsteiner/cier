# cier_find_cutoff(): the cutting verb, and the `cier_cutoffs` record. The rules
# themselves are in R/cutoff-*.R and the record's grain is R/cier-score.R's; nothing here
# computes a score or produces a flag.
#
# ONE ROW PER (SCORE COLUMN x SELECTOR x TAIL), AND BY DEFAULT EVERY SELECTOR THE CELL
# ADMITS. `method = NULL` is not "some sensible rule": it is all of them. A menu of
# uncalibrated rules behind an argument is a trap -- a user runs several and keeps
# whichever burden looks right -- and the honest answer to "where should I cut?" is the
# spread across the rules that could cut, with each rule's promise beside its number.
# Eligibility is already decided and a selector is a near-free function of a sorted vector,
# so showing all of them costs almost nothing and hides nothing.
#
# THE TAIL IS PART OF THE KEY because an index can be suspicious in both, and the two ends
# are two answers rather than one: a rule can cut one and decline the other, and each end
# has its own level, its own burden and its own tie mass. A review budget is SPLIT between
# the tails and a hyperparameter is not -- a budget is a level, and asking for the same
# level twice would spend it twice, where halving a fence width would be a different rule
# at each end. Halving is not a workload guarantee: each half is rounded up on its own
# tail and a tie mass on either cut is spent whole, so the two burdens sum to at least the
# budget and can far exceed it, which is why both are on the record rather than
# summarised. Admissibility is registered at (index, resolution, tail): a two-sided index
# admits only the selectors with a defined two-sided form.
#
# BOTH REALISED BURDENS ARE ON THE RECORD, as `n_flagged` (under this cut's comparator) and
# `n_tied` (the mass exactly on it). q_>=(c) and q_>(c) differ by exactly P(S = c), so the
# pair is stored rather than a third count, and they cannot come apart. Where a review
# budget falls strictly between them it is unattainable by any threshold treating equal
# scores equally; cier reports both bounds and never splits a tie to reach it.
#
# A CONVENTIONAL THRESHOLD CARRIES ITS UNIT OF APPLICATION. A published number was
# calibrated on a whole survey or on a single scale, and applying it to the other is a
# different rule whose burden is not comparable with the studies that used it. `unit` is
# recorded and reported, never enforced: which object to apply it to is the analyst's
# decision, and cier's part is to say what the decision costs.
#
# THE `promises` COLUMN IS WHAT THE RECORD IS FOR. A cutoff is a number; what a reader
# needs beside it is the claim it entitles them to make. cutoff_promises() composes the
# family's promise with the selector's level clause, so a review budget can never be read
# as an error rate -- and conformal's exchangeability condition rides in the same column,
# because a condition that VOIDS a promise belongs where the promise is read.
#
# A REFUSAL IS NOT AN ABSTENTION HERE EITHER. A selector this call cannot supply the input
# for -- a Monte-Carlo null the record was not asked to carry, a calibration sample nobody
# passed -- produces NO ROW and is logged on `$refusals`. A selector that could have cut
# here and did not produces a row with `cutoff = NA` and the reason it gave. Folding either
# into the other would make "this rule was never asked" and "this rule looked and declined"
# the same cell. `as.data.frame()` is the abstention half alone, because it is `$cutoffs`
# itself: a refusal has no cut, no burden and no tail, so a row for it would be empty in
# every column a reader came for.
#
# TWO SUMMARY CONDITIONS, AND NO PER-CELL ONE. Every condition a selector raises on its
# way to a number is collected here rather than signalled, because a default battery
# resolves hundreds of cells and a warning apiece would bury the report the record exists
# to give. Collected is not the same as lost: the abstentions leave one condition naming
# every cell that could not cut, and the cuts that RESOLVED but are worth a second look
# leave another naming every cell that did. Both read the same cause off the same row the
# printed record does, so a script's handler and a reader's screen cannot come to disagree.
# Neither becomes a column: every note is derived from the row it is about, so a prose
# column would restate `status` and the two burdens in a form nothing can filter on.
#
# `mc_null` IS THE REFUSAL WORTH READING TWICE, because whether it is one depends on the
# call rather than on the selector. Its reference distribution can only be simulated by the
# owning index, which does so at scoring time and only when asked
# (`control = list(cier_gnormed = list(null_reps = ))`), so it travels here on the score
# record's diagnostics. A record carrying one cuts with it; a record carrying none refuses,
# and the refusal names the option rather than reporting a dead end.

# Assemble a cier_cutoffs. `cutoffs` is the per-cell frame, `diagnostics` a parallel list
# holding whatever each selector's kernel computed, `refusals` the selectors this call
# could not supply. `fingerprint` identifies the scores the cuts were taken on, so
# cier_flag() cannot pair them with another sample's values. `bare` records that the scores
# came in as a plain vector and `withheld` why a column that could have had an attainable
# bound has none -- both are checks that did NOT run, which print() states rather than
# leaving the weaker answer looking like the stronger one.
new_cier_cutoffs <- function(cutoffs, diagnostics, refusals, by, n, fingerprint,
                             bare = FALSE, withheld = NA_character_) {
  validate_new_cier_cutoffs(cutoffs, diagnostics)
  # NAMED BY THE CELL THEY BELONG TO, derived from the frame rather than carried alongside
  # it, so a name cannot come to describe a different row than the one beside it. The list
  # stays parallel to `$cutoffs` and is still indexable by position; the names are what
  # spare a reader a three-column `which()` to reach one rule's evidence. A record with no
  # cell at all flattens to NULL, which takes no names.
  diagnostics <- diagnostics %||% list()
  names(diagnostics) <- cutoff_cell_labels(cutoffs)
  structure(
    list(cutoffs = cutoffs, diagnostics = diagnostics, refusals = refusals,
         by = by, n = n, fingerprint = fingerprint, bare = bare, withheld = withheld),
    class = "cier_cutoffs"
  )
}

# Contract guard: one diagnostics entry per row, and the abstention pairing this record's
# half of the doctrine rests on -- an unresolved cutoff carries exactly one reason, and a
# resolved one carries none. TWO STATUSES ARE WHY THE PAIRING IS ON THE CUTOFF AND NOT ON
# THE STATUS: `alpha_unattainable` resolves a +/-Inf cutoff and `fence_beyond_support` a
# fence past the range the score can reach, and everyone was evaluated against both -- so
# neither is "ok" and neither is an abstention.
validate_new_cier_cutoffs <- function(cutoffs, diagnostics) {
  statuses <- c("ok", "alpha_unattainable", .cier_fence_status,
                cier_cutoff_statuses())
  ok <- all(c(
    is.data.frame(cutoffs), length(diagnostics) == nrow(cutoffs),
    identical(is.na(cutoffs$cutoff), !is.na(cutoffs$reason)),
    !anyNA(cutoffs$status), all(cutoffs$status %in% statuses)
  ))
  if (!ok) {
    cier_abort(
      "cier_error_state",
      c("Invalid {.cls cier_cutoffs} construction (internal contract).",
        "i" = "Every unresolved cutoff ({.code is.na(cutoff)}) carries exactly one \\
               {.field reason}, and every {.field status} is a declared one.")
    )
  }
  invisible(NULL)
}

# ---- the two shapes a cut can be asked of ------------------------------------

# The score columns to cut, in one internal form whichever way they arrived: `value` a
# matrix of columns, `methods` one row per column, `ranges` each column's attainable range
# or NULL. A bare numeric vector is one column whose tail the CALLER has to name, because no
# registry row says which of its ends is the suspicious one; on a record the tail is the
# index's own and naming it again is refused rather than honoured, since a score's
# suspicious end is a property of the statistic.
cutoff_score_view <- function(scores, direction, call, require_direction = TRUE) {
  if (inherits(scores, "cier_scores")) {
    if (!is.null(direction)) {
      cier_abort(
        "cier_error_input",
        c("{.arg direction} cannot be set on a {.cls cier_scores} record.",
          "i" = "Which tail is suspicious is a property of each index and is already \\
                 on the record; cutting the other one would be a different statistic \\
                 under the same name.",
          "i" = "Pass a bare numeric vector to cut a tail you name yourself."),
        data = list(arg = "direction", observed = direction), call = call
      )
    }
    return(list(value = scores$value, methods = scores$methods, by = scores$by,
                ranges = lapply(scores$diagnostics, function(d) d$attainable),
                # The reference distribution mc_null cuts against, per column. Only the
                # person-fit indices can produce one, and only when asked for it.
                nulls = lapply(scores$diagnostics, function(d) d$null_scores),
                # Why a column that could have had an attainable bound has none, so the
                # cut-offs can report the check that did not run.
                withheld = vapply(scores$diagnostics,
                                  function(d) d$range_withheld %||% NA_character_,
                                  character(1L)),
                bare = FALSE))
  }
  check_score_vector(scores, "scores", call = call)
  # Anything the caller supplied is validated as a tail; only an ABSENT one falls through,
  # and then only for the caller that already has the cutoffs (cier_flag) and reads each
  # tail off them rather than making the user say it twice.
  if (!is.null(direction)) {
    check_choice(direction, "direction", cier_index_tails(), call = call)
  } else if (require_direction) {
    cier_abort(
      "cier_error_input",
      c("{.arg direction} is required when {.arg scores} is a bare numeric vector.",
        "i" = "Nothing says which tail of an unlabelled score is the suspicious one: \\
               {.val upper} flags high values, {.val lower} low ones, {.val both} cuts \\
               each tail and records which one flagged.",
        "i" = "Pass a {.cls cier_scores} from {.fn cier_score} to take each index's \\
               own tail."),
      data = list(arg = "direction"), call = call
    )
  } else {
    direction <- NA_character_
  }
  list(
    value = matrix(as.numeric(scores), ncol = 1L,
                   dimnames = list(NULL, "score")),
    methods = data.frame(column = "score", method = NA_character_,
                         scale = NA_character_, direction = direction,
                         resolution = NA_character_, n_items = NA_integer_,
                         stringsAsFactors = FALSE),
    # A bare vector carries no design, so nothing bounds what its statistic could have
    # reached and the range veto has nothing to apply -- and no index stands behind it to
    # have simulated a null.
    by = "survey", ranges = list(NULL), nulls = list(NULL),
    withheld = NA_character_, bare = TRUE
  )
}

# Every selector one score column can be cut with. On a record this is the (index x
# selector) admissibility the eligibility layer and cier_prepare() already use, so the
# cells reported before scoring are the cells cut afterwards; on a bare vector it is every
# user-selectable rule defined for the tail that reads nothing but the scores.
cutoff_admissible <- function(view, i) {
  if (!view$bare) {
    return(index_cutoff_methods(cier_method_spec(view$methods$method[[i]])))
  }
  specs <- cier_cutoff_specs()
  usable <- specs$user_selectable & cuts_any_index(specs$input) &
    selector_cuts_tail(specs, view$methods$direction[[i]])
  specs$method[usable]
}

# Why this call cannot supply an admissible selector's input, or NA when it can. Every cause
# is a property of the CALL rather than of the scores, which is what makes them refusals:
# ask again with the missing input and the rule runs. A rule that RAN and declined is a
# different answer and gets a row.
#
# The DATA a selector cannot be built without is read off the registry's `required` column
# rather than named here, and it is looked for wherever this call could carry it -- on the
# spec the caller built as well as in the call-wide knobs, since a spec is a complete
# description of one rule and refusing it for want of what it already holds would be a
# refusal about nothing.
cutoff_refusal <- function(selector, request, view, i, knobs) {
  row <- cier_cutoff_spec_row(selector)
  if (identical(row$input, "calibration") && is.null(view$nulls[[i]])) {
    return(paste("its reference distribution is simulated by the owning index, and this",
                 "score record carries none; re-score asking for one, e.g.",
                 "`cier_score(x, control = list(cier_gnormed = list(null_reps = 1000)))`"))
  }
  # `fixed` states its threshold as a fraction of the scoring unit's item count, so it
  # needs one; a bare score vector carries no design and no item count.
  if (identical(selector, "fixed") && is.na(view$methods$n_items[[i]])) {
    return(paste("it cuts at a fraction of the item count, which a bare score vector does",
                 "not carry; cut a `cier_scores` record, or name the threshold with",
                 "`cier_cutoff(\"literal\", value = )`"))
  }
  supplied <- c(names(cutoff_request_params(request)), names(knobs))
  absent <- setdiff(cier_cutoff_required_params(row), supplied)
  if (length(absent) == 0L || !is.na(conventional_default(selector, view, i))) {
    return(NA_character_)
  }
  .cier_required_param_reasons[[absent[[1L]]]]
}

# What a caller's own spec already carries, or nothing where the rule arrived as a name.
cutoff_request_params <- function(request) {
  if (is_cier_cutoff_spec(request)) request$params else list()
}

# Why a required hyperparameter cannot be defaulted. Both are DATA rather than knobs, which
# is why there is no number cier could put there.
.cier_required_param_reasons <- c(
  calib = paste("no calibration sample was supplied; pass one clean sample's scores on",
                "this index's own scale as `calib`"),
  value = paste("no threshold was supplied and this index registers no published one;",
                "pass the number as `cier_cutoff(\"literal\", value = )`")
)

# The conventional level this index registers for `selector`, or NA. A published number is
# calibrated for one index and one selector, so it is read off the method registry only
# where that index names this selector as its conventional threshold -- `fixed`'s fraction
# on the longest string, `literal`'s rapid-page count on page time.
conventional_default <- function(selector, view, i) {
  method <- view$methods$method[[i]]
  if (is.na(method)) {
    return(NA_real_)
  }
  row <- cier_method_spec(method)
  if (identical(row$default_cutoff_method, selector)) row$default_cutoff_value else NA_real_
}

# The resolver for a selector that does not read the score vector, or NULL for the rest.
# Three are reachable from a score record: the chi-square reference, whose degrees of
# freedom are the item count of the block the score was taken over; and the two conventional
# thresholds, which read a number rather than any data at all.
cutoff_bridge <- function(selector, spec, view, i, seed = NULL, tail = NULL) {
  n_items <- view$methods$n_items[[i]]
  switch(
    selector,
    chisq   = function(rate) as.numeric(stats::qchisq(1 - rate, df = n_items)),
    fixed   = function(rate) resolve_fixed_cutoff(rate, n_items),
    literal = function(rate) as.numeric(spec$params$value),
    # THE ONE STOCHASTIC BRIDGE. The cutoff is a BAGGED tail quantile of the null, so it
    # draws random numbers where every other selector is a pure function of a sorted vector.
    #
    # KEYED BY THE COLUMN'S NAME AND TAIL, NEVER BY ITS POSITION. A positional key makes the
    # substream a function of which OTHER columns the call asked for: drop one and every
    # later column shifts down, so the same index cut from the same scores answers
    # differently in a call that scored fewer methods. Measured before this was keyed by
    # name: cier_ht's cutoff moved from -0.0308 to -0.0299 when cier_gnormed was dropped
    # from the same call. That is the failure the substream doctrine exists to prevent.
    # `tail` is the cell's own tail rather than the index's registered direction: a cell is
    # resolved once per tail, and reading the index's direction would cut the same tail
    # twice on any two-sided index registered here later.
    mc_null = function(rate) {
      key <- paste0("mc_null:", view$methods$column[[i]], ":", tail)
      with_local_seed(
        if (is.null(seed)) NULL else derive_stream_seed(seed, key),
        function() mc_null_threshold(view$nulls[[i]], tail, rate)$cutoff
      )
    },
    NULL
  )
}

# ---- resolving one cell ------------------------------------------------------

# Route `...` to the selectors that accept each name. A knob is passed only to a selector
# that takes it, which is what lets one call set `share` for the review budget and `alpha`
# for the calibrated rules without either meaning the other; a name no selector accepts is
# a typed error rather than a knob that silently does nothing.
cutoff_knobs <- function(dots, call) {
  if (length(dots) == 0L) {
    return(list())
  }
  check_unique_names(names(dots), "...", call = call)
  specs <- cier_cutoff_specs()
  rows <- specs[specs$user_selectable, , drop = FALSE]
  allowed <- unique(c(stats::na.omit(rows$rate_arg),
                      split_registry_field(rows$params)))
  reject_unknown_keys(names(dots), allowed, "...", "hyperparameter", call = call)
  dots
}

# Calibration scores are DATA on one index's scale, so one call carrying them can cut one
# score column. Refused rather than broadcast: handing longstring's clean scores to an
# IRV column resolves a perfectly healthy-looking cutoff off the wrong axis, and nothing
# downstream could tell.
check_calib_one_column <- function(dots, requests, view, call) {
  on_spec <- any(vapply(requests, function(r) {
    !is.null(cutoff_request_params(r)$calib)
  }, logical(1L)))
  if ((is.null(dots$calib) && !on_spec) || ncol(view$value) <= 1L) {
    return(invisible(NULL))
  }
  cier_abort(
    "cier_error_input",
    c("{.arg calib} cuts one score column, but {.arg scores} carries \\
       {ncol(view$value)}: {.val {view$methods$column}}.",
      "i" = "Calibration scores are on ONE index's scale, so cutting a whole battery \\
             with them would read every other index off the wrong axis.",
      "i" = "Cut that column alone -- {.code cier_find_cutoff(scores$value[, \\
             \"<column>\"], direction = , calib = )} -- or leave {.arg calib} out and \\
             {.val conformal} is listed as unavailable rather than resolved wrongly."),
    data = list(arg = "calib", observed = view$methods$column), call = call
  )
}

selector_knobs <- function(dots, row) {
  dots[intersect(names(dots), selector_knob_names(row))]
}

selector_knob_names <- function(row) {
  c(if (!is.na(row$rate_arg)) row$rate_arg, cier_cutoff_params(row))
}

# A knob no rule in this call could use is an error, not a knob that quietly did nothing.
# Routing by name is what lets `share` and `alpha` travel in one call without either
# standing in for the other, and the price of that is saying so when a name lands nowhere
# -- `alpha` beside `method = "percentile"` is a level that rule does not have, which is
# exactly the confusion the package refuses. A rule given as a spec is already complete, so
# it does not count as a taker: a knob whose only rule arrived that way was ignored.
check_knobs_used <- function(dots, rows, requests, call) {
  if (length(dots) == 0L || nrow(rows) == 0L) {
    return(invisible(NULL))
  }
  takers <- Filter(function(selector) !is_cier_cutoff_spec(requests[[selector]]),
                   unique(rows$selector))
  used <- unique(unlist(lapply(takers, function(selector) {
    selector_knob_names(cier_cutoff_spec_row(selector))
  })))
  unused <- setdiff(names(dots), used)
  if (length(unused) == 0L) {
    return(invisible(NULL))
  }
  cier_abort(
    "cier_error_input",
    c("No rule in this call takes {.arg {unused}}.",
      "i" = "The rules cut here are {.val {unique(rows$selector)}}; a rule passed as a \\
             {.fn cier_cutoff} spec carries its own knobs and takes none from {.arg ...}.",
      "i" = "{.arg share} is a review budget, {.arg alpha} a calibrated level and \\
             {.arg frac} a multiplier on a sample statistic; they are different \\
             quantities and never interchangeable."),
    data = list(arg = unused, observed = unused), call = call
  )
}

# Build one selector's spec, blaming the verb the user called rather than the constructor
# it delegates to: cier_cutoff() names itself in its errors, and nobody called it here.
# A spec the caller built is passed through untouched -- it is already a complete
# description of one rule, so the call-wide knobs have nothing to add to it.
#
# A CONVENTIONAL THRESHOLD THE CALLER DID NOT SET FALLS BACK TO THE INDEX'S, never to the
# selector's: `fixed` and `literal` carry published numbers, and which number is published
# is a fact about the index rather than about the rule.
cutoff_build_spec <- function(selector, request, dots, tie, view, i, call) {
  if (is_cier_cutoff_spec(request)) {
    return(request)
  }
  row <- cier_cutoff_spec_row(selector, user_only = TRUE, call = call)
  # A selector whose validity depends on its comparator keeps it (conformal is strict or
  # it is not conformal), so a call-wide `tie` reaches every other rule and not that one.
  args <- c(list(method = selector), selector_knobs(dots, row),
            conventional_knob(selector, row, dots, view, i),
            if (!is.null(tie) && is.na(row$forced_tie)) list(tie = tie))
  tryCatch(do.call(cier_cutoff, args),
           cier_error_input = function(e) cier_reraise(e, call))
}

# The published number this index registers for a conventional selector, under the name
# that selector reads it by, or nothing where the caller set one or none is registered.
conventional_knob <- function(selector, row, dots, view, i) {
  if (!identical(row$family, "conventional")) {
    return(NULL)
  }
  name <- if (identical(selector, "literal")) "value" else row$rate_arg
  if (is.na(name) || !is.null(dots[[name]])) {
    return(NULL)
  }
  level <- conventional_default(selector, view, i)
  if (is.na(level)) NULL else stats::setNames(list(level), name)
}

# `method` normalised to one entry per rule, named by selector id: a rule name, or a spec
# from cier_cutoff() carrying its own knobs. One entry per selector, because the record is
# keyed by (score column x selector) and two rows under one key would leave cier_flag()
# with no way to say which of them flagged.
cutoff_requests <- function(method, call) {
  if (is.null(method)) {
    return(NULL)
  }
  entries <- if (is_cier_cutoff_spec(method)) list(method) else as.list(method)
  ids <- vapply(entries, function(entry) {
    if (is_cier_cutoff_spec(entry)) {
      entry$method
    } else if (rlang::is_string(entry)) {
      entry
    } else {
      cier_abort(
        "cier_error_input",
        c("{.arg method} takes cutoff rule names or specs from {.fn cier_cutoff}, \\
           not {.cls {class(entry)}}.",
          "i" = "{.code NULL} resolves every rule the scores admit."),
        data = list(arg = "method", observed = entry), call = call
      )
    }
  }, character(1L))
  if (anyDuplicated(ids) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg method} names {.val {unique(ids[duplicated(ids)])}} more than once.",
        "i" = "One row per rule per score column, so two settings of one rule need two \\
               calls -- and comparing them is the comparison worth writing down."),
      data = list(arg = "method", observed = ids), call = call
    )
  }
  stats::setNames(entries, ids)
}

# Run a resolution with its conditions collected instead of signalled. Under the default
# every admissible rule runs, so most calls abstain somewhere and a warning per cell would
# bury the report the record exists to give: the causes are collected here, recorded on
# the row, and raised once for the whole call. `cier_warning` is the right net because
# every condition this layer raises is one.
capture_cutoff_conditions <- function(expr) {
  notes <- list()
  value <- withCallingHandlers(
    expr,
    cier_warning = function(w) {
      notes[[length(notes) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, notes = notes)
}

# The status and reason a resolution reached, read off the condition that CARRIES one
# rather than off the first one raised: a cut can warn on its way (a fence that flags a
# majority, a level no calibration size can attain) and still resolve, and only the
# abstention payload names a status. `reason` is the short cause phrase that goes beside
# an unresolved cutoff, so a cutoff that resolved carries none whatever it warned about.
cutoff_outcome <- function(resolved, notes) {
  payloads <- lapply(notes, cier_condition_data)
  named <- Filter(function(p) !is.null(p$status), payloads)
  payload <- if (length(named) == 0L) list() else named[[1L]]
  list(status = payload$status %||% "ok",
       reason = if (is.na(resolved$cutoff)) {
         payload$reason %||% "the rule resolved no cutoff"
       } else {
         NA_character_
       })
}

# What a cut warned about, or is worth saying, while still resolving -- the diagnostics that
# are not abstentions and would otherwise be lost, since this verb collects conditions
# instead of signalling them.
#
# Four, in the order they bite. A FENCE BEYOND THE ATTAINABLE RANGE is the one a reader is
# least able to see for themselves, since its row carries a finite cut, a healthy zero and
# no reason. A cut that flags a majority can mean a genuinely low-quality sample and can
# mean a cut that landed at or below the careful bulk of a bimodal one, and the burden alone
# does not say which. A REVIEW BUDGET STRADDLED BY A TIE MASS is unattainable by any
# threshold treating equal scores equally, and cier will not split a tie at random to reach
# it -- so both bounds are reported and neither is chosen. And a conventional threshold
# applied to a unit it was not calibrated on is a different rule from the published one,
# whatever its burden looks like.
cutoff_watch_note <- function(row) {
  if (is.na(row$cutoff)) {
    return(NA_character_)
  }
  if (identical(row$status, "alpha_unattainable")) {
    return(paste("the level is unattainable at this calibration size, so the cut is",
                 "infinite and flags nobody"))
  }
  if (identical(row$status, .cier_fence_status)) {
    return(paste("the fence lies beyond the range this score can reach, so its zero",
                 "burden is a property of the threshold rather than of the sample",
                 "(`$diagnostics` holds the bound it passed)"))
  }
  # The unit mismatch comes FIRST among the rest, because it is a property of the rule
  # rather than of the burden -- and it can be the cause of a burden the majority note
  # would otherwise report as if the rule were the published one.
  unit <- mismatched_unit_note(row)
  if (!is.na(unit)) {
    return(unit)
  }
  if (row$n_scored > 0L && row$n_flagged > row$n_scored / 2) {
    return(paste("flags more than half the scored respondents -- a genuinely",
                 "low-quality sample, or a cut that landed at or below the careful",
                 "bulk of a bimodal one"))
  }
  straddled_budget_note(row)
}

# Every row's note, or NA where it has none. Rows as a list of columns, sliced with `[[`:
# `[.data.frame` rebuilds a one-row frame per cutoff, and this is walked over every row of
# a record a default battery fills with hundreds. Shared by print() and by the condition
# the verb raises, so the block a reader sees and the payload a script catches cannot
# drift apart.
cutoff_watch_notes <- function(rows) {
  cols <- as.list(rows)
  vapply(seq_len(nrow(rows)),
         function(i) cutoff_watch_note(lapply(cols, `[[`, i)), character(1L))
}

# The note a review budget the tie mass straddles gets: the two bounds, and the statement
# that no threshold reaches between them. NA where the budget is attainable, where the rule
# has no budget, or where nothing sits on the cut.
straddled_budget_note <- function(row) {
  if (!identical(row$rate_arg, "share") || row$n_scored == 0L ||
        is.na(row$n_tied) || row$n_tied == 0L) {
    return(NA_character_)
  }
  bounds <- if (identical(row$tie, "strict")) {
    c(row$n_flagged, row$n_flagged + row$n_tied)
  } else {
    c(row$n_flagged - row$n_tied, row$n_flagged)
  }
  target <- row$rate * row$n_scored
  if (target <= bounds[[1L]] || target >= bounds[[2L]]) {
    return(NA_character_)
  }
  # NO PER-CELL COUNTS IN THE SENTENCE. cutoffs_watch_lines() de-duplicates on the note
  # text, and a within-scale block holds one row per scale: baking this cell's numbers in
  # would print the same finding once per scale, which is the repetition that de-duplication
  # exists to prevent. The counts are on the record, beside the cut they belong to.
  sprintf(paste("share %s falls between the two burdens any threshold can reach, because",
                "respondents are tied on the cut. Both bounds are on the record as",
                "`n_flagged` and `n_tied`; cier reports them rather than splitting a tie",
                "at random"), format(row$rate))
}

# The note a published number applied to the wrong object gets.
mismatched_unit_note <- function(row) {
  applied <- if (is.na(row$scale)) "survey" else "scale"
  if (is.na(row$unit) || identical(row$unit, applied)) {
    return(NA_character_)
  }
  sprintf(paste("a published %s-level threshold applied to a %s. A number calibrated on",
                "one object is a different rule on the other, so the burden is not",
                "comparable with the studies that used it"),
          row$unit, applied)
}

# One (column x selector x TAIL) cell: the cut, what it flagged here, and the evidence
# behind both. The burden is counted through apply_flag(), the only producer of flags in the
# package, so the number printed beside a cutoff is the number cier_flag() will produce
# from it -- and it is NA rather than 0 where the rule abstained, since nobody was
# evaluated.
#
# `n_flagged` and `n_tied` ARE BOTH REALISED BURDENS, not one of them. `n_flagged` is the
# burden under the comparator this cut used and `n_tied` the mass sitting exactly on it, so
# the other bound is the two combined -- q_>=(c) and q_>(c) differ by exactly P(S = c), and
# on a lattice-valued score that difference is most of the burden. Storing the pair rather
# than a third count keeps them arithmetically inseparable.
find_cutoff_cell <- function(view, i, selector, tail, n_tails, request, dots, tie, call,
                             constants = selector_constants(selector), seed = NULL) {
  values <- view$value[, i]
  spec <- tail_spec(cutoff_build_spec(selector, request, dots, tie, view, i, call),
                    n_tails)
  spec_row <- constants$row
  captured <- capture_cutoff_conditions(
    spec_resolve(spec, values, spec_row, tail,
                 cutoff_bridge(selector, spec, view, i, seed, tail),
                 view$ranges[[i]], call)
  )
  resolved <- captured$value
  outcome <- cutoff_outcome(resolved, captured$notes)
  comparator <- resolved_tie(resolved)
  cut <- resolved$cutoff
  # Counted through apply_flag() rather than beside it, so the number printed here is the
  # number cier_flag() will produce; an unresolved cutoff evaluated nobody, so there is
  # nothing to count and nothing to allocate.
  n_flagged <- if (is.na(cut)) {
    NA_integer_
  } else {
    sum(apply_flag(values, cut, tail, comparator, call = call), na.rm = TRUE)
  }
  row <- data.frame(
    column = view$methods$column[[i]], method = view$methods$method[[i]],
    scale = view$methods$scale[[i]], selector = selector, family = spec_row$family,
    cutoff = cut, status = outcome$status, reason = outcome$reason,
    direction = tail, tie = comparator, rate = spec$rate,
    rate_arg = spec$rate_arg, unit = cutoff_unit(spec, spec_row),
    grid = resolved$provenance$grid,
    n_grid = resolved$provenance$n_grid, n_scored = sum(!is.na(values)),
    n_flagged = n_flagged,
    n_tied = if (is.na(cut)) NA_integer_ else sum(values == cut, na.rm = TRUE),
    promises = constants$promises, stringsAsFactors = FALSE
  )
  list(row = row, diagnostics = c(resolved$diagnostics,
                                  list(notes = vapply(captured$notes,
                                                      conditionMessage, character(1L)))))
}

# What a selector contributes to every cell it appears in, read once instead of once per
# (score column x tail): the registry row (which validates the whole registry on each
# access) and the promise sentence composed from it. A default call over a battery walks
# hundreds of cells and neither of these varies across them.
selector_constants <- function(selector) {
  list(row = cier_cutoff_spec_row(selector), promises = cutoff_promises(selector))
}

# One tail's spec. A LEVEL IS SPLIT ACROSS THE TAILS and a hyperparameter is not: asking
# for the same level at both ends would spend it twice, where halving a fence width or a
# search region would be a different rule in each tail rather than the same rule read at
# both ends. What halving does NOT do is fix the workload -- each half is rounded up
# against its own tail, and either tail can spend a whole tie mass -- so the realised
# burdens are reported per tail and never summed for the reader.
tail_spec <- function(spec, n_tails) {
  if (n_tails == 1L || is.na(spec$rate_arg) || is.na(spec$rate)) {
    return(spec)
  }
  spec$rate <- spec$rate / n_tails
  spec
}

# The object a conventional threshold was calibrated on, or NA where nothing says. A
# published number was calibrated on a whole survey or on a single scale, and applying it
# to the other is a different rule -- so it travels on the record rather than being assumed
# to match whatever unit the score was taken over.
#
# NOT DEFAULTED. `fixed` states its threshold as a fraction of the item count, which is a
# whole-instrument convention wherever an index registers one, so that is what the registry
# supplies. `literal` is a number the caller typed and cier knows nothing about what it was
# calibrated on; filling in "survey" there would assert a provenance nobody stated, and the
# mismatch note would then fire or stay silent on cier's guess rather than on the user's.
cutoff_unit <- function(spec, spec_row) {
  if (!identical(spec_row$family, "conventional")) {
    return(NA_character_)
  }
  spec$params$unit %||%
    if (identical(spec$method, "fixed")) cier_score_resolutions()[[1L]] else NA_character_
}

# ---- the verb ----------------------------------------------------------------

# The zero-row prototypes, so a call that cut nothing still returns a record with the
# schema every reader indexes into.
cutoffs_empty <- function() {
  data.frame(column = character(0L), method = character(0L), scale = character(0L),
             selector = character(0L), family = character(0L), cutoff = numeric(0L),
             status = character(0L), reason = character(0L), direction = character(0L),
             tie = character(0L), rate = numeric(0L), rate_arg = character(0L),
             unit = character(0L), grid = character(0L), n_grid = integer(0L),
             n_scored = integer(0L), n_flagged = integer(0L), n_tied = integer(0L),
             promises = character(0L), stringsAsFactors = FALSE)
}

cutoffs_refusals_empty <- function() {
  data.frame(column = character(0L), method = character(0L), scale = character(0L),
             selector = character(0L), reason = character(0L),
             stringsAsFactors = FALSE)
}

# Raise the abstentions once for the whole call, one cause phrase per unresolved cell in
# the payload and the distinct causes in the message. Once rather than per cell because
# under the default every admissible rule runs on every score, so a warning apiece would
# bury the record that reports them properly -- and the cells are named through
# {.val {}}, which renders a scale label carrying braces as the data it is.
warn_cutoff_abstentions <- function(rows, call) {
  at <- which(!is.na(rows$reason))
  if (length(at) == 0L) {
    return(invisible(NULL))
  }
  labels <- cutoff_cell_labels(rows[at, , drop = FALSE])
  causes <- unique(rows$reason[at])
  cier_warn(
    "cier_warning_insufficient_items",
    c("{length(at)} of {nrow(rows)} cutoff{?s} could not be resolved: {.val {labels}}.",
      "i" = "Cause{?s}: {.val {causes}}.",
      "i" = "Their cutoffs are {.val NA}, so no respondent is evaluated against them \\
             and every flag they would produce is {.val NA}. {.code print()} puts each \\
             cause beside its own cutoff."),
    data = list(method = labels, reason = rows$reason[at], status = rows$status[at]),
    call = call
  )
}

# The resolved half of the header's two summary conditions: the cuts that stand and are
# still worth a second look. The one that costs to miss is a cut flagging every scored
# respondent, whose row carries a finite cutoff, a healthy status and a burden that reads
# like a finding.
warn_cutoff_notes <- function(rows, call) {
  notes <- cutoff_watch_notes(rows)
  at <- which(!is.na(notes))
  if (length(at) == 0L) {
    return(invisible(NULL))
  }
  labels <- cutoff_cell_labels(rows[at, , drop = FALSE])
  # THE COUNT COMES LAST, before the verb. A cli plural marker agrees with the quantity
  # substituted nearest before it, so "{length(at)} of {nrow(rows)} ... {?is/are}" would
  # agree with the row total and render one finding among twenty as "1 of 20 ... are".
  cier_warn(
    "cier_warning_cutoff_note",
    c("Of {nrow(rows)} resolved cutoff{?s}, {length(at)} {?is/are} worth a second \\
       look: {.val {labels}}.",
      "i" = "Finding{?s}: {.val {unique(notes[at])}}.",
      "i" = "Each one stands, and every scored respondent was evaluated against it. \\
             {.code print()} puts each finding beside its own cutoff."),
    data = list(method = labels, note = notes[at], status = rows$status[at]),
    call = call
  )
}

# The key a cell is named by wherever it has to be named outside its own row -- the two
# summary conditions, and the diagnostics list. One spelling, so a cell a reader copies out
# of a condition is the cell that indexes the evidence it is about.
cutoff_cell_labels <- function(rows) {
  paste(rows$column, rows$selector, rows$direction, sep = " x ")
}

#' Find the cutoffs a score could be cut at
#'
#' @description
#' Resolves a flagging threshold on each score, under every cutoff rule that score admits,
#' and reports what each rule would cost you and what each rule promises. It resolves
#' cutoffs and nothing else: no respondent is flagged here, and no rule is recommended
#' over another.
#'
#' @details
#' **`method = NULL` means every admissible rule, and that is the default on purpose.**
#' Most of these rules are not calibrated against anything, and a menu of them behind an
#' argument invites running several and keeping whichever burden looks right. So the
#' default resolves all of them and shows the spread; choosing one is a decision you make
#' and record, not one cier makes quietly.
#'
#' **What each rule promises is on the record, in `$cutoffs$promises`.** Rules differ
#' first in what claim they entitle you to make and only then in accuracy. A review budget
#' (`share`) cuts that share of *this* sample whatever its quality and controls no error
#' rate; a calibrated level (`alpha`) is read off a reference distribution, so the share
#' flagged is free to differ from it; a conventional threshold is a published number
#' carrying its source. `"chisq"` is registered as a conventional threshold rather than a
#' calibrated one: with the centroid and covariance estimated from the same sample the
#' exact null is a scaled Beta, not chi-square, so p < .001 is a convention applied
#' verbatim -- which is what practice does -- and not an error rate anyone controls.
#'
#' **`"conformal"` carries two conditions, and both travel with the promise.** Its
#' finite-sample rank correction assumes exchangeable *rows*: repeated administrations by
#' one respondent do not merely perturb the estimate the way they would for a percentile,
#' they void the guarantee. And its level holds against whatever the calibration sample
#' actually is --- which in screening is usually a slice of the data being screened, so it
#' holds against the *contaminated mixture* rather than against the careful respondents
#' "false positive" suggests. cier holds no respondent id and cannot inspect your
#' calibration sample's quality, so it can check neither condition for you.
#' See [cier_cutoff()] for the measured size of the second one.
#'
#' **An index suspicious in both tails is cut once per tail.** [cier_irv] is the one, and
#' each of its rows is one tail's own cutoff, level, burden and tie mass -- a rule can cut
#' one end and decline the other. A review budget is halved and each half resolved on its
#' own tail, which makes the budget a *floor* on the workload rather than the workload:
#' two independently rounded-up tail quantiles need not sum back to it, and a tie mass on
#' either cut is spent whole, because cier will not split one to hit a number. On the
#' bundled `bfi_careless` IRV column `share = 0.02` of 394 respondents asks for 8 and
#' delivers 22, 18 of them tied on the lower cut. Read the realised total off the two
#' rows' `n_flagged` rather than assuming it. Rules with no two-sided form are not offered
#' there at all: a conventional threshold is a one-sided published number with no
#' principled mirror, and the two knees read the bend in the direction the sorted curve
#' rises.
#'
#' **Both realised burdens are on the record.** `n_flagged` is what the comparator this cut
#' used flagged and `n_tied` is how many respondents sit exactly on the cutoff, so the other
#' comparator would flag `n_flagged - n_tied` (from `"inclusive"`) or `n_flagged + n_tied`
#' (from `"strict"`) -- and on a score that takes few distinct values that difference is
#' most of the burden. `print()` shows both. When a review budget falls *between* them, no
#' threshold treating equal scores equally reaches it; cier reports both bounds and says so
#' rather than splitting a tie at random.
#'
#' **Abstention is an answer.** A rule that cannot cut these scores -- too few of them,
#' all of them equal, a support too coarse for a rule that reads the distribution's shape
#' -- returns `NA` with the reason it gave, never a `0` and never an error. So does a rule
#' whose cutoff lands where the statistic cannot go: a published threshold longer than the
#' questionnaire, or a robust fence widened past the arithmetic maximum, would flag nobody
#' whatever the respondents answered, and that zero is a property of the threshold rather
#' than a finding about the sample. A rule this call could not supply the *input* for is
#' different again: it produces no row at all and is listed on `$refusals`, because "never
#' asked" and "asked and declined" are different answers. `"mc_null"` is always in that
#' second group here, since the null it cuts against is simulated by the index from the
#' response block, which a score record does not carry.
#'
#' **A conventional threshold carries the object it was calibrated on.** A published number
#' was fixed on a whole survey or on a single scale, and applying it to the other is a
#' different rule whose burden is not comparable with the studies that used it. The `unit`
#' column records which, and `print()` says so when it differs from the unit the score was
#' taken over.
#'
#' **What this tells you, and where it stops.** How many people a rule would remove, how
#' much the rules disagree, and who could not be evaluated -- that is the whole of it.
#' Nothing here says what removing those respondents would do to a mean, a reliability or a
#' correlation. That is a deliberate boundary: the burden number is not a verdict, and cier
#' does not estimate the cost of acting on it.
#'
#' @param scores A `cier_scores` from [cier_score()], or a bare numeric vector of one
#'   index's scores.
#' @param method Cutoff rules to resolve: `NULL` (default) for every rule each score
#'   admits, or rule names and [cier_cutoff()] specs (one, or a list of them). A spec
#'   carries its own knobs and is used as it stands, so `...` and `tie` do not reach it.
#'   One entry per rule -- two settings of one rule are two calls, and comparing them is
#'   worth writing down. Naming a rule a score cannot be cut with is a typed error listing
#'   the ones it can.
#' @param ... Hyperparameters for the rules that take them -- `share` for the review
#'   budget, `alpha` for the calibrated levels, `frac` for the published fraction of the
#'   item count, `z`, `k`, `S`, `spar`, `curve`, `region`, `calib` for `"conformal"`, and
#'   `value` and `unit` for the conventional thresholds. Each is passed only to the rules
#'   that accept it, so one call can set both a budget and a level without either standing
#'   in for the other. A name no rule in the call accepts is an error rather than a knob
#'   that does nothing. See [cier_cutoff()] for what each one means.
#' @param direction Which tail is suspicious: `"upper"`, `"lower"`, or `"both"` for one
#'   cutoff per tail. Required when `scores` is a bare numeric vector, and refused on a
#'   `cier_scores`, where each index's tail is already registered.
#' @param tie How a respondent sitting exactly *on* a cutoff is treated: `"inclusive"`
#'   (the default) flags them, `"strict"` does not. It reaches every rule except
#'   `"conformal"`, whose guarantee depends on its own comparator.
#' @param seed Optional integer, needed only by `"mc_null"`. Every other rule is a pure
#'   function of the scores; `"mc_null"` takes a *bagged* tail quantile of its reference
#'   distribution, so it resamples and its cutoff moves run to run without one. Applied
#'   locally, so your random state is restored, and each score column draws from its own
#'   substream, so which columns you asked for cannot move any one of their cutoffs.
#'
#' @return
#' A `cier_cutoffs`: a list with `cutoffs` (one row per score column per rule per *tail* --
#' the resolved `cutoff` and its `status` and `reason`, the `family` and `promises`, the
#' `direction` it cuts, the `rate` and what it means, the `unit` a conventional threshold
#' was calibrated on, the realised `grid`, and the burden as `n_flagged` and `n_tied` out
#' of `n_scored`), a parallel `diagnostics` list holding whatever each rule computed on the
#' way -- one entry per row, named `"<column> x <selector> x <direction>"`, so
#' `` x$diagnostics[["cier_irv x adjbox x upper"]] `` reaches one rule's evidence --
#' `refusals`, the scoring unit `by`, the respondent count `n`, a `fingerprint` of
#' the scores these cuts were taken on, and two records of checks that could not run:
#' `bare` (the scores arrived as a plain vector, so nothing bounded what the statistic could
#' reach) and `withheld` (per column, why an index that registers an attainable bound had
#' none here). `print()` states both and reads the record column by column; `summary()`
#' reads it rule by rule, which is the comparison a choice is made from, and
#' `as.data.frame()` is `$cutoffs` itself. Hand it to [cier_flag()] with a rule you have
#' chosen.
#'
#' @family orchestration
#' @seealso [cier_cutoff()] for what each rule cuts at, [cier_flag()] for turning a chosen
#'   cutoff into flags.
#' @export
#' @examples
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' scores <- cier_score(bfi_careless[, 1:44], items,
#'                      methods = c("cier_longstring", "cier_irv"))
#'
#' # Every rule these two scores admit, with the spread across them.
#' cuts <- suppressWarnings(cier_find_cutoff(scores))
#' cuts
#' cuts$cutoffs[, c("column", "selector", "cutoff", "n_flagged", "n_tied")]
#'
#' # A wider review budget reaches the budget rule and nothing else.
#' suppressWarnings(cier_find_cutoff(scores, method = "percentile", share = 0.10))
#'
#' # A rule tuned on a spec, beside one taken as it ships.
#' suppressWarnings(
#'   cier_find_cutoff(scores, method = list("percentile", cier_cutoff("mad", z = 2)))
#' )
#'
#' # A bare score vector: nothing says which tail is suspicious, so you do.
#' cier_find_cutoff(scores$value[, "cier_longstring"], method = "percentile",
#'                  direction = "upper")
cier_find_cutoff <- function(scores, method = NULL, ..., direction = NULL,
                             tie = NULL, seed = NULL) {
  call <- rlang::current_env()
  view <- cutoff_score_view(scores, direction, call)
  dots <- cutoff_knobs(list(...), call)
  requests <- cutoff_requests(method, call)
  check_calib_one_column(dots, requests, view, call)
  if (!is.null(tie)) check_choice(tie, "tie", cier_flag_ties(), call = call)
  if (!is.null(seed)) check_int(seed, "seed", call = call)
  # Built once for the whole call: the registry validates itself on every access and the
  # promise sentence is a pure function of the selector, so both are read once per selector
  # rather than once per (column x selector x tail).
  constants <- lapply(stats::setNames(nm = unique(cier_cutoff_specs()$method)),
                      selector_constants)
  cells <- lapply(seq_len(ncol(view$value)), function(i) {
    find_cutoff_column(view, i, requests, dots, tie, call, constants, seed)
  })
  rows <- do.call(rbind, c(list(cutoffs_empty()),
                           lapply(cells, function(cell) cell$rows)))
  refusals <- do.call(rbind, c(list(cutoffs_refusals_empty()),
                               lapply(cells, function(cell) cell$refusals)))
  check_knobs_used(dots, rows, requests, call)
  warn_cutoff_abstentions(rows, call)
  warn_cutoff_notes(rows, call)
  new_cier_cutoffs(rows, unlist(lapply(cells, function(cell) cell$diagnostics),
                                recursive = FALSE),
                   refusals, view$by, nrow(view$value), rlang::hash(view$value),
                   view$bare, view$withheld)
}

# One score column's cells. `requests = NULL` takes every admissible selector and logs
# the ones this call cannot supply; a named rule is checked against the column rather than
# silently dropped, since a rule named for a score it cannot cut is a mistake to correct.
#
# ONE CELL PER TAIL. A two-sided index resolves each tail separately, and the two cells stay
# apart because they are different answers: a rule can cut one tail and decline the other,
# with its own level, its own burden and its own tie mass on each.
find_cutoff_column <- function(view, i, requests, dots, tie, call, constants = list(),
                               seed = NULL) {
  admissible <- cutoff_admissible(view, i)
  selectors <- names(requests) %||% admissible
  if (!is.null(requests)) {
    check_cutoff_selectors(selectors, admissible, view, i, call)
  }
  refused <- vapply(selectors, function(selector) {
    cutoff_refusal(selector, requests[[selector]], view, i, dots)
  }, character(1L), USE.NAMES = FALSE)
  tails <- index_tails(view$methods$direction[[i]])
  # A NAMED selector this call cannot supply is still a refusal rather than an error: the
  # missing piece is an input, and saying so beats refusing to answer the rest of the call.
  cells <- unlist(lapply(selectors[is.na(refused)], function(selector) {
    fixed <- constants[[selector]] %||% selector_constants(selector)
    lapply(tails, function(tail) {
      find_cutoff_cell(view, i, selector, tail, length(tails), requests[[selector]],
                       dots, tie, call, fixed, seed)
    })
  }), recursive = FALSE)
  list(rows = do.call(rbind, lapply(cells, function(cell) cell$row)),
       diagnostics = lapply(cells, function(cell) cell$diagnostics),
       refusals = column_refusals(view, i, selectors, refused))
}

column_refusals <- function(view, i, selectors, refused) {
  at <- which(!is.na(refused))
  if (length(at) == 0L) {
    return(NULL)
  }
  data.frame(column = view$methods$column[[i]], method = view$methods$method[[i]],
             scale = view$methods$scale[[i]], selector = selectors[at],
             reason = refused[at], stringsAsFactors = FALSE)
}

# ---- reading the record ------------------------------------------------------

# A cutoff rendered at four significant digits. Enough to tell two rules' cuts apart on
# any real score, short enough that a column of them stays scannable.
format_cutoff <- function(x) {
  if (is.na(x)) "--" else format(signif(x, 4L), trim = TRUE)
}

# The share a burden is of the scores it was taken over. Guarded rather than divided
# inline, because a rule that reads no values at all (the chi-square reference takes only
# an item count) resolves a cutoff on a column every index abstained on -- and 0 / 0
# reaches format_share_pct() as a NaN it tests with `>`.
burden_share <- function(n_flagged, n_scored) {
  format_share_pct(if (n_scored == 0L) 0 else n_flagged / n_scored)
}

# The burden a cutoff realised, as a COUNT beside the share at every n. A share alone
# invites a precision small samples cannot carry: on a pool of eighty, 5% is four people,
# and "5.0%" reads as though the fourth were divisible.
format_burden <- function(n_flagged, n_scored) {
  if (is.na(n_flagged)) {
    return("--")
  }
  sprintf("%d / %d (%s)", n_flagged, n_scored, burden_share(n_flagged, n_scored))
}

# What a rule's level was set to, for the burden lines. The argument NAME travels with the
# number, because the same 0.05 is a review budget under one rule and a calibrated level
# under another and the two are not comparable quantities.
format_level <- function(rate, rate_arg) {
  if (is.na(rate_arg) || is.na(rate)) "--" else paste0(rate_arg, " ", format(rate))
}

# One line per rule that cut: the tail, the level, the cut, and BOTH realised burdens --
# the one this comparator produced and the one the other would, which differ by exactly the
# mass sitting on the cut. Reporting one of them alone is what makes a tie-heavy score look
# like it was cut at a budget nothing could reach. NOT sorted by burden: a burden-ranked
# menu is pre-ranked on the most treacherous axis, so the order is the registry's, which
# groups the families.
cutoffs_cut_lines <- function(rows, tails) {
  sprintf("%-11s %s%-14s cut %-10s flags %s%s", rows$selector,
          if (length(tails) > 1L) sprintf("%-6s ", rows$direction) else "",
          map_chr2(format_level, rows$rate, rows$rate_arg),
          vapply(rows$cutoff, format_cutoff, character(1L)),
          map_chr2(format_burden, rows$n_flagged, rows$n_scored),
          format_tie_bound(rows))
}

# The other realised burden, where a tie mass makes it a different number. Vectorised over
# the rows and phrased from the comparator this cut used, because the tie mass moves from
# one side of the cut to the other and "the other comparator" is not a phrase an applied
# reader has to know.
format_tie_bound <- function(rows) {
  strict <- rows$tie == "strict"
  other <- ifelse(strict, rows$n_flagged + rows$n_tied, rows$n_flagged - rows$n_tied)
  said <- ifelse(strict,
                 sprintf("   %d score exactly on the cut and are not flagged; counting them, %d",
                         rows$n_tied, other),
                 sprintf("   %d score exactly on the cut; without them, %d",
                         rows$n_tied, other))
  ifelse(is.na(rows$n_tied) | rows$n_tied == 0L, "", said)
}

# vapply over two parallel vectors. mapply() would return a list from a zero-row frame,
# and a block for a column where every rule declined is exactly that case.
map_chr2 <- function(fn, x, y) {
  vapply(seq_along(x), function(i) fn(x[[i]], y[[i]]), character(1L))
}

# The spread across the cuts that resolved, which is the number the record exists to show:
# one cut's burden is a choice, and the range over the rules is what that choice was made
# from. Counted in CUTS rather than rules, because a two-sided index contributes two of
# them under one rule and calling those two rules would overstate the disagreement.
cutoffs_spread_line <- function(rows) {
  cut <- rows[!is.na(rows$cutoff), , drop = FALSE]
  if (nrow(cut) == 0L) {
    return("Spread: no rule cut these scores.")
  }
  if (nrow(cut) == 1L) {
    return(sprintf("Spread: one rule cut, at %s.",
                   format_burden(cut$n_flagged[[1L]], cut$n_scored[[1L]])))
  }
  lo <- which.min(cut$n_flagged)
  hi <- which.max(cut$n_flagged)
  share <- function(i) burden_share(cut$n_flagged[[i]], cut$n_scored[[i]])
  label <- selector_label(cut, unique(rows$direction))
  sprintf("Spread: %d (%s, %s) to %d (%s, %s) of %d, across the %d cuts that resolved.",
          cut$n_flagged[[lo]], share(lo), label[[lo]],
          cut$n_flagged[[hi]], share(hi), label[[hi]],
          cut$n_scored[[hi]], nrow(cut))
}

# The cuts that resolved but warned on the way. Reported here because the verb collects
# those conditions rather than signalling them -- a diagnostic nobody sees is worse than
# no diagnostic, and the burden alone does not say which of its two readings applies.
cutoffs_watch_lines <- function(rows) {
  notes <- cutoff_watch_notes(rows)
  at <- which(!is.na(notes))
  if (length(at) == 0L) {
    return(character(0L))
  }
  grouped_rule_lines("Watch: ",
                     selector_label(rows[at, , drop = FALSE], unique(rows$direction)),
                     notes[at])
}

# The rules that looked at this column and declined, each with the cause it gave.
cutoffs_declined_lines <- function(rows) {
  declined <- rows[is.na(rows$cutoff), , drop = FALSE]
  if (nrow(declined) == 0L) {
    return(character(0L))
  }
  grouped_rule_lines("No cutoff: ", selector_label(declined, unique(rows$direction)),
                     declined$reason)
}

# ONE ENTRY PER DISTINCT SENTENCE, naming every rule that produced it, wrapped into one
# line. Shared by the two blocks that report per-rule findings, which is what keeps them
# from de-duplicating differently -- print() and summary() put them next to each other.
#
# A within-scale block holds one row per scale, and the same sentence repeated forty times
# is not forty findings; neither is one repeated once per rule and per tail, which is what a
# finding about the SCORE rather than about the rule produces. The tail is part of a rule's
# name here, because on a two-sided index the two cuts can report different things.
grouped_rule_lines <- function(lead, selectors, sentences) {
  seen <- unique(data.frame(selector = selectors, sentence = sentences,
                            stringsAsFactors = FALSE))
  entries <- vapply(unique(seen$sentence), function(sentence) {
    sprintf("%s -- %s", paste(seen$selector[seen$sentence == sentence], collapse = ", "),
            sentence)
  }, character(1L), USE.NAMES = FALSE)
  design_wrap(paste0(lead, paste(entries, collapse = "; "), "."),
              indent = 2L, exdent = 4L)
}

# What the bracket after a two-sided column says. IT HAS TO EXPLAIN THE HALVED LEVEL: a
# user who asked for `share = 0.05` reads `share 0.025` on the line below, and without this
# that number looks like a bug rather than half a budget spent at each end.
tails_headline <- function(rows, tails) {
  if (length(tails) < 2L) {
    return(paste(tails, "tail"))
  }
  at <- which(!is.na(rows$rate_arg) & !is.na(rows$rate))
  if (length(at) == 0L) {
    return("both tails, one cutoff each")
  }
  levels <- unique(rows$rate[at])
  sprintf("both tails, one cutoff each; %s %s splits to %s per tail",
          rows$rate_arg[[at[[1L]]]], commas(format(levels * 2)),
          commas(format(levels)))
}

# How a rule is named in a report line: by itself where the column has one tail, and with
# the tail it cut where it has two, since a two-sided rule can resolve one and decline the
# other and the two must not read as one verdict. `tails` is the COLUMN's, not the subset
# being rendered -- half a two-sided pair is exactly the case that needs the label.
selector_label <- function(rows, tails) {
  if (length(tails) < 2L) {
    return(rows$selector)
  }
  sprintf("%s (%s)", rows$selector, rows$direction)
}

# The rules this call never asked, once for the record rather than once per column: the
# cause is a property of the call, so repeating it under every column would read as many
# findings instead of the one it is.
cutoffs_refusal_lines <- function(x) {
  if (nrow(x$refusals) == 0L) {
    return(character(0L))
  }
  seen <- unique(x$refusals[, c("selector", "reason")])
  unlist(lapply(seq_len(nrow(seen)), function(i) {
    n <- sum(x$refusals$selector == seen$selector[[i]] &
               x$refusals$reason == seen$reason[[i]])
    design_wrap(sprintf("%s, on %d score column%s: %s.", seen$selector[[i]], n,
                        if (n == 1L) "" else "s", seen$reason[[i]]),
                indent = 2L, exdent = 4L)
  }), use.names = FALSE)
}

# One block per score column: the header a reader needs to read the numbers under it
# (which tail, or that there are two), then the burdens, the spread, and what declined.
cutoffs_column_block <- function(x, column) {
  rows <- x$cutoffs[x$cutoffs$column == column, , drop = FALSE]
  tails <- unique(rows$direction)
  head <- sprintf("%s [%s]", column, tails_headline(rows, tails))
  c(head,
    paste0("  ", cutoffs_cut_lines(rows[!is.na(rows$cutoff), , drop = FALSE], tails)),
    paste0("  ", cutoffs_spread_line(rows)), cutoffs_watch_lines(rows),
    cutoffs_declined_lines(rows))
}

# The scale-resolution form: one line per (method, rule) with the range over that method's
# scales, because a within-scale call is one block per scale per rule and a battery of
# forty scales would print four hundred lines of a table `$cutoffs` already holds.
cutoffs_method_block <- function(x, method) {
  rows <- x$cutoffs[x$cutoffs$method %in% method, , drop = FALSE]
  tails <- unique(rows$direction)
  n_scales <- length(unique(rows$scale))
  head <- sprintf("%s [%s, %d scale%s]", method, tails_headline(rows, tails),
                  n_scales, if (n_scales == 1L) "" else "s")
  # Keyed by (rule, tail): on a two-sided index the two cuts have different levels and
  # different burdens, and one line covering both would report a range across a boundary
  # rather than across the scales.
  keys <- unique(rows[, c("selector", "direction")])
  body <- vapply(seq_len(nrow(keys)), function(j) {
    at <- rows[rows$selector == keys$selector[[j]] &
                 rows$direction == keys$direction[[j]], , drop = FALSE]
    # The tail is its own column, as in the survey-level block, so the numbers under a
    # two-sided index stay in the same place as under a one-sided one.
    label <- sprintf("%-11s %s", keys$selector[[j]],
                     if (length(tails) > 1L) sprintf("%-6s", keys$direction[[j]]) else "")
    cut <- at[!is.na(at$cutoff), , drop = FALSE]
    if (nrow(cut) == 0L) {
      # The count only: the causes are in the declined block below, where they are one
      # entry per distinct reason rather than one per scale.
      return(sprintf("%s cut on none of %d scales", label, nrow(at)))
    }
    sprintf("%s cut %s to %s on %d / %d scales   flags %d to %d per scale",
            label, format_cutoff(min(cut$cutoff)), format_cutoff(max(cut$cutoff)),
            nrow(cut), nrow(at), min(cut$n_flagged), max(cut$n_flagged))
  }, character(1L), USE.NAMES = FALSE)
  # The causes too, exactly as the survey block gives them: "cut on 3 of 5 scales" without
  # them leaves a reader unable to tell an out-of-range threshold from a coarse support.
  c(head, paste0("  ", body), cutoffs_watch_lines(rows), cutoffs_declined_lines(rows))
}

# What each rule that appears in the record promises, once per rule rather than once per
# cell. This is the section a reader compares rules on: the burden above says what a rule
# costs, and only this says what it entitles them to claim.
cutoffs_promise_lines <- function(x) {
  seen <- unique(x$cutoffs[, c("selector", "promises")])
  unlist(lapply(seq_len(nrow(seen)), function(i) {
    design_wrap(paste0(seen$selector[[i]], ": ", seen$promises[[i]]),
                indent = 2L, exdent = 4L)
  }), use.names = FALSE)
}

#' Print a cier cutoffs record
#'
#' @param x A `cier_cutoffs` object, as returned by [cier_find_cutoff()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_cutoffs <- function(x, ...) {
  rows <- x$cutoffs
  blocks <- if (identical(x$by, "scale")) {
    lapply(unique(rows$method), function(m) cutoffs_method_block(x, m))
  } else {
    lapply(unique(rows$column), function(column) cutoffs_column_block(x, column))
  }
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier cutoffs")
    if (nrow(rows) == 0L) {
      cli::cli_text("No cutoff was resolved: no score column admits a rule this call \\
                     could supply. {.code $refusals} says which rules were not asked.")
    } else {
      cli::cli_text("{length(unique(rows$selector))} rule{?s} on \\
                     {length(unique(rows$column))} score column{?s}: {nrow(rows)} \\
                     cutoff{?s} over {x$n} respondent{?s} (one per tail, so a two-sided \\
                     index takes two).")
      verbatim_lines(unlist(blocks, use.names = FALSE))
      if (nrow(x$refusals) > 0L) {
        cli::cli_text("Never asked, for want of an input this call cannot supply \\
                       ({.code $refusals}):")
        verbatim_lines(cutoffs_refusal_lines(x))
      }
      cli::cli_text("What each rule promises ({.code $cutoffs$promises}):")
      verbatim_lines(cutoffs_promise_lines(x))
    }
    cutoffs_unchecked_report(x)
    cli::cli_alert_info("A burden is not a verdict: this says how many people a rule \\
                        would remove and how far the rules disagree, and nothing about \\
                        what removing them would do to an estimate.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# A CHECK THAT DID NOT RUN IS SAID OUT LOUD, wherever the record is read. A bare vector
# carries no design, so nothing bounds what the statistic could have reached and the
# attainable-range veto has nothing to judge against -- the same data cut as a record can
# withdraw an imported threshold at several times its arithmetic maximum and mark a fence
# that reaches past it, and here both resolve with a healthy status. A withheld bound is the
# same silence on one column. Neither may be left to make the weaker answer look like the
# stronger one.
cutoffs_unchecked_report <- function(x) {
  if (isTRUE(x$bare)) {
    cli::cli_alert_info("Cut from a bare score vector, so no attainable range was known: \\
                         no cut-off could be withdrawn for landing outside one, and no \\
                         fence could be marked for reaching past it. Cut the \\
                         {.cls cier_scores} record instead to get that check.")
  }
  withheld <- cutoffs_withheld_ranges(x)
  if (length(withheld) > 0L) {
    cli::cli_text("Cut without an attainable-range check, so no threshold on \\
                   {cli::qty(length(withheld))}{?this/these} column{?s} could be \\
                   judged for landing where the statistic cannot go:")
    verbatim_lines(withheld)
  }
  invisible(NULL)
}

# The columns whose index registers an attainable bound but could not supply one here, one
# line each. Read off the diagnostics rather than recomputed, so the line and the check it
# reports on cannot disagree.
cutoffs_withheld_ranges <- function(x) {
  reasons <- x$withheld
  at <- !is.na(reasons)
  if (!any(at)) {
    return(character(0L))
  }
  # Only columns this call actually cut: a withheld bound on a column no rule reached is
  # a check that had nothing to guard.
  cut_here <- names(reasons)[at] %in% x$cutoffs$column
  if (!any(cut_here)) {
    return(character(0L))
  }
  sprintf("  * %s: %s", names(reasons)[at][cut_here], reasons[at][cut_here])
}

#' Coerce cutoffs to a data frame
#'
#' @details
#' The flat form -- one row per score column per rule per *tail* -- which is `$cutoffs`
#' itself: the resolved `cutoff` with its `status` and `reason`, the `family` and
#' `promises`, the `direction` it cuts, the `rate` and what it means, the `unit` a
#' conventional threshold was calibrated on, the realised `grid`, and the burden as
#' `n_flagged` and `n_tied` out of `n_scored`.
#'
#' The rules this call could not ask are a different grain and stay on `$refusals`: they
#' resolved no cutoff and produced no row, so folding them in would make "never asked"
#' and "asked and declined" the same cell.
#'
#' @param x A `cier_cutoffs` object, as returned by [cier_find_cutoff()].
#' @param ... Ignored.
#' @return A data frame, one row per (score column x rule x tail).
#' @export
as.data.frame.cier_cutoffs <- function(x, ...) {
  out <- x$cutoffs
  rownames(out) <- NULL
  out
}

# One line per (rule x tail) across every score column it cut: how many cells it resolved,
# the range of the cuts, and the range of the burdens. Keyed by tail as well as by rule,
# because a two-sided index's two cuts carry different levels and different burdens and one
# line over both would report a range across a boundary rather than across the columns.
cutoffs_rule_lines <- function(rows) {
  tails <- unique(rows$direction)
  keys <- unique(rows[, c("selector", "direction")])
  # In the registry's order, which groups the families, rather than in the order the score
  # columns happened to produce them -- where one rule's two tails can end up pages apart.
  keys <- keys[order(match(keys$selector, cier_cutoff_methods()),
                     match(keys$direction, cier_flag_directions())), , drop = FALSE]
  vapply(seq_len(nrow(keys)), function(j) {
    at <- rows[rows$selector == keys$selector[[j]] &
                 rows$direction == keys$direction[[j]], , drop = FALSE]
    label <- sprintf("%-11s %s", keys$selector[[j]],
                     if (length(tails) > 1L) sprintf("%-6s", keys$direction[[j]]) else "")
    cut <- at[!is.na(at$cutoff), , drop = FALSE]
    if (nrow(cut) == 0L) {
      return(sprintf("%s cut none of %d column%s", label, nrow(at),
                     if (nrow(at) == 1L) "" else "s"))
    }
    # Both realised burdens, as everywhere else on this record: `n_flagged` is what this
    # comparator flagged and the tie mass is what the other one would move across the cut.
    sprintf("%s cut %d / %d   cutoff %s   flags %s, tied %s%s", label, nrow(cut),
            nrow(at), range_text(cut$cutoff, format_cutoff),
            range_text(cut$n_flagged), range_text(cut$n_tied), format_grid(cut))
  }, character(1L), USE.NAMES = FALSE)
}

# A range rendered as one number where both ends agree, so a record holding one column does
# not read as a spread over several.
range_text <- function(x, fmt = as.character) {
  lo <- fmt(min(x))
  hi <- fmt(max(x))
  if (identical(lo, hi)) lo else paste(lo, "to", hi)
}

# The curve a shape rule actually walked, where it walked one. Reported because the same
# rule lands somewhere else on each of the three grids, so a cut read off one of them is
# not comparable with a cut read off another -- and nothing else the record prints says
# which was used.
format_grid <- function(cut) {
  at <- !is.na(cut$grid)
  if (!any(at)) {
    return("")
  }
  sprintf("   grid %s, %s points", commas(unique(cut$grid[at])),
          range_text(cut$n_grid[at]))
}

#' Summarise a cier cutoffs record
#'
#' Reads across the score columns where [print()][print.cier_cutoffs] reads down them: one
#' line per rule, with how many columns it cut, the range of its cuts and the range of the
#' burdens it produced. Choosing a rule is the decision this record exists to inform, and
#' that comparison is between rules rather than between columns.
#'
#' @param object A `cier_cutoffs` object, as returned by [cier_find_cutoff()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_cutoffs <- function(object, ...) {
  x <- object
  rows <- x$cutoffs
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier cutoffs (summary)")
    if (nrow(rows) == 0L) {
      cli::cli_text("No cutoff was resolved: no score column admits a rule this call \\
                     could supply. {.code $refusals} says which rules were not asked.")
    } else {
      cli::cli_text("{length(unique(rows$selector))} rule{?s} on \\
                     {length(unique(rows$column))} score column{?s}: \\
                     {sum(!is.na(rows$cutoff))} of {nrow(rows)} cut{?s} resolved over \\
                     {x$n} respondent{?s}.")
      cli::cli_text("By rule, over the score columns it could cut:")
      verbatim_lines(paste0("  ", cutoffs_rule_lines(rows)))
      # The watch lines belong here as much as on print(): a rule line condenses a tail to
      # a range of cuts and a range of burdens, so a cut that could not have flagged
      # anybody reads there as a rule that looked and found nothing.
      verbatim_lines(cutoffs_watch_lines(rows))
      verbatim_lines(cutoffs_declined_lines(rows))
      if (nrow(x$refusals) > 0L) {
        cli::cli_text("Never asked, for want of an input this call cannot supply \\
                       ({.code $refusals}):")
        verbatim_lines(cutoffs_refusal_lines(x))
      }
      cli::cli_text("What each rule promises ({.code $cutoffs$promises}):")
      verbatim_lines(cutoffs_promise_lines(x))
    }
    cutoffs_unchecked_report(x)
    cli::cli_alert_info("A burden is not a verdict: this says how many people a rule \\
                        would remove and how far the rules disagree, and nothing about \\
                        what removing them would do to an estimate.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# Reject a selector this column cannot be cut with, naming the ones it can. On a record
# the index's own registry row gives the better message (which tail the rule cuts, which
# index owns it), so that check is deferred to; a bare vector has no such row.
check_cutoff_selectors <- function(selectors, admissible, view, i, call) {
  unknown <- setdiff(selectors, admissible)
  if (length(unknown) == 0L) {
    return(invisible(NULL))
  }
  if (!view$bare) {
    # Raises with the index's own explanation: the wrong tail, or a selector bound to
    # another index.
    check_spec_for_index(list(method = unknown[[1L]]),
                         cier_method_spec(view$methods$method[[i]]), call)
  }
  cier_abort(
    "cier_error_input",
    c("{.val {unknown}} cannot cut {?this score/these scores}.",
      "i" = "Available here: {.val {admissible}}."),
    data = list(arg = "method", observed = unknown), call = call
  )
}
