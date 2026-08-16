# cier_find_cutoff(): the cutting verb, and the `cier_cutoffs` record. The rules
# themselves are in R/cutoff-*.R and the record's grain is R/cier-score.R's; nothing here
# computes a score or produces a flag.
#
# ONE ROW PER (SCORE COLUMN x SELECTOR), AND BY DEFAULT EVERY SELECTOR THE CELL ADMITS.
# `method = NULL` is not "some sensible rule": it is all of them. A menu of uncalibrated
# rules behind an argument is a trap -- a user runs several and keeps whichever burden
# looks right -- and the honest answer to "where should I cut?" is the spread across the
# rules that could cut, with each rule's promise beside its number. Eligibility is already
# decided and a selector is a near-free function of a sorted vector, so showing all of
# them costs almost nothing and hides nothing.
#
# THE `promises` COLUMN IS WHAT THE RECORD IS FOR. A cutoff is a number; what a reader
# needs beside it is the claim it entitles them to make. cutoff_promises() composes the
# family's promise with the selector's level clause, so a review budget can never be read
# as an error rate -- and conformal's exchangeability condition rides in the same column,
# because a condition that VOIDS a promise belongs where the promise is read.
#
# A REFUSAL IS NOT AN ABSTENTION HERE EITHER. A selector this call cannot supply the input
# for -- a null the index would have to simulate from responses a score record does not
# carry, a calibration sample nobody passed -- produces NO ROW and is logged on
# `$refusals`. A selector that could have cut here and did not produces a row with
# `cutoff = NA` and the reason it gave. Folding either into the other would make "this
# rule was never asked" and "this rule looked and declined" the same cell.

# Assemble a cier_cutoffs. `cutoffs` is the per-cell frame, `diagnostics` a parallel list
# holding whatever each selector's kernel computed, `refusals` the selectors this call
# could not supply. `fingerprint` identifies the scores the cuts were taken on, so
# cier_flag() cannot pair them with another sample's values.
new_cier_cutoffs <- function(cutoffs, diagnostics, refusals, by, n, fingerprint) {
  validate_new_cier_cutoffs(cutoffs, diagnostics)
  structure(
    list(cutoffs = cutoffs, diagnostics = diagnostics, refusals = refusals,
         by = by, n = n, fingerprint = fingerprint),
    class = "cier_cutoffs"
  )
}

# Contract guard: one diagnostics entry per row, and the abstention pairing this record's
# half of the doctrine rests on -- an unresolved cutoff carries exactly one reason, and a
# resolved one carries none. `alpha_unattainable` is why the pairing is on the CUTOFF and
# not on the status: that rule resolves a +/-Inf cutoff everyone was evaluated against, so
# it is not "ok" and is not an abstention either.
validate_new_cier_cutoffs <- function(cutoffs, diagnostics) {
  statuses <- c("ok", "alpha_unattainable", cier_cutoff_statuses())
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
# matrix of columns, `methods` one row per column. A bare numeric vector is one column
# whose tail the CALLER has to name, because no registry row says which of its ends is the
# suspicious one; on a record the tail is the index's own and naming it again is refused
# rather than honoured, since a score's suspicious end is a property of the statistic.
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
                bare = FALSE))
  }
  check_score_vector(scores, "scores", call = call)
  # Anything the caller supplied is validated as a tail; only an ABSENT one falls through,
  # and then only for the caller that already has the cutoffs (cier_flag) and reads each
  # tail off them rather than making the user say it twice.
  if (!is.null(direction)) {
    check_choice(direction, "direction", cier_flag_directions(), call = call)
  } else if (require_direction) {
    cier_abort(
      "cier_error_input",
      c("{.arg direction} is required when {.arg scores} is a bare numeric vector.",
        "i" = "Nothing says which tail of an unlabelled score is the suspicious one: \\
               {.val upper} flags high values, {.val lower} low ones.",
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
    by = "survey", bare = TRUE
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
  usable <- specs$user_selectable & resolvable_from_values(specs$input) &
    (is.na(specs$direction) | specs$direction == view$methods$direction[[i]])
  specs$method[usable]
}

# Why this call cannot supply an admissible selector's input, or NA when it can. Both
# causes are properties of the CALL rather than of the scores, which is what makes them
# refusals: ask again with the missing input and the rule runs.
cutoff_refusal <- function(selector, knobs) {
  input <- cier_cutoff_spec_row(selector)$input
  if (identical(input, "calibration")) {
    return(paste("its reference distribution is simulated by the index from the response",
                 "block, which a score record does not carry"))
  }
  if (identical(input, "values_calib") && is.null(knobs$calib)) {
    return(paste("no calibration sample was supplied; pass one clean sample's scores on",
                 "this index's own scale as `calib`"))
  }
  NA_character_
}

# The resolver for a selector that reads something only the owning index has, or NULL for
# the rest. Only the chi-square reference is reachable from a score record: its degrees of
# freedom are the item count of the block the score was taken over, which every column
# carries.
cutoff_bridge <- function(selector, view, i) {
  if (!identical(selector, "chisq")) {
    return(NULL)
  }
  df <- view$methods$n_items[[i]]
  function(rate) as.numeric(stats::qchisq(1 - rate, df = df))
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
check_calib_one_column <- function(dots, view, call) {
  if (is.null(dots$calib) || ncol(view$value) <= 1L) {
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
cutoff_build_spec <- function(selector, request, dots, tie, call) {
  if (is_cier_cutoff_spec(request)) {
    return(request)
  }
  row <- cier_cutoff_spec_row(selector, user_only = TRUE, call = call)
  # A selector whose validity depends on its comparator keeps it (conformal is strict or
  # it is not conformal), so a call-wide `tie` reaches every other rule and not that one.
  args <- c(list(method = selector), selector_knobs(dots, row),
            if (!is.null(tie) && is.na(row$forced_tie)) list(tie = tie))
  tryCatch(do.call(cier_cutoff, args),
           cier_error_input = function(e) cier_reraise(e, call))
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

# What a cut warned about while still resolving -- the diagnostics that are not
# abstentions and would otherwise be lost, since this verb collects conditions instead of
# signalling them. A majority flag rate is the one worth surfacing on its own: it can mean
# a genuinely low-quality sample, and it can mean the cut landed at or below the careful
# bulk of a bimodal one, and the record cannot tell a reader which without saying it.
cutoff_watch_note <- function(row) {
  if (is.na(row$cutoff)) {
    return(NA_character_)
  }
  if (identical(row$status, "alpha_unattainable")) {
    return(paste("the level is unattainable at this calibration size, so the cut is",
                 "infinite and flags nobody"))
  }
  if (row$n_scored > 0L && row$n_flagged > row$n_scored / 2) {
    return(paste("flags more than half the scored respondents -- a genuinely",
                 "low-quality sample, or a cut that landed at or below the careful",
                 "bulk of a bimodal one"))
  }
  NA_character_
}

# One (column x selector) cell: the cut, what it flagged here, and the evidence behind
# both. The burden is counted through apply_flag(), the only producer of flags in the
# package, so the number printed beside a cutoff is the number cier_flag() will produce
# from it -- and it is NA rather than 0 where the rule abstained, since nobody was
# evaluated.
find_cutoff_cell <- function(view, i, selector, request, dots, tie, call) {
  values <- view$value[, i]
  direction <- view$methods$direction[[i]]
  spec <- cutoff_build_spec(selector, request, dots, tie, call)
  spec_row <- cier_cutoff_spec_row(selector)
  captured <- capture_cutoff_conditions(
    spec_resolve(spec, values, spec_row, direction,
                 cutoff_bridge(selector, view, i), call)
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
    sum(apply_flag(values, cut, direction, comparator, call = call), na.rm = TRUE)
  }
  row <- data.frame(
    column = view$methods$column[[i]], method = view$methods$method[[i]],
    scale = view$methods$scale[[i]], selector = selector, family = spec_row$family,
    cutoff = cut, status = outcome$status, reason = outcome$reason,
    direction = direction, tie = comparator, rate = spec$rate,
    rate_arg = spec$rate_arg, grid = resolved$provenance$grid,
    n_grid = resolved$provenance$n_grid, n_scored = sum(!is.na(values)),
    n_flagged = n_flagged,
    n_tied = if (is.na(cut)) NA_integer_ else sum(values == cut, na.rm = TRUE),
    promises = cutoff_promises(selector), stringsAsFactors = FALSE
  )
  list(row = row, diagnostics = c(resolved$diagnostics,
                                  list(notes = vapply(captured$notes,
                                                      conditionMessage, character(1L)))))
}

# ---- the verb ----------------------------------------------------------------

# The zero-row prototypes, so a call that cut nothing still returns a record with the
# schema every reader indexes into.
cutoffs_empty <- function() {
  data.frame(column = character(0L), method = character(0L), scale = character(0L),
             selector = character(0L), family = character(0L), cutoff = numeric(0L),
             status = character(0L), reason = character(0L), direction = character(0L),
             tie = character(0L), rate = numeric(0L), rate_arg = character(0L),
             grid = character(0L), n_grid = integer(0L), n_scored = integer(0L),
             n_flagged = integer(0L), n_tied = integer(0L), promises = character(0L),
             stringsAsFactors = FALSE)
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
  labels <- paste(rows$column[at], rows$selector[at], sep = " x ")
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
#' **`"conformal"` carries a condition, and it travels with the promise.** Its
#' finite-sample rank correction assumes exchangeable *rows*. Repeated administrations by
#' one respondent do not merely perturb the estimate the way they would for a percentile:
#' they void the guarantee. cier holds no respondent id, so it cannot check this for you.
#'
#' **Abstention is an answer.** A rule that cannot cut these scores -- too few of them,
#' all of them equal, a support too coarse for a rule that reads the distribution's shape
#' -- returns `NA` with the reason it gave, never a `0` and never an error. A rule this
#' call could not supply the *input* for is different again: it produces no row at all and
#' is listed on `$refusals`, because "never asked" and "asked and declined" are different
#' answers. `"mc_null"` is always in that second group here, since the null it cuts
#' against is simulated by the index from the response block, which a score record does
#' not carry.
#'
#' **What this does not tell you.** How many people a rule would remove, how much the
#' rules disagree, and who could not be evaluated -- that is the whole of it. Nothing here
#' says what removing those respondents would do to a mean, a reliability or a
#' correlation. That is a deliberate boundary: the burden number is not a verdict, and
#' cier does not estimate the cost of acting on it.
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
#'   budget, `alpha` for the calibrated levels, `z`, `k`, `S`, `spar`, `curve`, `region`,
#'   and `calib` for `"conformal"`. Each is passed only to the rules that accept it, so
#'   one call can set both a budget and a level without either standing in for the other.
#'   A name no rule in the call accepts is an error rather than a knob that does nothing.
#'   See [cier_cutoff()] for what each one means.
#' @param direction Which tail is suspicious, `"upper"` or `"lower"`. Required when
#'   `scores` is a bare numeric vector, and refused on a `cier_scores`, where each index's
#'   tail is already registered.
#' @param tie How a respondent sitting exactly *on* a cutoff is treated: `"inclusive"`
#'   (the default) flags them, `"strict"` does not. It reaches every rule except
#'   `"conformal"`, whose guarantee depends on its own comparator.
#'
#' @return
#' A `cier_cutoffs`: a list with `cutoffs` (one row per score column per rule -- the
#' resolved `cutoff` and its `status` and `reason`, the `family` and `promises`, the
#' `rate` and what it means, the realised `grid`, and the burden as `n_flagged` and
#' `n_tied` out of `n_scored`), a parallel `diagnostics` list holding whatever each rule
#' computed on the way, `refusals`, the scoring unit `by`, the respondent count `n`, and a
#' `fingerprint` of the scores these cuts were taken on. Hand it to [cier_flag()] with a
#' rule you have chosen.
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
                             tie = NULL) {
  call <- rlang::current_env()
  view <- cutoff_score_view(scores, direction, call)
  dots <- cutoff_knobs(list(...), call)
  check_calib_one_column(dots, view, call)
  if (!is.null(tie)) check_choice(tie, "tie", cier_flag_ties(), call = call)
  requests <- cutoff_requests(method, call)
  cells <- lapply(seq_len(ncol(view$value)), function(i) {
    find_cutoff_column(view, i, requests, dots, tie, call)
  })
  rows <- do.call(rbind, c(list(cutoffs_empty()),
                           lapply(cells, function(cell) cell$rows)))
  refusals <- do.call(rbind, c(list(cutoffs_refusals_empty()),
                               lapply(cells, function(cell) cell$refusals)))
  check_knobs_used(dots, rows, requests, call)
  warn_cutoff_abstentions(rows, call)
  new_cier_cutoffs(rows, unlist(lapply(cells, function(cell) cell$diagnostics),
                                recursive = FALSE),
                   refusals, view$by, nrow(view$value), rlang::hash(view$value))
}

# One score column's cells. `requests = NULL` takes every admissible selector and logs
# the ones this call cannot supply; a named rule is checked against the column rather than
# silently dropped, since a rule named for a score it cannot cut is a mistake to correct.
find_cutoff_column <- function(view, i, requests, dots, tie, call) {
  admissible <- cutoff_admissible(view, i)
  selectors <- names(requests) %||% admissible
  if (!is.null(requests)) {
    check_cutoff_selectors(selectors, admissible, view, i, call)
  }
  refused <- vapply(selectors, cutoff_refusal, character(1L), knobs = dots,
                    USE.NAMES = FALSE)
  # A NAMED selector this call cannot supply is still a refusal rather than an error: the
  # missing piece is an input, and saying so beats refusing to answer the rest of the call.
  cells <- lapply(selectors[is.na(refused)], function(selector) {
    find_cutoff_cell(view, i, selector, requests[[selector]], dots, tie, call)
  })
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

# One line per rule that cut: the level, the cut, the burden, and the tie mass sitting
# exactly on it. NOT sorted by burden -- a burden-ranked menu is pre-ranked on the most
# treacherous axis, so the order is the registry's, which groups the families.
cutoffs_cut_lines <- function(rows) {
  sprintf("%-11s %-14s cut %-10s flags %s%s", rows$selector,
          map_chr2(format_level, rows$rate, rows$rate_arg),
          vapply(rows$cutoff, format_cutoff, character(1L)),
          map_chr2(format_burden, rows$n_flagged, rows$n_scored),
          ifelse(!is.na(rows$n_tied) & rows$n_tied > 0L,
                 sprintf("   %d sitting on the cut", rows$n_tied), ""))
}

# vapply over two parallel vectors. mapply() would return a list from a zero-row frame,
# and a block for a column where every rule declined is exactly that case.
map_chr2 <- function(fn, x, y) {
  vapply(seq_along(x), function(i) fn(x[[i]], y[[i]]), character(1L))
}

# The spread across the rules that cut, which is the number the record exists to show: one
# rule's burden is a choice, and the range over the rules is what that choice was made
# from.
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
  sprintf("Spread: %d (%s, %s) to %d (%s, %s) of %d, across the %d rules that cut.",
          cut$n_flagged[[lo]], share(lo), cut$selector[[lo]],
          cut$n_flagged[[hi]], share(hi), cut$selector[[hi]],
          cut$n_scored[[hi]], nrow(cut))
}

# The cuts that resolved but warned on the way. Reported here because the verb collects
# those conditions rather than signalling them -- a diagnostic nobody sees is worse than
# no diagnostic, and the burden alone does not say which of its two readings applies.
cutoffs_watch_lines <- function(rows) {
  notes <- vapply(seq_len(nrow(rows)),
                  function(i) cutoff_watch_note(rows[i, , drop = FALSE]),
                  character(1L))
  at <- which(!is.na(notes))
  if (length(at) == 0L) {
    return(character(0L))
  }
  # One entry per (rule, note): a within-scale block holds one row per scale, and the same
  # sentence repeated forty times is not forty findings.
  seen <- unique(data.frame(selector = rows$selector[at], note = notes[at],
                            stringsAsFactors = FALSE))
  design_wrap(paste0("Watch: ",
                     paste(sprintf("%s -- %s", seen$selector, seen$note),
                           collapse = "; "), "."), indent = 2L, exdent = 4L)
}

# The rules that looked at this column and declined, each with the cause it gave.
cutoffs_declined_lines <- function(rows) {
  declined <- rows[is.na(rows$cutoff), , drop = FALSE]
  if (nrow(declined) == 0L) {
    return(character(0L))
  }
  design_wrap(paste0("No cutoff: ",
                     paste(sprintf("%s -- %s", declined$selector, declined$reason),
                           collapse = "; "), "."), indent = 2L, exdent = 4L)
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
# (which tail), then the burdens, the spread, and what declined.
cutoffs_column_block <- function(x, column) {
  rows <- x$cutoffs[x$cutoffs$column == column, , drop = FALSE]
  head <- sprintf("%s [%s tail]", column, rows$direction[[1L]])
  c(head, paste0("  ", cutoffs_cut_lines(rows[!is.na(rows$cutoff), , drop = FALSE])),
    paste0("  ", cutoffs_spread_line(rows)), cutoffs_watch_lines(rows),
    cutoffs_declined_lines(rows))
}

# The scale-resolution form: one line per (method, rule) with the range over that method's
# scales, because a within-scale call is one block per scale per rule and a battery of
# forty scales would print four hundred lines of a table `$cutoffs` already holds.
cutoffs_method_block <- function(x, method) {
  rows <- x$cutoffs[x$cutoffs$method %in% method, , drop = FALSE]
  head <- sprintf("%s [%s tail, %d scale%s]", method, rows$direction[[1L]],
                  length(unique(rows$scale)),
                  if (length(unique(rows$scale)) == 1L) "" else "s")
  body <- vapply(unique(rows$selector), function(selector) {
    at <- rows[rows$selector == selector, , drop = FALSE]
    cut <- at[!is.na(at$cutoff), , drop = FALSE]
    if (nrow(cut) == 0L) {
      return(sprintf("%-11s cut on none of %d scales -- %s", selector, nrow(at),
                     at$reason[[1L]]))
    }
    sprintf("%-11s cut %s to %s on %d / %d scales   flags %d to %d per scale",
            selector, format_cutoff(min(cut$cutoff)), format_cutoff(max(cut$cutoff)),
            nrow(cut), nrow(at), min(cut$n_flagged), max(cut$n_flagged))
  }, character(1L), USE.NAMES = FALSE)
  c(head, paste0("  ", body), cutoffs_watch_lines(rows))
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
                     {length(unique(rows$column))} score column{?s} = {nrow(rows)} \\
                     cutoff{?s}, over {x$n} respondent{?s}.")
      verbatim_lines(unlist(blocks, use.names = FALSE))
      if (nrow(x$refusals) > 0L) {
        cli::cli_text("Never asked, for want of an input this call cannot supply \\
                       ({.code $refusals}):")
        verbatim_lines(cutoffs_refusal_lines(x))
      }
      cli::cli_text("What each rule promises ({.code $cutoffs$promises}):")
      verbatim_lines(cutoffs_promise_lines(x))
    }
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
