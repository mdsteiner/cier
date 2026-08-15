# cier_score(): the scoring verb, the `cier_scores` record, and the dispatcher behind
# them. The per-method scorers are in R/score-methods.R, the arithmetic in
# R/index-kernels-*.R, the prepared data in R/cier-prepare.R.
#
# ONE COLUMN PER SCORE, AND NO CUTOFF ANYWHERE. Scoring and cutting are separate
# decisions taken by separate verbs, so nothing here resolves a threshold, produces a
# flag, or reads one. A record carries values, the reason each missing value is missing,
# and the two per-respondent diagnostics a value alone cannot express.
#
# THE COLUMN DIMENSION IS (method x scoring unit), not method. Today every call scores
# the whole survey, so there is exactly one column per method and `$methods$scale` is NA
# throughout -- but the frame, the matrices and `as.data.frame()` are all keyed by column
# rather than by method, so a within-scale unit adds rows and columns instead of a
# dimension.
#
# ABSTENTION IS FIRST-CLASS AND IS ONE THING. `is.na($value)` IS the abstention; nothing
# else records it, so a `0` or a `FALSE` cannot stand in for one. `$reason` carries the
# cause in the same shape, and the constructor refuses a record where the two disagree.
#
# CERTIFICATION IS A SECOND, DISTINCT DIAGNOSTIC and is NOT an abstention. An index that
# answers on a row carrying nothing for it to read has answered -- usually with its best
# possible value, which reads as positive evidence of care. An abstention would have said
# so; this does not, which is exactly why it is invisible in an abstention count and needs
# a field of its own (see ?cier_gnormed).

# Assemble a cier_scores. `value` / `reason` / `certified` are n x M matrices sharing
# `methods$column` as their column names.
new_cier_scores <- function(value, reason, certified, methods, diagnostics) {
  validate_new_cier_scores(value, reason, certified, methods)
  structure(
    list(value = value, reason = reason, certified = certified,
         methods = methods, diagnostics = diagnostics),
    class = "cier_scores"
  )
}

# Contract guard: the three matrices are parallel, and every abstention carries exactly
# one reason. A missing value with no reason, or a reason on a scored cell, would leave
# the printed abstention inventory disagreeing with the values it describes.
validate_new_cier_scores <- function(value, reason, certified, methods) {
  ok <- all(c(
    is.matrix(value), is.numeric(value),
    identical(dim(reason), dim(value)), is.character(reason),
    identical(dim(certified), dim(value)), is.logical(certified),
    identical(colnames(value), methods$column),
    nrow(methods) == ncol(value),
    identical(is.na(value), !is.na(reason)),
    !anyNA(certified)
  ))
  if (!ok) {
    cier_abort(
      "cier_error_state",
      c("Invalid {.cls cier_scores} construction (internal contract).",
        "i" = "{.field value}, {.field reason} and {.field certified} must be \\
               parallel matrices whose columns are {.code methods$column}.",
        "i" = "Every abstention ({.code is.na(value)}) carries exactly one \\
               {.field reason}, and {.field certified} is never {.val NA}.")
    )
  }
  invisible(NULL)
}

#' Score respondents on the C/IER indices
#'
#' @description
#' Computes one score per respondent for each C/IER method, and nothing else: no cutoff
#' is resolved and no respondent is flagged. Choosing a threshold is a separate decision
#' taken on the scores this returns.
#'
#' @details
#' **What each method measures, what it catches and what it misses** is on its own
#' reference page: [cier_irv], [cier_longstring], [cier_lazr], [cier_autocorrelation],
#' [cier_even_odd], [cier_personal_reliability], [cier_psychsyn], [cier_psychant],
#' [cier_mahalanobis], [cier_person_total], [cier_gnormed], [cier_ht],
#' [cier_total_time], [cier_page_time]. Those pages also list the per-method arguments
#' `control` accepts.
#'
#' **Which responses a method reads is a property of the method, not a choice you make.**
#' The same statistic on the same row gives a different verdict on the responses as
#' collected and on the keyed ones, so it cannot be a knob. The split-half and person-fit
#' methods reflect reverse-keyed items onto the trait direction first ([cier_even_odd],
#' [cier_personal_reliability], [cier_gnormed], [cier_ht]). The rest read the responses as
#' collected, each for its own reason: the sequence family because key reversal destroys
#' the straightlining signature, [cier_person_total] because that is the form the
#' literature computes and the one the published results reproduce, the pairing family
#' because reverse-scoring would collapse the very correlations it selects pairs on, and
#' [cier_mahalanobis] because its metric is unchanged by the reflection either way.
#'
#' **The sequence indices read the order the respondent actually saw.** Where
#' [cier_prepare()] recorded an administration order, [cier_longstring], [cier_lazr] and
#' [cier_autocorrelation] score the responses gathered into presented order, which is
#' built once per call. Where presentation was randomised and never recorded they abstain
#' with that reason rather than falling back on the stored column order, which is the one
#' order known to be wrong. Where the order was recorded for some respondents and not
#' others, only those respondents abstain.
#'
#' **A method that cannot be scored returns `NA` with a reason, and the rest of the call
#' still runs.** A payload you did not supply, a battery Gnormed's single-category backend
#' refuses, an instrument with one scale, a lost administration order: each is recorded as
#' an abstention with its cause, never as an error and never as a `0`. A malformed `items`
#' frame is different -- that is a mistake to correct, so the method raises.
#'
#' @param x A `cier_data` from [cier_prepare()], or a bare response matrix (data.frame /
#'   tibble coerced internally), which is prepared internally with `items`. Prepare the
#'   data yourself when you want the feasibility report, or an administration order.
#' @param items Optional item metadata, one row per item aligned to the columns of `x`,
#'   used only when `x` is a bare matrix. See [cier_prepare()] for the columns each
#'   method reads. Supplying it alongside a prepared `x` is an error: the prepared object
#'   already carries one, and the keyed matrix was derived from it.
#' @param methods Character vector of method ids, or `NULL` (default) for every method
#'   whose data is present -- the response matrix alone, plus the methods whose `items`
#'   or timing payload you supplied. Naming a method whose payload is absent records an
#'   abstention rather than an error.
#' @param control Named list of per-method argument lists, keyed by method id, e.g.
#'   `control = list(cier_psychsyn = list(critical_r = 0.4))`. Each method's page lists
#'   the arguments it takes.
#' @param seed Optional integer making the randomised methods reproducible. Applied
#'   locally, so the caller's random state is restored. Each method draws from its own
#'   substream derived from `seed` and its own id, so which *other* methods you asked for
#'   cannot move a method's scores. A per-method `seed` in `control` wins.
#' @param seconds,page_seconds,items_per_page Optional payloads for the timing methods,
#'   one entry per respondent: total completion times in seconds for [cier_total_time],
#'   and a respondents-by-pages matrix of per-page totals with the declared item count per
#'   page for [cier_page_time].
#'
#' @return
#' A `cier_scores`: a list with the parallel `n` x (number of score columns) matrices
#' `value` (numeric, `NA` on abstention), `reason` (character, `NA` where a value was
#' produced) and `certified` (logical), plus a `methods` frame describing each column and
#' a `diagnostics` list holding whatever each method registers beside its score. Use
#' [as.data.frame()][as.data.frame.cier_scores] for a tidy long frame, `print()` for the
#' per-method inventory and `summary()` for the score distributions.
#'
#' @family orchestration
#' @export
#' @examples
#' # The 44 BFI items are the first 44 columns of the bundled example data;
#' # "_R" marks a reverse-keyed item and the scale is the BFI domain.
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' scores <- cier_score(bfi_careless[, 1:44], items, seed = 1)
#' scores
#' head(as.data.frame(scores))
#'
#' # A few methods, one of them retuned:
#' cier_score(bfi_careless[, 1:44], items,
#'            methods = c("cier_irv", "cier_psychsyn"),
#'            control = list(cier_psychsyn = list(critical_r = 0.4)))
cier_score <- function(x, items = NULL, methods = NULL, control = list(),
                       seed = NULL, seconds = NULL, page_seconds = NULL,
                       items_per_page = NULL) {
  call <- rlang::current_env()
  if (!is.null(seed)) check_int(seed, "seed", call = call)
  payloads <- score_check_payloads(seconds, page_seconds, items_per_page, call)
  data <- score_resolve_data(x, items, payloads, call)
  score_check_payload_rows(payloads, data$design$n, call)
  selected <- score_resolve_methods(methods, data, payloads, call)
  control <- score_check_control(control, selected, call)
  # Each randomised method on its own substream, so which OTHER methods were asked for
  # cannot move its scores.
  control <- splice_stream_seeds(control, selected, seed)
  if (any(selected %in% cier_methods_requiring_items())) {
    inform_if_unkeyed(data$items, data$design$k)
  }
  d <- score_inputs(data, payloads, selected, call)
  # The battery seed still wraps the run: it restores the caller's stream and covers any
  # stochastic path that takes no `seed` of its own.
  with_local_seed(seed, function() score_run(selected, data, d, control, payloads))
}

# ---- resolving the call ------------------------------------------------------

# The prepared data behind this call. A bare matrix is prepared here, so a casual caller
# never needs to know cier_prepare() exists; a prepared object is checked against the
# inputs it was built from, which is the one failure mode it introduces.
score_resolve_data <- function(x, items, payloads, call) {
  if (inherits(x, "cier_data")) {
    if (!is.null(items)) {
      cier_abort(
        "cier_error_input",
        c("{.arg items} cannot be supplied alongside a prepared {.arg x}.",
          "x" = "{.arg x} already carries an {.field items} frame, and its keyed \\
                 matrix and feasibility report were derived from that one.",
          "i" = "Prepare the metadata you mean to use: \\
                 {.code cier_prepare(responses, items)}."),
        data = list(arg = "items"), call = call
      )
    }
    return(check_cier_data(x, arg = "x", call = call))
  }
  responses <- check_responses(x, arg = "x", call = call)
  build_cier_data(responses, items, payloads, call, decide_cells = FALSE)
}

# The methods this call scores, in registry order. `NULL` takes every method whose data is
# present -- the matrix-only ones always, the rest as their payload arrives -- so the
# default names no preferred index and ships no screening policy. A named id the registry
# does not know aborts; a named id whose payload is absent abstains with a reason.
score_resolve_methods <- function(methods, data, payloads, call) {
  specs <- cier_method_specs()
  if (is.null(methods)) {
    supplied <- c("responses", names(payloads)[!vapply(payloads, is.null, logical(1L))],
                  if (!is.null(data$items)) "items")
    return(specs$method[specs$payload %in% supplied])
  }
  if (!is.character(methods) || anyNA(methods) || length(methods) == 0L) {
    cier_abort(
      "cier_error_input",
      "{.arg methods} must be {.val NULL} or a character vector of method ids.",
      data = list(arg = "methods"), call = call
    )
  }
  bad <- setdiff(methods, specs$method)
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{cli::qty(bad)}Unknown method{?s}: {.val {bad}}.",
        "i" = "Available methods: {.val {specs$method}}."),
      data = list(arg = "methods", observed = bad), call = call
    )
  }
  specs$method[specs$method %in% methods]
}

# Validate the standalone payloads: `page_seconds` and `items_per_page` arrive together
# or not at all, since half a pair is a mistake rather than an absent payload. The scorers
# own the rest of each payload's contract.
score_check_payloads <- function(seconds, page_seconds, items_per_page, call) {
  if (is.null(page_seconds) != is.null(items_per_page)) {
    have <- if (is.null(page_seconds)) "items_per_page" else "page_seconds"
    want <- if (is.null(page_seconds)) "page_seconds" else "items_per_page"
    cier_abort(
      "cier_error_input",
      c("{.arg {have}} was supplied without {.arg {want}}.",
        "i" = "The rapid-page score needs both -- give the pair, or neither."),
      data = list(arg = want), call = call
    )
  }
  list(seconds = seconds, page_seconds = page_seconds,
       items_per_page = items_per_page)
}

# Every payload carries one entry per respondent, in the row order of the responses.
# Checked once the respondent count is known, and before anything is scored: a payload of
# the wrong length would otherwise produce a score column of the wrong length, which is an
# internal contract failure rather than the input error it is.
score_check_payload_rows <- function(payloads, n, call) {
  for (arg in c("seconds", "page_seconds")) {
    payload <- payloads[[arg]]
    if (is.null(payload) || NROW(payload) == n) {
      next
    }
    cier_abort(
      "cier_error_input",
      c("{.arg {arg}} must carry one entry per respondent.",
        "x" = "Got {NROW(payload)} for the {n} respondent{?s} being scored.",
        "i" = "Subset every payload to the same respondents, in the same order."),
      data = list(arg = arg, observed = NROW(payload), expected = n), call = call
    )
  }
  invisible(NULL)
}

# Validate the per-method control list: a named list keyed by selected methods, each
# element an argument list whose names are real arguments of that method's scorer. Turns a
# typo into a typed error rather than an opaque do.call failure. Checked before anything
# is skipped, so an override for a method that later abstains is still allowed.
score_check_control <- function(control, selected, call) {
  if (!is.list(control)) {
    cier_abort(
      "cier_error_input",
      "{.arg control} must be a named list of per-method argument lists.",
      data = list(arg = "control"), call = call
    )
  }
  if (length(control) == 0L) {
    return(control)
  }
  nms <- names(control)
  check_unique_names(nms, "control", call = call)
  if (!all(vapply(control, is.list, logical(1L)))) {
    cier_abort(
      "cier_error_input",
      "Each {.arg control} entry must be a list of arguments for one method.",
      data = list(arg = "control"), call = call
    )
  }
  bad <- setdiff(nms, selected)
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg control} names method{?s} not being scored: {.val {bad}}.",
        "i" = "Add {cli::qty(bad)}{?it/them} to {.arg methods}, supply the payload \\
               {cli::qty(bad)}{?it needs/they need}, or drop the override."),
      data = list(arg = "control", observed = bad), call = call
    )
  }
  for (nm in nms) {
    score_check_control_args(nm, control[[nm]], call)
  }
  control
}

score_check_control_args <- function(method, args, call) {
  if (length(args) == 0L) {
    return(invisible(NULL))
  }
  nms <- names(args)
  check_unique_names(nms, "control", call = call)
  allowed <- setdiff(names(formals(method_scorer(method))), "d")
  bad <- setdiff(nms, allowed)
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      # qty(bad) pins the plural quantity: two vectors interpolate, so {?s} cannot infer
      # which drives it.
      c("Unknown {cli::qty(bad)}{.arg control} argument{?s} for {.val {method}}: \\
         {.val {bad}}.",
        "i" = if (length(allowed) == 0L) {
          "{.val {method}} takes no arguments."
        } else {
          "Valid arguments: {.val {allowed}}."
        }),
      data = list(arg = "control", method = method, observed = bad), call = call
    )
  }
  invisible(NULL)
}

# Give each of `methods` its own substream off `seed`, spliced into that method's control
# entry. One seed covering several methods must not put them on ONE sequential stream:
# they would draw in run order, so dropping a method would move every later one's draws
# and with them its scores -- two runs differing only in which methods were asked for
# would disagree. An explicit per-method `seed` wins, a method with no `seed` argument is
# left alone, and a NULL `seed` splices nothing.
splice_stream_seeds <- function(control, methods, seed) {
  if (is.null(seed)) {
    return(control)
  }
  for (m in methods) {
    if (!is.null(control[[m]]$seed) ||
          !"seed" %in% names(formals(method_scorer(m)))) {
      next
    }
    control[[m]] <- c(control[[m]], list(seed = derive_stream_seed(seed, m)))
  }
  control
}

# ---- the routed inputs -------------------------------------------------------

# Everything a scorer may read, built ONCE per call. `$raw` and `$presented` are the two
# matrices the routing chooses between; `$k` is the scored column count, which is what a
# parameter default resolves on.
#
# The presented matrix is derived, never stored, so it is built here and only where some
# order-sensitive method can actually be scored -- on a lost order they abstain, and on a
# fixed one the accessor returns `$raw` itself, so a caller who declared no order pays
# nothing.
score_inputs <- function(data, payloads, selected, call) {
  specs <- cier_method_specs()
  sensitive <- specs$method[specs$order_sensitive]
  live <- intersect(selected, sensitive)
  live <- live[vapply(live, function(m) is.na(score_skip_reason(data, m, payloads)),
                      logical(1L))]
  presented <- if (length(live) > 0L) {
    order_presented(data$raw, data$order, call = call)
  }
  coverage <- order_row_coverage(data$order, data$design$n)
  list(raw = data$raw, presented = presented, items = data$items,
       k = data$design$k, n = data$design$n,
       partial_order = coverage$partial, order_none = coverage$none,
       seconds = payloads$seconds, page_seconds = payloads$page_seconds,
       items_per_page = payloads$items_per_page, call = call)
}

# The respondents whose administration order was recorded less completely than the rest of
# the sample's. A missing position is missing ORDER, not missing data: the respondent's
# answers are all there, but the sequence they were shown is not, so only the methods that
# read the sequence withdraw, and only for them. All-FALSE where there is no mask.
#
# `none` splits off the respondents recording NO position at all. They withdraw for the
# same reason, but they are a different export to chase: a reader told their order is
# "partly" recorded goes looking for the covered subset there is none of.
order_row_coverage <- function(order, n) {
  coverage <- order$coverage
  if (is.null(coverage)) {
    return(list(partial = rep(FALSE, n), none = rep(FALSE, n)))
  }
  list(partial = coverage$by_row < coverage$columns, none = coverage$by_row == 0L)
}

# Why THIS call cannot score `method`, or NA when it can. Two halves, taken from two
# places on purpose. The payload verdict is re-derived from the payloads this call was
# given, because a prepared object reports the payloads IT was shown and a caller may
# score with more. Everything the data itself decides -- a backend limit, a lost
# administration order, a single-scale instrument -- comes off the prepared object, so the
# printed verdict and the recorded abstention cannot disagree about it.
score_skip_reason <- function(data, method, payloads) {
  payload <- design_payload_reason(method, data$items, payloads)
  if (!is.na(payload)) {
    return(payload)
  }
  design_structural_reason(data, method)
}

# ---- running them ------------------------------------------------------------

# Which scorer implements each method. Held by NAME and resolved on use, so the mapping
# does not depend on the order the package's files are sourced in, and so the formals
# `control` is validated against are the scorer's own rather than a wrapper's restatement
# of them. A registry id with no scorer is a build-time mistake, not a user error.
.cier_scorers <- c(
  cier_longstring           = "score_longstring",
  cier_irv                  = "score_irv",
  cier_even_odd             = "score_even_odd",
  cier_personal_reliability = "score_personal_reliability",
  cier_psychsyn             = "score_psychsyn",
  cier_psychant             = "score_psychant",
  cier_mahalanobis          = "score_mahalanobis",
  cier_person_total         = "score_person_total",
  cier_gnormed              = "score_gnormed",
  cier_ht                   = "score_ht",
  cier_autocorrelation      = "score_autocorrelation",
  cier_lazr                 = "score_lazr",
  cier_total_time           = "score_total_time",
  cier_page_time            = "score_page_time"
)

method_scorer <- function(method) {
  at <- match(method, names(.cier_scorers))
  if (is.na(at)) {
    cier_abort("cier_error_state",
               "No scorer registered for method {.val {method}}.",
               data = list(observed = method))
  }
  match.fun(.cier_scorers[[at]])
}

# Score every selected method and assemble the record. The skip decision is the prepared
# object's, not this loop's: it covers the payload a caller did not supply, the backend
# limit a mixed battery puts on Gnormed, the single-scale instrument the split-half family
# cannot correlate across, and the lost administration order -- all knowable before
# anything runs, and all read from the same accessor print() reads, so the printed verdict
# and the recorded abstention cannot disagree.
score_run <- function(selected, data, d, control, payloads) {
  specs <- cier_method_specs()
  rows <- specs[match(selected, specs$method), , drop = FALSE]
  n <- d$n
  value <- matrix(NA_real_, n, length(selected),
                  dimnames = list(rownames(d$raw), selected))
  reason <- matrix(NA_character_, n, length(selected),
                   dimnames = dimnames(value))
  certified <- matrix(FALSE, n, length(selected), dimnames = dimnames(value))
  diagnostics <- stats::setNames(vector("list", length(selected)), selected)
  for (i in seq_along(selected)) {
    m <- selected[[i]]
    skip <- score_skip_reason(data, m, payloads)
    if (!is.na(skip)) {
      reason[, i] <- skip
      next
    }
    out <- score_call_method(m, rows[i, , drop = FALSE], d, control[[m]])
    if (is.character(out)) {                 # a backend limit the design could not see
      reason[, i] <- out
      next
    }
    value[, i] <- out$value
    certified[, i] <- out$certified %||% FALSE
    reason[, i] <- score_reasons(out$value, out$reason)
    # `[i] <-` not `[[i]] <-`: assigning NULL through `[[` DELETES the element and shifts
    # every later method's diagnostics onto the wrong name.
    diagnostics[i] <- list(out$diagnostics)
  }
  out <- new_cier_scores(value, reason, certified, score_columns(rows), diagnostics)
  warn_if_nobody_scored(out, d$call)
  out
}

# One warning naming every column that could answer for NOBODY. An all-NA column is the
# easiest thing in a record to miss, and reading it as "this index cleared everyone" is
# exactly the misread the abstention doctrine exists to prevent. Raised once for the whole
# call rather than once per method, so a thirteen-method call does not bury the answer in
# thirteen warnings; the cause-specific warnings a method raises for itself are separate
# and say something this cannot.
#
# EVERY distinct cause in the column, not the first respondent's: a column can be empty
# because different respondents failed differently, and naming one of them would report a
# cause that does not hold for most of the sample.
warn_if_nobody_scored <- function(x, call) {
  empty <- colSums(!is.na(x$value)) == 0L
  if (!any(empty)) {
    return(invisible(NULL))
  }
  columns <- x$methods$column[empty]
  reasons <- vapply(which(empty), function(i) {
    causes <- unique(x$reason[, i])
    paste(causes[!is.na(causes)], collapse = "; ")
  }, character(1L))
  cier_warn(
    "cier_warning_insufficient_items",
    c("{cli::qty(columns)}{?This method/These methods} could not evaluate anyone: \\
       {.val {columns}}.",
      "i" = "{paste(sprintf('%s: %s', columns, reasons), collapse = '; ')}.",
      "i" = "Every value is {.val NA} with its reason in {.code $reason}; an empty \\
             result there is absent evidence, not evidence of attentiveness."),
    data = list(method = columns, reason = reasons), call = call
  )
  invisible(NULL)
}

# Call one scorer with its routed inputs and the caller's overrides. Returns the
# normalised score record, or a character skip reason when the method raised a typed
# backend limit -- the backstop for the limits the prepared object cannot see in advance,
# such as an `items` frame whose `max` the report could not read. Every other error
# belongs to the verb the user called: re-raised against its frame, class chain and
# payload untouched, with the method named, because most preconditions bind one method
# rather than the whole call.
score_call_method <- function(method, row, d, args) {
  input <- d
  input$responses <- if (isTRUE(row$order_sensitive)) d$presented else d$raw
  out <- tryCatch(
    withCallingHandlers(
      do.call(method_scorer(method), c(list(input), args)),
      # Said once for the whole call; muffle the per-method repeats.
      cier_message_forward_keyed = function(m) invokeRestart("muffleMessage")
    ),
    cier_error_backend_limit = function(e) {
      cier_condition_data(e)$reason %||% "backend limit"
    },
    cier_error = function(e) {
      cier_reraise(e, d$call,
                   c("i" = cli::format_inline("Raised by {.val {method}}.")))
    }
  )
  if (is.character(out)) {
    return(out)
  }
  out <- as_score_result(out)
  # An order-sensitive method reads a sequence this respondent has only part of, so it
  # withdraws for them alone. Applied here rather than in the scorer: it is a fact about
  # the order, which the routing owns, and the scorer never sees the mask.
  if (isTRUE(row$order_sensitive) && any(d$partial_order)) {
    out$value[d$partial_order] <- NA_real_
    out$reason <- score_reasons(out$value, out$reason)
    out$reason[d$partial_order] <-
      order_incomplete_reason(d$order_none[d$partial_order])
    out$certified <- out$certified %||% rep(FALSE, length(out$value))
    out$certified[d$partial_order] <- FALSE
  }
  out
}

order_incomplete_reason <- function(none) {
  ifelse(none,
         "no administration order recorded for this respondent",
         "administration order recorded for only part of this respondent's items")
}

# One reason per abstaining cell and none anywhere else. `reason` is what the scorer knew
# -- one cause for the whole column, or one per respondent -- and the generic phrase fills
# the cells it did not name, so an unexplained NA cannot reach the record.
score_reasons <- function(value, reason) {
  out <- rep(NA_character_, length(value))
  missing <- is.na(value)
  if (!any(missing)) {
    return(out)
  }
  filled <- if (is.null(reason)) {
    NA_character_
  } else if (length(reason) == 1L) {
    reason
  } else {
    reason[missing]
  }
  out[missing] <- filled
  out[missing & is.na(out)] <- "no score for this respondent"
  out
}

# One row per score column: what it is, which unit it describes, and how to read it.
# `scale` is NA at survey resolution -- the column is the whole instrument -- and is where
# a within-scale unit names itself.
score_columns <- function(rows) {
  data.frame(column = rows$method, method = rows$method, scale = NA_character_,
             direction = rows$flag_direction, resolution = "survey",
             stringsAsFactors = FALSE)
}

# ---- reading the record ------------------------------------------------------

# The abstention inventory: one row per (column, reason) with the respondents it covers.
# print(), summary() and any caller read it from here, so the printed count and the
# recorded reasons are one derivation.
#
# Reasons keep FIRST-APPEARANCE order rather than being sorted. table() would order them
# by the collation locale, so the same record would print its causes in a different order
# on two machines -- and print / summary are snapshot-locked.
scores_abstentions <- function(x) {
  rows <- lapply(seq_len(ncol(x$value)), function(i) {
    r <- x$reason[, i]
    r <- r[!is.na(r)]
    if (length(r) == 0L) {
      return(NULL)
    }
    causes <- unique(r)
    data.frame(column = x$methods$column[[i]], method = x$methods$method[[i]],
               reason = causes,
               n = tabulate(match(r, causes), length(causes)),
               stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (length(rows) == 0L) {
    return(data.frame(column = character(0L), method = character(0L),
                      reason = character(0L), n = integer(0L),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

#' Coerce scores to a data frame
#'
#' @details
#' The long form -- one row per respondent per score column -- because that is the shape
#' that survives a within-scale call and the shape a plot or a join wants. The wide
#' numeric matrix is `x$value`.
#'
#' `abstained` is `is.na(value)`, and every abstention carries a `reason`. `certified`
#' marks the respondents an index answered for on a row that carried nothing for it to
#' read -- an answer, not an abstention, and usually the index's best possible value (see
#' [cier_gnormed]).
#'
#' @param x A `cier_scores` object, as returned by [cier_score()].
#' @param ... Ignored.
#' @return A data frame with `respondent`, `method`, `scale`, `value`, `abstained`,
#'   `certified` and `reason` columns.
#' @export
as.data.frame.cier_scores <- function(x, ...) {
  n <- nrow(x$value)
  m <- ncol(x$value)
  out <- data.frame(
    respondent = rep(seq_len(n), times = m),
    method = rep(x$methods$method, each = n),
    scale = rep(x$methods$scale, each = n),
    value = as.vector(x$value),
    abstained = as.vector(is.na(x$value)),
    certified = as.vector(x$certified),
    reason = as.vector(x$reason),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

# One line per score column: how many respondents it answered for, and the two things a
# count of answers cannot say -- how many it declined, and how many it certified.
#
# The share goes through format_share_pct(), which is also what the prepared report prints:
# it renders a nonzero share too small to survive rounding as "<0.1%" rather than "0.0%",
# and one index answering for a handful of a large sample is exactly the case a reader must
# not read as "answered for nobody".
scores_column_lines <- function(x) {
  n <- nrow(x$value)
  vapply(seq_len(ncol(x$value)), function(i) {
    n_scored <- sum(!is.na(x$value[, i]))
    n_cert <- sum(x$certified[, i])
    sprintf("%s: %d / %d scored (%s)%s", x$methods$column[[i]], n_scored, n,
            format_share_pct(n_scored / n),
            if (n_cert > 0L) sprintf("  [%d certified]", n_cert) else "")
  }, character(1L))
}

#' Print a cier scores record
#'
#' @param x A `cier_scores` object, as returned by [cier_score()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_scores <- function(x, ...) {
  n <- nrow(x$value)
  m <- ncol(x$value)
  abst <- scores_abstentions(x)
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier scores")
    cli::cli_text("{m} method{?s} on {n} respondent{?s}; no cutoff resolved.")
    cli::cli_verbatim(paste0("  ", scores_column_lines(x)))
    if (nrow(abst) > 0L) {
      cli::cli_text("Abstentions:")
      cli::cli_verbatim(paste0("  ", sprintf("%s: %d -- %s", abst$column, abst$n,
                                             abst$reason)))
    }
    if (any(x$certified)) {
      cli::cli_text("Certified respondents were SCORED, not skipped, on a row that \\
                     carried nothing for the index to read. Look at what it said about \\
                     them in {.code $value}: that answer is a property of the index, \\
                     not evidence about the respondent.")
    }
    cli::cli_alert_info("Scores in {.code $value}; \\
                        {.code as.data.frame()} for the long form.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

#' Summarise a cier scores record
#'
#' A fuller view than [print()][print.cier_scores]: per method, the flag direction, the
#' scoring unit, the scored and abstained counts, and the quartiles of the scored values.
#'
#' @param object A `cier_scores` object, as returned by [cier_score()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_scores <- function(object, ...) {
  x <- object
  n <- nrow(x$value)
  quartile_line <- function(i) {
    scored <- x$value[!is.na(x$value[, i]), i]
    head <- sprintf("%s [%s, %s]  %d / %d scored", x$methods$column[[i]],
                    x$methods$direction[[i]], x$methods$resolution[[i]],
                    length(scored), n)
    if (length(scored) == 0L) {
      return(head)
    }
    qs <- signif(stats::quantile(scored, c(0, .25, .5, .75, 1), names = FALSE,
                                 type = 7L), 3)
    paste0(head, sprintf("  |  min %s | Q1 %s | median %s | Q3 %s | max %s",
                         qs[[1L]], qs[[2L]], qs[[3L]], qs[[4L]], qs[[5L]]))
  }
  abst <- scores_abstentions(x)
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier scores (summary)")
    cli::cli_text("{ncol(x$value)} method{?s} on {n} respondent{?s}; \\
                   direction and scoring unit in brackets.")
    cli::cli_verbatim(paste0("  ", vapply(seq_len(ncol(x$value)), quartile_line,
                                          character(1L))))
    if (nrow(abst) > 0L) {
      cli::cli_text("Abstentions, by cause:")
      cli::cli_verbatim(paste0("  ", sprintf("%s: %d -- %s", abst$column, abst$n,
                                             abst$reason)))
    }
    n_cert <- colSums(x$certified)
    if (any(n_cert > 0L)) {
      cli::cli_text("Certified (scored, not skipped, on a row that carried nothing \\
                     for the index to read):")
      cli::cli_verbatim(paste0("  ", sprintf("%s: %d", x$methods$column[n_cert > 0L],
                                             n_cert[n_cert > 0L])))
    }
    cli::cli_alert_info("A score is not a verdict: cutting it is a separate decision.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
