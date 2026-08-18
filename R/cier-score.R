# cier_score(): the scoring verb, the `cier_scores` record, and the dispatcher behind
# them. The per-method scorers are in R/score-methods.R, the arithmetic in
# R/index-kernels-*.R, the prepared data in R/cier-prepare.R.
#
# ONE COLUMN PER SCORE, AND NO CUTOFF ANYWHERE. Scoring and cutting are separate
# decisions taken by separate verbs, so nothing here resolves a threshold, produces a
# flag, or reads one. A record carries values, the reason each missing value is missing,
# and the two per-respondent diagnostics a value alone cannot express.
#
# THE COLUMN DIMENSION IS (method x scoring unit), not method. `by` chooses the unit: the
# whole instrument, or one block per item scale. The frame, the matrices and
# `as.data.frame()` are all keyed by COLUMN rather than by method, so a within-scale call
# adds columns instead of a dimension. `$methods$scale` names the unit and is NA at survey
# resolution.
#
# A REFUSAL IS NOT AN ABSTENTION, AND THE TWO MUST NOT BE CONFLATED. An abstention is an
# index that could have answered here and did not: it produces a column of `NA` with a
# cause. A refusal is an index that has no within-scale FORM at all -- the split-half pair
# correlates halves across a person's subscales, the sequence family reads runs of the
# presented sequence -- so there is no such column to produce and none is. Refusals are
# taken from the registry's `resolution` column rather than named here, logged on
# `$refusals` and raised as a typed condition, so a protocol that cannot produce a
# scale-level decision says so rather than quietly producing a survey-level one instead.
#
# ABSTENTION IS FIRST-CLASS AND IS ONE THING. `is.na($value)` IS the abstention; nothing
# else records it, so a `0` or a `FALSE` cannot stand in for one. `$reason` carries the
# cause in the same shape, and the constructor refuses a record where the two disagree.
# At scale resolution abstention is the MAJORITY of the record rather than a footnote --
# real scales run from two items to forty-odd, and most indices carry an item floor -- so
# print() and summary() render it per method with a scale count, not as holes in a table.
#
# A CAUSE IS REPORTED AS A RATE, so a per-respondent reason has to GROUP. Two respondents
# who abstained for the same cause carry the same string, byte for byte, and the sentences
# name no counts -- `table()` over a `$reason` column is the abstention-by-cause report, and
# a count spliced into the string would turn every respondent into their own cause. A cause
# that holds for the WHOLE column is one string and is free to name its numbers. The generic
# phrase score_reasons() falls back on is the backstop for a cause a scorer did not name,
# never a substitute for naming one.
#
# THE OBSTACLES THE DATA DECIDES ARE THE PREPARED OBJECT'S VERDICT, NOT THIS LAYER'S, and
# they are read back through design_structural_reason() at survey resolution and
# unit_structural_reason() per scale. Two of them are properties of the INSTRUMENT rather
# than of an item block -- a response lattice mixing category counts, and a key with an
# undeclared item in it -- so a scale unit re-decides them on its own items and an index the
# survey withdraws comes back inside a block that is free of the obstacle. That is what
# `$recovered` counts, and it is why neither is an abort: an undeclared polarity and a mixed
# battery are things a data set IS, so the index is withdrawn with a reason the way a lost
# administration order withdraws the sequence family.
#
# CERTIFICATION IS A SECOND, DISTINCT DIAGNOSTIC and is NOT an abstention. An index that
# answers on a row carrying nothing for it to read has answered -- usually with its best
# possible value, which reads as positive evidence of care. An abstention would have said
# so; this does not, which is exactly why it is invisible in an abstention count and needs
# a field of its own (see ?cier_gnormed).
#
# `$methods$direction` IS THE INDEX'S REGISTERED TAIL and may be "both": IRV is compressed
# by one class of careless responding and inflated by another, so the cutoff layer resolves
# a cutoff at each end of it.
#
# THE ATTAINABLE RANGE RIDES ON `$diagnostics[[column]]$attainable` where the index has one
# (R/attainable-range.R). It is computed HERE rather than inside the scorer, because the
# bound is a property of the (index, scoring unit, design) and a scorer is deliberately
# blind to which unit it is on -- and it is read by the cutoff layer, which has no other
# way to know what the statistic could have reached.

# Assemble a cier_scores. `value` / `reason` / `certified` are n x M matrices sharing
# `methods$column` as their column names. `refusals` and `recovered` are the two things
# the scoring UNIT decided rather than the data: which methods have no form at this
# resolution, and which the unit bought back from a survey-level obstacle.
new_cier_scores <- function(value, reason, certified, methods, diagnostics,
                            by = "survey", refusals = score_refusals_empty(),
                            recovered = score_recovered_empty()) {
  validate_new_cier_scores(value, reason, certified, methods)
  structure(
    list(value = value, reason = reason, certified = certified,
         methods = methods, diagnostics = diagnostics, by = by,
         refusals = refusals, recovered = recovered),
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
    # `%||%`: a zero-column matrix has NULL dimnames however they were set, and a record
    # with no columns is a real answer -- every method asked for was refused at this
    # resolution -- not a contract failure.
    identical(colnames(value) %||% character(0), methods$column),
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
#' taken on the scores this returns: [cier_find_cutoff()] resolves the candidate cutoffs
#' and [cier_flag()] applies the one you choose.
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
#' still runs.** A payload you did not supply, a battery that mixes response formats, an
#' instrument with one scale, an item whose polarity you declared unknown
#' (`reverse_keyed = NA`), a lost administration order: each is recorded as an abstention
#' with its cause, never as an error and never as a `0`. A malformed `items` frame is
#' different -- that is a mistake to correct, so the method raises.
#'
#' **A battery mixing response formats withdraws the five methods that pool raw values
#' across items** -- [cier_irv], [cier_even_odd], [cier_personal_reliability],
#' [cier_person_total] and [cier_gnormed]. Gnormed's backend cannot run at all; the other
#' four would return a number, and the number would not be the statistic they are
#' registered as, because the level and spread gap between a wide block and a narrow one
#' enters every within-person correlation and spread. Score each same-format block in its
#' own call, or use `by = "scale"` where your scales are each of one format.
#'
#' **Four methods reflect reverse-keyed items, so an undeclared polarity withdraws them**
#' -- [cier_even_odd], [cier_personal_reliability], [cier_gnormed] and [cier_ht]. An
#' `NA` in `items$reverse_keyed` says the polarity of that item is not known, which is what
#' an archived instrument with no authoritative key is; declaring it `FALSE` instead would
#' write a keying claim into the score that nobody can stand behind. The other ten methods
#' are unaffected, and `by = "scale"` still scores the scales whose own items are declared.
#'
#' @section Scoring within scales:
#' `by = "scale"` takes each statistic over one item scale at a time instead of over the
#' whole instrument, so the record gains a scale dimension: one column per
#' (method, scale), named `method@scale`. Every score is still per respondent; what
#' changes is the block of items it is taken over.
#'
#' **Which level of your hierarchy `items$scale` names is your decision, and cier does
#' not second-guess it.** Real instruments carry constructs, scales and facets, and they
#' differ by a factor of three in item count; cier scores whatever single partition you
#' declare. There is no second grouping column.
#'
#' **Seven methods have no within-scale form, and refuse rather than substituting one.**
#' [cier_even_odd] and [cier_personal_reliability] correlate a person's half-scores
#' *across* their subscales, so inside one scale there is nothing to correlate.
#' [cier_longstring], [cier_lazr] and [cier_autocorrelation] read runs of the *presented*
#' sequence, and a scale occupies a contiguous stretch of that sequence only on a blocked
#' instrument -- on a rotating one a within-scale run is a run nobody experienced. The
#' timing methods read no response columns at all. A refusal produces no column, is listed
#' on `$refusals`, and is reported as a typed condition, so a screening protocol that
#' cannot reach a per-scale decision says so rather than quietly returning a survey-level
#' one.
#'
#' **Expect most of a scale-level record to be abstentions.** Most methods carry an item
#' floor -- three items for [cier_gnormed] and [cier_ht], four for
#' [cier_autocorrelation], three qualifying pairs for [cier_psychsyn] -- and real scales
#' are often two or three items long. Each abstention carries its reason per scale, and
#' `print()` reports how many scales each method answered for rather than listing every
#' column.
#'
#' **What the scale unit buys back.** A battery that mixes response formats over the whole
#' instrument usually does not mix them inside one scale, a key with a hole in one scale is
#' still whole in the next, and a covariance that is ill-conditioned over forty items is not
#' over five. So the response lattice, the declared polarity and [cier_mahalanobis]'s floor
#' are all recomputed on the scale's own items rather than inherited from the survey.
#' `$recovered` records what that actually returned, which on a mixed battery of short
#' scales is usually less than it sounds.
#'
#' A method's own condition -- a singular covariance, a partial row, no qualifying pairs
#' -- is raised **once per call** rather than once per scale, so forty scales do not mean
#' forty copies of one sentence. The first one carries its class and one scale's numbers;
#' every per-scale cause is on `$reason` regardless, and `print()` counts the scales each
#' one covers.
#'
#' @param x A `cier_data` from [cier_prepare()], or a bare response matrix (data.frame /
#'   tibble coerced internally), which is prepared internally with `items`. Prepare the
#'   data yourself when you want the feasibility report, or an administration order.
#' @param items Optional item metadata, one row per item aligned to the columns of `x`,
#'   used only when `x` is a bare matrix. See [cier_prepare()] for the columns each
#'   method reads. Supplying it alongside a prepared `x` is an error: the prepared object
#'   already carries one, and the keyed matrix was derived from it.
#' @param order Optional administration order, used only when `x` is a bare matrix, and
#'   taking the same shapes as [cier_prepare()]'s `order`: a length-*k* vector, an
#'   *n* x *k* matrix of per-respondent positions, `"fixed"`, `"lost"`, or a list spec for
#'   a generated one. **Supply it whenever the respondents did not all see the items in
#'   column order.** Omitting it is not neutral: a bare matrix defaults to the identity, so
#'   [cier_longstring], [cier_lazr] and [cier_autocorrelation] measure runs in the stored
#'   column order rather than the order anyone was shown, and they return numbers rather
#'   than abstaining. Pass `"lost"` where the order was randomised but never recorded, and
#'   those three abstain with a reason instead. Supplying it alongside a prepared `x` is an
#'   error, for the same reason `items` is.
#' @param methods Character vector of method ids, or `NULL` (default) for every method
#'   whose data is present -- the response matrix alone, plus the methods whose `items`
#'   or timing payload you supplied. Naming a method whose payload is absent records an
#'   abstention rather than an error.
#' @param by The block of items each statistic is taken over: `"survey"` (default) for the
#'   whole instrument, or `"scale"` for one score per (respondent, scale, method). See
#'   *Scoring within scales*. `"scale"` needs a `scale` column on `items`; without one it
#'   is a typed error naming that column, never a fall-back to survey level and never one
#'   undifferentiated scale.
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
#' produced) and `certified` (logical), plus a `methods` frame describing each column
#' (`column`, `method`, `scale`, `direction`, `resolution`, `n_items`), a `diagnostics`
#' list holding whatever each method registers beside its score, `by`, and the two
#' resolution logs `refusals` and `recovered`. Use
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
#'
#' # One score per (respondent, scale, method). The BFI domains run 8 to 10 items, so
#' # every scale-resolution method clears its item floor here; two-item scales are where
#' # the abstentions start.
#' by_scale <- suppressWarnings(cier_score(bfi_careless[, 1:44], items, by = "scale"))
#' by_scale
#' by_scale$refusals      # the methods with no within-scale form
cier_score <- function(x, items = NULL, order = NULL, methods = NULL,
                       by = c("survey", "scale"), control = list(), seed = NULL,
                       seconds = NULL, page_seconds = NULL, items_per_page = NULL) {
  call <- rlang::current_env()
  by <- score_check_by(by, call)
  if (!is.null(seed)) check_int(seed, "seed", call = call)
  payloads <- score_check_payloads(seconds, page_seconds, items_per_page, call)
  data <- score_resolve_data(x, items, order, payloads, call)
  # A prepared object carries whatever payload it was prepared with, and this call's own
  # wins where both name one -- so re-supplying is allowed and overriding is explicit, while
  # a caller who already gave it to cier_prepare() need not give it twice.
  payloads <- score_inherit_payloads(payloads, data)
  score_check_payload_rows(payloads, data$design$n, call)
  units <- score_units(data, by, call)
  requested <- score_resolve_methods(methods, data, payloads, call)
  # ONE derivation, split two ways: a method is scored or it is refused, and deriving the
  # two separately would let a method fall out of both -- dropped with nothing logged,
  # which is the failure the refusal machinery exists to prevent. Split before `control`
  # is checked, so an override for a refused method is caught as the mistake it is rather
  # than silently discarded with the method.
  refused <- method_resolution_reason(requested, by)
  selected <- requested[refused == ""]
  refusals <- data.frame(method = requested[refused != ""],
                         reason = refused[refused != ""], stringsAsFactors = FALSE)
  control <- score_check_control(control, selected, call)
  # Each randomised method on its own substream, so which OTHER methods were asked for
  # cannot move its scores.
  control <- splice_stream_seeds(control, selected, seed)
  if (any(selected %in% cier_methods_requiring_items())) {
    inform_if_unkeyed(data$items, data$design$k)
  }
  d <- score_inputs(data, payloads, selected, call)
  warn_if_resolution_refused(refusals, by, call)
  # The battery seed still wraps the run: it restores the caller's stream and covers any
  # stochastic path that takes no `seed` of its own.
  with_local_seed(seed, function() {
    score_run(selected, units, data, d, control, payloads, by, refusals)
  })
}

# ---- the scoring unit --------------------------------------------------------

# `by` arrives either as the caller's one choice or as the signature default -- the whole
# vocabulary, which means "the first of them". match.arg() does exactly this and raises an
# untyped error where it fails; this raises the package's own.
score_check_by <- function(by, call) {
  if (identical(by, cier_score_resolutions())) {
    return(cier_score_resolutions()[[1L]])
  }
  check_choice(by, "by", cier_score_resolutions(), call = call)
  by
}

# The item blocks this call scores over: the whole instrument, or one per item scale. A
# unit is `$scale` -- NA for the survey, which is the whole instrument and has no label --
# and `$columns`, the response columns it covers.
#
# A within-scale call on data carrying no scale map is a REFUSAL naming the column that is
# missing, and neither fall-back is available. Survey level would answer a question the
# caller did not ask. One undifferentiated "scale" would be worse: bare item columns with
# no construct labels are common in archived data, and pooling hundreds of unrelated items
# into a single block would return a number for every method and call it a scale score.
score_units <- function(data, by, call) {
  if (identical(by, "survey")) {
    return(list(list(scale = NA_character_, columns = seq_len(data$design$k))))
  }
  if (is.null(data$scales)) {
    cier_abort(
      c("cier_error_no_scale_map", "cier_error_input"),
      c("{.code by = \"scale\"} needs a usable {.field scale} column on {.arg items}.",
        "x" = "None was declared, so this data set has no scales to score within.",
        "i" = "Give {.arg items} one non-empty {.field scale} label per response column.",
        "i" = "Which level of your hierarchy those labels name -- construct, scale or \\
               facet -- is your decision: cier scores the partition you declare and \\
               invents no other."),
      data = list(arg = "by"), call = call
    )
  }
  lapply(names(data$scales), function(label) {
    list(scale = label, columns = data$scales[[label]])
  })
}

# Why `method` has no form at resolution `by`, or "" where it has one. Taken from the
# registry's `resolution` column rather than from a list here, so an index that later
# joins the split-half or the sequence family inherits the refusal without this moving.
#
# The registry says only THAT a method is survey-only; which of three reasons it is for is
# read off the other columns rather than stored a fourth time. The timing methods are the
# ones taking a timing payload, the sequence family is the order-sensitive one, and the
# split-half pair is the one requiring scales to correlate across. Anything else that were
# ever registered survey-only gets the general sentence rather than someone else's.
method_resolution_reason <- function(methods, by) {
  if (identical(by, "survey")) {
    return(rep("", length(methods)))
  }
  specs <- cier_method_specs()
  rows <- specs[match(methods, specs$method), , drop = FALSE]
  vapply(seq_along(methods), function(i) {
    if (identical(rows$resolution[[i]], "scale")) {
      return("")
    }
    if (rows$payload[[i]] %in% c("seconds", "page_seconds")) {
      "one time for the whole instrument; it reads no response columns to divide"
    } else if (isTRUE(rows$order_sensitive[[i]])) {
      paste("a run of the presented sequence, which a scale occupies contiguously only on",
            "a blocked instrument -- on a rotating one two same-scale items are almost",
            "never adjacent on screen, so a within-scale run is one nobody experienced")
    } else if (methods[[i]] %in% cier_methods_requiring_scales()) {
      paste("a correlation of half-scores ACROSS a person's scales; within one scale",
            "there is nothing to correlate")
    } else {
      "defined on the whole instrument only"
    }
  }, character(1L))
}

# The zero-row prototype of `$refusals`: one row per method this resolution cannot carry.
# Kept on the record rather than only raised, because a study protocol has to be able to
# ask which decisions its own method set could not produce -- a `drop-scale` action that no
# protocol can reach must be logged as refused, never silently replaced by the
# survey-level decision.
score_refusals_empty <- function() {
  data.frame(method = character(0L), reason = character(0L), stringsAsFactors = FALSE)
}

# The refusal, said out loud once for the whole call. Not an abstention and not an error:
# the caller asked for something these methods do not have a form for, and the answer is
# that they were left out rather than substituted.
warn_if_resolution_refused <- function(refusals, by, call) {
  if (nrow(refusals) == 0L) {
    return(invisible(NULL))
  }
  cier_warn(
    "cier_warning_resolution_refused",
    c("{cli::qty(refusals$method)}{?This method has/These methods have} no \\
       within-{by} form, so {cli::qty(refusals$method)}{?it was/they were} left out: \\
       {.val {refusals$method}}.",
      "i" = "{paste(sprintf('%s: %s', refusals$method, refusals$reason),
                    collapse = '; ')}.",
      "i" = "They are on {.code $refusals}. Score them with \\
             {.code by = \"survey\"}; nothing here substitutes a survey-level score for \\
             a within-{by} one."),
    data = list(method = refusals$method, reason = refusals$reason), call = call
  )
  invisible(NULL)
}

# ---- resolving the call ------------------------------------------------------

# The prepared data behind this call. A bare matrix is prepared here, so a casual caller
# never needs to know cier_prepare() exists; a prepared object is checked against the
# inputs it was built from, which is the one failure mode it introduces.
#
# `order` REACHES THIS PATH BECAUSE OMITTING IT IS SILENT AND WRONG. A bare matrix with no
# order resolves to the identity, so the sequence family scores the stored column order --
# runs nobody experienced on a randomised instrument -- and returns numbers rather than an
# abstention. A caller who has the order but no reason to meet cier_prepare() could only
# get it in by preparing, which is exactly the step the bare-matrix path exists to spare
# them. It is the same argument cier_prepare() takes, in the same position.
# Fill this call's empty payload slots from the ones the prepared object was built with.
# Slot by slot rather than all-or-nothing: a caller who prepared with `seconds` and now adds
# `page_seconds` means both, not the second alone.
score_inherit_payloads <- function(payloads, data) {
  stored <- data$payloads
  if (is.null(stored)) {
    return(payloads)
  }
  for (nm in names(payloads)) {
    if (is.null(payloads[[nm]])) {
      payloads[[nm]] <- stored[[nm]]
    }
  }
  payloads
}

score_resolve_data <- function(x, items, order, payloads, call) {
  if (inherits(x, "cier_data")) {
    for (arg in c("items", "order")) {
      supplied <- if (identical(arg, "items")) items else order
      if (is.null(supplied)) next
      cier_abort(
        "cier_error_input",
        c("{.arg {arg}} cannot be supplied alongside a prepared {.arg x}.",
          "x" = "{.arg x} already carries an {.field items} frame and an \\
                 {.field order}, and its keyed matrix, presented matrix and \\
                 feasibility report were all derived from those -- so a second one \\
                 here would score a different dataset than the one that was checked.",
          "i" = "Prepare the metadata you mean to use: \\
                 {.code cier_prepare(responses, items, order = )}."),
        data = list(arg = arg), call = call
      )
    }
    return(check_cier_data(x, arg = "x", call = call))
  }
  responses <- check_responses(x, arg = "x", call = call)
  build_cier_data(responses, items, payloads, call, decide_cells = FALSE, order = order)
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
#
# One substream per METHOD, not per (method, scale): every scale of one index draws the
# same numbers, so a scale's score does not depend on how many other scales there are or
# on where it sits among them. That is the same reason RPR shares its splits across
# respondents rather than drawing per row.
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

# The routed inputs restricted to one scoring unit. The survey unit IS the whole bundle;
# a scale unit reads the same objects through its own columns, so every parameter default,
# every item floor and every lattice verdict resolves on the block actually being scored
# rather than on the instrument it was cut from.
#
# `$presented` is dropped rather than subsetted: the three methods that read it are
# survey-resolution and never reach a scale unit, and a presented sequence gathered from a
# subset of columns would be a sequence with holes in it.
score_unit_inputs <- function(d, unit) {
  if (is.na(unit$scale)) {
    return(d)
  }
  d$raw <- d$raw[, unit$columns, drop = FALSE]
  d$presented <- NULL
  # Subset, never re-index: an `item` column and character row names are how
  # check_items_alignment() catches a frame whose rows do not line up with the response
  # columns, and both come through a row subset still aligned to the columns taken with
  # them. Resetting either would silently retire that check inside every scale.
  if (!is.null(d$items)) {
    d$items <- d$items[unit$columns, , drop = FALSE]
  }
  d$k <- length(unit$columns)
  d
}

# Why THIS call cannot score `method` on `unit`, or NA when it can. Two halves, taken from
# two places on purpose. The payload verdict is re-derived from the payloads this call was
# given, because a prepared object reports the payloads IT was shown and a caller may
# score with more. Everything the data itself decides -- a backend limit, a lost
# administration order, a single-scale instrument -- comes off the prepared object, so the
# printed verdict and the recorded abstention cannot disagree about it.
score_skip_reason <- function(data, method, payloads, unit = NULL, spec = NULL) {
  payload <- design_payload_reason(method, data$items, payloads)
  if (!is.na(payload)) {
    return(payload)
  }
  if (is.null(unit) || is.na(unit$scale)) {
    return(design_structural_reason(data, method))
  }
  # The scale unit's own verdict, taken from the feasibility report's derivation rather than
  # restated here: it is what decides which cells the report offers for this unit, so a
  # second spelling would let the cells and the scores disagree about what ran.
  unit_structural_reason(spec %||% cier_method_spec(method), data$items, unit$columns,
                         identical(data$design$items, "ok"))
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

# Score every selected method on every scoring unit and assemble the record. The skip
# decision is the prepared object's, not this loop's: it covers the payload a caller did
# not supply, the backend limit a mixed battery puts on Gnormed, the single-scale
# instrument the split-half family cannot correlate across, and the lost administration
# order -- all knowable before anything runs, and all read from the same accessor print()
# reads, so the printed verdict and the recorded abstention cannot disagree. The one half
# a scale unit re-decides for itself are the two an item BLOCK can be free of -- a mixed
# response lattice and a key with a hole in it (unit_structural_reason).
#
# METHOD-MAJOR, unit within method: a reader scanning a scale-level record is asking what
# one index made of the instrument's scales, not what forty indices made of one scale.
score_run <- function(selected, units, data, d, control, payloads, by, refusals) {
  specs <- cier_method_specs()
  rows <- specs[match(selected, specs$method), , drop = FALSE]
  at_method <- rep(seq_along(selected), each = length(units))
  at_unit <- rep(seq_along(units), times = length(selected))
  methods <- score_columns(rows[at_method, , drop = FALSE], units[at_unit])
  n <- d$n
  value <- matrix(NA_real_, n, nrow(methods),
                  dimnames = list(rownames(d$raw), methods$column))
  reason <- matrix(NA_character_, n, nrow(methods), dimnames = dimnames(value))
  certified <- matrix(FALSE, n, nrow(methods), dimnames = dimnames(value))
  diagnostics <- stats::setNames(vector("list", nrow(methods)), methods$column)
  # Subset once per unit rather than once per cell: a forty-scale call would otherwise cut
  # the same block out of the matrix once for every method.
  inputs <- lapply(units, score_unit_inputs, d = d)
  seen <- if (length(units) > 1L) new.env(parent = emptyenv())
  for (i in seq_len(nrow(methods))) {
    m <- methods$method[[i]]
    # The registry row is sliced once and handed to both, rather than looked up again per
    # cell: on a forty-scale battery that is one lookup instead of several hundred.
    spec <- rows[at_method[[i]], , drop = FALSE]
    skip <- score_skip_reason(data, m, payloads, units[[at_unit[[i]]]], spec)
    if (!is.na(skip)) {
      reason[, i] <- skip
      next
    }
    out <- score_once(m, spec, inputs[[at_unit[[i]]]], control[[m]], seen)
    if (is.character(out)) {                 # a backend limit the design could not see
      reason[, i] <- out
      next
    }
    value[, i] <- out$value
    certified[, i] <- out$certified %||% FALSE
    reason[, i] <- score_reasons(out$value, out$reason)
    # `[i] <-` not `[[i]] <-`: assigning NULL through `[[` DELETES the element and shifts
    # every later column's diagnostics onto the wrong name.
    range <- attainable_range(m, score_index_inputs(inputs[[at_unit[[i]]]], spec))
    # A METHOD THAT COULD HAVE HAD A RANGE AND DID NOT IS RECORDED AS SUCH. Withholding the
    # bound is right where it is not exact -- classical MD's closed form does not hold under
    # the pairwise covariance an incomplete block forces -- but the veto then passes every
    # cut through, and a fence resolving far past any reachable score reports a healthy
    # status and flags nobody. That silence is the same wrong answer the veto exists to
    # catch, so the missing check is named rather than left to be noticed.
    withheld <- if (is.null(range)) attainable_withheld_reason(m)
    diagnostics[i] <- list(c(out$diagnostics,
                             if (!is.null(range)) {
                               list(attainable = range)
                             } else if (!is.null(withheld)) {
                               list(range_withheld = withheld)
                             }))
  }
  out <- new_cier_scores(value, reason, certified, methods, diagnostics, by, refusals,
                         score_recovered(data, methods, value, by))
  warn_if_nobody_scored(out, d$call)
  out
}

# Score one (method, unit) pair, raising each method's own conditions ONCE PER CALL rather
# than once per scale. A forty-scale call runs every method forty times, and a method that
# cannot find a synonym pair says so on each of them -- eighty-odd warnings whose
# differences are one correlation apiece, which is not a report a reader can use. The key
# is (method, class), so the first occurrence carries its class, its payload and one
# scale's numbers, and a second method raising the same class is still heard.
#
# What is bounded here is the CONSOLE, never the record: `$reason` carries every
# per-scale cause, and print() counts the scales each cause covers. `seen` is NULL wherever
# there is only one scoring unit, since each method then runs once and nothing repeats.
score_once <- function(method, row, d, args, seen) {
  if (is.null(seen)) {
    return(score_call_method(method, row, d, args))
  }
  withCallingHandlers(
    score_call_method(method, row, d, args),
    cier_warning = function(w) {
      key <- paste(method, class(w)[[1L]])
      if (exists(key, envir = seen, inherits = FALSE)) {
        invokeRestart("muffleWarning")
      }
      assign(key, TRUE, envir = seen)
    }
  )
}

score_recovered_empty <- function() {
  data.frame(method = character(0L), survey_reason = character(0L),
             n_scored = integer(0L), n_scales = integer(0L), stringsAsFactors = FALSE)
}

# What the scale unit bought back, and how much of it. A method the survey-level report
# withdraws outright may still have a form inside a scale, because the obstacle was a
# property of the instrument rather than of the block: a battery mixing response formats
# is single-format within each of its own blocks.
#
# The COUNT is the honest half and is why this is recorded rather than left to be
# inferred. Told only that the refusal does not apply per scale, a reader hears "on all of
# them"; on a mixed battery of mostly two-item scales it is a minority of them, because
# the short scales fall foul of an item floor instead.
score_recovered <- function(data, methods, value, by) {
  if (identical(by, "survey")) {
    return(score_recovered_empty())
  }
  rows <- lapply(unique(methods$method), function(m) {
    survey <- design_structural_reason(data, m)
    if (is.na(survey)) {
      return(NULL)
    }
    at <- methods$method == m
    data.frame(method = m, survey_reason = survey,
               n_scored = sum(colSums(!is.na(value[, at, drop = FALSE])) > 0L),
               n_scales = sum(at), stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (length(rows) == 0L) score_recovered_empty() else do.call(rbind, rows)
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
#
# Named per METHOD at scale resolution, with the scale count. A forty-scale battery on
# which one index answers nowhere is forty empty columns, and a warning quoting forty
# column names to say one thing is a worse report than no warning.
warn_if_nobody_scored <- function(x, call) {
  empty <- colSums(!is.na(x$value)) == 0L
  if (!any(empty)) {
    return(invisible(NULL))
  }
  reasons <- vapply(which(empty), function(i) {
    causes <- unique(x$reason[, i])
    paste(causes[!is.na(causes)], collapse = "; ")
  }, character(1L))
  method <- x$methods$column[empty]
  label <- method
  if (identical(x$by, "scale")) {
    at <- x$methods$method[empty]
    method <- unique(at)
    reasons <- vapply(method, function(m) paste(unique(reasons[at == m]), collapse = "; "),
                      character(1L), USE.NAMES = FALSE)
    label <- sprintf("%s (%d of %d scales)", method,
                     tabulate(match(at, method)),
                     tabulate(match(x$methods$method, method), length(method)))
  }
  cier_warn(
    "cier_warning_insufficient_items",
    c("{cli::qty(label)}{?This method/These methods} could not evaluate anyone: \\
       {.val {label}}.",
      "i" = "{paste(sprintf('%s: %s', label, reasons), collapse = '; ')}.",
      "i" = "Every value is {.val NA} with its reason in {.code $reason}; an empty \\
             result there is absent evidence, not evidence of attentiveness."),
    # `method` carries the ids, never the rendered label: a handler matching the payload
    # against the registry has to find them there at either resolution.
    data = list(method = method, reason = reasons), call = call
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
#
# WHICH MATRIX a method reads is the registry's `order_sensitive`, spelled once: the
# attainable range is taken over the same matrix the score was, and a second spelling would
# let a bound describe a sequence the index never saw.
score_index_inputs <- function(d, row) {
  d$responses <- if (isTRUE(row$order_sensitive)) d$presented else d$raw
  d
}

score_call_method <- function(method, row, d, args) {
  input <- score_index_inputs(d, row)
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
# a within-scale unit names itself. `rows` and `units` are parallel.
#
# `n_items` is the REALISED item count of the unit, carried beside every value rather than
# left to be looked up. It is what tells a two-item scale's number apart from a forty-item
# scale's at a glance, and several indices return one at both lengths while only the
# longer carries any content (see ?cier_ht).
score_columns <- function(rows, units) {
  scale <- vapply(units, function(u) u$scale, character(1L))
  data.frame(
    column = score_column_key(rows$method, scale),
    method = rows$method, scale = scale, direction = rows$flag_direction,
    resolution = as.character(ifelse(is.na(scale), "survey", "scale")),
    n_items = vapply(units, function(u) length(u$columns), integer(1L)),
    stringsAsFactors = FALSE
  )
}

# What a (method, unit) pair is called. One spelling, because it is a KEY as well as a
# label: the eligibility cells look a unit's scores up under it, so a second spelling
# anywhere would decide a scale's cell against another scale's scores.
#
# as.character(): ifelse() on a zero-length test returns logical(0), not character(0), and
# a record with NO columns is a real answer here -- every method the caller named was
# refused at this resolution. Without the coercion the frame types those columns logical
# and the record's own contract guard rejects it.
score_column_key <- function(method, scale) {
  as.character(ifelse(is.na(scale), method, paste0(method, "@", scale)))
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
               scale = x$methods$scale[[i]], reason = causes,
               n = tabulate(match(r, causes), length(causes)),
               stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (length(rows) == 0L) {
    return(data.frame(column = character(0L), method = character(0L),
                      scale = character(0L), reason = character(0L), n = integer(0L),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

# The abstention inventory, rendered for the resolution it was taken at. At survey
# resolution one line per (column, cause) is the whole story. At scale resolution it is
# not: abstention is the MAJORITY of the record there rather than a scattering of holes,
# and one line per (column, cause) would run to hundreds of lines saying one sentence over
# and over. So the scale form collapses to (method, cause) and reports how many SCALES
# each cause covers -- which is the number a reader is actually after.
scores_abstention_lines <- function(x, abst) {
  if (identical(x$by, "survey")) {
    return(sprintf("%s: %d -- %s", abst$column, abst$n, abst$reason))
  }
  keys <- unique(abst[, c("method", "reason")])
  vapply(seq_len(nrow(keys)), function(i) {
    hit <- abst$method == keys$method[[i]] & abst$reason == keys$reason[[i]]
    sprintf("%s: %d scale%s, %d respondent-cell%s -- %s", keys$method[[i]], sum(hit),
            if (sum(hit) == 1L) "" else "s", sum(abst$n[hit]),
            if (sum(abst$n[hit]) == 1L) "" else "s", keys$reason[[i]])
  }, character(1L))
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
#' [cier_gnormed]). `scale` is `NA` at survey resolution and `n_items` is the number of
#' items the score was actually taken over, which is what makes a two-item scale's value
#' readable beside a forty-item one's.
#'
#' @param x A `cier_scores` object, as returned by [cier_score()].
#' @param ... Ignored.
#' @return A data frame with `respondent`, `method`, `scale`, `n_items`, `value`,
#'   `abstained`, `certified` and `reason` columns.
#' @export
as.data.frame.cier_scores <- function(x, ...) {
  n <- nrow(x$value)
  m <- ncol(x$value)
  out <- data.frame(
    respondent = rep(seq_len(n), times = m),
    method = rep(x$methods$method, each = n),
    scale = rep(x$methods$scale, each = n),
    n_items = rep(x$methods$n_items, each = n),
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
  if (identical(x$by, "scale")) {
    return(scores_scale_lines(x))
  }
  n <- nrow(x$value)
  vapply(seq_len(ncol(x$value)), function(i) {
    n_scored <- sum(!is.na(x$value[, i]))
    n_cert <- sum(x$certified[, i])
    sprintf("%s: %d / %d scored (%s)%s", x$methods$column[[i]], n_scored, n,
            format_share_pct(n_scored / n),
            if (n_cert > 0L) sprintf("  [%d certified]", n_cert) else "")
  }, character(1L))
}

# The scale-resolution inventory: one line per METHOD, counting the scales it answered for
# rather than listing every column. A forty-scale battery is four hundred-odd columns, so
# a line apiece is not a report -- and the number a reader wants is how much of the
# instrument each index could reach, with the item lengths that decided it.
scores_scale_lines <- function(x) {
  n <- nrow(x$value)
  vapply(unique(x$methods$method), function(m) {
    at <- which(x$methods$method == m)
    per_scale <- colSums(!is.na(x$value[, at, drop = FALSE]))
    scored <- per_scale > 0L
    items <- x$methods$n_items[at]
    n_cert <- sum(x$certified[, at, drop = FALSE])
    sprintf("%s: %d / %d scale%s scored, %d / %d respondent-cells; %s%s",
            m, sum(scored), length(at), if (length(at) == 1L) "" else "s",
            sum(per_scale), n * length(at),
            if (all(scored) || !any(scored)) {
              sprintf("%d-%d items", min(items), max(items))
            } else {
              sprintf("%d-%d items scored, %d-%d not", min(items[scored]),
                      max(items[scored]), min(items[!scored]), max(items[!scored]))
            },
            if (n_cert > 0L) sprintf("  [%d certified]", n_cert) else "")
  }, character(1L), USE.NAMES = FALSE)
}

# Classical Mahalanobis is the one index whose value cannot be read without the n and the
# J it was computed at (mahalanobis_range() in R/score-methods.R says why), so both travel
# with every column it produced.
#
# `detail` splits the two verbs rather than the requirement: summary() quotes every
# column's distribution, so every column gets its own line there. print() quotes no values
# at all, so on a forty-scale record it gives the range the compression runs over and says
# where the rest is -- forty lines of ceiling arithmetic under an inventory is a section a
# reader skips, which is the one outcome this must not have.
scores_mahalanobis_lines <- function(x, detail) {
  at <- which(x$methods$method == "cier_mahalanobis")
  # NA where the block was incomplete: the ceiling is the complete-data identity and the
  # pairwise estimator runs past it, so there is no range to report rather than a wrong one.
  at <- at[vapply(at, function(i) isTRUE(is.finite(x$diagnostics[[i]]$max_possible)),
                  logical(1L))]
  if (length(at) == 0L) {
    return(character(0L))
  }
  note <- design_wrap("The compression is an artefact of n, not a property of the index.
                       Report it with its n.", exdent = 2L)
  if (!detail && length(at) > 1L) {
    return(c(scores_mahalanobis_range(x, at), note))
  }
  body <- vapply(at, function(i) {
    dg <- x$diagnostics[[i]]
    sprintf(paste("%s: n/J = %d/%d = %s; max observed D^2 %s against a ceiling of %s",
                  "and an expectation of %s -- a usable range of %sx."),
            x$methods$column[[i]], dg$n, dg$n_items, signif(dg$n / dg$n_items, 3L),
            signif(dg$max_observed, 3L), signif(dg$max_possible, 3L),
            signif(dg$expected, 3L), signif(dg$usable_range, 3L))
  }, character(1L))
  c("Mahalanobis range, per column:", paste0("  ", body), note)
}

# The pairing family's evidence, which its value cannot be read without: how many item
# pairs the rule actually found, and the strongest in-tail inter-item correlation. An
# all-NA pairing column is a REFUSAL -- the inventory holds no pair this strong -- and in
# a column of NAs that is indistinguishable from a scoring failure. The strongest
# correlation is the number reported because it is defined even when no pair qualifies,
# and it says how far the threshold would have to move.
#
# One line per METHOD, not per column: at scale resolution the pair count is the thing
# that varies across scales, so the range plus the extremes is the report, and summary()
# gives the per-column detail. `detail` splits the two verbs exactly as it does for
# Mahalanobis above.
scores_pairing_lines <- function(x, detail) {
  has <- vapply(seq_along(x$diagnostics),
                function(i) !is.null(x$diagnostics[[i]]$strongest_r), logical(1L))
  if (!any(has)) {
    return(character(0L))
  }
  body <- unlist(lapply(unique(x$methods$method[has]), function(m) {
    at <- which(has & x$methods$method == m)
    if (detail && length(at) > 1L) {
      return(vapply(at, function(i) scores_pairing_one(x, i, x$methods$column[[i]]),
                    character(1L)))
    }
    scores_pairing_group(x, at)
  }), use.names = FALSE)
  c("Pair evidence, per method:",
    unlist(lapply(body, design_wrap), use.names = FALSE))
}

scores_pairing_one <- function(x, i, label) {
  dg <- x$diagnostics[[i]]
  sprintf("%s: %d pair%s of %d candidate%s (%s); strongest in-tail r %s",
          label, dg$n_pairs, if (dg$n_pairs == 1L) "" else "s", dg$n_candidate_pairs,
          if (dg$n_candidate_pairs == 1L) "" else "s", pairing_rule_label(dg),
          signif(dg$strongest_r, 3L))
}

# Which rule produced the count. The absolute rule's threshold IS that rule, so it is
# named; under the relative rule `critical_r` never entered the selection, and printing it
# there would credit a threshold nothing was compared against.
pairing_rule_label <- function(dg) {
  if (identical(dg$pair_rule, "absolute")) {
    sprintf("critical_r %s", signif(dg$critical_r, 3L))
  } else {
    "relative rule, critical_r not applied"
  }
}

# The same line collapsed over a method's scoring units. The count that scored nothing is
# named rather than left inside a range: it is the scale where the index refused. A method
# with ONE unit is labelled by its column, not by its method id, so the line joins to the
# rest of the record on the same key -- at scale resolution those differ.
scores_pairing_group <- function(x, at) {
  if (length(at) == 1L) {
    return(scores_pairing_one(x, at[[1L]], x$methods$column[[at[[1L]]]]))
  }
  pairs <- vapply(at, function(i) x$diagnostics[[i]]$n_pairs, integer(1L))
  # A scale whose items are all constant has no defined correlation at all, so the range
  # is over the scales that have one and is NA where none does.
  strongest <- vapply(at, function(i) x$diagnostics[[i]]$strongest_r, numeric(1L))
  strongest <- strongest[!is.na(strongest)]
  span <- if (length(strongest) == 0L) {
    "NA"
  } else {
    sprintf("%s-%s", signif(min(strongest), 3L), signif(max(strongest), 3L))
  }
  sprintf(paste("%s: %d-%d pairs over %d scales (%s), %d with none; strongest in-tail",
                "r %s. Per scale in summary() and `$diagnostics`."),
          x$methods$method[[at[[1L]]]], min(pairs), max(pairs), length(at),
          pairing_rule_label(x$diagnostics[[at[[1L]]]]), sum(pairs == 0L), span)
}

# What a Laz.R value is read against, which it cannot be read without: the two tabulated
# reference values at this unit's OWN item and option counts, and whether they are far
# enough apart here for the distance between a respondent and a staircase to mean
# anything. A unit with no single option count gets a refusal rather than one of the two
# floors it could have had.
#
# The blind spot is stated on every record carrying the index, not only where the lookup
# succeeded: it is a property of the statistic. Laz.R reads regularity, so random
# responding sits at the low end and looks careful, and a reader who takes a low Laz.R as
# reassurance has read it backwards.
scores_lazr_lines <- function(x, detail) {
  at <- which(vapply(x$diagnostics, function(d) !is.null(d$reference), logical(1L)))
  if (length(at) == 0L) {
    return(character(0L))
  }
  body <- unlist(lapply(at, function(i) scores_lazr_one(x, i, detail)), use.names = FALSE)
  c("Laz.R reference:", unlist(lapply(body, design_wrap), use.names = FALSE),
    design_wrap("Laz.R reads REGULARITY, not improbability: random responding of any
                 flavour sits at the floor, where it looks careful. Pair it with an index
                 that reads content."))
}

scores_lazr_one <- function(x, i, detail) {
  ref <- x$diagnostics[[i]]$reference
  label <- x$methods$column[[i]]
  if (!identical(ref$status, "ok")) {
    return(sprintf("%s: no reference -- %s.", label, ref$reason))
  }
  lines <- sprintf(
    paste("%s: at %d items x %d options, unpatterned responding scores %s (SD %s, 95th",
          "pct %s) and a staircase scores %s. Tabulated at these counts, not extrapolated."),
    label, ref$items, ref$categories, signif(ref$floor_mean, 3L),
    signif(ref$floor_sd, 2L), signif(ref$floor_p95, 3L), signif(ref$staircase, 3L)
  )
  if (lazr_reference_overlaps(ref)) {
    lines <- c(lines, sprintf(
      paste("The two OVERLAP at this length: the top 5%% of unpatterned responding reaches",
            "%s against a staircase of %s, so how far a respondent sits below the staircase",
            "is not evidence about them here."),
      signif(ref$floor_p95, 3L), signif(ref$staircase, 3L)
    ))
  }
  c(lines, if (detail) scores_lazr_concentration(x, i))
}

# The per-respondent half, in summary() only: a concentrated but perfectly careful
# responder sits above the floor by an amount that is a function of exactly these two
# quantities, so a value near the floor's upper reach is read against the respondent's own
# concentration rather than against the sample's.
scores_lazr_concentration <- function(x, i) {
  # Over the respondents this column SCORED, as every other number in the report is. The
  # diagnostics describe a row whether or not it got a value -- a row withdrawn for a
  # partial administration order still answered something -- so a range taken over all of
  # them would describe rows the record has no value for.
  scored <- !is.na(x$value[, i])
  conc <- x$diagnostics[[i]]$concentration[scored]
  used <- x$diagnostics[[i]]$anchors_used[scored]
  conc <- conc[!is.na(conc)]
  used <- used[!is.na(used)]
  if (length(conc) == 0L) {
    return(character(0L))
  }
  sprintf(paste("Concentration sum(p^2) %s-%s (median %s), %s categories used. A",
                "respondent who concentrates their answers scores above the floor with no",
                "patterning at all."),
          signif(min(conc), 2L), signif(max(conc), 2L), signif(stats::median(conc), 2L),
          if (min(used) == max(used)) min(used) else sprintf("%d-%d", min(used), max(used)))
}

scores_mahalanobis_range <- function(x, at) {
  usable <- vapply(at, function(i) x$diagnostics[[i]]$usable_range, numeric(1L))
  # One bound for every column: (n-1)^2/n reads only n, which no scoring unit changes.
  bound <- x$diagnostics[[at[[1L]]]]$max_possible
  design_wrap(sprintf(
    "Mahalanobis range: over %d columns the usable range runs %sx (%s) to %sx (%s),
     against one ceiling of %s -- (n-1)^2/n does not move with the item count, only the
     expectation does. Per column in summary() and `$diagnostics`.",
    length(at), signif(min(usable), 3L), x$methods$column[[at[[which.min(usable)]]]],
    signif(max(usable), 3L), x$methods$column[[at[[which.max(usable)]]]],
    signif(bound, 3L)
  ), indent = 0L, exdent = 2L)
}

# cli_verbatim() with nothing to render is an empty block rather than no block, and the
# print output is snapshot-locked; a section that has nothing to say emits no lines.
# Shared by every record's print method, so none of them has to remember it.
verbatim_lines <- function(lines) {
  if (length(lines) > 0L) {
    cli::cli_verbatim(lines)
  }
  invisible(NULL)
}

# What the scoring unit itself decided, as opposed to what the data did: which methods
# have no form here, and which the unit brought back from a survey-level obstacle. Silent
# at survey resolution, where neither can happen.
#
# The recovery is reported as a COUNT rather than as a verdict, because that is the part
# that transports: a mixed-format battery is single-format inside each of its scales, but
# if most of those scales are two items long the index that came back still has an item
# floor to clear, and the recovered count is the only number that says which happened.
scores_resolution_report <- function(x) {
  entry <- function(method, said) {
    unlist(lapply(seq_along(method),
                  function(i) design_wrap(sprintf("%s: %s", method[[i]], said[[i]]))),
           use.names = FALSE)
  }
  if (nrow(x$refusals) > 0L) {
    cli::cli_text("No within-scale form, so left out rather than substituted \\
                   ({.code $refusals}):")
    # Grouped by reason: a family shares one, and three copies of the sentence about
    # presented runs reads as three findings rather than as the one it is.
    causes <- unique(x$refusals$reason)
    cli::cli_verbatim(entry(
      vapply(causes, function(r) commas(x$refusals$method[x$refusals$reason == r]),
             character(1L), USE.NAMES = FALSE),
      causes
    ))
  }
  if (nrow(x$recovered) > 0L) {
    cli::cli_text("Recomputed per scale rather than inherited from the survey \\
                   ({.code $recovered}):")
    cli::cli_verbatim(entry(
      x$recovered$method,
      sprintf("scored %d of %d scales, where the whole instrument gave %s",
              x$recovered$n_scored, x$recovered$n_scales, x$recovered$survey_reason)
    ))
  }
  invisible(NULL)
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
  n_methods <- length(unique(x$methods$method))
  n_scales <- length(unique(x$methods$scale))
  abst <- scores_abstentions(x)
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier scores")
    if (m == 0L) {
      # Every method the caller asked for was refused at this resolution, so there is no
      # product to report -- and "0 methods x 0 scales" would read as a fact about the
      # data rather than about the call.
      cli::cli_text("Nothing was computed: no method asked for has a within-{x$by} \\
                     form. {n} respondent{?s} in.")
    } else if (identical(x$by, "scale")) {
      cli::cli_text("{n_methods} method{?s} x {n_scales} scale{?s} = {m} column{?s} \\
                     on {n} respondent{?s}; no cutoff resolved.")
    } else {
      cli::cli_text("{m} method{?s} on {n} respondent{?s}; no cutoff resolved.")
    }
    verbatim_lines(paste0("  ", scores_column_lines(x)))
    if (nrow(abst) > 0L) {
      cli::cli_text("Abstentions:")
      cli::cli_verbatim(paste0("  ", scores_abstention_lines(x, abst)))
    }
    verbatim_lines(scores_pairing_lines(x, detail = FALSE))
    verbatim_lines(scores_mahalanobis_lines(x, detail = FALSE))
    verbatim_lines(scores_lazr_lines(x, detail = FALSE))
    scores_resolution_report(x)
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
    head <- sprintf("%s [%s, %s, %d item%s]  %d / %d scored", x$methods$column[[i]],
                    x$methods$direction[[i]], x$methods$resolution[[i]],
                    x$methods$n_items[[i]], if (x$methods$n_items[[i]] == 1L) "" else "s",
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
    cli::cli_text("{ncol(x$value)} column{?s} on {n} respondent{?s}; \\
                   direction, scoring unit and item count in brackets.")
    # At scale resolution a column that scored nobody is the common case rather than the
    # exception, and it has no distribution to quote: it is fully described by its cause
    # below, where it is counted once per method instead of once per scale.
    shown <- if (identical(x$by, "scale")) {
      which(colSums(!is.na(x$value)) > 0L)
    } else {
      seq_len(ncol(x$value))
    }
    verbatim_lines(paste0("  ", vapply(shown, quartile_line, character(1L))))
    if (length(shown) < ncol(x$value)) {
      cli::cli_text("{ncol(x$value) - length(shown)} of {ncol(x$value)} columns scored \\
                     nobody and have no distribution to quote; their causes are below.")
    }
    if (nrow(abst) > 0L) {
      cli::cli_text("Abstentions, by cause:")
      cli::cli_verbatim(paste0("  ", scores_abstention_lines(x, abst)))
    }
    verbatim_lines(scores_pairing_lines(x, detail = TRUE))
    verbatim_lines(scores_mahalanobis_lines(x, detail = TRUE))
    verbatim_lines(scores_lazr_lines(x, detail = TRUE))
    scores_resolution_report(x)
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
