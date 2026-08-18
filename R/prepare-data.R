# The data half of a cier_data: the keyed matrix, the scale map, and the fingerprint that
# guards all of it. The administration order is in R/prepare-order.R, the feasibility half
# in R/prepare-design.R; the object, its wrapper and its print method are in
# R/cier-prepare.R.
#
# WHICH responses an index reads is a property of the index and not a choice the caller
# makes (see ?cier_prepare): the same statistic on the same row gives a different verdict
# on the raw and the keyed matrix, so it cannot be a knob.
#
# `$keyed` is derived here so a caller can INSPECT what the keying indices score, and so
# the report can say when it is not knowable. The scorers still build their own, because
# the same validator owns the reflection and the range contract that licenses it -- an
# `items` frame is read for `scale` / `ncat` / `min` / `max` in one pass, and splitting
# the reflection away from that pass would leave two places to disagree about what a
# reverse item is. Both go through apply_split_half_keying(), so they cannot differ.
#
# NOT KNOWABLE AND WRONG ARE DIFFERENT, and only one of them is a mistake. An `NA` in
# `reverse_keyed` DECLARES an item's polarity unknown, which an archived instrument shipped
# without an authoritative key genuinely is; the alternative -- calling it forward-keyed --
# writes a claim into every keyed score that nobody can stand behind. So that state is
# answered here with its own sentence, ahead of the validator that would read the `NA` as a
# malformed column, and the four indices that key are withdrawn with a reason rather than
# aborting. Everything else that leaves `$keyed` NULL stays a mistake to correct.

# The keyed matrix: reverse-keyed items reflected onto the trait direction with
# (min + max) - x. Built through the same step the indices that key apply themselves, so a
# prepared matrix and an index's own keying cannot come apart.
#
# NULL, with a reason, wherever the keying is not knowable -- no `items`, a frame that
# cannot be read, a reverse-keyed item with no usable `max` or `min`, a response outside
# its declared range. Reported rather than raised, exactly as an unreadable `items` frame
# is: the index that needs the keying raises for itself when it runs, and pre-empting that
# error here would withhold the report for every index that does not key.
prepare_keyed <- function(responses, items, frame) {
  if (is.null(items)) {
    return(list(matrix = NULL,
                reason = "No `items` frame was supplied, so no keying is declared."))
  }
  if (!identical(frame$status, "ok")) {
    return(list(matrix = NULL,
                reason = sprintf("The `items` frame cannot be read: %s.", frame$reason)))
  }
  # Polarity DECLARED UNKNOWN is answered before the validator, which reads an `NA` as a
  # malformed column and would report the state as a mistake. It is neither: it is the only
  # way an instrument with no authoritative key can say so, and the four indices that key
  # are withdrawn with this same sentence rather than aborting.
  unknown <- design_keying(items, TRUE, ncol(responses))$n_unknown
  if (isTRUE(unknown > 0L)) {
    return(list(matrix = NULL, reason = keying_unknown_reason(unknown)))
  }
  out <- tryCatch({
    spec <- check_items_ht(items, ncol(responses), "items", rlang::current_env())
    # forward_range = FALSE: a forward item's declared range does not enter its keyed
    # value, so only a reverse item's range is a contract for the reflection itself. The
    # range checks an index makes of its own inputs stay with that index.
    apply_split_half_keying(responses, spec, rlang::current_env(),
                            forward_range = FALSE)
  }, cier_error_input = function(e) e)
  if (inherits(out, "condition")) {
    # The owning validator's own sentence, not a paraphrase of it.
    return(list(matrix = NULL, reason = conditionMessage(out)))
  }
  list(matrix = out, reason = NA_character_)
}

# The scale map: which response columns belong to which item scale, in the order the
# labels first appear. NULL where `items` declares no usable `scale` column -- a battery
# whose scales are unstated is not a battery of one scale.
#
# THAT `NULL` IS LOAD-BEARING and must stay one: it is what makes `cier_score(by =
# "scale")` a typed refusal rather than a silent answer. Archived instruments routinely
# ship bare unlabelled item columns, and a map invented here -- one undifferentiated
# "scale" over every column -- would pool hundreds of unrelated items and return a number
# for each of them under the name of a scale score.
#
# WHICH LEVEL of a caller's hierarchy the labels name -- construct, scale or facet -- is
# the caller's decision and is not inspected. Real instruments carry all three and they
# differ by a factor of three in item count, so guessing would be worse than reading; the
# help page says so, and there is deliberately no second grouping column.
#
# The grouping itself is scale_block_indices(), the one the split-half family scores its
# blocks from, so the map a scorer reads off a prepared object and the blocks an index
# builds for itself cannot drift apart. Only the "is this column usable at all" guards are
# here: the kernel is handed a validated frame and does not ask.
prepare_scale_map <- function(items, usable, k) {
  if (!usable) {
    return(NULL)
  }
  scale <- design_item_column(items, "scale", k)
  if (is.null(scale)) {
    return(NULL)
  }
  scale <- as.character(scale)
  if (anyNA(scale) || any(!nzchar(scale))) {
    return(NULL)
  }
  scale_block_indices(list(scale = scale))
}

# What identifies the inputs a cier_data was prepared from. ALL THREE inputs: the keyed
# matrix, the per-index verdicts and the eligibility cells are derived from the responses
# and from the `items` frame, and the presented sequence from the order, so an edited frame
# or an edited order leaves exactly as much of the object wrong as an edited matrix does.
#
# Three hashes, never one standing in for another, because check_cier_data() names the field
# that went stale from the hash that moved. It is also what keeps one matrix prepared under
# two order states apart: the two objects carry different fingerprints, so a scoring pass
# that recovered the order and one that declared it lost cannot be confused.
#
# The hasher's version travels with the hashes. rlang does not promise hash stability
# across its own versions -- its 1.3.0 notes say to assume a new version can invalidate
# existing hashes -- and a prepared object outlives the session that made it, since
# prepare-once-score-later is what it is for. A hash taken by a different hasher is not
# evidence of a change, so it is not read as evidence of one.
data_fingerprint <- function(responses, items, order) {
  list(hash = rlang::hash(responses), items_hash = rlang::hash(items),
       order_hash = rlang::hash(order),
       hasher = as.character(utils::packageVersion("rlang")),
       n = nrow(responses), k = ncol(responses))
}

# Which recorded input each hash stands for. A map rather than a set of tests, because
# check_cier_data() names the field that went stale from the hash that moved: a hash added
# here later names its own field, where a fixed test would report it as one of these.
data_fingerprint_fields <- function() {
  c(raw = "hash", items = "items_hash", order = "order_hash")
}

# The fields whose hash has moved, named for the reader rather than for the hash.
stale_fields <- function(observed, expected) {
  fields <- data_fingerprint_fields()
  moved <- !vapply(fields, function(key) identical(observed[[key]], expected[[key]]),
                   logical(1L))
  names(fields)[moved]
}

# Verify a prepared object still describes the inputs it was built from, and -- where
# `responses` is supplied -- that it describes the data it is about to be used against.
# Both failures are the same mistake, a cier_data that has gone stale, and both are the one
# failure mode the object introduces: without the check what comes back is a wrong answer
# rather than an error. Returns `x` invisibly.
#
# The two checks are built differently on purpose. The identity check compares OBJECTS,
# because a stored hash is only as good as the hasher that made it and a prepared object
# can be reopened under a different one (data_fingerprint) -- comparing `$raw` with what
# the caller handed in needs no stored state and cannot go stale. The self-check has
# nothing to compare against and must read the stored hashes, so it runs only where the
# hasher agrees; after an rlang upgrade a saved object keeps its identity check and loses
# its tamper check, which is the right way round.
#
# `responses` is coerced here rather than assumed coerced. `$raw` holds what
# check_responses() made of the caller's input -- a data.frame becomes a matrix, an all-NA
# logical one becomes double -- so comparing the argument as handed in would report the
# very data the object was prepared from as different data. A guard that cries stale on
# the identical input is worse than no guard: it teaches the caller to route around it.
check_cier_data <- function(x, responses = NULL, arg = "x",
                            responses_arg = "responses",
                            call = rlang::caller_env()) {
  if (!inherits(x, "cier_data")) {
    cier_abort(
      "cier_error_input",
      c("{.arg {arg}} must be a {.cls cier_data}, as returned by {.fn cier_prepare}.",
        "x" = "Got {.cls {class(x)}}."),
      data = list(arg = arg), call = call
    )
  }
  observed <- data_fingerprint(x$raw, x$items, x$order)
  moved <- stale_fields(observed, x$fingerprint)
  if (identical(observed$hasher, x$fingerprint$hasher) && length(moved) > 0L) {
    changed <- paste0(arg, "$", moved)
    keys <- data_fingerprint_fields()[moved]
    cier_abort(
      c("cier_error_stale_data", "cier_error_input"),
      c("{.arg {arg}} no longer describes the data it was prepared from.",
        "x" = "{.code {changed}} {cli::qty(changed)}{?has/have} changed since \\
               {.fn cier_prepare} read the data, so the keyed matrix, the per-index \\
               verdicts and the eligibility cells are all stale.",
        "i" = "Run {.fn cier_prepare} again on the data you mean to use."),
      data = list(arg = arg, field = moved,
                  expected = unlist(x$fingerprint[keys], use.names = FALSE),
                  observed = unlist(observed[keys], use.names = FALSE)),
      call = call
    )
  }
  if (is.null(responses)) {
    return(invisible(x))
  }
  supplied <- check_responses(responses, arg = responses_arg, call = call)
  if (!identical(x$raw, supplied)) {
    cier_abort(
      c("cier_error_stale_data", "cier_error_input"),
      c("{.arg {arg}} was prepared from different responses.",
        "x" = "Prepared from a {x$fingerprint$n} x {x$fingerprint$k} matrix; \\
               {.arg {responses_arg}} is {nrow(supplied)} x {ncol(supplied)}.",
        "i" = "Prepare the data you are about to use: \\
               {.code cier_prepare({responses_arg}, items)}."),
      data = list(arg = arg, expected = c(x$fingerprint$n, x$fingerprint$k),
                  observed = dim(supplied)),
      call = call
    )
  }
  invisible(x)
}
