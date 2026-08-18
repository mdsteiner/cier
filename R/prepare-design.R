# Internal builders behind cier_prepare()'s feasibility half: the design record, the
# per-index computability table, the (index x selector) eligibility cells and the review
# budgets a sample size can carry. The data half is in R/prepare-data.R; the object, its
# wrapper and its print method are in R/cier-prepare.R.
#
# Everything here is derived, never asserted. The cell verdicts come from
# R/eligibility.R's predicates and the skip reasons are read back by the scoring verb
# through design_skip_reason(), so the report cannot disagree with the scoring layer about
# what ran or with the cutoff layer about what could cut it.
#
# THE CELLS ARE KEYED BY (index, scale, selector), NOT BY (index, selector). A scoring unit
# is the whole instrument or one item scale, and the structural rules are answered on the
# unit's OWN item count and the unit's OWN scores. Inheriting the survey's answer is a
# silently wrong verdict rather than a conservative one: R-DIM over a hundred items at
# n = 121 wants n >= 500 and refuses every Mahalanobis cell, where each five-item facet of
# the same instrument wants 25 and clears. The cutoff record is keyed the same way, so a
# cell and the cut it predicts stay in one grain.

# ---- the items frame ---------------------------------------------------------

# Whether `items` can be read at all, and why not. The verdict must agree with
# check_items_frame(), which is the precondition every index validator runs first: an
# obstacle this cannot see becomes a skip further down (design_index_cause() reports
# `metadata`, which a battery deliberately does not skip on), so a frame this call passes
# and check_items_frame() rejects would let a design-level skip pre-empt an error the user
# needs to see. Hence the alignment test, asked of the same validator rather than restated.
#
# It stops there on purpose. The per-column validators raise on a malformed frame and must
# go on doing so, because a metadata mistake is something to correct rather than an index
# to leave out; this asks only whether the report can READ the frame, so one is still
# produced for the matrix-only indices when it cannot.
# An items frame that cannot be read is DEMOTED, and the demotion is said out loud.
#
# Silence here was the sharpest remaining trap. A frame with the wrong row count, item ids
# that do not match the response columns, or a list-ish object is recorded as `unusable` and
# the call carries on with no scale map, no keying -- and, because the order column is only
# read off a usable frame, NO ADMINISTRATION ORDER. A sequence-only scoring call then scores
# the stored column order and returns numbers, which is the failure the order layer exists to
# prevent, while a call that also names a metadata-reading index aborts loudly. Same mistake,
# two outcomes, and the quiet one was the wrong answer.
#
# A warning rather than an error, because a matrix-only battery is still scoreable and
# cier_prepare()'s job is to report feasibility rather than to refuse it.
warn_if_items_unusable <- function(frame, items, call) {
  if (!identical(frame$status, "unusable")) {
    return(invisible(NULL))
  }
  had_order <- is.data.frame(items) && !is.null(items[["order"]])
  cier_warn(
    "cier_warning_items_unusable",
    c("The {.arg items} frame cannot be read, so it was not used: {frame$reason}.",
      "x" = "Scored without a scale map and without keying, so the methods needing \\
             either abstain.",
      if (had_order) {
        c("x" = "Its {.field order} column went with it, so the sequence methods measure \\
                 the stored COLUMN order rather than the order anyone saw. Pass the order \\
                 as {.arg order} instead, or fix the frame.")
      },
      "i" = "Check {.code x$design$items} after preparing."),
    data = list(reason = frame$reason, had_order = had_order), call = call
  )
  invisible(NULL)
}

design_items_status <- function(items, k, response_names = NULL) {
  if (is.null(items)) {
    return(list(status = "absent", reason = NA_character_))
  }
  if (!is.data.frame(items)) {
    return(list(status = "unusable",
                reason = sprintf("item metadata is a %s, not a data.frame",
                                 paste(class(items), collapse = "/"))))
  }
  if (nrow(items) != k) {
    return(list(status = "unusable",
                reason = sprintf("item metadata has %d row%s for %d item%s",
                                 nrow(items), if (nrow(items) == 1L) "" else "s",
                                 k, if (k == 1L) "" else "s")))
  }
  # The one validator this consults rather than mirrors. Caught rather than raised here:
  # cier_prepare() reports what it finds, and the index that reads the frame is where the
  # error belongs.
  misaligned <- tryCatch(
    check_items_alignment(items, response_names, "items", rlang::current_env()),
    cier_error_input = function(e) e
  )
  if (inherits(misaligned, "condition")) {
    return(list(status = "unusable",
                reason = "item metadata rows do not match the response columns"))
  }
  list(status = "ok", reason = NA_character_)
}

# A per-item metadata column: one value per item, or NULL when absent or not that shape.
# The quantity is then reported as unknown rather than guessed at. (`items` has already
# been checked to have k rows, so an atomic column is k long by construction; the length
# test catches the shapes that are not -- a matrix or data.frame column.)
design_item_column <- function(items, name, k) {
  column <- items[[name]]
  if (is.null(column) || length(column) != k) NULL else column
}

# The DECLARED response lattice: each item's option count, max - min + 1, with `min`
# defaulting to 1 as everywhere else. `mixed` is NA rather than FALSE when the lattice is
# not declared -- a battery whose options are unstated is one whose homogeneity is unknown,
# and the eligibility module's own doctrine is that an unevaluated rule reports the absence
# of a verdict. The OBSERVED distinct values are not a substitute: an option nobody chose
# would read as a narrower lattice.
#
# The admissibility test is check_items_max_personfit()'s, `max >= min + 1`, and not the
# weaker `max >= min` -- because the one thing read off this is whether Gnormed's single-
# Ncat backend refuses, and a `max` that validator would REJECT must leave the lattice
# unknown so the refusal is not reported in place of the input error the index raises.
design_categories <- function(items, usable, k) {
  unknown <- list(categories = NULL, lattice = integer(0L), mixed = NA)
  if (!usable) {
    return(unknown)
  }
  maxs <- design_item_column(items, "max", k)
  mins <- design_item_column(items, "min", k) %||% rep(1L, k)
  if (is.null(maxs) || !is_finite_whole(maxs) || !is_finite_whole(mins) ||
        any(maxs < mins + 1)) {
    return(unknown)
  }
  categories <- as.integer(maxs - mins + 1L)
  list(categories = categories, lattice = sort(unique(categories)),
       mixed = length(unique(categories)) > 1L)
}

design_keying <- function(items, usable, k) {
  unknown <- list(n_reverse = NA_integer_, n_forward = NA_integer_, declared = NA)
  if (!usable) {
    return(unknown)
  }
  reverse <- design_item_column(items, "reverse_keyed", k)
  # An absent column is not an unknown: every validator reads it as all-forward, and the
  # keyed matrix is built that way.
  if (is.null(reverse)) {
    return(list(n_reverse = 0L, n_forward = k, declared = FALSE))
  }
  if (!is.logical(reverse) || anyNA(reverse)) {
    return(unknown)
  }
  list(n_reverse = sum(reverse), n_forward = sum(!reverse), declared = TRUE)
}

# How many scale labels there are, and how many carry the two items a split half needs.
# Counted off the scale map rather than off `items` a second time, so the map a scorer
# reads and the count a reader sees are one derivation.
design_scales <- function(scales) {
  if (is.null(scales)) {
    return(list(n_scales = NA_integer_, n_scorable = NA_integer_))
  }
  list(n_scales = length(scales), n_scorable = sum(lengths(scales) >= 2L))
}

# The response lattice as the DATA shows it: each item's observed max - min + 1, distinct.
# A floor on the declared lattice rather than a substitute for it -- an option nobody chose
# makes an item look narrower -- so it is reported only where nothing was declared, and
# reported as a floor. `integer(0)` on non-integer responses, where a count of options is
# not a quantity that exists.
#
# Kept in DOUBLE. A response column is meant to hold a handful of option codes, but nothing
# stops a caller passing one that does not (a numeric id, an epoch stamp), and as.integer()
# on a span past 2^31 returns NA with a base coercion warning -- so the report would leak a
# warning on a success path and then drop the very column a reader needs to see.
design_observed_lattice <- function(responses) {
  if (!all(responses == round(responses), na.rm = TRUE)) {
    return(numeric(0L))
  }
  ranges <- matrixStats::colRanges(responses, na.rm = TRUE)
  spans <- ranges[, 2L] - ranges[, 1L] + 1L
  sort(unique(spans[is.finite(spans)]))
}

design_missing <- function(responses) {
  missing <- is.na(responses)
  per_row <- rowSums(missing)
  list(n_cells = length(missing), n_missing = sum(missing),
       prop_missing = mean(missing),
       rows_complete = sum(per_row == 0L),
       rows_empty = sum(per_row == ncol(responses)),
       # rowSums() is double, where every other count here is a count; kept integer so the
       # record's missing-data fields are one type.
       max_row_missing = as.integer(max(per_row)),
       items_empty = sum(colSums(missing) == nrow(responses)))
}

# The reason a sequence index cannot be scored where presentation was randomised and never
# recorded. Written once because two layers say it: cier_prepare() reports it as a
# computability verdict, and the score path skips the index with it.
order_lost_reason <- function() {
  "administration order randomised and not recorded (order = \"lost\")"
}

# The whole design record: what this design IS, before any index is asked what it makes of
# it. One flat list, because every field is a scalar or a short vector a reader wants to
# see side by side. `order` is the resolved administration order and `keyed_reason` the data
# half's verdict on whether a keyed matrix could be built -- both taken from the caller,
# which already has them, rather than derived twice.
design_record <- function(responses, items, frame, scales, order, keyed_reason) {
  n <- nrow(responses)
  k <- ncol(responses)
  usable <- identical(frame$status, "ok")
  categories <- design_categories(items, usable, k)
  keying <- design_keying(items, usable, k)
  counts <- design_scales(scales)
  # Only where nothing was declared: the observed spans are the fallback report, and taking
  # them otherwise would be an O(n x k) pass over the responses for a number nothing reads.
  # `integer(0)` is also what an unreadable matrix gives, so the two agree.
  observed <- if (is.na(categories$mixed)) {
    design_observed_lattice(responses)
  } else {
    numeric(0L)
  }
  # The realised layout, as two numbers with their reasons rather than as a category name:
  # a fixed rotation interleaves MORE than randomisation does, so any ordered label would
  # rank the two the wrong way round.
  layout <- order_layout(order, scales, k, n)
  declared <- list(
    n = n, k = k, items = frame$status, items_reason = frame$reason,
    categories = categories$categories, lattice = categories$lattice,
    mixed_lattice = categories$mixed, observed_lattice = observed,
    n_scales = counts$n_scales, n_scorable_scales = counts$n_scorable,
    n_reverse_keyed = keying$n_reverse, n_forward_keyed = keying$n_forward,
    keying_declared = keying$declared, keyed_reason = keyed_reason,
    order_mode = order$mode, order_per = order_per(order),
    order_length = order$length, order_provenance = order$provenance,
    order_matches_columns = order_matches_columns(order, k),
    layout_interleaving = layout$interleaving, layout_scales = layout$scales,
    layout_randomised = layout$randomised, layout_maximum = layout$maximum,
    layout_blocks = layout$blocks,
    layout_e_share = layout$e_share, layout_onset = layout$onset,
    layout_e_share_reason = layout$e_share_reason,
    layout_rows = layout$rows, layout_reason = layout$reason,
    # The smallest review budget this n can cut, exactly: a percentile needs
    # ceiling(1 / share) finite scores, and ceiling(x) <= n is x <= n for whole n.
    min_share = 1 / n
  )
  c(declared, design_missing(responses))
}

# ---- what each index makes of it ---------------------------------------------

# How a skip names the payload it wanted, keyed by the payload kind -- which is also the
# name of the argument that leads it (see .cier_payload_args).
.cier_payload_labels <- c(items = "item metadata", seconds = "completion times",
                          page_seconds = "page times")

# The payload skip reason for one index, or NA when its data is all present. A payload the
# caller did not supply gates its index -- item metadata, completion times, page times --
# so a method asked for without its data is recorded with a reason rather than aborting the
# call. A malformed payload is NOT a skip: the index's own error propagates.
design_payload_reason <- function(method, items, payloads) {
  supplied <- c(list(items = items), payloads)
  needed <- cier_method_payload_args(method)
  absent <- needed[vapply(supplied[needed], is.null, logical(1L))]
  if (length(absent) == 0L) {
    return(NA_character_)
  }
  # The pair payloads arrive whole or not at all, so the first absent argument is always
  # the payload kind's leading one.
  sprintf("needs %s (%s = NULL)", .cier_payload_labels[[absent[[1L]]]], absent[[1L]])
}

# Why an index cannot be scored on this design, in the order the obstacles actually bite.
# A payload that was not supplied comes first because it is the only one the caller can fix
# without touching the data; then a metadata frame the index cannot read; then a backend
# that could read it and still cannot score it. Each returns the reason in the words the
# layer that owns it would use, never a paraphrase of them.
design_index_cause <- function(method, spec, design, items, payloads) {
  payload <- design_payload_reason(method, items, payloads)
  if (!is.na(payload)) {
    return(list(cause = "payload", reason = payload))
  }
  if (identical(spec$payload, "items") && identical(design$items, "unusable")) {
    return(list(cause = "metadata", reason = design$items_reason))
  }
  if (method %in% cier_methods_requiring_scales() &&
        !isTRUE(design$n_scales >= 2L)) {
    return(design_scale_cause(design$n_scales))
  }
  # A sequence index on a battery whose presentation was randomised and never recorded has
  # no sequence to read: the stored column order is one nobody was shown. Ahead of the
  # lattice clause because it withdraws the index outright, where the lattice only decides
  # how a still-scoreable index is exposed.
  if (isTRUE(spec$order_sensitive) && identical(design$order_mode, "lost")) {
    return(list(cause = "order_lost", reason = order_lost_reason()))
  }
  if (identical(spec$lattice, "refuses") && isTRUE(design$mixed_lattice)) {
    return(list(cause = "backend_limit", reason = single_ncat_reason()))
  }
  list(cause = "ok", reason = NA_character_)
}

# The split-half pair correlates ACROSS scales, and the two ways it can fail to are
# different mistakes. An `items` frame with no readable `scale` column cannot serve the
# index at all, so it stays a metadata error the index raises. An instrument that really
# does administer ONE undifferentiated pool is a design property rather than a mistake --
# "fix your items frame" is unactionable there -- so it is a skip with a reason, and the
# rest of the panel is still scored.
design_scale_cause <- function(n_scales) {
  if (is.na(n_scales)) {
    return(list(cause = "metadata",
                reason = "item metadata has no usable `scale` column"))
  }
  list(cause = "single_scale",
       reason = sprintf("only %d item scale (the split-half correlation runs %s)",
                        n_scales, "across scales"))
}

# The indices whose `items` frame must carry >= 2 scale labels: the split-half family, and
# only it. The other two metadata indices validate through check_items_personfit() /
# check_items_ht(), neither of which reads `scale` at all.
#
# A list rather than a registry column, for two rows -- but a list that cannot drift: the
# test walks every index against a one-scale frame and asserts that the ones which raise
# are exactly these.
cier_methods_requiring_scales <- function() {
  c("cier_even_odd", "cier_personal_reliability")
}

# What a mixed battery does to an index that can still be scored on one, in one sentence
# naming the two ends of the lattice. NA where the exposure is "none" (nothing to say) or
# "refuses" (already said, as the reason it is not computable).
design_lattice_note <- function(exposure, lattice) {
  ends <- c(min(lattice), max(lattice))
  switch(
    exposure,
    none = NA_character_,
    refuses = NA_character_,
    weighted = sprintf(
      paste("pools raw response values across items, so the %d-option items carry more",
            "weight than the %d-option ones"),
      ends[[2L]], ends[[1L]]
    ),
    alphabet = sprintf(
      paste("reads response codes as symbols from one pooled alphabet, so a %d on a",
            "%d-option item and a %d on a %d-option item are the same symbol"),
      ends[[1L]], ends[[1L]], ends[[1L]], ends[[2L]]
    ),
    # switch must stay exhaustive over cier_lattice_exposures(); fail loudly.
    cier_abort(
      "cier_error_state",
      "No mixed-lattice note for exposure {.val {exposure}}.",
      data = list(arg = "lattice", observed = exposure)
    )
  )
}

design_index_notes <- function(method, spec, design) {
  notes <- character(0L)
  if (isTRUE(design$mixed_lattice)) {
    notes <- c(notes, design_lattice_note(spec$lattice, design$lattice))
  }
  # The degenerate-design warning warn_two_scale_consistency() raises once the index runs,
  # said here before it does.
  if (method %in% cier_methods_requiring_scales() &&
        isTRUE(design$n_scorable_scales == 2L)) {
    # A plain string, so it is joined with paste() rather than a `\` continuation: only a
    # cli FORMAT string folds one, and this note is rendered as a value.
    notes <- c(notes, paste("only two scorable scale blocks, so the consistency",
                            "correlation can only be -1 or 1"))
  }
  notes <- notes[!is.na(notes)]
  if (length(notes) == 0L) NA_character_ else paste(notes, collapse = "; ")
}

# One row per index: can it be scored on this design, why not, and what a reader should
# know if it can. `order_sensitive` and `lattice` are the registry's, carried here so the
# frame is self-describing without a second lookup. The four score columns are the evidence
# behind the structural rules and are NA until scores exist (design_resolve).
design_indices <- function(design, items, payloads) {
  specs <- cier_method_specs()
  causes <- lapply(seq_len(nrow(specs)), function(i) {
    design_index_cause(specs$method[[i]], specs[i, , drop = FALSE], design,
                       items, payloads)
  })
  cause <- vapply(causes, function(c) c$cause, character(1L))
  data.frame(
    index = specs$method, computable = cause == "ok", cause = cause,
    reason = vapply(causes, function(c) c$reason, character(1L)),
    order_sensitive = specs$order_sensitive, lattice = specs$lattice,
    note = vapply(seq_len(nrow(specs)), function(i) {
      design_index_notes(specs$method[[i]], specs[i, , drop = FALSE], design)
    }, character(1L)),
    n_scored = NA_integer_, n_distinct = NA_integer_, n_upper = NA_integer_,
    mad = NA_real_, stringsAsFactors = FALSE
  )
}

# ---- the score-dependent half ------------------------------------------------
#
# Two of the four structural rules read the SCORES, which do not exist when the data is
# prepared. So the report answers what it can and marks the rest undecided, and this is
# what fills the rest in once the scores are there. One function does both the cells and
# the per-index evidence, off ONE set of verdicts per index, so a battery-wide report costs
# fifteen predicate evaluations rather than one per cell.

# The (index x scoring unit) pairs the structural rules are evaluated at: the survey unit
# for every computable index, plus -- where a scale map exists -- one per scale for the
# indices whose registered resolution reaches inside a scale.
#
# R-DIM IS WHY THIS IS NOT ONE GRAIN. It is a property of n and the unit's OWN k, and
# inheriting the survey's answer refuses every Mahalanobis cell on designs where most of
# them are fine: on a finely-grained programme the survey rule wants n >= 470 at n = 121,
# where each five-item facet wants 25. R-SUPPORT and R-SCALE follow for the same reason --
# they read the unit's own score vector, and a scale's scores are not the survey's.
design_unit_frame <- function(indices, scales, k) {
  computable <- indices$index[indices$computable]
  survey <- data.frame(index = computable, scale = NA_character_, k = k,
                       stringsAsFactors = FALSE)
  specs <- cier_method_specs()
  fine <- intersect(computable, specs$method[specs$resolution == "scale"])
  if (is.null(scales) || length(scales) == 0L || length(fine) == 0L) {
    return(survey)
  }
  rbind(survey, data.frame(
    index = rep(fine, each = length(scales)),
    scale = rep(names(scales), times = length(fine)),
    k = rep(unname(lengths(scales)), times = length(fine)),
    stringsAsFactors = FALSE
  ))
}

# Every rule's verdict for every (index, unit) pair. All four rules are evaluated whether
# or not an index declares them; a cell then selects the ones it does, BY RULE NAME, so
# the verdicts a cell reads are the ones the cut would have consulted. Scores are looked up
# under the same key a score column names itself with, so a scale's scores cannot be read
# against another scale's cell.
design_verdicts <- function(indices, scores, n, k, scales = NULL) {
  units <- design_unit_frame(indices, scales, k)
  verdicts <- lapply(seq_len(nrow(units)), function(i) {
    eligibility_verdicts(
      cier_eligibility_rules(),
      values = scores[[score_column_key(units$index[[i]], units$scale[[i]])]],
      n = n, k = units$k[[i]]
    )
  })
  list(units = units, verdicts = verdicts)
}

# The R-SUPPORT / R-SCALE evidence, per index, in the columns a reader wants to sort on.
# Left NA for an index with no scores yet and for one that cannot be scored at all. Read
# off the SURVEY unit: the frame is one row per index, so a per-scale figure has nowhere to
# go in it and belongs on `$cells`, which is keyed by unit.
design_score_columns <- function(indices, decided) {
  at <- which(is.na(decided$units$scale))
  by_index <- stats::setNames(decided$verdicts[at], decided$units$index[at])
  pull <- function(rule, key, na) {
    vapply(indices$index, function(index) {
      diagnostics <- by_index[[index]][[rule]]$diagnostics
      if (is.null(diagnostics[[key]])) na else diagnostics[[key]]
    }, na, USE.NAMES = FALSE)
  }
  indices$n_scored <- pull("R-SUPPORT", "n_used", NA_integer_)
  indices$n_distinct <- pull("R-SUPPORT", "n_distinct", NA_integer_)
  indices$n_upper <- pull("R-SUPPORT", "n_upper", NA_integer_)
  indices$mad <- pull("R-SCALE", "mad", NA_real_)
  indices
}

# The structural reason one index cannot be scored on this data, or NA. Read off the
# prepared object rather than re-derived, so the printed verdict and the abstention the
# score path produces are one derivation and cannot drift.
#
# Only the three causes the DATA decides. A metadata frame the index cannot read is an
# error the index itself must raise, since leaving an index out is the wrong answer to a
# mistake in the metadata. An absent payload is not here either: it is a property of the
# call rather than of the data, and the caller who prepared without a payload may still
# supply one when they score (see score_skip_reason).
design_structural_reason <- function(x, method) {
  row <- x$indices[x$indices$index == method, , drop = FALSE]
  if (nrow(row) == 0L ||
        !row$cause %in% c("backend_limit", "order_lost", "single_scale")) {
    return(NA_character_)
  }
  row$reason
}

# A page is a contiguous block of COLUMNS, so under an order that varies from respondent to
# respondent it is a contiguous block of PRESENTED items and differs per person -- and
# `page_seconds` would then describe a partition no respondent was shown. Refused rather
# than redefined: redefining a page in presented space would move a payload the timing
# indices read, and one honest error path is the cheaper answer.
design_check_page_order <- function(payloads, order, call) {
  if (is.null(payloads$items_per_page) || !identical(order_per(order), "respondent")) {
    return(invisible(NULL))
  }
  cier_abort(
    "cier_error_input",
    c("{.arg items_per_page} cannot be read alongside a per-respondent {.arg order}.",
      "x" = "A page is a contiguous block of columns, so under an order that varies \\
             by respondent every respondent saw a different partition.",
      "i" = "Drop {.arg page_seconds} and {.arg items_per_page}, or prepare the \\
             timing indices against the order the pages were laid out in."),
    data = list(arg = "items_per_page"), call = call
  )
}

# ---- the cells ---------------------------------------------------------------

# Every (index x scale x selector) cell this design has, and the eligibility module's
# verdict on it. Only computable indices appear -- an index that cannot be scored has no
# scores for a selector to cut -- and only the selectors that index can be cut with at all,
# since a cutoff defined for the other tail, or bound to another index, is not a cell that
# exists.
#
# `scale` is NA on the survey unit. It is a column rather than a separate table because
# the cutoff record is keyed by (method, selector, scale) too: a cell and the cut it
# predicts have to be in one grain, or the eligibility table describes a cut nobody made.
design_cells <- function(decided) {
  # Both registries are read ONCE here rather than once per cell: they validate themselves
  # on every access, so a per-cell lookup would pay one validation of each registry per
  # (index x selector) pair to read two rows.
  specs <- cier_method_specs()
  cutoffs <- cier_cutoff_specs()
  selector_rules <- lapply(stats::setNames(cutoffs$eligibility, cutoffs$method),
                           split_registry_field)
  units <- decided$units
  rows <- lapply(seq_len(nrow(units)), function(u) {
    index <- units$index[[u]]
    spec <- specs[match(index, specs$method), , drop = FALSE]
    index_rules <- split_registry_field(spec$eligibility)
    selectors <- index_cutoff_methods(spec)
    cells <- lapply(selectors, function(selector) {
      rules <- cell_rules(index_rules, selector_rules[[selector]])
      cell_verdict(decided$verdicts[[u]][rules])
    })
    data.frame(index = index, scale = units$scale[[u]], selector = selectors,
               eligible = vapply(cells, function(cell) cell$eligible, logical(1L)),
               status = vapply(cells, function(cell) cell$status, character(1L)),
               rule = vapply(cells, function(cell) cell$rule, character(1L)),
               stringsAsFactors = FALSE)
  })
  # rbind() of an empty list gives NULL rather than a typed frame, so the schema of a
  # design with no cell has to come from the prototype.
  if (length(rows) == 0L) design_cells_empty() else do.call(rbind, rows)
}

# The zero-row cells prototype: the schema a prepared object carries when no cell exists.
design_cells_empty <- function() {
  data.frame(index = character(0L), scale = character(0L), selector = character(0L),
             eligible = logical(0L), status = character(0L), rule = character(0L),
             stringsAsFactors = FALSE)
}

# One prepared data set: the two entry points share it, so a battery's `$design` and a bare
# cier_prepare() on the same inputs are the same object. `scores` decides the half the
# structural rules read them for, and is taken here rather than through a second
# design_resolve() pass so a caller that already has the scores builds the cells once. A
# battery is the caller that cannot: it needs the computability table to know what to run,
# so it builds with no scores and resolves afterwards.
#
# `decide_cells = FALSE` is that caller. Deciding the cells here and again in
# design_resolve() is a quarter of a small battery's wall clock (25 ms of 104 measured on a
# 44-item battery) spent on a table overwritten before anything reads it -- and with no
# scores every cell it could reach is `not_evaluated` anyway. The score columns
# design_indices() starts with are already NA, which is the same answer.
build_cier_data <- function(responses, items, payloads, call, scores = list(),
                            decide_cells = TRUE, order = NULL) {
  k <- ncol(responses)
  frame <- design_items_status(items, k, colnames(responses))
  usable <- identical(frame$status, "ok")
  order <- resolve_order(order, items, usable && !is.null(items[["order"]]), responses,
                         call)
  design_check_page_order(payloads, order, call)
  warn_if_items_unusable(frame, items, call)
  scales <- prepare_scale_map(items, usable, k)
  keyed <- prepare_keyed(responses, items, frame)
  design <- design_record(responses, items, frame, scales, order, keyed$reason)
  indices <- design_indices(design, items, payloads)
  # THE PAYLOAD IS KEPT, NOT ONLY READ. It used to reach the feasibility report and stop
  # there, so a caller who gave `cier_prepare()` their timings saw both timing methods
  # reported computable and then got a record without them -- the one place a method was
  # neither scored nor refused, with `$indices$computable` (the field a script branches on)
  # saying TRUE. Carried here, the scoring verb finds them and the report cannot promise
  # what the next call will not deliver.
  parts <- list(raw = responses, keyed = keyed$matrix, items = items, scales = scales,
                order = order, payloads = payloads,
                fingerprint = data_fingerprint(responses, items, order),
                design = design)
  budgets <- design_budgets(design$n)
  if (!decide_cells) {
    return(new_cier_data(parts, indices, design_cells_empty(), budgets))
  }
  decided <- design_verdicts(indices, scores, design$n, design$k, scales)
  new_cier_data(parts, design_score_columns(indices, decided), design_cells(decided),
                budgets)
}

# Decide the score-dependent half of a prepared object and return it. `scores` is a named
# list of per-index value vectors; an index it does not name keeps its undecided cells, so
# a partial battery resolves the part it ran. The data half and the computability table are
# untouched -- neither depends on a score.
design_resolve <- function(x, scores) {
  decided <- design_verdicts(x$indices, scores, x$design$n, x$design$k, x$scales)
  x$indices <- design_score_columns(x$indices, decided)
  x$cells <- design_cells(decided)
  x
}

# ---- the budgets -------------------------------------------------------------

# Which review budgets this many respondents can cut. The count is the SAME arithmetic
# resolve_percentile_cutoff() abstains on, so the report predicts that abstention rather
# than approximating it -- but it counts respondents where the resolver counts finite
# scores, so a resolvable budget here is an upper bound on an index that abstains for
# anybody.
design_budgets <- function(n, shares = cier_review_budgets()) {
  required <- percentile_min_n(shares)
  data.frame(share = shares, n_required = required, resolvable = n >= required,
             stringsAsFactors = FALSE)
}
