# Internal builders behind cier_audit(): the design fingerprint, the per-index
# computability table, the (index x selector) eligibility cells and the review budgets a
# sample size can carry. The object, its wrapper and its print method are in
# R/cier-audit.R.
#
# Everything here is derived, never asserted. The payload verdicts come from
# screen_skip_reason() -- the same function cier_screen() records a skip with -- and the
# cell verdicts from R/eligibility.R's predicates, so the audit cannot disagree with the
# screen about what ran or with the cutoff layer about what could cut it.

# ---- the items frame ---------------------------------------------------------

# Whether `items` can be read at all, and why not. The verdict must agree with
# check_items_frame(), which is the precondition every index validator runs first: an
# obstacle the audit cannot see becomes a skip further down (design_index_cause() reports
# `metadata`, which the screen deliberately does not skip on), so a frame this call passes
# and check_items_frame() rejects would let a design-level skip pre-empt an error the user
# needs to see. Hence the alignment test, asked of the same validator rather than restated.
#
# It stops there on purpose. The per-column validators raise on a malformed frame and must
# go on doing so, because a metadata mistake is something to correct rather than an index
# to leave out; this asks only whether the audit can READ the frame, so a design report is
# still produced for the matrix-only indices when it cannot.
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
  # The one validator the audit consults rather than mirrors. Caught rather than raised
  # here: cier_audit() reports what it finds, and the index that reads the frame is where
  # the error belongs.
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
# The audit then reports the quantity as unknown rather than guessing at it. (`items` has
# already been checked to have k rows, so an atomic column is k long by construction; the
# length test catches the shapes that are not -- a matrix or data.frame column.)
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
  # screen says so once through inform_if_unkeyed().
  if (is.null(reverse)) {
    return(list(n_reverse = 0L, n_forward = k, declared = FALSE))
  }
  if (!is.logical(reverse) || anyNA(reverse)) {
    return(unknown)
  }
  list(n_reverse = sum(reverse), n_forward = sum(!reverse), declared = TRUE)
}

# Scale labels: how many there are, and how many carry the two items a split half needs.
# The second is what the consistency family actually runs on -- a one-item block is skipped
# downstream, and exactly two scorable blocks make the correlation degenerate.
design_scales <- function(items, usable, k) {
  unknown <- list(n_scales = NA_integer_, n_scorable = NA_integer_)
  if (!usable) {
    return(unknown)
  }
  scale <- design_item_column(items, "scale", k)
  if (is.null(scale)) {
    return(unknown)
  }
  scale <- as.character(scale)
  if (anyNA(scale) || any(!nzchar(scale))) {
    return(unknown)
  }
  sizes <- table(scale)
  list(n_scales = length(sizes), n_scorable = sum(sizes >= 2L))
}

design_order <- function(items, usable, k, call) {
  if (!usable) {
    return(list(known = FALSE, matches_columns = NA))
  }
  order <- check_items_order(items, k, call = call)
  if (is.null(order)) {
    return(list(known = FALSE, matches_columns = NA))
  }
  list(known = TRUE, matches_columns = identical(order, seq_len(k)))
}

# The response lattice as the DATA shows it: each item's observed max - min + 1, distinct.
# A floor on the declared lattice rather than a substitute for it -- an option nobody chose
# makes an item look narrower -- so it is reported only where nothing was declared, and
# reported as a floor. `integer(0)` on non-integer responses, where a count of options is
# not a quantity that exists.
#
# Kept in DOUBLE. A response column is meant to hold a handful of option codes, but nothing
# stops a caller passing one that does not (a numeric id, an epoch stamp), and as.integer()
# on a span past 2^31 returns NA with a base coercion warning -- so the audit would leak a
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
       # fingerprint's missing-data fields are one type.
       max_row_missing = as.integer(max(per_row)),
       items_empty = sum(colSums(missing) == nrow(responses)))
}

# The whole fingerprint: what this design IS, before any index is asked what it makes of
# it. One flat list, because every field is a scalar or a short vector a reader wants to
# see side by side.
design_fingerprint <- function(responses, items, call) {
  n <- nrow(responses)
  k <- ncol(responses)
  frame <- design_items_status(items, k, colnames(responses))
  usable <- identical(frame$status, "ok")
  categories <- design_categories(items, usable, k)
  keying <- design_keying(items, usable, k)
  scales <- design_scales(items, usable, k)
  order <- design_order(items, usable, k, call)
  # Only where nothing was declared: the observed spans are the fallback report, and taking
  # them otherwise would be an O(n x k) pass over the responses for a number nothing reads.
  # `integer(0)` is also what an unreadable matrix gives, so the two agree.
  observed <- if (is.na(categories$mixed)) {
    design_observed_lattice(responses)
  } else {
    numeric(0L)
  }
  declared <- list(
    n = n, k = k, items = frame$status, items_reason = frame$reason,
    categories = categories$categories, lattice = categories$lattice,
    mixed_lattice = categories$mixed, observed_lattice = observed,
    n_scales = scales$n_scales, n_scorable_scales = scales$n_scorable,
    n_reverse_keyed = keying$n_reverse, n_forward_keyed = keying$n_forward,
    keying_declared = keying$declared,
    order_known = order$known, order_matches_columns = order$matches_columns,
    # The smallest review budget this n can cut, exactly: a percentile needs
    # ceiling(1 / share) finite scores, and ceiling(x) <= n is x <= n for whole n.
    min_share = 1 / n
  )
  c(declared, design_missing(responses))
}

# ---- what each index makes of it ---------------------------------------------

# Why an index cannot be scored on this design, in the order the obstacles actually bite.
# A payload that was not supplied comes first because it is the only one the caller can fix
# without touching the data; then a metadata frame the index cannot read; then a backend
# that could read it and still cannot score it. Each returns the reason in the words the
# layer that owns it would use, never a paraphrase of them.
design_index_cause <- function(method, spec, fingerprint, responses, items, payloads) {
  payload <- screen_skip_reason(method, responses, items, payloads)
  if (!is.na(payload)) {
    return(list(cause = "payload", reason = payload))
  }
  if (identical(spec$payload, "items") && identical(fingerprint$items, "unusable")) {
    return(list(cause = "metadata", reason = fingerprint$items_reason))
  }
  # The split-half pair correlates ACROSS scales, so one scale is not a thin design but a
  # statistic with nothing to correlate; check_items() raises on it.
  if (method %in% cier_methods_requiring_scales() &&
        !isTRUE(fingerprint$n_scales >= 2L)) {
    reason <- if (is.na(fingerprint$n_scales)) {
      "item metadata has no usable `scale` column"
    } else {
      sprintf("only %d item scale (the split-half correlation runs across scales)",
              fingerprint$n_scales)
    }
    return(list(cause = "metadata", reason = reason))
  }
  if (identical(spec$lattice, "refuses") && isTRUE(fingerprint$mixed_lattice)) {
    return(list(cause = "backend_limit", reason = single_ncat_reason()))
  }
  list(cause = "ok", reason = NA_character_)
}

# The indices whose `items` frame must carry >= 2 scale labels: the split-half family, and
# only it. The other two metadata indices validate through check_items_personfit() /
# check_items_ht(), neither of which reads `scale` at all.
#
# A list rather than a registry column, for two rows -- but a list that cannot drift: the
# audit test walks every index against a one-scale frame and asserts that the ones which
# raise are exactly these.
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

design_index_notes <- function(method, spec, fingerprint) {
  notes <- character(0L)
  if (isTRUE(fingerprint$mixed_lattice)) {
    notes <- c(notes, design_lattice_note(spec$lattice, fingerprint$lattice))
  }
  # The degenerate-design warning warn_two_scale_consistency() raises once the index runs,
  # said here before it does.
  if (method %in% cier_methods_requiring_scales() &&
        isTRUE(fingerprint$n_scorable_scales == 2L)) {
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
design_indices <- function(fingerprint, responses, items, payloads) {
  specs <- cier_method_specs()
  causes <- lapply(seq_len(nrow(specs)), function(i) {
    design_index_cause(specs$method[[i]], specs[i, , drop = FALSE], fingerprint,
                       responses, items, payloads)
  })
  cause <- vapply(causes, function(c) c$cause, character(1L))
  data.frame(
    index = specs$method, computable = cause == "ok", cause = cause,
    reason = vapply(causes, function(c) c$reason, character(1L)),
    order_sensitive = specs$order_sensitive, lattice = specs$lattice,
    note = vapply(seq_len(nrow(specs)), function(i) {
      design_index_notes(specs$method[[i]], specs[i, , drop = FALSE], fingerprint)
    }, character(1L)),
    n_scored = NA_integer_, n_distinct = NA_integer_, n_upper = NA_integer_,
    mad = NA_real_, stringsAsFactors = FALSE
  )
}

# ---- the score-dependent half ------------------------------------------------
#
# Two of the four structural rules read the SCORES, which do not exist when a design is
# audited. So the audit answers what it can and marks the rest undecided, and this is what
# fills the rest in once the scores are there -- from cier_screen(), which has just made
# them, or from a caller handing back a `cutoff = "none"` run. One function does both the
# cells and the per-index evidence, off ONE set of verdicts per index, so a battery-wide
# audit costs fifteen predicate evaluations rather than one per cell.

# Every rule's verdict for every computable index. All four rules are evaluated whether or
# not an index declares them; a cell then selects the ones it does, BY RULE NAME, so the
# verdicts a cell reads are the ones the cut would have consulted.
design_verdicts <- function(indices, scores, n, k) {
  computable <- indices$index[indices$computable]
  verdicts <- lapply(computable, function(index) {
    eligibility_verdicts(cier_eligibility_rules(), values = scores[[index]],
                         n = n, k = k)
  })
  stats::setNames(verdicts, computable)
}

# The R-SUPPORT / R-SCALE evidence, per index, in the columns a reader wants to sort on.
# Left NA for an index with no scores yet and for one that cannot be scored at all.
design_score_columns <- function(indices, verdicts) {
  pull <- function(rule, key, na) {
    vapply(indices$index, function(index) {
      diagnostics <- verdicts[[index]][[rule]]$diagnostics
      if (is.null(diagnostics[[key]])) na else diagnostics[[key]]
    }, na, USE.NAMES = FALSE)
  }
  indices$n_scored <- pull("R-SUPPORT", "n_used", NA_integer_)
  indices$n_distinct <- pull("R-SUPPORT", "n_distinct", NA_integer_)
  indices$n_upper <- pull("R-SUPPORT", "n_upper", NA_integer_)
  indices$mad <- pull("R-SCALE", "mad", NA_real_)
  indices
}

# The skip reason cier_screen() records for one index, or NA when it should run. Reads the
# design rather than re-deriving it, so the screen's `$skipped` and the audit's verdicts
# are one table. Only the two causes the screen SKIPS on: a metadata frame the index cannot
# read is an error the index itself must raise, since leaving an index out is the wrong
# answer to a mistake in the metadata.
design_skip_reason <- function(design, method) {
  row <- design$indices[design$indices$index == method, , drop = FALSE]
  if (nrow(row) == 0L || !row$cause %in% c("payload", "backend_limit")) {
    return(NA_character_)
  }
  row$reason
}

# ---- the cells ---------------------------------------------------------------

# Every (index x selector) cell this design has, and the eligibility module's verdict on
# it. Only computable indices appear -- an index that cannot be scored has no scores for a
# selector to cut -- and only the selectors that index can be cut with at all, since a
# cutoff defined for the other tail, or bound to another index, is not a cell that exists.
design_cells <- function(verdicts) {
  # Both registries are read ONCE here rather than once per cell: they validate themselves
  # on every access, so a per-cell lookup would pay one validation of each registry per
  # (index x selector) pair to read two rows.
  specs <- cier_method_specs()
  cutoffs <- cier_cutoff_specs()
  selector_rules <- lapply(stats::setNames(cutoffs$eligibility, cutoffs$method),
                           split_registry_field)
  rows <- lapply(names(verdicts), function(index) {
    spec <- specs[match(index, specs$method), , drop = FALSE]
    index_rules <- split_registry_field(spec$eligibility)
    selectors <- index_cutoff_methods(spec)
    cells <- lapply(selectors, function(selector) {
      rules <- cell_rules(index_rules, selector_rules[[selector]])
      cell_verdict(verdicts[[index]][rules])
    })
    data.frame(index = index, selector = selectors,
               eligible = vapply(cells, function(cell) cell$eligible, logical(1L)),
               status = vapply(cells, function(cell) cell$status, character(1L)),
               rule = vapply(cells, function(cell) cell$rule, character(1L)),
               stringsAsFactors = FALSE)
  })
  rbind_rows(rows, design_cells_empty())
}

# The zero-row cells prototype: the schema a design carries when no cell exists, and the
# one cier_screen() holds while its own cells are still waiting on the scores.
design_cells_empty <- function() {
  data.frame(index = character(0L), selector = character(0L), eligible = logical(0L),
             status = character(0L), rule = character(0L), stringsAsFactors = FALSE)
}

# The design of one dataset: the two entry points share it, so cier_screen()'s `$design`
# and a bare cier_audit() on the same inputs are the same object. `scores` decides the half
# the structural rules read them for, and is taken here rather than through a second
# design_resolve() pass so a caller that already has the scores builds the cells once.
# cier_screen() is the caller that cannot: it needs the computability table to know what to
# run, so it builds with no scores and resolves afterwards.
#
# `decide_cells = FALSE` is that caller. Deciding the cells here and again in
# design_resolve() is a quarter of a small screen's wall clock (25 ms of 104 measured on a
# 44-item battery) spent on a table overwritten before anything reads it -- and with no
# scores every cell it could reach is `not_evaluated` anyway. The score columns
# design_indices() starts with are already NA, which is the same answer.
build_cier_design <- function(responses, items, payloads, call, scores = list(),
                              decide_cells = TRUE) {
  fingerprint <- design_fingerprint(responses, items, call)
  indices <- design_indices(fingerprint, responses, items, payloads)
  budgets <- design_budgets(fingerprint$n)
  if (!decide_cells) {
    return(new_cier_design(fingerprint, indices, design_cells_empty(), budgets))
  }
  verdicts <- design_verdicts(indices, scores, fingerprint$n, fingerprint$k)
  new_cier_design(fingerprint, design_score_columns(indices, verdicts),
                  design_cells(verdicts), budgets)
}

# Decide the score-dependent half of a design and return it. `scores` is a named list of
# per-index value vectors; an index it does not name keeps its undecided cells, so a
# partial battery resolves the part it ran. The fingerprint and the computability table are
# untouched -- neither depends on a score.
design_resolve <- function(design, scores) {
  verdicts <- design_verdicts(design$indices, scores, design$fingerprint$n,
                              design$fingerprint$k)
  design$indices <- design_score_columns(design$indices, verdicts)
  design$cells <- design_cells(verdicts)
  design
}

# ---- the budgets -------------------------------------------------------------

# Which review budgets this many respondents can cut. The count is the SAME arithmetic
# resolve_percentile_cutoff() abstains on, so the audit predicts that abstention rather
# than approximating it -- but it counts respondents where the resolver counts finite
# scores, so a resolvable budget here is an upper bound on an index that abstains for
# anybody.
design_budgets <- function(n, shares = cier_review_budgets()) {
  required <- percentile_min_n(shares)
  data.frame(share = shares, n_required = required, resolvable = n >= required,
             stringsAsFactors = FALSE)
}
