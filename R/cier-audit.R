# cier_audit(): the design record, its wrapper, and its print / summary methods. The
# builders are in R/design-fingerprint.R.
#
# The object answers one question -- "what can this design support?" -- before any index is
# run, and it answers it from the same two places the rest of the package decides it from:
# screen_skip_reason() for what can be scored, and R/eligibility.R's predicates for what
# can be cut. Nothing here is a second opinion on either.

new_cier_design <- function(fingerprint, indices, cells, budgets) {
  structure(list(fingerprint = fingerprint, indices = indices, cells = cells,
                 budgets = budgets),
            class = "cier_design")
}

# The per-index scores a caller handed in, normalised to a named list. A cier_screen is
# accepted whole because "score once with cutoff = "none", then ask what can cut them" is
# the path this argument exists for, and making the caller unpack it would be a step with
# no decision in it.
design_check_scores <- function(scores, n, call) {
  if (is.null(scores)) {
    return(list())
  }
  # A screen whose every index was skipped carries no scores. That is an answer -- nothing
  # to decide the cells with -- not a malformed argument, so it leaves here rather than
  # meeting the type guard below and being told to pass the screen it just passed. The
  # per-entry checks still run on what a screen DID score: a screen built on other data has
  # the wrong length, and that is worth catching.
  if (inherits(scores, "cier_screen")) {
    scores <- lapply(scores$indices, function(index) index$value)
    if (length(scores) == 0L) {
      return(list())
    }
  }
  if (!is.list(scores) || length(scores) == 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg scores} must be a named list of per-index score vectors, or a \\
         {.fn cier_screen}.",
        "i" = "Score with {.code cutoff = \"none\"} and pass the result: \\
               {.code cier_audit(responses, items, scores = cier_screen(responses, \\
               items, cutoff = \"none\"))}."),
      data = list(arg = "scores"), call = call
    )
  }
  check_unique_names(names(scores), "scores", call = call)
  reject_unknown_keys(names(scores), cier_method_specs()$method, "scores",
                      "method id", call = call)
  for (index in names(scores)) {
    value <- scores[[index]]
    if (!is.numeric(value) || length(value) != n) {
      cier_abort(
        "cier_error_input",
        c("{.arg scores} entries must be one numeric score per respondent.",
          "x" = "{.val {index}} has {length(value)} value{?s} for {n} \\
                 respondent{?s}."),
        data = list(arg = "scores", method = index, observed = length(value),
                    expected = n),
        call = call
      )
    }
  }
  scores
}

#' Audit what a survey design can support
#'
#' Reports what your data can and cannot carry, before any index is computed: which
#' indices are scoreable at all, which cutoff rules could cut their scores, and which
#' review budgets your sample size can resolve. It replaces running the battery and
#' reading the abstention warnings afterwards.
#'
#' @details
#' Nothing is scored. Everything reported is either a property of the design -- how many
#' respondents and items, how many response options, how the items are keyed, what is
#' missing -- or a rule applied to one, so `cier_audit()` is cheap and is meant to be the
#' first thing you run.
#'
#' **The fingerprint.** `$fingerprint` is a flat list. Beyond `n` and `k` it carries
#' `lattice` (the declared number of response options, distinct across items) and
#' `mixed_lattice`, `n_scales`, the reverse-keying counts, `order_known`, the missing-data
#' counts, and `min_share` -- the smallest review budget this many respondents can cut.
#' A field is `NA` where `items` did not declare it: an undeclared response lattice is one
#' whose homogeneity is unknown, not one known to be homogeneous.
#'
#' **`mixed_lattice`: a battery with more than one response format.** Real instruments mix
#' them -- a 5-point personality block beside a 9-point affect block -- and what that does
#' depends entirely on the index, so `$indices$lattice` says which of four things happens:
#'
#' - `"none"` -- nothing: the score does not change with a per-item change of range.
#'   [cier_mahalanobis()], whose metric absorbs one, and the timing and attention indices,
#'   which never read the response lattice.
#' - `"weighted"` -- the score pools raw response values across items, so an item with
#'   more options contributes larger deviations and carries more weight. [cier_irv()], the
#'   consistency family, [cier_ht()] and [cier_autocorrelation()].
#' - `"alphabet"` -- response codes are read as symbols from one pooled alphabet, so the
#'   same code on a 5-point and a 9-point item is the same symbol -- different positions
#'   on the two scales. [cier_longstring()] and [cier_lazr()].
#' - `"refuses"` -- the index needs one category count and cannot be scored on a mixed
#'   battery at all. [cier_gnormed()].
#'
#' [cier_irv()] is the case to know, because the damage runs the wrong way. On a battery
#' mixing 5- and 9-point items the wide items carry roughly twice the per-item standard
#' deviation, but worse, the respondent's own mean sits *between* the two blocks, so the
#' format gap enters every score as variability. A respondent choosing the same relative
#' *position* on every item scores an IRV of 0 on a homogeneous battery -- the 2.2nd
#' percentile, well inside a 5% lower-tail budget -- and 1.52 on the mixed one, the 14.8th
#' percentile and outside it. The straightliner the index exists to catch is the one it
#' stops catching. Score each same-format block in its own call.
#'
#' **Administration order.** Three indices read the response columns as a sequence
#' ([cier_longstring()] counts runs of adjacent answers, [cier_autocorrelation()] and
#' [cier_lazr()] read consecutive ones), so their scores depend on the column order. cier
#' cannot verify that order -- it is a promise you make by the order you pass the columns
#' in. Record it with an optional integer `order` column on `items`, giving each item's
#' position in administration (a permutation of `1:k`). The audit then reports whether the
#' columns are in that order, which is the case worth catching: cier scores the column
#' order whatever `order` says, so a mismatch means reordering `responses` before scoring.
#' With no `order` column the audit reports the assumption rather than pretending to know.
#'
#' **`$indices`: computable or not, with a reason.** One row per index. `computable` is
#' `FALSE` for three kinds of obstacle, told apart by `cause`, because they are fixed
#' differently:
#'
#' - `"payload"` -- data the index needs was not supplied (`items`, `seconds`,
#'   `page_seconds`, `checks`). [cier_screen()] records exactly these as skips.
#' - `"backend_limit"` -- otherwise-valid data a backend cannot score, which today is
#'   [cier_gnormed()] on a mixed lattice. [cier_screen()] skips these too.
#' - `"metadata"` -- an `items` frame that cannot serve this index (wrong number of rows,
#'   or fewer than two item scales for the split-half pair). [cier_screen()] does **not**
#'   skip these: a malformed metadata frame is a mistake to correct rather than an index to
#'   leave out, so the index's own typed error surfaces. The audit is where you find out
#'   first.
#'
#' `note` carries what is worth knowing about an index that *is* computable -- its
#' mixed-lattice exposure, or a two-scale design whose consistency correlation can only be
#' -1 or 1. `n_scored`, `n_distinct`, `n_upper` and `mad` are the evidence behind the
#' structural rules below and are `NA` until scores exist.
#'
#' **`$cells`: which cutoff rule could cut which index.** One row per (index, selector)
#' pair that exists for this design -- a rule defined for the other tail, or bound to
#' another index, is not a cell. `eligible` is three-valued:
#'
#' - `TRUE` -- every structural rule the cell carries was checked and holds.
#' - `FALSE` -- one failed; `status` and `rule` name it. Before anything is scored the only
#'   rule that can fail is R-DIM, which is why an under-powered [cier_mahalanobis()]
#'   design shows up here first.
#' - `NA` -- **undecided**, because a rule could not be evaluated yet. Two of the four
#'   structural rules read the *scores*: R-SUPPORT asks whether the score's support is fine
#'   enough for a rule that reads the shape of a distribution, and R-SCALE whether a robust
#'   scale exists to build a fence in. Neither has anything to read before the indices run.
#'
#' To decide them, score once and hand the values back: `scores` accepts a
#' [cier_screen()] run with `cutoff = "none"`, or a named list of score vectors. This is
#' where the longest string earns its reputation -- on the bundled `bfi_careless` data it
#' takes 25 distinct values, so the three shape rules can cut it, but over the first 120
#' respondents only 15, and every one of them declines while `"conformal"` and a `share`
#' percentile cut it unchanged. [cier_screen()] does this for you and leaves the finished
#' design on `$design`.
#'
#' `"conformal"` stays undecided either way: its rule (R-CALIB) asks whether your
#' *calibration sample* can attain the level you ask of it, and that sample lives on the
#' [cier_cutoff()] spec rather than in the design.
#'
#' **`$budgets`: which review budgets resolve.** An empirical percentile at `share` needs
#' `ceiling(1 / share)` finite scores, so `share = 0.01` needs 100 of them. The table
#' answers that for the conventional budgets and `$fingerprint$min_share` answers it in
#' general. It counts *respondents* where the cutoff counts *finite scores*, so an index
#' that abstains for anybody has fewer -- read it as an upper bound.
#'
#' @param responses Numeric matrix (or data.frame / tibble coerced internally), one row
#'   per respondent and one column per item; `NA` marks a missing response.
#' @param items Optional item metadata, one row per item aligned to the columns of
#'   `responses` (`scale`, `reverse_keyed`, `max`, optional `min`, optional `order`; see
#'   [cier_screen()]). `NULL` (default) still audits every index -- the four that read item
#'   metadata are simply reported as not computable, with that as the reason. A frame the
#'   audit cannot read at all (not a data.frame, or the wrong number of rows) is reported
#'   rather than raised, so the rest of the audit still runs; the index validators still
#'   raise on it when they run.
#' @param scores Optional per-index scores, which decide the cells the structural rules
#'   read the scores for (see *Details*): a [cier_screen()] run with `cutoff = "none"`, or
#'   a named list of numeric vectors keyed by method id, each one value per respondent.
#'   `NULL` (default) leaves those cells undecided.
#' @param seconds,page_seconds,items_per_page,checks,pass Optional payloads for the timing
#'   and attention indices, exactly as [cier_screen()] takes them. Supplying one makes its
#'   index computable in the report; each is validated as [cier_screen()] validates it.
#'
#' @return A `cier_design`: a list with `fingerprint` (the design's properties),
#'   `indices` (`data.frame(index, computable, cause, reason, order_sensitive, lattice,
#'   note, n_scored, n_distinct, n_upper, mad)`), `cells`
#'   (`data.frame(index, selector, eligible, status, rule)`) and `budgets`
#'   (`data.frame(share, n_required, resolvable)`). `print()` reads it in prose.
#'
#' @seealso [cier_screen()], which runs this internally and leaves the finished design on
#'   `$design`; [cier_cutoff()] for the rules `$cells` reports on
#' @family orchestration
#' @export
#' @examples
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' cier_audit(bfi_careless[, 1:44], items)
#'
#' # The cells the structural rules read the scores for are undecided above. Score once
#' # and hand the values back to decide them -- on these data the longest string clears
#' # the support rule and the same index over the first 120 respondents does not.
#' scores <- cier_screen(bfi_careless[, 1:44], items, cutoff = "none", seed = 1)
#' design <- cier_audit(bfi_careless[, 1:44], items, scores = scores)
#' subset(design$cells, index == "cier_longstring" & !eligible)   # none: all 394 cut it
#'
#' small <- cier_screen(bfi_careless[1:120, 1:44], items, cutoff = "none", seed = 1)
#' thin <- cier_audit(bfi_careless[1:120, 1:44], items, scores = small)
#' subset(thin$cells, index == "cier_longstring" & !eligible)     # every shape rule
cier_audit <- function(responses, items = NULL, scores = NULL, seconds = NULL,
                       page_seconds = NULL, items_per_page = NULL, checks = NULL,
                       pass = NULL) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  payloads <- screen_check_payloads(responses, seconds, page_seconds, items_per_page,
                                    checks, pass, call)
  scores <- design_check_scores(scores, nrow(responses), call)
  build_cier_design(responses, items, payloads, call, scores)
}

# ---- print -------------------------------------------------------------------

# Wrap a sentence to a fixed width with a hanging indent. strwrap() rather than cli, for
# the same reason print.cier_screen() cats its body: the width has to be a property of the
# object and not of the console the reader happens to have open.
design_wrap <- function(text, indent = 2L, exdent = 4L) {
  strwrap(gsub("[ \t]*\n[ \t]*", " ", text), width = 80L, indent = indent,
          exdent = exdent)
}

# The response format, in the terms the design actually declared it. An undeclared lattice
# is reported as undeclared and the observed spans offered as a floor -- never silently
# promoted to a declaration, since an option nobody chose narrows the observed span.
design_lattice_line <- function(fp) {
  if (isTRUE(fp$mixed_lattice)) {
    return(design_wrap(sprintf(
      "Response options: %s -- this battery MIXES response formats, which means
       different things to different indices (see the per-index note below).",
      commas(fp$lattice)
    ), indent = 0L, exdent = 2L))
  }
  if (isFALSE(fp$mixed_lattice)) {
    return(sprintf("Response options: %d on every item.", fp$lattice[[1L]]))
  }
  observed <- if (length(fp$observed_lattice) == 0L) {
    ""
  } else {
    sprintf(" Observed span%s %s, which is a floor -- an option nobody chose narrows it.",
            if (length(fp$observed_lattice) == 1L) "" else "s",
            commas(fp$observed_lattice))
  }
  design_wrap(paste0(
    "Response options: not declared (`items` carries no usable `max`), so whether this ",
    "battery mixes response formats is unknown.", observed
  ), indent = 0L, exdent = 2L)
}

design_keying_line <- function(fp) {
  if (is.na(fp$keying_declared)) {
    return(character(0L))
  }
  if (!fp$keying_declared) {
    return("Keying: not declared -- every item is read as forward-keyed.")
  }
  sprintf("Keying: %d forward, %d reverse-keyed.", fp$n_forward_keyed,
          fp$n_reverse_keyed)
}

design_scales_line <- function(fp) {
  if (is.na(fp$n_scales)) {
    return(character(0L))
  }
  sprintf("Item scales: %d, of which %d carr%s two or more items.", fp$n_scales,
          fp$n_scorable_scales, if (fp$n_scorable_scales == 1L) "ies" else "y")
}

# What is known about administration order, and what rests on it. The indices are named
# from the registry rather than listed here, so an index that becomes order-sensitive is
# named without this line being edited.
design_order_lines <- function(fp) {
  specs <- cier_method_specs()
  sensitive <- specs$method[specs$order_sensitive]
  if (!fp$order_known) {
    return(design_wrap(sprintf(
      "Administration order: not recorded. cier reads the COLUMN order as the order the
       items were administered, and %s score that sequence. Record it with an integer
       `order` column on `items` if you have it.",
      commas(sensitive)
    ), indent = 0L, exdent = 2L))
  }
  if (isTRUE(fp$order_matches_columns)) {
    return("Administration order: recorded, and the columns are in it.")
  }
  design_wrap(sprintf(
    "Administration order: recorded, and the columns are NOT in it. cier scores the column
     order whatever `order` says, so reorder `responses` (and `items` with it) before
     scoring %s.",
    commas(sensitive)
  ), indent = 0L, exdent = 2L)
}

design_missing_lines <- function(fp) {
  if (fp$n_missing == 0L) {
    return("Missing responses: none.")
  }
  extra <- c(
    if (fp$rows_empty > 0L) {
      sprintf("%d respondent%s answered nothing", fp$rows_empty,
              if (fp$rows_empty == 1L) "" else "s")
    },
    if (fp$items_empty > 0L) {
      sprintf("%d item%s answered by nobody", fp$items_empty,
              if (fp$items_empty == 1L) " was" else "s were")
    }
  )
  design_wrap(sprintf(
    "Missing responses: %d of %d cells (%s); %d of %d respondents complete, worst row
     %d of %d%s.",
    fp$n_missing, fp$n_cells, format_share_pct(fp$prop_missing), fp$rows_complete,
    fp$n, fp$max_row_missing, fp$k,
    if (length(extra) == 0L) "" else paste0("; ", paste(extra, collapse = ", "))
  ), indent = 0L, exdent = 2L)
}

# One aligned "index    no -- reason" entry. The reason wraps under its own column rather
# than through design_wrap(), which collapses the padding that keeps the index names in a
# scannable column.
design_reason_line <- function(index, reason) {
  prefix <- sprintf("  %-26s no -- ", index)
  wrapped <- strwrap(reason, width = 80L - nchar(prefix))
  c(paste0(prefix, wrapped[[1L]]),
    if (length(wrapped) > 1L) paste0(strrep(" ", nchar(prefix)), wrapped[-1L]))
}

# One entry per index that cannot be scored, and a count. An index that CAN be scored needs
# no line -- listing fifteen "yes" rows would bury the four that matter.
design_index_lines <- function(x) {
  indices <- x$indices
  n_ok <- sum(indices$computable)
  head <- if (n_ok == nrow(indices)) {
    sprintf("Indices this design supports: all %d.", nrow(indices))
  } else {
    sprintf("Indices this design supports: %d of %d.", n_ok, nrow(indices))
  }
  out <- indices[!indices$computable, , drop = FALSE]
  body <- unlist(lapply(seq_len(nrow(out)),
                        function(i) design_reason_line(out$index[[i]], out$reason[[i]])),
                 use.names = FALSE)
  # A metadata obstacle is the one kind cier_screen() will not skip past, so the reader is
  # told that the battery stops rather than shrinks.
  tail <- if (any(out$cause == "metadata")) {
    design_wrap("Fix the `items` frame before screening: an index blocked by metadata
                 raises a typed error rather than being skipped.")
  }
  c("", head, body, tail)
}

# What a mixed battery does to each index, grouped by exposure so nine "weighted" indices
# are one line rather than nine. Printed only where the lattice IS mixed: on a homogeneous
# battery the column is a property of the index with no bearing on the design in hand.
design_lattice_lines <- function(x) {
  if (!isTRUE(x$fingerprint$mixed_lattice)) {
    return(character(0L))
  }
  # Only the indices that could actually run on this design, plus the one whose refusal IS
  # the lattice. What a mixed battery does to an index waiting on a payload it never got is
  # not a fact about this design, and listing it contradicts the section above, which has
  # just said that index cannot be scored.
  indices <- x$indices[x$indices$computable | x$indices$cause == "backend_limit", ,
                       drop = FALSE]
  body <- unlist(lapply(cier_lattice_exposures(), function(exposure) {
    members <- indices$index[indices$lattice == exposure]
    if (length(members) == 0L) {
      return(NULL)
    }
    # The note is the exposure's own sentence, and only the two middle exposures have one:
    # "none" has nothing to say and "refuses" has already said it, as the reason the index
    # is not computable.
    what <- if (identical(exposure, "none")) {
      "unaffected -- the score does not change with a per-item change of range"
    } else if (identical(exposure, "refuses")) {
      "cannot be scored on a mixed battery at all"
    } else {
      design_lattice_note(exposure, x$fingerprint$lattice)
    }
    design_wrap(sprintf("%s: %s.", commas(members), what))
  }), use.names = FALSE)
  c("", "Mixed response formats, by index:", body,
    design_wrap("Score each same-format block in its own call to keep every index on the
                 format it was validated for."))
}

# The one-line reason a cell was refused, in the words of the rule that refused it. The
# support clause reads its own diagnostics, so the sentence names the number that decided.
design_cell_reason <- function(status, index_row, fp) {
  # An index that scored nobody fails every score-reading rule, and reporting that as a
  # coarse support would send the reader looking for a lattice problem that is not there.
  if (isTRUE(index_row$n_scored == 0L)) {
    return("the index produced no score for anybody, so there is nothing to cut")
  }
  switch(
    status,
    insufficient_support_resolution = {
      floors <- cier_support_floors()
      if (isTRUE(index_row$n_distinct < floors[["distinct"]])) {
        sprintf("the scores take %d distinct value%s where a shape rule needs %d",
                index_row$n_distinct, if (index_row$n_distinct == 1L) "" else "s",
                floors[["distinct"]])
      } else {
        sprintf("only %d score%s reach the upper decile where a shape rule needs %d",
                index_row$n_upper, if (isTRUE(index_row$n_upper == 1L)) "" else "s",
                floors[["upper_tail"]])
      }
    },
    zero_scale = paste("the scores have a zero median absolute deviation, so a robust",
                       "fence has no scale to sit in"),
    singular_or_illconditioned = sprintf(
      paste("a %d x %d covariance estimated from %d respondent%s is ill-conditioned",
            "(R-DIM wants n >= %d)"),
      fp$k, fp$k, fp$n, if (fp$n == 1L) "" else "s", cier_dimension_ratio() * fp$k
    ),
    sprintf("the cell is ineligible (%s)", status)
  )
}

# Which rules could cut which index. Refusals are grouped per index and status, since one
# coarse score refuses every shape rule for the same reason and a line apiece would say it
# once per selector.
design_cell_lines <- function(x) {
  cells <- x$cells
  if (nrow(cells) == 0L) {
    return(c("", "Cutoff rules: none -- no index on this design can be scored."))
  }
  fp <- x$fingerprint
  n_yes <- sum(cells$eligible, na.rm = TRUE)
  n_no <- sum(!cells$eligible, na.rm = TRUE)
  n_undecided <- sum(is.na(cells$eligible))
  n_indices <- length(unique(cells$index))
  head <- c(
    sprintf("Cutoff rules (index x selector): %d cells over %d ind%s.", nrow(cells),
            n_indices, if (n_indices == 1L) "ex" else "ices"),
    sprintf("  %d eligible, %d ruled out, %d undecided.", n_yes, n_no, n_undecided)
  )
  refused <- cells[!is.na(cells$eligible) & !cells$eligible, , drop = FALSE]
  # R-DIM is pulled out of the per-selector rendering because its consequence is different
  # in kind: it refuses every cell an index has, and what it impugns is the SCORE rather
  # than any threshold -- cier still scores and still cuts at n < 5k. Rendered as a list of
  # selectors it would read as "you cannot cut this", which is not what the package does.
  dim_refused <- refused[!is.na(refused$rule) & refused$rule == "R-DIM", , drop = FALSE]
  refused <- refused[is.na(refused$rule) | refused$rule != "R-DIM", , drop = FALSE]
  dim_body <- unlist(lapply(unique(dim_refused$index), function(index) {
    design_wrap(sprintf(
      "%s: no cell is well defined -- %s, so the distances are inflated by sampling error
       in the inverse rather than by anything about the respondent. It is the SCORE that is
       impugned, not any cutoff: cier still scores and still cuts, and this is the number
       to report the caveat against.",
      index, design_cell_reason("singular_or_illconditioned",
                                x$indices[x$indices$index == index, , drop = FALSE], fp)
    ))
  }), use.names = FALSE)
  body <- if (nrow(refused) > 0L) {
    # Grouped by the rendered REASON, not by the status behind it: two rules that fail for
    # one cause (an index that scored nobody fails both score-reading rules) would
    # otherwise print the same sentence twice under two rule names.
    refused$why <- vapply(seq_len(nrow(refused)), function(i) {
      design_cell_reason(refused$status[[i]],
                         x$indices[x$indices$index == refused$index[[i]], , drop = FALSE],
                         fp)
    }, character(1L))
    keys <- unique(refused[, c("index", "why")])
    unlist(lapply(seq_len(nrow(keys)), function(i) {
      hit <- refused$index == keys$index[[i]] & refused$why == keys$why[[i]]
      design_wrap(sprintf("%s cannot be cut by %s: %s.", keys$index[[i]],
                          commas(refused$selector[hit]), keys$why[[i]]))
    }), use.names = FALSE)
  }
  c("", head, dim_body, body, design_undecided_lines(x, cells))
}

# Undecided is the audit's normal state, not a defect, so it says what WOULD decide each
# kind. Two kinds, and they are fixed differently: a cell waiting on scores that were never
# taken needs the index scored, where conformal's cell is undecided permanently because the
# thing its rule reads is not part of the design at all.
design_undecided_lines <- function(x, cells) {
  undecided <- cells[is.na(cells$eligible), , drop = FALSE]
  if (nrow(undecided) == 0L) {
    return(character(0L))
  }
  unscored <- unique(undecided$index[undecided$rule != "R-CALIB"])
  scored <- x$indices$index[!is.na(x$indices$n_scored)]
  c(
    if (length(unscored) > 0L) {
      design_wrap(sprintf(
        "Undecided: two of the four structural rules read the scores, and %s. Score with
         `cutoff = \"none\"` and pass the values back as `scores`, or read `$design` off a
         cier_screen().",
        if (length(scored) == 0L) {
          "nothing has been scored yet"
        } else {
          sprintf("%s %s not scored here", commas(unscored),
                  if (length(unscored) == 1L) "was" else "were")
        }
      ))
    },
    if (any(undecided$rule == "R-CALIB")) {
      design_wrap("Undecided: `conformal`, permanently. Its rule asks whether YOUR
                   calibration sample attains the level you ask of it, and that sample
                   rides on the cier_cutoff() spec rather than on the design.")
    }
  )
}

design_budget_lines <- function(x) {
  budgets <- x$budgets
  ok <- budgets$share[budgets$resolvable]
  no <- budgets[!budgets$resolvable, , drop = FALSE]
  smallest <- sprintf("the smallest that resolves is %s (1 / %d)",
                      format(signif(x$fingerprint$min_share, 3L)), x$fingerprint$n)
  lines <- c(
    if (nrow(no) == 0L) {
      design_wrap(sprintf("share = %s all resolve; %s.", commas(ok), smallest))
    } else {
      c(
        design_wrap(sprintf("share = %s cut%s nothing at this n: %s.", commas(no$share),
                            if (nrow(no) == 1L) "s" else "",
                            commas(sprintf("%s needs %d finite scores", no$share,
                                           no$n_required)))),
        design_wrap(if (length(ok) == 0L) {
          sprintf("No conventional budget resolves; %s.", smallest)
        } else {
          sprintf("share = %s resolve; %s.", commas(ok), smallest)
        })
      )
    },
    design_wrap("Counted on respondents where the cutoff counts finite scores, so an index
                 that abstains for anybody has fewer -- read this as an upper bound.")
  )
  c("", sprintf("Review budgets at n = %d:", x$fingerprint$n), lines)
}

# "a, b and c" -- an Oxford-comma-free English list, for the several places a design line
# names a set of indices or selectors.
commas <- function(x) {
  x <- as.character(x)
  if (length(x) <= 1L) {
    return(paste(x, collapse = ""))
  }
  paste0(paste(x[-length(x)], collapse = ", "), " and ", x[[length(x)]])
}

#' Print a cier design audit
#'
#' @param x A `cier_design`, as returned by [cier_audit()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_design <- function(x, ...) {
  fp <- x$fingerprint
  body <- c(
    sprintf("%d respondent%s x %d item%s.", fp$n, if (fp$n == 1L) "" else "s", fp$k,
            if (fp$k == 1L) "" else "s"),
    if (identical(fp$items, "absent")) {
      "Item metadata: not supplied -- the indices that read it cannot be scored."
    } else if (identical(fp$items, "unusable")) {
      design_wrap(sprintf("Item metadata: unusable (%s). The indices that read it will
                           raise a typed error rather than be skipped.", fp$items_reason),
                  indent = 0L, exdent = 2L)
    },
    design_lattice_line(fp),
    design_keying_line(fp),
    design_scales_line(fp),
    design_order_lines(fp),
    design_missing_lines(fp),
    design_index_lines(x),
    design_lattice_lines(x),
    design_cell_lines(x),
    design_budget_lines(x)
  )
  # cli for the rule, cat for the body: cli_verbatim() drops empty strings, and the blank
  # lines are what separate the sections (as in print.cier_screen).
  rule <- cli::cli_format_method(cli::cli_rule(left = "cier_design"))
  cat(rule, body, sep = "\n")
  cat("\n")
  invisible(x)
}

#' Summarise a cier design audit
#'
#' The design's [print()][print.cier_design] output is its summary, so `summary()`
#' delegates to it.
#'
#' @param object A `cier_design`, as returned by [cier_audit()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_design <- function(object, ...) {
  print(object)
}
