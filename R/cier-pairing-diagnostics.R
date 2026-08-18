# Read-only pairing diagnostics for the synonyms / antonyms indices: which item pairs
# qualify (cier_synonym_pairs) and a critical_r sweep of pairs vs. scorable respondents
# (cier_psychsyn_critval). They reuse the production kernels on the whole sample (the
# index default reference = NULL); neither takes a `reference`, so to mirror a
# cier_psychsyn(reference = ...) run pass that subset/sample as `responses`. One `antonym`
# switch routes the synonym (positive) or antonym (negative) tail.
#
# THE SWEEP IS OVER FIXED THRESHOLDS AND STAYS THAT WAY. It is what makes an absolute pair
# rule choosable in advance -- one row per candidate threshold, with the pairs and the
# coverage each would buy. Rebuilding it around the relative rule (R/score-methods.R's
# `top_pairs`) would answer a different question: a relative selection always finds its
# pairs, so a sweep over it has no coverage trade to show. The relative rule belongs
# BESIDE this shape if it is offered here at all, never in place of it.
#
# Both report the pair count and the strongest in-tail correlation, which is the same pair
# of diagnostics the scorer carries, for the same reason: without them an empty result is
# indistinguishable from a broken one.

# Validate the sweep grid: non-empty numeric, every element finite and in (0, 1).
check_critical_r_grid <- function(grid, call = rlang::caller_env()) {
  ok <- is.numeric(grid) && length(grid) >= 1L && all(is.finite(grid)) &&
    all(grid > 0 & grid < 1)
  if (!ok) {
    cier_abort(
      "cier_error_input",
      c("{.arg critical_r} must be a non-empty numeric vector of values in (0, 1).",
        "i" = "Each value is a candidate pairing threshold to evaluate."),
      data = list(arg = "critical_r"), call = call
    )
  }
  invisible(grid)
}

# The candidate pool sorted strongest-first, optionally filtered to a threshold.
# `antonym` selects tail and sort: synonyms keep r > critical_r (descending), antonyms
# keep r < -critical_r (ascending). critical_r = NULL lists the whole pool. Same accessor
# and same sort as top_item_pairs(), which is why the first m rows of the unfiltered table
# ARE that rule's selection rather than merely agreeing with it.
build_pair_table <- function(responses, critical_r, antonym) {
  cor_mat <- pairing_cor(responses)
  flat_idx <- pairing_candidates(cor_mat)
  r <- cor_mat[flat_idx]
  if (!is.null(critical_r)) {
    keep <- if (antonym) r < -critical_r else r > critical_r
    flat_idx <- flat_idx[keep]
    r <- r[keep]
  }
  ord <- order(r, decreasing = !antonym)
  pairs <- pairing_pair_matrix(flat_idx[ord], ncol(cor_mat))
  item_i <- pairs[, 1L]
  item_j <- pairs[, 2L]
  nm <- colnames(responses)
  data.frame(
    item_i = item_i,
    item_j = item_j,
    name_i = if (is.null(nm)) rep(NA_character_, length(item_i)) else nm[item_i],
    name_j = if (is.null(nm)) rep(NA_character_, length(item_j)) else nm[item_j],
    r = r[ord],
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

# Strongest in-tail inter-item correlation over the candidate pool: max for synonyms, min
# (most negative) for antonyms; NA when no pair has a defined correlation.
strongest_pairing_cor <- function(cor_mat, antonym) {
  r <- cor_mat[pairing_candidates(cor_mat)]
  if (length(r) == 0L) {
    return(NA_real_)
  }
  if (antonym) min(r) else max(r)
}

# Guidance message when the strictest threshold tested still finds no pairs.
inform_no_pairs <- function(strictest, strongest, antonym) {
  noun <- if (antonym) "antonyms" else "synonyms"
  strongest_disp <- round(strongest, 3)
  cier_inform(
    "cier_message_no_pairs",
    c("No {noun} clear {.arg critical_r} = {strictest} \\
       (strongest inter-item r = {strongest_disp}).",
      "i" = "Lower {.arg critical_r} to surface pairs and score more respondents."),
    data = list(critical_r = strictest, strongest_r = strongest)
  )
}

# Typed warning when a pairing index discovers no qualifying pairs, naming the cause
# (critical_r too strict for this inventory) and the remedy. Returns the short cause
# phrase, which is what the score record carries as the abstention reason -- the warning
# and the recorded reason are then one derivation. `strongest` is passed in rather than
# re-derived, so the number the warning quotes and the one the record carries are the same
# number and not merely the same formula.
warn_no_pairs <- function(pairing, critical_r, strongest,
                          call = rlang::caller_env()) {
  antonym <- identical(pairing, "ant")
  noun <- if (antonym) "antonym" else "synonym"
  strongest_disp <- round(strongest, 3)
  # Tail-aware sweep hint: the antonym index sweeps the negative tail. Branched because cli
  # does not re-process inline markup inside an interpolated value.
  hint <- if (antonym) {
    "Strongest in-tail inter-item r = {strongest_disp}. Lower {.arg critical_r}, \\
     or sweep candidate thresholds with \\
     {.code cier_psychsyn_critval(antonym = TRUE)}."
  } else {
    "Strongest in-tail inter-item r = {strongest_disp}. Lower {.arg critical_r}, \\
     or sweep candidate thresholds with {.fun cier_psychsyn_critval}."
  }
  reason <- paste("no", noun, "pairs clear critical_r")
  cier_warn(
    c("cier_warning_no_pairs", "cier_warning_insufficient_items"),
    c("No {noun} pairs clear {.arg critical_r} = {critical_r}; every \\
       respondent abstains.",
      "i" = hint),
    # `antonym` in the payload lets a caller phrase the noun and the sweep hint from the
    # condition itself, without re-deriving the pairing.
    data = list(reason = reason, critical_r = critical_r, strongest_r = strongest,
                antonym = antonym, n_used = 0L),
    call = call
  )
  reason
}

# ---- Clean-reference pairing ------------------------------------------------

# Resolve the opt-in `reference` of cier_psychsyn() / cier_psychant() into the p x p
# inter-item correlation matrix that DISCOVERS the pairs, decoupling discovery from
# per-respondent scoring (which always uses the full `responses`). A clean reference
# restores the pairs on a heavily contaminated sample where whole-sample correlations
# shrink. `reference`:
#   * NULL (default) -> pairing_cor(responses), the self-pairing path.
#   * atomic, no `dim` (logical mask length n, or integer row indices in 1:n) -> subset
#     of the analysis rows.
#   * has `dim` (matrix / data.frame) -> external clean sample (m x p), checked to match
#     the item count.
# Either path needs >= 3 rows. Pairs are estimated on the raw responses (no reverse-keying).
resolve_pairing_cor <- function(responses, reference,
                                call = rlang::caller_env()) {
  if (is.null(reference)) {
    return(pairing_cor(responses))
  }
  ref_resp <- if (is.atomic(reference) && is.null(dim(reference))) {
    mask <- resolve_reference_mask(reference, nrow(responses), call)
    responses[mask, , drop = FALSE]
  } else {
    # An external clean sample. `arg = "reference"` so a malformed sample blames the
    # reference, not `responses`.
    ext <- check_responses(reference, arg = "reference", call = call)
    if (ncol(ext) != ncol(responses)) {
      cier_abort(
        "cier_error_input",
        c("{.arg reference} sample must measure the same items as \\
           {.arg responses}.",
          "x" = "It has {ncol(ext)} item{?s}; {.arg responses} has \\
                 {ncol(responses)}."),
        data = list(arg = "reference", observed = ncol(ext)), call = call
      )
    }
    align_reference_columns(ext, responses, call)
  }
  if (nrow(ref_resp) < 3L) {
    cier_abort(
      "cier_error_input",
      c("{.arg reference} must provide at least 3 rows to estimate item pairs.",
        "x" = "It provides {nrow(ref_resp)} row{?s}."),
      data = list(arg = "reference", observed = nrow(ref_resp)), call = call
    )
  }
  pairing_cor(ref_resp)
}

# Align an external reference sample to the analysis column order. Pairs are discovered
# positionally, so a different column order would silently pair the wrong columns. With
# unique names on both, items must match as a set and are reordered (name-set mismatch is
# a typed error); otherwise alignment is positional.
align_reference_columns <- function(ext, responses, call) {
  rn <- colnames(responses)
  en <- colnames(ext)
  by_name <- !is.null(rn) && !is.null(en) &&
    !anyDuplicated(rn) && !anyDuplicated(en)
  if (!by_name) {
    return(ext)
  }
  if (!setequal(rn, en)) {
    cier_abort(
      "cier_error_input",
      c("{.arg reference} sample must measure the same items as {.arg responses}.",
        "x" = "Its column names name different items than {.arg responses}.",
        "i" = "A same-items sample in a different column order is aligned by \\
               name; here the item sets differ."),
      data = list(arg = "reference"), call = call
    )
  }
  ext[, match(rn, en), drop = FALSE]
}

# Turn a subset-selector `reference` into a logical mask over the analysis rows: accepts a
# logical mask (length n, no NA, >= 1 TRUE) or integer row indices in 1:n; any other
# atomic vector is a typed input error.
resolve_reference_mask <- function(reference, n, call) {
  if (is.logical(reference)) {
    if (length(reference) != n || anyNA(reference) || !any(reference)) {
      cier_abort(
        "cier_error_input",
        c("{.arg reference} as a logical mask must have length {n}, no \\
           {.val NA}, and select at least one row.",
          "x" = "Got a logical of length {length(reference)} selecting \\
                 {sum(reference, na.rm = TRUE)} row{?s}."),
        data = list(arg = "reference"), call = call
      )
    }
    return(reference)
  }
  ok_idx <- is.numeric(reference) &&
    checkmate::test_integerish(reference, lower = 1L, upper = n,
                               any.missing = FALSE, min.len = 1L)
  if (ok_idx) {
    mask <- logical(n)
    mask[as.integer(reference)] <- TRUE
    return(mask)
  }
  cier_abort(
    "cier_error_input",
    c("{.arg reference} must be {.code NULL}, a logical mask of length {n}, \\
       integer row indices in 1:{n}, or a clean reference sample (a matrix or \\
       data.frame measuring the same items).",
      "x" = "Got {.obj_type_friendly {reference}}."),
    data = list(arg = "reference"), call = call
  )
}

# ---- which pair rule this call used -----------------------------------------

# `top_pairs`: NULL (the published absolute rule), "matched" (the matched pair count), or
# a single positive whole number of pairs, returned coerced to integer. A mistyped string
# must be an error rather than a silent fall-back to the default, because the two rules
# answer different questions and only one of them can decline.
resolve_top_pairs <- function(top_pairs, call = rlang::caller_env()) {
  if (is.null(top_pairs) || identical(top_pairs, "matched")) {
    return(top_pairs)
  }
  if (!isTRUE(checkmate::check_count(top_pairs, positive = TRUE))) {
    cier_abort(
      "cier_error_input",
      c("{.arg top_pairs} must be {.code NULL}, {.val matched}, or a single whole \\
         number of pairs (>= 1).",
        "i" = "{.code NULL} keeps every pair clearing {.arg critical_r} -- the \\
               published rule, and the only one that can decline."),
      data = list(arg = "top_pairs", observed = top_pairs), call = call
    )
  }
  as.integer(top_pairs)
}

# The pair set this call scores over, and WHICH RULE PRODUCED IT -- recorded rather than
# assumed, because the same score means a different thing under each.
resolve_pair_set <- function(cor_mat, critical_r, pairing, top_pairs) {
  n_candidate <- length(pairing_candidates(cor_mat))
  if (is.null(top_pairs)) {
    # `responses = NULL`: with the correlation matrix in hand find_item_pairs() reads no
    # responses at all, and passing them would suggest discovery still looks at them.
    return(list(pairs = find_item_pairs(NULL, critical_r, pairing, cor_mat = cor_mat),
                rule = "absolute", n_candidate = n_candidate))
  }
  m <- if (identical(top_pairs, "matched")) {
    matched_pair_count(n_candidate)
  } else {
    min(top_pairs, n_candidate)
  }
  list(pairs = top_item_pairs(m, pairing, cor_mat), rule = "relative",
       n_candidate = n_candidate)
}

#' List the synonym (or antonym) item pairs and their inter-item correlations
#'
#' Surfaces the whole-sample inter-item correlations that [cier_psychsyn] (and the
#' antonyms index) use to discover item pairs, so you can see which pairs qualify at a
#' candidate `critical_r` -- or the full distribution -- and choose a threshold. On broad
#' inventories the strongest correlations can fall below the default `0.60`, leaving no
#' synonym pairs; this makes that visible.
#'
#' @details
#' Pairs are the lower triangle of the whole-sample correlation matrix, each appearing once
#' with the larger item index first (`item_i > item_j`). The result is exactly the pairs
#' [cier_psychsyn] discovers from the whole sample at that threshold. No `reference`
#' argument, so to inspect a `cier_psychsyn(reference = ...)` run pass that subset/sample
#' as `responses`. A constant (zero-variance) item is omitted; a threshold no pair clears
#' returns a zero-row frame, which is the answer rather than a failure.
#'
#' `critical_r = NULL` lists **every** pair, which is one row per item pair: 1,225 rows on
#' a 50-item inventory and 104,653 on a 458-item battery. Useful for plotting the
#' distribution, not for reading. It is also how you see the relative rule's selection:
#' the table is sorted strongest-first, so its first *m* rows are exactly the pairs
#' [cier_psychsyn]'s `top_pairs = m` scores over.
#'
#' @param responses Numeric matrix (or data.frame / tibble coerced internally),
#'   one row per respondent, one column per item.
#' @param critical_r A single number in `(0, 1)`: keep only pairs whose inter-item
#'   correlation clears that magnitude. Defaults to `0.60`, the published threshold
#'   [cier_psychsyn] uses. `NULL` lists every pair -- see above for how many that is.
#' @param antonym Single logical. `FALSE` (default) lists positive synonym pairs
#'   descending by correlation; `TRUE` lists negative antonym pairs ascending (most
#'   negative first).
#'
#' @return A data frame, one row per pair: `item_i`, `item_j` (integer column
#'   indices, `item_i > item_j`), `name_i`, `name_j` (item names, or `NA` when
#'   `responses` has no column names), and `r` (signed inter-item correlation).
#'
#' @references
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437–455. \doi{10.1037/a0028085}
#'
#' @seealso [cier_psychsyn_critval()] for the coverage sweep, [cier_psychsyn] for the
#'   index.
#' @family pairing diagnostics
#' @export
#' @examples
#' # BFI correlations fall below 0.60, so list pairs qualifying at a lower threshold:
#' head(cier_synonym_pairs(bfi_careless[, 1:44], critical_r = 0.5))
cier_synonym_pairs <- function(responses, critical_r = 0.60, antonym = FALSE) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  check_flag(antonym, "antonym", call = call)
  if (!is.null(critical_r)) {
    check_open_unit(critical_r, "critical_r", call = call)
  }
  build_pair_table(responses, critical_r, antonym)
}

#' Sweep `critical_r` to weigh synonym pairs against respondent coverage
#'
#' Evaluates a grid of candidate `critical_r` values, reporting for each how many synonym
#' (or antonym) item pairs qualify and how many respondents become scorable by
#' [cier_psychsyn]. Lowering `critical_r` admits more pairs, usually scoring more
#' respondents at the cost of weaker pairs -- this table makes that trade legible.
#'
#' @details
#' `critical_r` is a property of the inventory, not a calibrated cutoff: it sets which item
#' pairs count as near-synonyms. The sweep reuses the production pairing and scoring on the
#' whole sample, so coverage is exactly what the index produces under its default
#' `reference = NULL`. No `reference` argument; to weigh coverage for a
#' `cier_psychsyn(reference = ...)` run, pass that subset/sample as `responses`.
#' `n_pairs` and `strongest_r` are the two diagnostics [cier_psychsyn] reports beside every
#' score, here at every rung. `strongest_r` is the strongest in-tail inter-item correlation
#' (most positive for synonyms, most negative for antonyms) and is constant across the
#' grid, because it is a property of the inventory rather than of the threshold -- so it
#' gives the lowest threshold that can find any pair. When even the strictest grid value
#' finds no pairs, a typed message (`cier_message_no_pairs`) points you to lower
#' `critical_r`.
#'
#' **Use this to choose a threshold in advance, not to find one that works.** The `0.60`,
#' `0.50` and `0.40` rungs are the sensitivity ladder described in [cier_psychsyn]: read
#' what each buys, decide, and re-score there. Taking whichever rung first yields pairs is
#' a search, and it turns a refusal into a number without saying so.
#'
#' @param responses Numeric matrix (or data.frame / tibble coerced internally),
#'   one row per respondent, one column per item.
#' @param critical_r Numeric vector of candidate thresholds, each in `(0, 1)`.
#'   Defaults to a grid from `0.70` down to `0.30`.
#' @param antonym Single logical. `FALSE` (default) sweeps the synonym (positive)
#'   tail; `TRUE` sweeps the antonym (negative) tail.
#' @param min_pairs The observed-pair floor a respondent must clear to be counted as
#'   scored, as in [cier_psychsyn]. Default `3`. **Set it to whatever you will score
#'   with**: coverage is the quantity this table exists to report, and reading it at a
#'   different floor from the one you screen at answers a question you did not ask.
#'
#' @return A data frame, one row per `critical_r`: `critical_r`, `n_pairs`,
#'   `n_scored`, `n_abstain`, `abstention_rate` (share of respondents with no usable
#'   score, rounded to 3 dp), and `strongest_r` (strongest in-tail inter-item
#'   correlation, rounded to 3 dp; constant across rows, signed -- most positive for
#'   synonyms, most negative for antonyms).
#'
#' @references
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437–455. \doi{10.1037/a0028085}
#'
#' @seealso [cier_synonym_pairs()] to list the pairs themselves, [cier_psychsyn] for
#'   the index.
#' @family pairing diagnostics
#' @export
#' @examples
#' # On the BFI the default 0.60 finds no pairs; the sweep shows where coverage appears:
#' cier_psychsyn_critval(bfi_careless[, 1:44])
cier_psychsyn_critval <- function(responses,
                                  critical_r = c(0.70, 0.65, 0.60, 0.55, 0.50,
                                                 0.45, 0.40, 0.35, 0.30),
                                  antonym = FALSE, min_pairs = 3L) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  check_flag(antonym, "antonym", call = call)
  check_count(min_pairs, "min_pairs", min = 3L, call = call)
  check_critical_r_grid(critical_r, call = call)
  pairing <- if (antonym) "ant" else "syn"
  n <- nrow(responses)
  # One p x p pairing correlation serves the whole sweep; the grid only moves the
  # threshold filter over it.
  cor_mat <- pairing_cor(responses)
  strongest <- strongest_pairing_cor(cor_mat, antonym)
  # Discover each threshold's pairs once, reused for the count and the scoring pass.
  pairs_by_cr <- lapply(critical_r, function(cr) {
    find_item_pairs(responses, cr, pairing, cor_mat = cor_mat)
  })
  n_pairs <- vapply(pairs_by_cr, nrow, integer(1L))
  n_scored <- vapply(seq_along(critical_r),
                     function(i) {
                       sum(!is.na(kernel_psychsyn(responses, critical_r[[i]],
                                                  pairing,
                                                  pairs = pairs_by_cr[[i]],
                                                  min_pairs = min_pairs)$value))
                     },
                     integer(1L))
  out <- data.frame(
    critical_r = critical_r,
    n_pairs = n_pairs,
    n_scored = n_scored,
    n_abstain = n - n_scored,
    abstention_rate = round((n - n_scored) / n, 3),
    strongest_r = round(strongest, 3),
    row.names = NULL
  )
  if (n_pairs[[which.max(critical_r)]] == 0L) {
    inform_no_pairs(max(critical_r), strongest, antonym)
  }
  out
}
