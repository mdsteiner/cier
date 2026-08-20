# cier_prepare(): the prepared-data object, its wrapper, and its print / summary methods.
# The builders are in R/prepare-data.R (the data half) and R/prepare-design.R (the
# feasibility half).
#
# The object answers one question -- "what can this data support?" -- before any index is
# run, and it answers it from the same two places the rest of the package decides it from:
# design_index_cause() for what can be scored (which the scoring verb reads back through
# design_skip_reason), and R/eligibility.R's predicates for what can be cut. Nothing here
# is a second opinion on either.

new_cier_data <- function(parts, indices, cells, budgets) {
  structure(c(parts, list(indices = indices, cells = cells, budgets = budgets)),
            class = "cier_data")
}

# The scores a caller handed in, normalised to a list keyed the way the eligibility units
# are keyed. An empty list is an answer -- nothing to decide the cells with -- rather than
# a malformed argument, so a caller who scored nothing gets a report instead of an error.
design_check_scores <- function(scores, n, call) {
  if (is.null(scores)) {
    return(list())
  }
  if (inherits(scores, "cier_scores")) {
    return(design_scores_from_record(scores, n, call))
  }
  if (!is.list(scores)) {
    cier_abort(
      "cier_error_input",
      c("{.arg scores} must be a named list of per-index score vectors.",
        "i" = "One numeric vector per method id, one value per respondent."),
      data = list(arg = "scores"), call = call
    )
  }
  if (length(scores) == 0L) {
    return(list())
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

# A whole score record handed back, which is the only way to decide the SCALE-level cells:
# a bare named list is keyed by method id and so can only speak for the survey unit. The
# record's own column names are already the keys the units are looked up under, so a
# scale's scores cannot land against another scale's cell.
design_scores_from_record <- function(scores, n, call) {
  if (nrow(scores$value) != n) {
    cier_abort(
      "cier_error_input",
      c("{.arg scores} describes a different sample.",
        "x" = "{nrow(scores$value)} respondent{?s} scored, {n} being prepared.",
        "i" = "Score the data you are preparing, or prepare the data you scored."),
      data = list(arg = "scores", observed = nrow(scores$value), expected = n),
      call = call
    )
  }
  # Checked on the same footing as the named-list form. A record whose method ids this
  # build does not know would key nothing, so every rule would report `not_evaluated` and
  # the object would say nothing had been scored -- a silent no-op where the caller
  # supplied the scores and is entitled to an error naming what did not match.
  reject_unknown_keys(unique(scores$methods$method), cier_method_specs()$method,
                      "scores", "method id", call = call)
  stats::setNames(
    lapply(seq_len(ncol(scores$value)), function(i) scores$value[, i]),
    scores$methods$column
  )
}

#' Prepare survey responses for scoring
#'
#' @description
#' Reads a response matrix and its item metadata once and reports what the data can carry,
#' before any index is computed: which indices are scoreable at all, which cutoff rules
#' could cut their scores, and which review budgets your sample size can resolve. It also
#' does the shared work every index would otherwise repeat -- reverse-scoring the keyed
#' items, mapping the item scales, resolving the administration order -- so each index reads
#' the matrix it needs rather than building it again.
#'
#' Nothing in this object reports a probability of carelessness and nothing in it detects
#' anything. It says what your data can support, and stops.
#'
#' @details
#' Everything reported is either a property of the data -- how many respondents and items,
#' how many response options, how the items are keyed, what is missing -- or a rule applied
#' to one, so `cier_prepare()` is cheap and is meant to be the first thing you run. It
#' works on a bare matrix with no `items` frame at all, which is where most people start:
#' the four indices that read item metadata are reported as not computable, and everything
#' else is answered in full.
#'
#' **The matrices.** `$raw` is the responses as given; `$keyed` is the same matrix with
#' every reverse-keyed item reflected onto the trait direction, `(min + max) - x`.
#' `$order` is what is known about the sequence each respondent was shown, and `$scales`
#' maps each item scale to its columns. Which matrix an index reads is a property of the index
#' and not a choice you make -- the two are different statistics, so the same row gets a
#' different verdict from each. The sequence indices ([cier_longstring],
#' [cier_autocorrelation], [cier_lazr]) score `$raw`, and must score it in presentation
#' order: key reversal destroys the straightlining signature they look for, and stored
#' column order is not presented order wherever presentation was randomised. `$keyed` is
#' the matrix the indices that reverse-score work on -- [cier_even_odd],
#' [cier_personal_reliability], [cier_gnormed] and [cier_ht] -- reflected through the same
#' step each of them applies, so what you can inspect here is what they score.
#' [cier_person_total] scores `$raw`, and that is a
#' citation-following decision rather than an oversight: the raw-input and keyed-input
#' versions are different statistics, and it is the raw one that reproduces the published
#' results this package is checked against (Curran, 2016; Goldammer et al., 2024;
#' Brühlmann et al., 2020).
#'
#' `$keyed` is `NULL`, with the reason on `$design$keyed_reason`, when the keying is not
#' knowable: no `items`, a frame that cannot be read, an item whose polarity you declared
#' unknown (`reverse_keyed = NA`), a reverse-keyed item with no usable `max`, or a response
#' outside its declared range. An undeclared polarity is a design property, so the four
#' indices that key are reported as not computable with `keying_unknown` as the cause and
#' [cier_score()] abstains for them; the rest are mistakes to correct, and the index that
#' needs the keying raises its own error when it runs.
#'
#' **Prepare the responses as collected, and never impute first.** Filling in a missing
#' response manufactures or erases the very patterns every index here reads: mean or median
#' substitution writes a straight line, hot-deck writes somebody else's pattern, and a model
#' imputation writes the maximally consistent respondent -- so a careless row can be imputed
#' into a careful-looking one, and a careful row with a few gaps into a flagged one. Screen
#' first, decide, then impute whatever survives. `NA` is a first-class input here: an index
#' that cannot be computed for a respondent abstains for them and says why.
#'
#' **The fingerprint is a guard.** `$fingerprint` identifies the responses, the items frame
#' *and* the administration order this object was prepared from. Everything else in it is
#' derived from those three, so editing `$raw`, `$items` or `$order`, or using the object
#' against a data set that has moved on, makes every derived part stale. cier verifies the
#' fingerprint wherever a prepared object is used, so that is a typed error
#' (`cier_error_stale_data`) naming the input that moved, and never a silently wrong answer.
#'
#' **`$design`: the design's properties.** A flat list. Beyond `n` and `k` it carries
#' `lattice` (the declared number of response options, distinct across items) and
#' `mixed_lattice`, `n_scales`, the reverse-keying counts, the `order_` and `layout_`
#' fields below, the missing-data counts, and `min_share` -- the smallest review budget this
#' many respondents can cut. A field is `NA` where `items` did not declare it: an undeclared
#' response lattice is one whose homogeneity is unknown, not one known to be homogeneous.
#'
#' **`mixed_lattice`: a battery with more than one response format.** Real instruments mix
#' them -- a 5-point personality block beside a 9-point affect block -- and what that does
#' depends entirely on the index, so `$indices$lattice` says which of four things happens:
#'
#' - `"none"` -- nothing: the score does not change with a per-item change of range.
#'   [cier_mahalanobis], whose metric absorbs one, and the timing and attention indices,
#'   which never read the response lattice.
#' - `"weighted"` -- the score pools raw response values across items, so an item with
#'   more options contributes larger deviations and carries more weight. [cier_irv], the
#'   consistency family, [cier_ht] and [cier_autocorrelation].
#' - `"alphabet"` -- response codes are read as symbols from one pooled alphabet, so the
#'   same code on a 5-point and a 9-point item is the same symbol -- different positions
#'   on the two scales. [cier_longstring] and [cier_lazr].
#' - `"refuses"` -- the index needs one category count and cannot be scored on a mixed
#'   battery at all. [cier_gnormed].
#'
#' [cier_irv] is the case to know, because the damage runs the wrong way. On a battery
#' mixing 5- and 9-point items the wide items carry roughly twice the per-item standard
#' deviation, but worse, the respondent's own mean sits *between* the two blocks, so the
#' format gap enters every score as variability. A respondent choosing the same relative
#' *position* on every item scores an IRV of 0 on a homogeneous battery -- the 2.2nd
#' percentile, well inside a 5% lower-tail budget -- and 1.52 on the mixed one, the 14.8th
#' percentile and outside it. The straightliner the index exists to catch is the one it
#' stops catching. Score each same-format block in its own call.
#'
#' **Administration order, and the three states it can be in.** Three indices read the
#' response columns as a sequence ([cier_longstring] counts runs of adjacent answers,
#' [cier_autocorrelation] and [cier_lazr] read consecutive ones), so their scores
#' depend on which order that is. `$design$order_mode` says which of three you are in:
#'
#' - `"recorded"` -- the positions are known, either from an integer `order` column on
#'   `items` or from `order` itself. The report says whether the columns are in that order,
#'   which is the case worth catching.
#' - `"fixed"` -- nothing recorded, so the stored column order is taken to be the
#'   administered one. That is a promise you make by the order you pass the columns in;
#'   cier cannot verify it.
#' - `"lost"` -- presentation was randomised and never exported. You have to declare this
#'   (`order = "lost"`): a response matrix carries no trace of a randomiser, so nothing
#'   distinguishes it from `"fixed"` except being told. The three sequence indices then
#'   have no sequence to read, so the report withdraws them with `order_lost` as the cause
#'   and leads with it.
#'
#' **A recorded order is per respondent, because presentation usually is.** `$order$position`
#' holds the **on-screen position of each item** -- entry `[i, j]` is where respondent `i`
#' saw column `j`, not which item they saw at position `j`. It is `NULL` for a fixed
#' identity order, a length-`k` integer vector for one order the whole sample shared, and an
#' `n` x `k` integer matrix for an order drawn per person. Within a row the recorded entries
#' must be distinct whole numbers, but they need **not** be a permutation of `1:k`: a cell
#' may be `NA` where a position was not recorded, whole columns may carry no position at
#' all, and a position may exceed `k` where an item was administered and its responses were
#' never exported. `$order$coverage` reports what was recorded and `$order$provenance` how it
#' arrived. `print()` decodes one respondent's row back into the sequence cier believes they
#' saw, which is the only way to catch a transposed export -- a mask and its inverse are both
#' permutations and are indistinguishable as data.
#'
#' Two `NA`s in a mask mean different things and are resolved differently. An **unrecorded
#' position** is a missing input, so the three sequence indices abstain for that respondent
#' -- and only those three: nothing else reads the order, so a missing position is missing
#' *order*, not missing *data*. A **slot no scored column claims** is fully known, and the
#' registered rule is that it **breaks the run**: an answer nobody exported cannot be
#' asserted to have continued one, so the index can under-flag and never over-flag.
#'
#' **The realised layout, as two numbers rather than a label.** `$design$layout_interleaving`
#' is the mean over respondents of `(runs - K) / (J - K)`, `runs` being the contiguous scale
#' runs in that respondent's presented order. It is exactly 0 when the `K` scales were
#' presented as `K` blocks, and a fixed rotation scores *above* randomising, so any ordered
#' label would rank the two the wrong way round. Its two reference points are computed for
#' your own scale lengths rather than quoted: `$design$layout_randomised` is what a random
#' presentation expects and `$design$layout_maximum` the most any layout of these scales
#' attains, which is below 1 wherever one scale holds more than half the items. Where the
#' recorded positions show the scales confined to separate blocks the randomisation point is
#' taken within them (`$design$layout_blocks`), since scales in different blocks can never be
#' adjacent; on a fixed order it is the unconstrained value, and reads as a counterfactual
#' rather than as a null your data failed.
#'
#' The figure is computed over the `scale` column of your `items`, so it describes an order
#' **and a grouping** together: twelve items in one fixed order score 0.000 grouped into four
#' consecutive three-item scales and 1.000 grouped into four scales that take every fourth
#' item -- same order, same scale count, same scale lengths. The printed line carries the
#' scale count and both reference points recomputed for it, so it reads correctly where it
#' stands -- but it does not record which items sit in which scale, so quote the figure with
#' its grouping and do not compare it across designs that group differently.
#'
#' `$design$layout_e_share` is `E[e_s]`, the share of each scale a careless span is expected
#' to corrupt under an onset uniform over each respondent's positions up to their last scored
#' one; the assumption it is exact under is on `$design$layout_onset`. The two statistics are
#' not monotone in each other. Both are `NA` with the reason on `$design$layout_reason` where
#' the order was lost. Where coverage is partial they part company: interleaving is taken on
#' the covered sub-block and labelled with it, being a shape statistic of that block, while
#' `E[e_s]` is **withheld** with its own reason on `$design$layout_e_share_reason`, because
#' its denominator is the last scored position and the columns recording none put that out of
#' reach.
#'
#' **`$indices`: computable or not, with a reason.** One row per index. `computable` is
#' `FALSE` for six kinds of obstacle, told apart by `cause`, because they are fixed
#' differently:
#'
#' - `"payload"` -- data the index needs was not supplied (`items`, `seconds`,
#'   `page_seconds`). Supply it and the index runs.
#' - `"backend_limit"` -- a battery mixing response-category counts, which withdraws the
#'   five indices that pool raw values across items ([cier_irv], [cier_even_odd],
#'   [cier_personal_reliability], [cier_person_total] and [cier_gnormed]). Score each
#'   same-format block on its own, or per scale where your scales are each of one format.
#' - `"order_lost"` -- a sequence index on a battery whose presentation order was lost.
#'   Nothing fixes this after the fact; it is a property of how the survey was run.
#' - `"single_scale"` -- an instrument that administers one undifferentiated pool, which
#'   the split-half pair cannot correlate across. A design property, not a mistake.
#' - `"keying_unknown"` -- an `NA` in `items$reverse_keyed`, which declares that item's
#'   polarity unknown. It withdraws the four indices that reflect reverse-keyed items
#'   ([cier_even_odd], [cier_personal_reliability], [cier_gnormed] and [cier_ht]). Also a
#'   design property: an archived instrument may ship without an authoritative key, and
#'   declaring it `FALSE` instead would assert a key nobody has.
#' - `"metadata"` -- an `items` frame that cannot serve this index (wrong number of rows,
#'   no readable `scale` column for the split-half pair). A malformed metadata frame is a
#'   mistake to correct rather than an index to leave out, so the index raises its own
#'   typed error when it runs. This is where you find out first.
#'
#' The first five abstain with their reason and the rest of the panel is still scored; the
#' last is the one that raises. `backend_limit` and `keying_unknown` are properties of the
#' instrument rather than of an item block, so `$cells` still carries the per-scale cells
#' of an index whose scales are individually free of them.
#'
#' `note` carries what is worth knowing about an index that *is* computable -- its
#' mixed-lattice exposure, or a two-scale design whose consistency correlation can only be
#' -1 or 1. `n_scored`, `n_distinct`, `n_upper` and `mad` are the evidence behind the
#' structural rules below and are `NA` until scores exist.
#'
#' **`$cells`: which cutoff rule could cut which index, on which scoring unit.** One row
#' per (index, scale, selector) that exists for this design -- a rule defined for the other
#' tail, or bound to another index, is not a cell. `scale` is `NA` on the whole-instrument
#' unit and carries a label on the per-scale ones, which exist for the indices
#' [cier_score()] can take `by = "scale"`. That is not bookkeeping: R-DIM is a property of
#' *n* and the unit's **own** item count, so a survey verdict inherited by a scale would
#' refuse every [cier_mahalanobis] cell on a design where most of them are fine -- a
#' 100-item survey at *n* = 121 wants *n* >= 500 where each of its five-item facets wants
#' 25. R-SUPPORT and R-SCALE likewise read the unit's own score vector.
#'
#' `eligible` is three-valued:
#'
#' - `TRUE` -- every structural rule the cell carries was checked and holds.
#' - `FALSE` -- one failed; `status` and `rule` name it. Before anything is scored the only
#'   rule that can fail is R-DIM, which is why an under-powered [cier_mahalanobis]
#'   design shows up here first.
#' - `NA` -- **undecided**, because a rule could not be evaluated yet. Two of the four
#'   structural rules read the *scores*: R-SUPPORT asks whether the score's support is fine
#'   enough for a rule that reads the shape of a distribution, and R-SCALE whether a robust
#'   scale exists to build a fence in. Neither has anything to read before the indices run.
#'
#' To decide them, score once and hand the values back through `scores`. This is where the
#' longest string earns its reputation -- on the bundled `bfi_careless` data it takes 25
#' distinct values, so the three shape rules can cut it, but over the first 120
#' respondents only 15, and every one of them declines while `"conformal"` and a `share`
#' percentile cut it unchanged.
#'
#' `"conformal"` stays undecided either way: its rule (R-CALIB) asks whether your
#' *calibration sample* can attain the level you ask of it, and that sample lives on the
#' [cier_cutoff()] spec rather than in the data.
#'
#' **`$budgets`: which review budgets resolve.** An empirical percentile at `share` needs
#' `ceiling(1 / share)` finite scores, so `share = 0.01` needs 100 of them. The table
#' answers that for the conventional budgets and `$design$min_share` answers it in
#' general. It counts *respondents* where the cutoff counts *finite scores*, so an index
#' that abstains for anybody has fewer -- read it as an upper bound.
#'
#' @param responses Numeric matrix (or data.frame / tibble coerced internally), one row
#'   per respondent and one column per item; `NA` marks a missing response.
#' @param items Optional item metadata, one row per item aligned to the columns of
#'   `responses`: `scale` (the label of the item's scale), `reverse_keyed` (logical),
#'   `max` (the largest response option), optional `min` (the smallest, default `1`) and
#'   optional `order` (the item's position in administration). `NULL` (default) still
#'   reports on every index -- the four that read item metadata are simply reported as not
#'   computable, with that as the reason. A frame that cannot be read at all (not a
#'   data.frame, or the wrong number of rows) is reported rather than raised, so the rest
#'   of the report still runs; the index validators still raise on it when they run.
#' @param order What is known about the order the items were administered in. `NULL`
#'   (default) reads it off `items`: an integer `order` column is the recorded order, and
#'   its absence means the stored column order is the administered one. `"fixed"` says that
#'   in so many words. `"lost"` says presentation was randomised and never exported, which
#'   only you can know and which withdraws the three sequence indices (see *Details*).
#'   An integer vector gives one order the whole sample shared, one position per item; an
#'   `n` x `k` integer matrix gives one order per respondent, `[i, j]` being where
#'   respondent `i` saw column `j`. A named vector or matrix is matched to the response
#'   columns by name and padded, so an export covering only some items needs no filling in.
#'   Any of these -- and the `order` column on `items` -- may declare the administered
#'   sequence length as an `admin_length` attribute. Declare it whenever slots after your
#'   last recorded position were administered: without it the length is inferred from the
#'   largest position recorded, which is a lower bound rather than the length.
#'   A data frame of positions -- one column per item, as a platform exports them -- is
#'   read as the positions it holds.
#'   A list either carries `position` (with an optional `length`, the same declaration) or
#'   builds an order from `rule`: `"columns"`, `"blocked"`, `"rotate"` or
#'   `"permute"`, with an optional `blocks` grouping permuted inside and an optional `seed`.
#'   `per = "sample"` or `"respondent"` says whether the sample shares one draw or each
#'   respondent gets their own, and only `"permute"` draws -- asking the deterministic rules
#'   for a per-respondent layout is a typed error rather than one layout for everybody.
#'   Declaring anything alongside an `order` column is a contradiction, and a typed error.
#' @param scores Optional scores, which decide the cells the structural rules read the
#'   scores for (see *Details*). Either a `cier_scores` from [cier_score()] -- which is
#'   what decides the per-scale cells, since its columns already name their unit -- or a
#'   named list of numeric vectors keyed by method id, one value per respondent, which can
#'   only speak for the whole-instrument unit. `NULL` (default) leaves those cells
#'   undecided.
#' @param seconds,page_seconds,items_per_page Optional payloads for the timing indices.
#'   Supplying one makes its index computable in the report; each is validated as its index
#'   validates it, and each must carry one row per respondent in the row order of
#'   `responses`. A page is a contiguous block of columns, so `items_per_page` alongside a
#'   per-respondent `order` is a typed error rather than a partition nobody was shown.
#'
#' @return A `cier_data`: a list with `raw` (the responses, coerced to a numeric matrix),
#'   `keyed` (the same matrix reverse-scored, or `NULL`), `items` (the metadata as
#'   supplied), `scales` (column indices per item scale, or `NULL`), `order` (what is known
#'   about the administration order), `fingerprint` (what
#'   identifies these inputs), `design` (the design's properties), `indices`
#'   (`data.frame(index, computable, cause, reason, order_sensitive, lattice, note,
#'   n_scored, n_distinct, n_upper, mad)`), `cells`
#'   (`data.frame(index, scale, selector, eligible, status, rule)`) and `budgets`
#'   (`data.frame(share, n_required, resolvable)`). `print()` reads it in prose.
#'
#' @references
#' Brühlmann, F., Petralito, S., Aeschbach, L. F., & Opwis, K. (2020). The quality of data
#' collected online: An investigation of careless responding in a crowdsourced sample.
#' *Methods in Psychology*, 2, 100022. \doi{10.1016/j.metip.2020.100022}
#'
#' Curran, P. G. (2016). Methods for the detection of carelessly invalid responses in
#' survey data. *Journal of Experimental Social Psychology*, 66, 4-19.
#' \doi{10.1016/j.jesp.2015.07.006}
#'
#' Goldammer, P., Stöckli, P. L., Escher, Y. A., Annen, H., Jonas, K., & Antonakis, J.
#' (2024). Careless responding detection revisited: Accuracy of direct and indirect
#' measures. *Behavior Research Methods*, 56, 8422-8449.
#'
#' @seealso [cier_cutoff()] for the rules `$cells` reports on, and
#'   [cier_find_cutoff()], which resolves them once the scores exist
#' @family orchestration
#' @export
#' @examples
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' cier_prepare(bfi_careless[, 1:44], items)
#'
#' # A bare matrix is the usual starting point, and the report says what it costs.
#' cier_prepare(bfi_careless[, 1:44])
#'
#' # The cells the structural rules read the scores for are undecided above. Score once
#' # and hand the values back to decide them -- on these data the longest string clears
#' # the support rule and the same index over the first 120 respondents does not.
#' ls_of <- function(rows) {
#'   list(cier_longstring = cier_score(bfi_careless[rows, 1:44],
#'                                     methods = "cier_longstring")$value[, 1L])
#' }
#' prepared <- cier_prepare(bfi_careless[, 1:44], items, scores = ls_of(1:394))
#' subset(prepared$cells, index == "cier_longstring" & !eligible)  # none: all 394 cut it
#'
#' thin <- cier_prepare(bfi_careless[1:120, 1:44], items, scores = ls_of(1:120))
#' subset(thin$cells, index == "cier_longstring" & !eligible)      # every shape rule
#'
#' # An administration order that is not the column order. Each entry is the POSITION its
#' # item was shown at, so a recorded display order goes in as it comes out; print()
#' # decodes one respondent's row back, which is what makes a transposed one visible.
#' cier_prepare(bfi_careless[, 1:44], items, order = c(2:44, 1L))
#'
#' # Randomised presentation you did not export is the verdict to declare: it withdraws
#' # the three indices that read the sequence rather than scoring one nobody saw.
#' cier_prepare(bfi_careless[, 1:44], items, order = "lost")
cier_prepare <- function(responses, items = NULL, order = NULL, scores = NULL,
                         seconds = NULL, page_seconds = NULL, items_per_page = NULL) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  payloads <- score_check_payloads(seconds, page_seconds, items_per_page, call)
  score_check_payload_rows(payloads, nrow(responses), call)
  scores <- design_check_scores(scores, nrow(responses), call)
  build_cier_data(responses, items, payloads, call, scores, order = order)
}

# ---- print -------------------------------------------------------------------

# Pre-round with round(., 1) BEFORE sprintf: a share can land one ulp from a %.1f
# boundary where C's sprintf rounding diverges across platforms and breaks the snapshot
# bytewise. A nonzero share too small to survive rounding prints "<0.1%", not a
# misleading "0.0%".
format_share_pct <- function(p) {
  rounded <- round(100 * p, 1)
  if (p > 0 && rounded == 0) {
    "<0.1%"
  } else {
    sprintf("%.1f%%", rounded)
  }
}

# Wrap a sentence to a fixed width with a hanging indent. strwrap() rather than cli: the
# width has to be a property of the object and not of the console the reader happens to
# have open, or the same report reads differently to two people.
design_wrap <- function(text, indent = 2L, exdent = 4L) {
  strwrap(gsub("[ \t]*\n[ \t]*", " ", text), width = 80L, indent = indent,
          exdent = exdent)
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

# What can be scored here, and one entry per index that cannot. This leads the report
# because it is the question the object exists to answer; the design's own properties come
# after it, where they read as the reasons rather than as an inventory. An index that CAN
# be scored needs no line -- listing fifteen "yes" rows would bury the four that matter.
design_index_lines <- function(x) {
  indices <- x$indices
  dg <- x$design
  n_ok <- sum(indices$computable)
  # A lost presentation order leads, because it is a feasibility verdict of the same kind
  # as an n too small to resolve a budget: nothing the caller does to this data set brings
  # the sequence family back.
  lost <- if (identical(dg$order_mode, "lost")) {
    c(design_wrap("Presentation was randomised and not recorded, so the indices that read
                   the response sequence cannot be scored on this data at all.",
                  indent = 0L, exdent = 2L), "")
  }
  head <- design_wrap(sprintf(
    "Indices this data can support: %s, over %d respondent%s x %d item%s.",
    if (n_ok == nrow(indices)) {
      sprintf("all %d", n_ok)
    } else {
      sprintf("%d of %d", n_ok, nrow(indices))
    },
    dg$n, if (dg$n == 1L) "" else "s", dg$k, if (dg$k == 1L) "" else "s"
  ), indent = 0L, exdent = 2L)
  out <- indices[!indices$computable, , drop = FALSE]
  body <- unlist(lapply(seq_len(nrow(out)),
                        function(i) design_reason_line(out$index[[i]], out$reason[[i]])),
                 use.names = FALSE)
  # A metadata obstacle is the one kind a battery will not skip past, so the reader is
  # told that it stops rather than shrinks.
  tail <- if (any(out$cause == "metadata")) {
    design_wrap("Fix the `items` frame before scoring: an index blocked by metadata
                 raises a typed error rather than being skipped.")
  }
  c(lost, head, body, tail)
}

# ---- the design's own properties ---------------------------------------------

# What `items` did or did not bring. The absent arm is the first-contact case -- a bare
# matrix -- so it says what supplying the frame would add rather than only what is missing.
design_items_lines <- function(dg) {
  if (identical(dg$items, "absent")) {
    return(design_wrap("Item metadata: not supplied, so there is no keying, no scale map
                        and no keyed matrix. An `items` frame -- one row per column of
                        `responses`, carrying `scale`, `reverse_keyed` and `max` -- is
                        what the indices above are waiting for."))
  }
  if (identical(dg$items, "unusable")) {
    return(design_wrap(sprintf("Item metadata: unusable (%s). The indices that read it
                                will raise a typed error rather than be skipped.",
                               dg$items_reason)))
  }
  character(0L)
}

# The response format, in the terms the design actually declared it. An undeclared lattice
# is reported as undeclared and the observed spans offered as a floor -- never silently
# promoted to a declaration, since an option nobody chose narrows the observed span.
design_lattice_line <- function(dg) {
  if (isTRUE(dg$mixed_lattice)) {
    return(design_wrap(sprintf(
      "Response options: %s -- this battery MIXES response formats, which means
       different things to different indices (see the per-index note below).",
      commas(dg$lattice)
    )))
  }
  if (isFALSE(dg$mixed_lattice)) {
    return(sprintf("  Response options: %d on every item.", dg$lattice[[1L]]))
  }
  observed <- if (length(dg$observed_lattice) == 0L) {
    ""
  } else {
    sprintf(" Observed span%s %s, which is a floor -- an option nobody chose narrows it.",
            if (length(dg$observed_lattice) == 1L) "" else "s",
            commas(dg$observed_lattice))
  }
  design_wrap(paste0(
    "Response options: not declared (`items` carries no usable `max`), so whether this ",
    "battery mixes response formats is unknown.", observed
  ))
}

design_keying_line <- function(dg) {
  # A hole in the key is the one state that must not read as an absent column: an absent
  # column IS "every item is forward-keyed", and a hole is the caller declining to say so.
  if (isTRUE(dg$n_unknown_keyed > 0L)) {
    return(design_wrap(sprintf(
      paste("Keying: %d forward, %d reverse-keyed, %d not declared (`reverse_keyed` is",
            "NA), so no `$keyed` matrix was built."),
      dg$n_forward_keyed, dg$n_reverse_keyed, dg$n_unknown_keyed
    )))
  }
  if (is.na(dg$keying_declared)) {
    return(character(0L))
  }
  if (!dg$keying_declared) {
    return("  Keying: not declared -- every item is read as forward-keyed.")
  }
  design_wrap(sprintf(
    "Keying: %d forward, %d reverse-keyed%s.", dg$n_forward_keyed, dg$n_reverse_keyed,
    if (dg$n_reverse_keyed > 0L && is.na(dg$keyed_reason)) {
      ", reflected onto the trait direction in `$keyed`"
    } else {
      ""
    }
  ))
}

# The keyed matrix is the one derived thing that can be missing on an otherwise readable
# design, and every obstacle but one is a mistake to correct -- so the reason is said here,
# where it can still be acted on. Silent where `items` itself is the obstacle and where the
# polarity was declared unknown: the line above has already said both, and the second is a
# statement about the instrument rather than something to fix.
design_keyed_line <- function(dg) {
  if (is.na(dg$keyed_reason) || !identical(dg$items, "ok") ||
        isTRUE(dg$n_unknown_keyed > 0L)) {
    return(character(0L))
  }
  design_wrap(sprintf("Keyed matrix: not built. %s", dg$keyed_reason))
}

design_scales_line <- function(dg) {
  if (is.na(dg$n_scales)) {
    return(character(0L))
  }
  sprintf("  Item scales: %d, of which %d carr%s two or more items.", dg$n_scales,
          dg$n_scorable_scales, if (dg$n_scorable_scales == 1L) "ies" else "y")
}

# What is known about administration order, and what rests on it. Three branches, because
# the three states are three different conversations. The indices are named from the
# registry rather than listed here, so an index that becomes order-sensitive is named
# without this line being edited.
design_order_lines <- function(x) {
  dg <- x$design
  specs <- cier_method_specs()
  sensitive <- specs$method[specs$order_sensitive]
  if (identical(dg$order_mode, "lost")) {
    return(design_wrap("Administration order: randomised and never recorded, as declared.
                        There is no sequence to score, and no layout to report from one."))
  }
  if (identical(dg$order_mode, "fixed")) {
    return(c(
      design_wrap(sprintf(
        "Administration order: not recorded -- cier reads the COLUMN order as the order the
         items were administered, and %s score that sequence. Record it with an integer
         `order` column on `items`, or in `order` itself, if you have it. If presentation
         was randomised and you did not record it, declare `order = \"lost\"`: scoring the
         stored column order then counts runs no respondent saw.",
        commas(sensitive)
      )),
      design_layout_lines(dg)
    ))
  }
  c(design_recorded_lines(x, dg, sensitive),
    design_layout_lines(dg, x$order$coverage$columns),
    design_decode_lines(x, dg))
}

# A recorded order, said in the terms that decide how far to trust it: shared or per
# respondent, how much of it was actually recorded, and how it arrived. A joined order is a
# match on item names and must not read as one recorded for every column.
design_recorded_lines <- function(x, dg, sensitive) {
  coverage <- x$order$coverage
  # `per` is said before the provenance, and separately from the mode, because one random
  # mix fixed for the whole sample is not a randomised design however faithfully recorded.
  # A cell count is reported only where cells can differ from columns.
  per_respondent <- identical(dg$order_per, "respondent")
  shape <- sprintf("%s, %s",
    if (per_respondent) "one order per respondent" else
      "one order shared by every respondent",
    switch(
      dg$order_provenance,
      declared = "drawn here",
      joined = sprintf("matched to %d of %d response columns by name", coverage$columns,
                       dg$k),
      partial = sprintf("recorded for %d of %d columns%s", coverage$columns, dg$k,
                        if (per_respondent) {
                          sprintf(" and %d of %d cells", coverage$cells, dg$n * dg$k)
                        } else {
                          ""
                        }),
      "recorded for every column"
    )
  )
  unclaimed <- dg$order_length - coverage$columns
  slots <- if (unclaimed > 0L) {
    sprintf(" The sequence ran to %d slots, so %d of them no scored column claims -- and
             an answer nobody exported cannot be asserted to have carried a run on, so
             those BREAK a run rather than continue one.",
            dg$order_length, unclaimed)
  } else {
    ""
  }
  short <- sum(coverage$by_row < coverage$columns)
  gaps <- if (short > 0L) {
    sprintf(" %d respondent%s missing a position the rest of the sample records, so %s
             abstain for them and for nobody else.",
            short, if (short == 1L) " is" else "s are", commas(sensitive))
  } else {
    ""
  }
  c(design_wrap(sprintf("Administration order: recorded -- %s.%s%s", shape, slots, gaps)),
    if (isFALSE(dg$order_matches_columns)) {
      design_wrap(sprintf("The columns are NOT in that order. cier scores the sequence it
                           derives from the order, so %s read it rather than the columns.",
                          commas(sensitive)))
    })
}

# One respondent's row, decoded back into the sequence cier believes they saw. This is the
# only defence against the ORIENTATION FLIP, which no validator can catch: a mask and its
# inverse are both permutations, so a transposed export is a valid object that scores a
# sequence nobody was shown, and the failure is a plausible wrong number rather than an
# error. Printed as a sentence the reader can check against their own questionnaire.
design_decode_lines <- function(x, dg, show = 6L) {
  position <- x$order$position
  row <- if (is.matrix(position)) position[1L, ] else position
  labels <- colnames(x$raw) %||% sprintf("column %d", seq_len(dg$k))
  seen <- labels[order(row, na.last = NA)]
  design_wrap(sprintf(
    "Respondent 1 saw, in order: %s%s. If that is not the sequence they saw, `order` is
     transposed -- each entry is read as the POSITION its item was shown at, not as the
     item shown at that position.",
    paste(utils::head(seen, show), collapse = ", "),
    if (length(seen) > show) sprintf(", ... (%d items)", length(seen)) else ""
  ))
}

# The realised layout, as two numbers against reference points computed for THIS design.
# Never a category name: a fixed rotation interleaves above randomisation, so any ordered
# label inverts the recommendation the corpus actually earns -- interleave with a fixed
# rotation, which spreads more than randomising and needs no order recording at all. Never a
# literal either: both reference points depend on the scale lengths, so a quoted constant
# reports a design sitting exactly on its own expectation as one that failed to randomise.
design_layout_lines <- function(dg, covered = dg$k) {
  if (is.na(dg$layout_interleaving)) {
    return(if (!is.na(dg$layout_reason)) {
      design_wrap(sprintf("Layout: not reported -- %s.", dg$layout_reason))
    })
  }
  c(
    design_wrap(sprintf(
      "Layout: interleaving %.3f. Computed for these %d scales: 0.000 with each presented
       as one contiguous block, %.3f the most any layout of them attains, and %.3f under
       randomisation%s.",
      dg$layout_interleaving, dg$layout_scales, dg$layout_maximum, dg$layout_randomised,
      design_reference_note(dg)
    )),
    design_e_share_line(dg),
    # The scope is its own sentence and not a clause on the first line, because it labels
    # whatever was reported above: a figure over a sub-block is a reading of that sub-block
    # and not of the questionnaire, and that is as true of the second statistic as the first.
    if (covered < dg$k || dg$layout_rows < dg$n) {
      design_wrap(sprintf("Taken over the %d item%s with a recorded position and the %d
                           respondent%s recording all of them.",
                          covered, if (covered == 1L) "" else "s", dg$layout_rows,
                          if (dg$layout_rows == 1L) "" else "s"))
    }
  )
}

# Which reading the randomisation point is. Within recovered blocks it is the null this
# design could actually produce; on a fixed order there is no randomisation to have been
# constrained, so it is the counterfactual a caller weighing a layout change is after.
design_reference_note <- function(dg) {
  if (!is.na(dg$layout_blocks) && dg$layout_blocks > 1L) {
    sprintf(" within the %d position blocks this order shows, since scales in different
             blocks are never adjacent", dg$layout_blocks)
  } else if (identical(dg$order_mode, "fixed")) {
    " -- a counterfactual for this design, which randomised nothing"
  } else {
    ""
  }
}

# E[e_s] as a range over the scales, or the reason it has no form at this resolution. It is
# withheld rather than approximated where whole columns record no position: its denominator
# is the last scored position, which those columns put out of reach, so the figure would be
# an endpoint of a bound printed as if it were identified.
design_e_share_line <- function(dg) {
  shares <- dg$layout_e_share[!is.na(dg$layout_e_share)]
  if (length(shares) == 0L) {
    return(if (!is.na(dg$layout_e_share_reason)) {
      design_wrap(sprintf("Expected share corrupted by a careless span: not reported -- %s.",
                          dg$layout_e_share_reason))
    })
  }
  design_wrap(sprintf(
    "Expected share corrupted by a careless span, per scale: %.3f (%s) to %.3f (%s), a
     %.1f-fold spread, under an onset %s.",
    min(shares), names(shares)[which.min(shares)], max(shares),
    names(shares)[which.max(shares)], max(shares) / min(shares), dg$layout_onset
  ))
}

design_missing_lines <- function(dg) {
  if (dg$n_missing == 0L) {
    return("  Missing responses: none.")
  }
  extra <- c(
    if (dg$rows_empty > 0L) {
      sprintf("%d respondent%s answered nothing", dg$rows_empty,
              if (dg$rows_empty == 1L) "" else "s")
    },
    if (dg$items_empty > 0L) {
      sprintf("%d item%s answered by nobody", dg$items_empty,
              if (dg$items_empty == 1L) " was" else "s were")
    }
  )
  design_wrap(sprintf(
    "Missing responses: %d of %d cells (%s); %d of %d respondents complete, worst row
     %d of %d%s.",
    dg$n_missing, dg$n_cells, format_share_pct(dg$prop_missing), dg$rows_complete,
    dg$n, dg$max_row_missing, dg$k,
    if (length(extra) == 0L) "" else paste0("; ", paste(extra, collapse = ", "))
  ))
}

design_property_lines <- function(x) {
  dg <- x$design
  c("", "The design:", design_items_lines(dg), design_lattice_line(dg),
    design_keying_line(dg), design_keyed_line(dg), design_scales_line(dg),
    design_order_lines(x), design_missing_lines(dg))
}

# What a mixed battery does to each index, grouped by exposure so nine "weighted" indices
# are one line rather than nine. Printed only where the lattice IS mixed: on a homogeneous
# battery the column is a property of the index with no bearing on the data in hand.
design_lattice_lines <- function(x) {
  if (!isTRUE(x$design$mixed_lattice)) {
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
      design_lattice_note(exposure, x$design$lattice)
    }
    design_wrap(sprintf("%s: %s.", commas(members), what))
  }), use.names = FALSE)
  c("", "Mixed response formats, by index:", body,
    design_wrap("Score each same-format block in its own call to keep every index on the
                 format it was validated for."))
}

# ---- what could cut it -------------------------------------------------------

# The one-line reason a cell was refused, in the words of the rule that refused it. The
# support clause reads its own diagnostics, so the sentence names the number that decided.
design_cell_reason <- function(status, index_row, dg) {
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
      dg$k, dg$k, dg$n, if (dg$n == 1L) "" else "s", cier_dimension_ratio() * dg$k
    ),
    sprintf("the cell is ineligible (%s)", status)
  )
}

# Which rules could cut which index. Refusals are grouped per index and status, since one
# coarse score refuses every shape rule for the same reason and a line apiece would say it
# once per selector.
design_cell_lines <- function(x) {
  all_cells <- x$cells
  if (nrow(all_cells) == 0L) {
    return(c("", "Cutoff rules: none -- no index on this data can be scored."))
  }
  # The two units are rendered apart. The whole-instrument cells are what a reader asks
  # about first and are named one by one; the per-scale ones are the same question asked
  # five or forty times over and are counted instead.
  cells <- all_cells[is.na(all_cells$scale), , drop = FALSE]
  dg <- x$design
  n_yes <- sum(cells$eligible, na.rm = TRUE)
  n_no <- sum(!cells$eligible, na.rm = TRUE)
  n_undecided <- sum(is.na(cells$eligible))
  n_indices <- length(unique(cells$index))
  head <- c(
    # "over the whole instrument" rather than a bare cell count: `$cells` is keyed
    # (index, scale, selector) and holds the per-scale rows too, so an unqualified total
    # here would not match the frame the reader is about to look at.
    sprintf(paste("Cutoff rules over the whole instrument (index x selector):",
                  "%d cells over %d ind%s."),
            nrow(cells), n_indices, if (n_indices == 1L) "ex" else "ices"),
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
                                x$indices[x$indices$index == index, , drop = FALSE], dg)
    ))
  }), use.names = FALSE)
  body <- if (nrow(refused) > 0L) {
    # Grouped by the rendered REASON, not by the status behind it: two rules that fail for
    # one cause (an index that scored nobody fails both score-reading rules) would
    # otherwise print the same sentence twice under two rule names.
    refused$why <- vapply(seq_len(nrow(refused)), function(i) {
      design_cell_reason(refused$status[[i]],
                         x$indices[x$indices$index == refused$index[[i]], , drop = FALSE],
                         dg)
    }, character(1L))
    keys <- unique(refused[, c("index", "why")])
    unlist(lapply(seq_len(nrow(keys)), function(i) {
      hit <- refused$index == keys$index[[i]] & refused$why == keys$why[[i]]
      design_wrap(sprintf("%s cannot be cut by %s: %s.", keys$index[[i]],
                          commas(refused$selector[hit]), keys$why[[i]]))
    }), use.names = FALSE)
  }
  c("", head, dim_body, body, design_undecided_lines(x, cells),
    design_scale_cell_lines(x, all_cells))
}

# The per-scale half of the cells, as counts rather than cell by cell. A five-scale design
# carries five times the survey's cells; rendered one apiece they would bury the ones a
# reader came for, and the number wanted from them is one per index -- on how many of your
# scales does this rule hold.
#
# R-DIM IS THE ONE NAMED OUTRIGHT, because there it is a recommendation rather than a
# report: an index refused over the whole instrument that clears every scale on the
# scale's own item count is an index to score per scale, and nothing else in the object
# says so.
design_scale_cell_lines <- function(x, cells) {
  scaled <- cells[!is.na(cells$scale), , drop = FALSE]
  if (nrow(scaled) == 0L) {
    return(character(0L))
  }
  n_scales <- length(unique(scaled$scale))
  refused <- scaled[!is.na(scaled$eligible) & !scaled$eligible, , drop = FALSE]
  keys <- unique(refused[, c("index", "status")])
  body <- vapply(seq_len(nrow(keys)), function(i) {
    hit <- refused$index == keys$index[[i]] & refused$status == keys$status[[i]]
    sprintf("  %s: ruled out on %d of %d scales (%s).", keys$index[[i]],
            length(unique(refused$scale[hit])), n_scales, keys$status[[i]])
  }, character(1L))
  c("",
    design_wrap(sprintf(
      "Per scale (%d more cells, over %d ind%s x %d scales): %d eligible, %d ruled out,
       %d undecided. Scored with `cier_score(by = \"scale\")`, each rule is answered on
       the scale's own item count and the scale's own scores rather than the survey's.",
      nrow(scaled), length(unique(scaled$index)),
      if (length(unique(scaled$index)) == 1L) "ex" else "ices", n_scales,
      sum(scaled$eligible, na.rm = TRUE), sum(!scaled$eligible, na.rm = TRUE),
      sum(is.na(scaled$eligible))
    ), indent = 0L, exdent = 2L),
    body, design_unit_recovery_lines(x, cells), design_dim_recovery_lines(cells))
}

# The indices with cells HERE that the section above reported as not computable. A mixed
# response lattice and an undeclared item polarity are properties of the instrument rather
# than of a block, so an index the survey unit withdraws can still be scored inside a scale
# that has neither -- and a reader counting the index total in this line against the one
# above would otherwise be counting two different sets.
design_unit_recovery_lines <- function(x, cells) {
  back <- intersect(unique(cells$index[!is.na(cells$scale)]),
                    x$indices$index[!x$indices$computable])
  if (length(back) == 0L) {
    return(character(0L))
  }
  design_wrap(sprintf(
    paste("Recovered here: %s. Not computable over the whole instrument, but what",
          "withdrew them there is a property of the instrument rather than of a block,",
          "so `cier_score(by = \"scale\")` reaches them inside a scale that is free",
          "of it."),
    commas(back)
  ))
}

# What the per-scale unit recovers from R-DIM, with the count that makes it honest. An
# index refused over the whole instrument may clear the rule on every one of its scales,
# on some of them, or on none -- and only the number says which.
#
# The denominator is the scales THIS index has cells on, not the design's scale count: a
# survey-resolution index has none, and reporting "0 of 42" for it would put a number on
# evaluations that never happened.
design_dim_recovery_lines <- function(cells) {
  is_dim <- !is.na(cells$rule) & cells$rule == "R-DIM" &
    !is.na(cells$eligible) & !cells$eligible
  refused <- unique(cells$index[is_dim & is.na(cells$scale)])
  unlist(lapply(refused, function(index) {
    at <- cells$index == index & !is.na(cells$scale)
    scales <- unique(cells$scale[at])
    if (length(scales) == 0L) {
      return(NULL)
    }
    clear <- setdiff(scales, unique(cells$scale[at & is_dim]))
    design_wrap(sprintf(
      "%s is refused by R-DIM over the whole instrument and clears it on %d of the %d
       item scales, each judged on its own item count. %s",
      index, length(clear), length(scales),
      if (length(clear) == 0L) {
        "Scoring per scale does not recover it here."
      } else {
        "That is what `cier_score(by = \"scale\")` recovers."
      }
    ))
  }), use.names = FALSE)
}

# Undecided is the normal state before anything is scored, not a defect, so it says what
# WOULD decide each kind. Two kinds, and they are fixed differently: a cell waiting on
# scores that were never taken needs the index scored, where conformal's cell is undecided
# permanently because the thing its rule reads is not part of the data at all.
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
        "Undecided: two of the four structural rules read the scores, and %s. Score them
         and hand the values back as `scores`.",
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
                   rides on the cier_cutoff() spec rather than on the data.")
    }
  )
}

design_budget_lines <- function(x) {
  budgets <- x$budgets
  ok <- budgets$share[budgets$resolvable]
  no <- budgets[!budgets$resolvable, , drop = FALSE]
  smallest <- sprintf("the smallest that resolves is %s (1 / %d)",
                      format(signif(x$design$min_share, 3L)), x$design$n)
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
  c("", sprintf("Review budgets at n = %d:", x$design$n), lines)
}

# "a, b and c" -- an Oxford-comma-free English list, for the several places a line names a
# set of indices or selectors.
commas <- function(x) {
  x <- as.character(x)
  if (length(x) <= 1L) {
    return(paste(x, collapse = ""))
  }
  paste0(paste(x[-length(x)], collapse = ", "), " and ", x[[length(x)]])
}

#' Print prepared cier data
#'
#' Leads with what the data can support -- which indices, which cutoff rules, which review
#' budgets -- and reports the design's own properties after it, as the reasons.
#'
#' @param x A `cier_data`, as returned by [cier_prepare()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_data <- function(x, ...) {
  body <- c(
    design_index_lines(x),
    design_cell_lines(x),
    design_budget_lines(x),
    design_property_lines(x),
    design_lattice_lines(x)
  )
  # cli for the rule, cat for the body: cli_verbatim() drops empty strings, and the blank
  # lines are what separate the sections.
  rule <- cli::cli_format_method(cli::cli_rule(left = "cier_data"))
  cat(rule, body, sep = "\n")
  cat("\n")
  invisible(x)
}

#' Summarise prepared cier data
#'
#' The object's [print()][print.cier_data] output is its summary, so `summary()`
#' delegates to it.
#'
#' @param object A `cier_data`, as returned by [cier_prepare()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_data <- function(object, ...) {
  print(object)
}
