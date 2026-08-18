# The fourteen scorers cier_score() dispatches to, and the reference page for each
# method. The dispatcher, the record and the routing are in R/cier-score.R; the
# arithmetic is in R/index-kernels-*.R and does not live here.
#
# THE CONTRACT EVERY SCORER KEEPS.
#
#   score_<id>(d, <tunables>) -> numeric length-n, or a list carrying
#     $value        the same numeric vector
#     $reason       one string, or a length-n character vector, naming why this index
#                   could not answer. Used for the cells where `value` is NA; the
#                   dispatcher fills the rest with its own generic phrase, so a scorer
#                   only names a cause it actually knows. A PER-RESPONDENT reason must
#                   group: same cause, same string, and no counts inside it, because
#                   abstention is reported as a rate per cause (abstain_reasons). A
#                   whole-column reason is one string and may name its numbers.
#     $certified    logical length-n -- the respondent the index returned its BEST
#                   POSSIBLE value for because the row carried nothing to be aberrant
#                   about, which is not an abstention and is invisible in one.
#     $diagnostics  anything the index registers beside the score.
#
# `d` carries the routed inputs (see score_inputs): `$responses` is already the matrix
# this index reads -- raw, or the presented sequence for the order-sensitive three -- so
# a scorer never consults `$order`. `$k` is the SCORED column count and is what a
# parameter default resolves on; `ncol(d$responses)` is the presented width, which is
# wider wherever unscored items held slots.
#
# A SCORER NEVER LEARNS WHICH UNIT IT IS ON, and must not. At `by = "scale"` it is handed
# that scale's columns, that scale's `items` rows and that scale's `$k`, so an item floor,
# a parameter default and a response-lattice verdict all resolve on the block being scored
# rather than on the instrument it came from. Making the unit visible here would invite a
# floor that binds at one resolution and not the other, which is a different statistic
# under one name.
#
# Keying stays inside the scorer that keys, not in the routing, because the same
# validator owns both: `items` is read for `scale` / `ncat` / `min` / `max` and for the
# range contract in one pass, and splitting the reflection away from the validation that
# licenses it would leave two places to disagree about what a reverse item is.
#
# NO SCORER RESOLVES A CUTOFF, and none returns a flag. A score and a threshold are
# separate decisions; apply_flag() is the only producer of flags.
#
# A SCORER IS NEVER REACHED ON A DESIGN ITS INDEX IS WITHDRAWN ON. A mixed response lattice
# and an undeclared item polarity are decided by the prepared object, per scoring unit, so a
# scorer that reflects reverse-keyed items or pools raw values across them may assume the
# block it is handed carries neither. Its own validator still raises on a malformed frame,
# which is a mistake to correct rather than a design to report.

# Render a kernel's per-respondent abstention CODES as the sentences a reader sees. `codes`
# is 0 for a scored respondent and indexes `sentences` otherwise. Coded in the kernel and
# spelled here so the arithmetic stays free of prose and the sentences stay in one place --
# which is also what keeps them identical for two respondents who abstained alike.
abstain_reasons <- function(codes, sentences) {
  # A code with no sentence would index past the vector, give NA, and be absorbed by
  # score_reasons()'s generic phrase -- silently restoring the unnamed abstention this
  # helper exists to retire. So it fails instead: a kernel that gains a cause and a scorer
  # that does not gain its sentence is a build-time mistake.
  if (max(codes, 0L) > length(sentences)) {
    cier_abort(
      "cier_error_state",
      c("An abstention code has no sentence (internal contract).",
        "i" = "Every cause a kernel codes needs one sentence in the scorer that renders it.")
    )
  }
  c(NA_character_, sentences)[codes + 1L]
}

# Normalise a scorer's return into the four-field record above.
as_score_result <- function(out) {
  if (!is.list(out)) {
    out <- list(value = out)
  }
  list(value = as.numeric(out$value), reason = out$reason,
       certified = out$certified, diagnostics = out$diagnostics)
}


# ---- the sequence family -----------------------------------------------------

#' Longest run of identical responses
#'
#' The maximum run length of consecutive identical responses (Johnson, 2005; Meade &
#' Craig, 2012). Long runs flag straightlining, so the suspicious tail is the upper one.
#' Computed over the raw responses in the order they were presented, with no
#' reverse-keying and no scale blocking.
#'
#' @details
#' A respondent who answered nothing abstains. **The score is a run length, so it takes
#' few distinct values** -- 8 to 45 across published data sets, where a continuous index
#' takes hundreds. A cutoff rule that reads the *shape* of the score distribution has
#' little to read on a support that coarse.
#'
#' **Survey resolution only.** [cier_score()]'s `by = "scale"` leaves this index out
#' rather than scoring it inside each scale, because a within-scale run is only meaningful
#' where that scale's items were *presented* contiguously. On a blocked instrument the
#' within-scale run is the presented run; on a rotating one the scale changes at nearly
#' every presented step, so two same-scale items are almost never adjacent on screen and a
#' within-scale run is a run nobody experienced. Which of the two your questionnaire is,
#' is a property of your data rather than of the index, so cier takes the safe reading and
#' the refusal is logged rather than quietly replaced by a survey-level score.
#'
#' @section What this catches:
#' Straightlining -- locking on one option for a long stretch.
#'
#' @section What this misses:
#' Random and alternating responding, both of which give short runs.
#'
#' @references
#' Johnson, J. A. (2005). Ascertaining the validity of individual protocols from
#' web-based personality inventories. *Journal of Research in Personality*,
#' 39(1), 103–129. \doi{10.1016/j.jrp.2004.09.009}
#'
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437–455. \doi{10.1037/a0028085}
#'
#' @name cier_longstring
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_longstring <- function(d) {
  value <- kernel_longstring(d$responses)
  value[rowSums(!is.na(d$responses)) == 0L] <- NA_real_
  value
}


#' Laz.R first-order Markov predictability
#'
#' The count-weighted average probability with which a respondent's previous answer
#' predicts their next (Biemann, Koch-Bayram, Meier-Barthold & Aguinis, 2025). Over each
#' presented sequence it builds the transition-count matrix \eqn{T} and its row-normalised
#' probability matrix \eqn{P}, and reports
#' \eqn{\sum_{i,j} P_{ij} T_{ij} / n_{\mathrm{trans}}}. A predictable pattern scores high,
#' so the suspicious tail is the upper one. Computed over the raw responses in presented
#' order.
#'
#' @details
#' Responses must be integer-coded (the chain is over discrete anchors); the score is
#' invariant to anchor count and scale base. A transition counts only when both endpoints
#' are present, so a missing response drops the two transitions it touches; a respondent
#' with fewer than two valid transitions abstains, since a lone transition gives the
#' uninformative `1`. Recode numeric missing codes (`99`, `-9`) to `NA` first, or they
#' score as anchors. Biemann et al. recommend at least 20 items, and one common response
#' scale throughout.
#'
#' Each respondent is scored against their **own** transition table. The sample-level
#' variant -- scoring everyone against one table pooled over the sample -- is a different
#' statistic with the opposite sign for the commonest careless pattern there is: where
#' straightlining is rare, a straightliner's repeated transition is a rare one, and
#' pooling would send them to the safe end.
#'
#' **Survey resolution only.** [cier_score()]'s `by = "scale"` leaves this index out
#' rather than scoring it inside each scale, because a within-scale transition is only
#' meaningful where that scale's items were *presented* contiguously. On a blocked
#' instrument they were; on a rotating one the scale changes at nearly every presented
#' step, so consecutive same-scale items are almost never consecutive on screen and the
#' transitions counted are ones nobody made. Which of the two your questionnaire is, is a
#' property of your data rather than of the index, so cier takes the safe reading and the
#' refusal is logged rather than quietly replaced by a survey-level score.
#'
#' **What a value is read against.**
#' Two reference values travel with every column, under `reference` in
#' `$diagnostics[["cier_lazr"]]`, looked up at the **scored unit's own** item and option
#' counts: what unpatterned responding scores there (`floor_mean`, with its `floor_sd` and
#' `floor_p95`), and what a monotone staircase
#' scores (`staircase`). Both are tabulated from simulation rather than taken from a closed
#' form -- the closed forms in circulation are asymptotic, and at real scale lengths the
#' random-responding one can *exceed* the staircase one, which inverts the reading. An item
#' count and option count outside the table, a unit mixing response widths, and items
#' declaring no width all yield no reference rather than an approximate one. The floor
#' rises as the sequence shortens, so for a respondent with missing responses it is a
#' lower bound rather than their own.
#'
#' **On a short scale the two references overlap**, and [print()][print.cier_scores] says
#' so where they do: the top 5% of unpatterned responding reaches the staircase value, so
#' how far a respondent sits below the staircase is not evidence about them, and no rule
#' cutting on a gap or a share can be read as separating pattern from noise. Where that
#' stops depends on both counts and is longer than it looks: the two come apart at 10
#' items on a 3-option scale, 13 on a 5-option one, 16 at 7 options and 23 at 11. A
#' ten-item five-option scale is inside it, and so is a twenty-item eleven-option one.
#'
#' **Two per-respondent diagnostics travel with every score** for the same reason: their
#' own `concentration` (the sum of their squared answer proportions) and `anchors_used`
#' (how many categories they actually used). A perfectly careful respondent who
#' concentrates their answers scores well above the floor with no patterning whatever -- at
#' 20 items and 5 options, putting 60% of answers in one box averages 0.54 against a floor
#' of 0.41 -- and those two numbers are what tells you that is what you are looking at.
#'
#' @section What this catches:
#' Predictable, repetitive responding of every kind -- straightlining, locking,
#' diagonal-lining, and seesaw / alternating patterns. Every period-1 and period-2 pattern
#' scores exactly `1` at every item and option count: straightlining, endpoint alternation
#' and adjacent alternation alike.
#'
#' @section What this misses:
#' Random responding of any flavour, which lands at the low, safe end by design: the index
#' reads **regularity, not improbability**, so a low value is not evidence of care. Pair it
#' with [cier_irv], [cier_mahalanobis] or [cier_psychsyn].
#'
#' @references
#' Biemann, T., Koch-Bayram, I. F., Meier-Barthold, M., & Aguinis, H. (2025).
#' Using Markov chains to detect careless responding in survey research.
#' *Organizational Research Methods*, 28(4), 543-568.
#' \doi{10.1177/10944281251334778}
#'
#' @name cier_lazr
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_lazr <- function(d) {
  check_integer_responses(d$responses, call = d$call)
  res <- kernel_lazr(d$responses, call = d$call)
  # The reference is keyed on the REALISED item and option counts of the unit being
  # scored, never on the instrument's: a Laz.R value read against the wrong length is read
  # against the wrong floor, and the floor moves fastest exactly where scales are short.
  list(value = res$value,
       reason = abstain_reasons(
         res$cause, "fewer than two answered adjacent pairs to read a transition from"
       ),
       diagnostics = list(concentration = res$concentration,
                          anchors_used = res$anchors_used,
                          reference = lazr_reference(d$items, d$k)))
}


#' Maximum absolute lag autocorrelation
#'
#' The largest absolute Pearson correlation between a respondent's presented response
#' sequence and its lag-shifted self, over a range of lags (Gottfried, Jezek, Kralova &
#' Rihacek, 2022). A repeating pattern -- seesaw, diagonal, straightlining -- yields high
#' autocorrelation, so the suspicious tail is the upper one. Computed over the raw
#' responses in presented order, with no reverse-keying and no scale blocking.
#'
#' @details
#' **Zero-variance convention.** A constant lag slice (a straightliner) has an undefined
#' correlation and scores `1` rather than abstaining, so it lands in the flagged tail.
#'
#' **Missing data.** With `na_rm = FALSE` (default) missingness is pairwise within each
#' lag; a lag with fewer than three complete pairs abstains, since a two-pair correlation
#' is `+/-1` by construction, and a row with too few scorable lags abstains entirely.
#' `na_rm = TRUE` strips each row's missing responses before lagging, which collapses the
#' spacing of the presented sequence and is rarely appropriate.
#'
#' The columns are read as an ordered sequence on a common response scale, so score each
#' same-format block separately on a mixed-format survey. Fewer than four items leaves no
#' valid lag -- the shortest one drops an item and a correlation needs three points -- so
#' the whole sample abstains there with that reason.
#'
#' **Survey resolution only.** [cier_score()]'s `by = "scale"` leaves this index out
#' rather than scoring it inside each scale, because a within-scale lag is only meaningful
#' where that scale's items were *presented* contiguously. On a blocked instrument they
#' were; on a rotating one the scale changes at nearly every presented step, so a lag-1
#' pair inside a scale is not a lag-1 pair on screen. Which of the two your questionnaire
#' is, is a property of your data rather than of the index, so cier takes the safe reading
#' and the refusal is logged rather than quietly replaced by a survey-level score.
#'
#' @section Control arguments:
#' Set these through [cier_score()]'s `control`.
#' * `min_lag` -- positive whole number, the smallest lag to evaluate. Default `1`.
#' * `max_lag` -- positive whole number or `NULL` (default), the largest lag to
#'   evaluate. `NULL` resolves to `min(k - 3, 10)`, the low lags Gottfried et al.
#'   recommend, capped so a long battery's short high-lag slices do not saturate the
#'   score. `k` is the number of scored items, never the presented width: otherwise the
#'   lag set would become a function of where unscored items sat on screen. An explicit
#'   value must satisfy `min_lag <= max_lag <= k - 3`.
#' * `na_rm` -- single `TRUE` / `FALSE`, see Details. Default `FALSE`.
#'
#' @section What this catches:
#' Repetitive and periodic responding -- seesaw, alternating, diagonal, and (through the
#' zero-variance convention) straightlining.
#'
#' @section What this misses:
#' Random responding, whose autocorrelation is near zero.
#'
#' @section Outside the evidence base:
#' This index is not scored by the evidence base behind this package's defaults, so cier
#' can say what it computes and not how well it detects anything. Its cutoff default is a
#' review budget rather than a calibrated level, and its agreement with the indices that
#' *are* scored is a property of your data. Read a flag rate from it as a description, and
#' do not carry a burden figure across instruments.
#'
#' @references
#' Gottfried, J., Jezek, S., Kralova, M., & Rihacek, T. (2022). Autocorrelation
#' screening: A potentially efficient method for detecting repetitive response
#' patterns in questionnaire data. *Practical Assessment, Research & Evaluation*,
#' 27, Article 2. \doi{10.7275/vyxb-gt24}
#'
#' @name cier_autocorrelation
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_autocorrelation <- function(d, min_lag = 1L, max_lag = NULL, na_rm = FALSE) {
  check_flag(na_rm, "na_rm", call = d$call)
  check_count(min_lag, "min_lag", call = d$call)
  # Fewer than four items leaves no valid lag: the shortest lag drops one item and an
  # autocorrelation needs three points. That is a property of the instrument rather than a
  # mistake in the call, so it abstains with a reason and the other methods still score.
  if (d$k < 4L) {
    return(list(
      value = rep(NA_real_, d$n),
      reason = sprintf("fewer than four items (%d); no lag leaves three points", d$k)
    ))
  }
  # On k, the SCORED column count -- not ncol(responses), which is the presented width.
  lags <- resolve_autocorrelation_lags(min_lag, max_lag, d$k, d$call)
  kernel_autocorrelation(d$responses, lags$min_lag, lags$max_lag, na_rm)
}

# Resolve and validate the lag range against the item count. `max_lag = NULL` defaults to
# `min(n_items - 3, 10)` (default-only; an explicit `max_lag` may reach `n_items - 3`). An
# irreconcilable EXPLICIT range is a mistake in the call, so it raises.
resolve_autocorrelation_lags <- function(min_lag, max_lag, n_items, call) {
  if (is.null(max_lag)) {
    max_lag <- min(n_items - 3L, 10L)
  }
  check_count(max_lag, "max_lag", call = call)
  min_lag <- as.integer(min_lag)
  max_lag <- as.integer(max_lag)
  if (min_lag > max_lag || max_lag > n_items - 3L) {
    cier_abort(
      "cier_error_input",
      c("The lag range cannot be reconciled with the item count.",
        "x" = "Need 1 <= min_lag <= max_lag <= (scored items) - 3 = {n_items - 3L}.",
        "i" = "Got min_lag = {min_lag}, max_lag = {max_lag}."),
      data = list(arg = "max_lag", observed = c(min_lag, max_lag),
                  expected = n_items - 3L),
      call = call
    )
  }
  list(min_lag = min_lag, max_lag = max_lag)
}


# ---- within-person variability -----------------------------------------------

#' Intra-individual response variability (IRV)
#'
#' The sample standard deviation of a respondent's answers across items (Marjanovic,
#' Holden, Struthers, Cribbie & Greenglass, 2015), computed over the raw response row with
#' no scale blocking. **Both tails are suspicious**, and it is the only index in the
#' package for which that is true.
#'
#' @details
#' **Why two tails.** Straightlining and adjacent alternation (3, 4, 3, 4, ...) compress a
#' row's variability *below* a real respondent's, because a genuine trait profile varies by
#' more than one category. Endpoint alternation (1, 5, 1, 5, ...) and extreme random
#' responding inflate it *above*. Those are different careless behaviours, and whichever
#' single tail were registered the index would be blind to one of them by construction. So
#' [cier_find_cutoff()] resolves one cutoff per tail -- half a review budget in each -- and
#' [cier_flag()] records which tail produced each flag in `$tail`.
#'
#' It also means the rules that can cut this index are the ones with a defined two-sided
#' form: `"percentile"`, `"mad"`, `"adjbox"` and `"max_gap"`. A conventional threshold is a
#' one-sided published number with no principled mirror, and `"chord"` / `"kneedle"` read
#' the bend in the direction the sorted curve rises, so neither is offered here.
#'
#' Blank items are dropped. A respondent with fewer than two answered items has no defined
#' standard deviation and abstains; a constant respondent with at least two items scores
#' `0`.
#'
#' **The score is bounded**, by the response range and by how many items the shortest row
#' answered, and the bound is reported with the scores. It matters because a robust fence
#' at its own paper's default width routinely lands *outside* it -- above the largest
#' variability the scale allows, or below zero -- where it would flag nobody whatever the
#' respondents did. cier abstains there rather than reporting that zero as a finding.
#'
#' **On a battery mixing response widths this index is withdrawn**, because the row mean
#' then sits between the blocks and every respondent picks up the level gap as variability:
#' a respondent choosing the same relative position on every item -- the straightliner the
#' index exists to catch -- scores 0 on a homogeneous battery and well above it on a mixed
#' one. Score each same-format block on its own, or use `by = "scale"` where your scales
#' are each of one width.
#'
#' @section What this catches:
#' In the lower tail, straightlining and midpoint responding, which compress the response
#' range, and adjacent alternation, whose variability sits below a careful respondent's. In
#' the upper tail, endpoint alternation and random responding confined to the extreme
#' categories, both of which inflate it.
#'
#' @section What this misses:
#' Uniform random responding, whose variability lands inside the careful bulk unless it is
#' confined to the extremes; marginal-preserving random responding with ordinary variance;
#' and the staircase, which walks the categories one step at a time and so has a perfectly
#' ordinary within-person SD. All three sit between the two tails.
#'
#' @references
#' Marjanovic, Z., Holden, R., Struthers, W., Cribbie, R., & Greenglass, E.
#' (2015). The inter-item standard deviation (ISD): An index that discriminates
#' between conscientious and random responders. *Personality and Individual
#' Differences*, 84, 79–83. \doi{10.1016/j.paid.2014.08.021}
#'
#' @name cier_irv
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_irv <- function(d) {
  # rowSds(na.rm = TRUE) is already NA below two answered items.
  kernel_irv(d$responses)
}


# ---- the split-half family ---------------------------------------------------

#' Even-odd consistency
#'
#' Within each scale block (`items$scale`) the even-position and odd-position item means
#' are formed, correlated across scale blocks, Spearman-Brown corrected
#' (`2r / (1 + r)`, clamped at `-1`), and negated. A careful respondent's halves correlate
#' highly and score low; a careless respondent's decouple, so the suspicious tail is the
#' upper one. Reverse-keyed items are reflected onto the trait direction first.
#'
#' It is the fixed-split special case of [cier_personal_reliability].
#'
#' @details
#' The Spearman-Brown clamp maps every across-block correlation at or below `-1/3` to
#' exactly `+1`, so the negated score carries a point mass at `+1`.
#'
#' A respondent abstains when fewer than two scale blocks are scorable, or when their
#' half-mean vectors have no across-scale variance -- a straightliner abstains only where
#' reverse-scoring leaves the row constant. With exactly two scorable blocks the
#' correlation is `+1` or `-1` by construction, a degenerate binary score returned with a
#' typed warning; three or more multi-item scales are recommended.
#'
#' **Survey resolution only.** The halves are correlated *across* a person's scales, so
#' inside one scale there is nothing to correlate. [cier_score()]'s `by = "scale"` leaves
#' this index out and logs the refusal rather than substituting a survey-level score for a
#' within-scale one.
#'
#' **A battery mixing response widths withdraws this index**, because the across-scale
#' correlation of half-means is then dominated by the level difference between a wide block
#' and a narrow one rather than by within-person consistency. Score each same-format block
#' on its own.
#'
#' @section What this catches:
#' Random, alternating, and opposite-pattern responding whose within-scale halves diverge.
#'
#' @section What this misses:
#' Invariant responding -- pure straightlining and midpoint locking abstain on a constant
#' keyed row rather than scoring. Catch those with [cier_longstring] and [cier_irv].
#'
#' @section Outside the evidence base:
#' The fixed split is not scored by the evidence base behind this package's defaults,
#' which scores the resampled form ([cier_personal_reliability]) instead. So cier can say
#' what this index computes and not how well it detects anything. One split is one draw
#' from the family the resampled form averages over, and which split you get is decided by
#' item order; where the two disagree, that disagreement is the split rather than a
#' finding.
#'
#' @references
#' Curran, P. G. (2016). Methods for the detection of carelessly invalid
#' responses in survey data. *Journal of Experimental Social Psychology*, 66,
#' 4–19. \doi{10.1016/j.jesp.2015.07.006}
#'
#' Jackson, D. N. (1976). The appraisal of personal reliability. Paper presented
#' at the meeting of the Society of Multivariate Experimental Psychology,
#' University Park, PA.
#'
#' @name cier_even_odd
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_even_odd <- function(d) {
  items <- check_items(d$items, d$k, min_scales = 2L, call = d$call,
                       response_names = colnames(d$responses))
  keyed <- apply_split_half_keying(d$responses, items, call = d$call)
  blocks <- scale_block_indices(items)
  warn_two_scale_consistency(blocks, call = d$call)
  out <- kernel_even_odd(keyed, blocks)
  list(value = out$value, reason = split_half_reasons(out$cause))
}

# The per-respondent abstention sentences even-odd, PR and RPR share, in the order the two
# kernels code them. One vocabulary because the three are one statistic under three splits,
# so a study tabulating abstentions across them counts the same causes. The third can only
# come from RPR, whose constructions may disagree about why a respondent has no score.
split_half_reasons <- function(cause) {
  abstain_reasons(cause, c(
    "fewer than two scale blocks give this respondent a pair of half-means",
    "this respondent's scale half-means do not vary",
    "no split-half construction could be scored for this respondent"
  ))
}


#' Personal reliability (PR / RPR)
#'
#' Within each scale block (`items$scale`) the items are split into two halves, each
#' half's mean is formed, and the two half-mean vectors are correlated across scale
#' blocks, Spearman-Brown corrected (`2r / (1 + r)`, clamped at `-1`), and negated. A
#' careful respondent's halves correlate highly and score low, so the suspicious tail is
#' the upper one. Reverse-keyed items are reflected onto the trait direction first.
#'
#' The two variants differ only in how each scale is halved:
#' * **PR** (Jackson, 1976; `resample = FALSE`): one deterministic split, first half of
#'   each scale against the second.
#' * **RPR** (Goldammer et al., 2024; `resample = TRUE`, the default and the recommended
#'   variant): the statistic averaged over `n_resamples` random within-scale splits.
#'
#' @details
#' The same splits are used for every respondent, so a score depends only on that
#' respondent's own answers -- not on where their row sits and not on who else is in the
#' sample. The resampling error is then shared across respondents rather than independent,
#' which is what makes the ranking stable.
#'
#' A respondent abstains when fewer than two scale blocks are scorable, or when their
#' half-mean vectors have no across-scale variance; under RPR, only when every iteration
#' abstains. Which of the two it was is on `$reason`, per respondent. With exactly two
#' scorable blocks the correlation is `+1` or `-1` by construction, returned with a typed
#' warning.
#'
#' **RPR averages over the splits that came out defined, and reports how many those were.**
#' A respondent whose halves are undefined under some splits -- a scale where their answers
#' fall entirely on one side of it, say -- is still scored, on the remaining ones.
#' `$diagnostics$n_finite` is each respondent's count out of `$diagnostics$n_constructions`,
#' and nothing in the score itself says a value rests on four splits rather than 25. At the
#' three-scale minimum roughly a quarter of respondents can be below the full count, so
#' check it before comparing scores across data sets, and `NA` the rows you will not accept.
#'
#' **Survey resolution only.** The half-mean vectors are correlated *across* a person's
#' scales, so inside one scale there is nothing to correlate. [cier_score()]'s
#' `by = "scale"` leaves this index out and logs the refusal rather than substituting a
#' survey-level score for a within-scale one.
#'
#' @section Control arguments:
#' Set these through [cier_score()]'s `control`.
#' * `resample` -- `TRUE` (default) for RPR, `FALSE` for deterministic PR.
#' * `n_resamples` -- positive whole number of random split-halves averaged for RPR.
#'   Default `25`. Unused when `resample = FALSE`.
#' * `seed` -- optional integer for RPR's splits, applied locally so the caller's random
#'   state is restored. `NULL` (default) draws from the ambient stream. [cier_score()]'s
#'   own `seed` gives this index its own substream, so passing one here is only needed to
#'   pin the splits independently of the rest of the call.
#'
#' @section What this catches:
#' Random, alternating, and opposite-pattern responding whose within-scale halves diverge.
#'
#' @section What this misses:
#' Invariant responding -- a constant keyed row has no across-scale variance and abstains.
#' Catch those with [cier_longstring] and [cier_irv].
#'
#' @references
#' Jackson, D. N. (1976). The appraisal of personal reliability. Paper presented
#' at the meeting of the Society of Multivariate Experimental Psychology,
#' University Park, PA.
#'
#' Goldammer, P., Stöckli, P. L., Annen, H., & Schmitz-Wilhelmy, A. (2024). A
#' comparison of conventional and resampled personal reliability in detecting
#' careless responding. *Behavior Research Methods*, 56, 8831–8851.
#' \doi{10.3758/s13428-024-02506-0}
#'
#' @name cier_personal_reliability
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_personal_reliability <- function(d, resample = TRUE, n_resamples = 25L,
                                       seed = NULL) {
  check_flag(resample, "resample", call = d$call)
  check_count(n_resamples, "n_resamples", call = d$call)
  if (!is.null(seed)) check_int(seed, "seed", call = d$call)
  items <- check_items(d$items, d$k, min_scales = 2L, call = d$call,
                       response_names = colnames(d$responses))
  keyed <- apply_split_half_keying(d$responses, items, call = d$call)
  blocks <- scale_block_indices(items)
  warn_two_scale_consistency(blocks, call = d$call)
  if (!resample) {
    out <- kernel_personal_reliability(keyed, blocks)
    return(list(value = out$value, reason = split_half_reasons(out$cause)))
  }
  out <- kernel_rpr(keyed, blocks, n_resamples, seed)
  list(value = out$value, reason = split_half_reasons(out$cause),
       # The score is the mean over the constructions that came out finite, so a respondent
       # below `n_constructions` was averaged over fewer splits than the index is defined on.
       # Nothing in the value says so, and RPR is what the caller would abstain on.
       diagnostics = list(n_constructions = n_resamples, n_finite = out$n_finite))
}


# ---- the pairing family ------------------------------------------------------

#' Psychometric synonyms
#'
#' The Pearson correlation, within a respondent, across the item pairs that are strongly
#' *positively* correlated in the whole sample -- the synonyms (Meade & Craig, 2012).
#' Careless answers decouple near-synonymous items and drive the correlation toward zero,
#' so the suspicious tail is the lower one.
#'
#' @details
#' Synonym pairs are item pairs whose whole-sample inter-item correlation exceeds
#' `critical_r`. Pairing uses the responses as given, with no reverse-scoring, so a
#' reverse-keyed item is never a synonym -- it may be an antonym instead (see
#' [cier_psychant]). The score is the single correlation across all qualifying pairs'
#' stacked values.
#'
#' `critical_r` is a property of the inventory, and `0.60` is Meade & Craig's published
#' number applied verbatim. **Expect it to refuse on a broad inventory, and read that as
#' an answer.** Items loading around `0.60` on their factor correlate at about `0.36`, so
#' a perfectly well-behaved scale can contain no qualifying pair at all -- and the refusal
#' gets *more* likely as your sample grows, because sampling noise stops pushing marginal
#' pairs over the threshold. A respondent with fewer complete pairs than `min_pairs`
#' (default three), or with zero-variance pair values, abstains for a different reason, and
#' the two are reported apart.
#'
#' **Why the index does not simply lower `critical_r` until pairs appear.** Lowering it
#' does not buy signal, it buys *pairs*: pairs at `0.40` share at most 16% of their
#' variance, and a within-person correlation over pairs like that cannot be told from
#' noise -- so an automatic relaxation would trade an honest refusal for a number that
#' looks like an answer. It would also be a search wearing a constant's clothes, and a
#' fixed published number is what makes your result comparable with the studies that used
#' it. Run `0.50` and `0.40` as a **sensitivity ladder you choose in advance** instead:
#' [cier_psychsyn_critval()] shows what each rung buys, and `control` re-scores at the one
#' you decide on.
#'
#' **On a contaminated sample** the inter-item correlations shrink and fewer pairs clear
#' `critical_r`, so the index abstains most readily exactly when carelessness is highest.
#' `reference` discovers the pairs on a clean source while every respondent is still
#' scored on the full sample. Pairs are estimated from the sample either way, so a data
#' set stacking two administrations by one person lets that person shape the pairs they
#' are judged against; cier holds no respondent id, so de-duplicate before scoring. The
#' same caveat applies to every index that estimates a reference from the sample.
#' [cier_synonym_pairs()] lists the qualifying pairs and [cier_psychsyn_critval()] sweeps
#' the threshold.
#'
#' **Reported beside every score** ([cier_score()]'s `$diagnostics`, and its `print()` /
#' `summary()`): the realised pair count and the strongest in-tail inter-item correlation.
#' Without them an all-`NA` column cannot be told from a scoring failure. The *strongest*
#' correlation is the one reported because it is defined even when no pair qualifies --
#' which is the case the diagnostic exists for. `pair_rule` records which of the two rules
#' below produced the score, and `n_pairs_observed` how many of the pair set each
#' respondent answered both halves of -- a score over four pairs and a score over forty
#' are the same number on the record and are not the same evidence.
#'
#' @section Control arguments:
#' Set these through [cier_score()]'s `control`.
#' * `critical_r` -- the inter-item correlation a pair must exceed, a number in `(0, 1)`.
#'   Default `0.60` (Meade & Craig, 2012).
#' * `reference` -- optional clean source for pair discovery only. `NULL` (default)
#'   discovers pairs on the scored sample. Otherwise a logical mask or integer row
#'   indices selecting a clean subset, or a separate clean sample with the same items and
#'   at least three rows.
#' * `top_pairs` -- the **relative** pair rule, off by default. `NULL` (default) uses
#'   `critical_r`. A whole number takes that many strongest pairs whatever their strength;
#'   `"matched"` takes 5% of the candidate pairs, floored at 5 and capped at 30. Use it to
#'   compare two instruments at equal pair counts rather than at equal thresholds. **It
#'   cannot decline**: with pairs available it returns them even when the best is
#'   `r = 0.2`, so it never tells you the inventory has no synonyms. Report it as a
#'   comparator beside the `critical_r` result, never in place of it. `"matched"` counts
#'   the pairs of the unit being scored, so under `by = "scale"` a short scale and a long
#'   one get different counts -- give a whole number instead when the columns of one call
#'   are what you want held equal.
#' * `min_pairs` -- how many pairs a respondent must have answered **both** halves of for
#'   their correlation to be reported. Default `3`, the point at which a correlation stops
#'   being arithmetic on two points, and the lowest value accepted. Raising it is a real
#'   decision rather than a formality: under random responding a three-pair correlation has
#'   sd 0.707 and falls below -0.5 about a third of the time, against a fifth of the time at
#'   five pairs, so the respondents with the fewest observed pairs crowd the suspicious tail
#'   whatever their effort was. `$diagnostics$n_pairs_observed` carries each respondent's
#'   own count, so you can see how far above the floor a score sits.
#'
#' @section What this catches:
#' Random, and partial or changepoint responding.
#'
#' @section What this misses:
#' Invariant responding -- a constant row abstains rather than scoring. It also needs
#' genuine synonym pairs to exist. Pair it with [cier_longstring] and [cier_irv].
#'
#' @section Outside the evidence base:
#' `top_pairs` alone. The evidence base behind this package's defaults scores the index at
#' `critical_r`; nothing in it measures how a top-*m* pair set behaves under
#' contamination. The index at its default is inside that evidence base.
#'
#' @references
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437–455. \doi{10.1037/a0028085}
#'
#' @name cier_psychsyn
#' @family cier methods
#' @seealso [cier_score()], which computes it; [cier_synonym_pairs()] and
#'   [cier_psychsyn_critval()] for the pairing diagnostics
NULL

score_psychsyn <- function(d, critical_r = 0.60, reference = NULL, top_pairs = NULL,
                           min_pairs = 3L) {
  score_pairing(d, critical_r, reference, "syn", top_pairs, min_pairs)
}


#' Psychometric antonyms
#'
#' The Pearson correlation, within a respondent, across the item pairs that are strongly
#' *negatively* correlated in the whole sample -- the antonyms. A careful respondent
#' answers genuine antonyms in opposition; a careless respondent's answers decouple toward
#' zero, so the suspicious tail is the upper one. The mirror of [cier_psychsyn] (Meade &
#' Craig, 2012).
#'
#' @details
#' Antonym pairs are item pairs whose whole-sample inter-item correlation is below
#' `-critical_r`. Pairing uses the responses as given -- reverse-scoring would collapse
#' exactly the negative correlations this index is looking for. `critical_r` is supplied as
#' a positive magnitude applied to the negative tail, matching [cier_psychsyn] and the
#' pairing diagnostics so one threshold means the same pair strength either way.
#'
#' If no two items oppose each other strongly enough, every respondent abstains with a
#' warning; so does a respondent with fewer complete pairs than `min_pairs` (default three)
#' or with zero-variance pair values. `reference` moves pair discovery to a clean source,
#' as for [cier_psychsyn]. The
#' realised pair count and the strongest in-tail correlation are reported beside every
#' result, so an all-`NA` column can be told from a scoring failure.
#'
#' @section Control arguments:
#' Set these through [cier_score()]'s `control`.
#' * `critical_r` -- positive magnitude in `(0, 1)` applied to the negative tail. Default
#'   `0.60` (Meade & Craig, 2012).
#' * `reference` -- optional clean source for pair discovery only, as for
#'   [cier_psychsyn].
#' * `top_pairs` -- the relative pair rule applied to the negative tail, off by default
#'   and unable to decline, as for [cier_psychsyn].
#' * `min_pairs` -- the observed-pair floor, default `3`, as for [cier_psychsyn].
#'
#' @section What this catches:
#' Random, and partial or changepoint responding.
#'
#' @section What this misses:
#' Invariant responding -- a constant row abstains. It also needs genuine antonym pairs to
#' exist, which usually means forward / reverse item pairs. Pair it with [cier_longstring]
#' and [cier_irv].
#'
#' @section Outside the evidence base:
#' The antonym form is not scored by the evidence base behind this package's defaults,
#' which scores the synonym form ([cier_psychsyn]) instead. So cier can say what this index
#' computes and not how well it detects anything. The asymmetry is not cosmetic: a strong
#' negative inter-item correlation usually means a forward / reverse item pair, so on a
#' forward-keyed instrument the pair set is empty and every respondent abstains, and where
#' it is not empty the index is reading the keying structure as much as the content.
#'
#' @references
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437–455. \doi{10.1037/a0028085}
#'
#' @name cier_psychant
#' @family cier methods
#' @seealso [cier_score()], which computes it; [cier_synonym_pairs()] and
#'   [cier_psychsyn_critval()] for the pairing diagnostics
NULL

score_psychant <- function(d, critical_r = 0.60, reference = NULL, top_pairs = NULL,
                           min_pairs = 3L) {
  score_pairing(d, critical_r, reference, "ant", top_pairs, min_pairs)
}

# THE PAIRING FAMILY'S CONTRACT, and what a maintainer must not break from elsewhere.
#
# THE PAIR RULE IS ABSOLUTE BY DEFAULT AND THE THRESHOLD NEVER RELAXES ITSELF. An
# automatic fall-back when the published `critical_r` finds nothing is a search wearing a
# constant's clothes: it converts a refusal into a number and tells nobody. `top_pairs` is
# off by default for the same reason -- it cannot decline. WHICH rule produced a score is
# therefore recorded on the diagnostics rather than inferred from the arguments.
#
# THE MINIMUM-PAIRS FLOOR COUNTS SELECTED PAIRS, not candidates, and counting the pool
# would let a selection below the floor through. `min_pairs` sets it and CANNOT go below
# three, where a correlation stops being arithmetic on two points; raising it is a real
# decision about who crowds the suspicious tail rather than a formality (see ?cier_psychsyn).
# It is applied TWICE against different quantities, and both are needed: the pair SET is
# checked once for the whole column, since a set below the floor can score nobody, and each
# respondent's OWN observed pairs are checked in the kernel. Each case carries its own
# reason, distinct from the zero-pair one and from each other.
#
# BOTH DIAGNOSTICS TRAVEL UNCONDITIONALLY (`n_pairs`, `strongest_r`), because without them
# an all-NA pairing column is indistinguishable from a scoring failure. The STRONGEST
# in-tail correlation is the one reported rather than the minimum or the median over the
# qualifying pairs, which are undefined in exactly the zero-pair case it exists for. See
# ?cier_psychsyn for what a user is told about all of this.
score_pairing <- function(d, critical_r, reference, pairing, top_pairs = NULL,
                          min_pairs = 3L) {
  check_open_unit(critical_r, "critical_r", call = d$call)
  check_count(min_pairs, "min_pairs", min = 3L, call = d$call)
  top_pairs <- resolve_top_pairs(top_pairs, d$call)
  cor_mat <- resolve_pairing_cor(d$responses, reference, d$call)
  strongest <- strongest_pairing_cor(cor_mat, identical(pairing, "ant"))
  set <- resolve_pair_set(cor_mat, critical_r, pairing, top_pairs)
  n_pairs <- nrow(set$pairs)
  out <- kernel_psychsyn(d$responses, critical_r, pairing, pairs = set$pairs,
                         min_pairs = min_pairs)
  reason <- if (n_pairs == 0L) {
    if (identical(set$rule, "absolute")) {
      warn_no_pairs(pairing, critical_r, strongest, call = d$call)
    } else {
      "no item pair has a defined correlation, so none can be selected"
    }
  } else if (n_pairs < min_pairs) {
    detail <- if (identical(set$rule, "absolute")) {
      if (n_pairs == 1L) "pair clears critical_r" else "pairs clear critical_r"
    } else {
      sprintf("candidate pair%s to select from", if (n_pairs == 1L) "" else "s")
    }
    sprintf("only %d %s; a within-person correlation needs %d here (`min_pairs`)",
            n_pairs, detail, min_pairs)
  } else {
    abstain_reasons(out$cause, c(
      "fewer observed item pairs than `min_pairs`",
      "one side of this respondent's pairs does not vary"
    ))
  }
  list(value = out$value, reason = reason,
       # `n_pairs` is the pair SET; `n_pairs_observed` is how many of it each respondent
       # answered both halves of, which is the quantity the floor is applied to and the only
       # way to see how far above the floor a score actually sits.
       diagnostics = list(n_pairs = n_pairs, critical_r = critical_r,
                          strongest_r = strongest, pair_rule = set$rule,
                          n_candidate_pairs = set$n_candidate,
                          min_pairs = min_pairs, n_pairs_observed = out$n_pairs))
}


# ---- profile distance --------------------------------------------------------

#' Mahalanobis distance
#'
#' Each respondent's squared Mahalanobis distance \eqn{D^2} of their response vector from
#' the sample centroid (Curran, 2016), with the covariance estimated pairwise. A profile
#' far from the multivariate centre has a large \eqn{D^2}, so the suspicious tail is the
#' upper one. This is the classical estimator, which is what the literature uses; there is
#' no robust (MCD) variant.
#'
#' @details
#' \eqn{D^2} is unchanged by any nonsingular linear map of the columns, so reverse-keying
#' and per-item rescaling do not move it and the index takes no item metadata.
#'
#' **Partial rows.** A respondent's missing items are mean-imputed so the row is scored,
#' but the observed terms are still weighted by the full inverse covariance, which
#' over-flags partial rows under inter-item correlation. The index warns when any scored
#' row carries a mean-imputed item; re-run on complete cases as a sensitivity check.
#'
#' **Read it with its sample size, which is why the sample size is reported beside it.**
#' \eqn{D^2} obeys \eqn{D^2_i \le (n-1)^2/n} whatever the data, because the centroid it is
#' measured from includes the respondent being measured. Against an expectation of
#' \eqn{J(n-1)/n} that leaves a usable range of only \eqn{(n-1)/J} -- about 2, 5 and 10
#' times the expectation at *n* = 100, 250 and 500 on a 50-item survey. So every column
#' this index produces carries its realised `n`, `n_items`, `max_observed`,
#' `max_possible`, `expected` and `usable_range` in `$diagnostics`, and `print()` renders
#' them. The compression is an artefact of small *n*, not a property of the index, and
#' must be reported with its *n*. The bound is the *complete-data* identity, so on a block
#' with any missing response `max_possible` and `usable_range` are `NA` and nothing is
#' printed: the pairwise covariance this index falls back to does not obey it, and a
#' distance above its own stated ceiling is worse than no ceiling.
#'
#' **Computing it per scale is what buys the range back**, because the same *n* then meets
#' a much smaller *J*: at *J* = 20 the same three sample sizes give roughly 5, 12.5 and 25
#' times the expectation. [cier_score()]'s `by = "scale"` recomputes the whole thing --
#' the centroid, the covariance, the \eqn{n > J + 1} floor and the ratio above -- on each
#' scale's own items, never inheriting the survey's. Where `items` declares no `scale`
#' column there is nothing to recompute on, so a survey-level abstention is final there.
#'
#' **The floor is *n* > *J* + 1, and the two ways it fails are different.** The sample
#' covariance has rank `min(n - 1, J)`, so at *n* at or below *J* it is singular and every
#' respondent abstains with that reason -- a clean abstention, not an error, which is what
#' a 458-item instrument administered to 342 people gets. At *n* = *J* + 1 exactly it
#' inverts, and every respondent then sits on the \eqn{(n-1)^2/n} ceiling to within
#' floating-point noise: a score that exists and separates nobody. Nothing abstains there,
#' because nothing has failed -- the number that gives it away is the `usable_range` in
#' `$diagnostics`, which is exactly 1 when *n* = *J* + 1. That is what the range is
#' reported for.
#'
#' An all-`NA` respondent abstains. Where no distance is computable for anyone -- fewer
#' than two respondents carry data, a singular covariance, or a pairwise covariance made
#' indefinite by heavy or structured missingness -- every respondent abstains with the
#' reason recorded.
#'
#' @section What this catches:
#' Multivariate outliers: response profiles inconsistent with the sample's covariance
#' structure, including some random and patterned responding, and invariant responding
#' whose keyed deviation points away from the general factor.
#'
#' @section What this misses:
#' Invariant responding whose deviation points *along* the general factor -- the cheapest
#' direction in Mahalanobis units.
#'
#' **And on invariant responding the index can invert**, which is worse than missing it.
#' The centroid and the covariance are estimated from the same sample being screened, so
#' straightliners pull the reference onto themselves and their distances end up *below*
#' everybody else's. Measured with straightlining planted in simulated data (500
#' respondents, 30 items), the median distance of the careless rows was 13.0 against 30.0
#' for the careful ones at 5% prevalence, 4.9 against 31.6 at 10% and 2.7 against 35.5 at
#' 20%. An upper-tail cut at a 5% review budget then removed mostly careful people: 96% of
#' those it flagged were careful at 5% prevalence, and all of them at 10% and 20%. Scored
#' against a *clean* reference the same rows separate at AUC 0.78 throughout, so what fails
#' is the self-estimation rather than the distance. A low distance is not evidence of care:
#' read it beside an index of within-person variability ([cier_irv], [cier_longstring]).
#'
#' @references
#' Curran, P. G. (2016). Methods for the detection of carelessly invalid
#' responses in survey data. *Journal of Experimental Social Psychology*, 66,
#' 4–19. \doi{10.1016/j.jesp.2015.07.006}
#'
#' @name cier_mahalanobis
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

# What a D^2 has to be read against, carried beside every value the index produces.
# Classical MD obeys D^2 <= (n-1)^2/n whatever the data, because the centroid it is
# measured from includes the respondent being measured; against an expectation of
# J(n-1)/n that leaves a usable range of only (n-1)/J. The compression is a property of
# the SAMPLE SIZE rather than of the index, so the realised n/J and the realised maximum
# travel with the score instead of being turned into a caveat on it -- and their ratio is
# the whole argument for taking the distance per scale, where the same n meets a much
# smaller J.
# THE CEILING IS THE COMPLETE-DATA ESTIMATOR'S, so it is withheld on an incomplete block
# rather than reported as one. The kernel estimates the covariance pairwise and zero-fills
# the centred missing cells, and that estimator is not the one the identity is derived for:
# with a third of the cells missing the observed distances run past the closed form
# (measured 65.4 against a ceiling of 58.0), so printing it there would show a maximum above
# its own ceiling and a "usable range" computed from an identity that does not hold.
mahalanobis_range <- function(value, n_items, n, complete = TRUE) {
  scored <- value[!is.na(value)]
  list(n_items = n_items, n = n,
       max_observed = if (length(scored) == 0L) NA_real_ else max(scored),
       max_possible = if (complete) mahalanobis_max(n) else NA_real_,
       expected = n_items * (n - 1) / n,
       usable_range = if (complete) (n - 1) / n_items else NA_real_)
}

score_mahalanobis <- function(d) {
  res <- kernel_mahalanobis(d$responses)
  reason <- NULL
  if (!identical(res$status, "ok")) {
    reason <- mahalanobis_abstain_reason(res$status, nrow(d$responses),
                                         ncol(d$responses))
    # A degenerate covariance is a fact about the data worth saying out loud, not only
    # recording: the remedy is different for each cause.
    msg <- c(paste0("Mahalanobis distance is undefined: ", reason, "."),
             "i" = "Every respondent abstains; the reason travels with the scores.")
    if (identical(res$status, "indefinite_covariance")) {
      msg <- c(msg, "i" = paste0("Heavy or structured missingness can make the pairwise ",
                                 "covariance inconsistent; consider scoring complete ",
                                 "cases or reducing missingness."))
    }
    cier_warn("cier_warning_singular_covariance", msg,
              data = list(reason = res$status), call = d$call)
  }
  warn_partial_rows(res$value, d$responses, call = d$call)
  list(value = res$value, reason = reason,
       diagnostics = mahalanobis_range(res$value, ncol(d$responses),
                                       nrow(d$responses), !anyNA(d$responses)))
}

# Why Mahalanobis could answer for nobody, in the words of the failure that stopped it.
# `n` and `n_items` are required rather than defaulted: only the dimension cause reads them,
# but it names the REQUIREMENT rather than the symptom, and a defaulted call would render
# that sentence with NA counts in it instead of failing.
mahalanobis_abstain_reason <- function(status, n, n_items) {
  switch(
    status,
    underdetermined_covariance = sprintf(
      paste("the covariance is underdetermined: %d respondents for %d items, where the",
            "distances need at least %d"),
      n, n_items, n_items + 2L
    ),
    singular_covariance   = "the covariance matrix is singular",
    indefinite_covariance = "the pairwise covariance is not positive definite",
    "fewer than two respondents have data"
  )
}

# Warn once when partial (mean-imputed) rows are scored. Inert on abstaining statuses.
warn_partial_rows <- function(value, responses, call = rlang::caller_env()) {
  scored <- !is.na(value)
  n_partial <- sum(scored & rowSums(is.na(responses)) > 0L)
  if (n_partial == 0L) {
    return(invisible(NULL))
  }
  n_scored <- sum(scored)
  cier_warn(
    "cier_warning_partial_rows",
    c("{n_partial} of {n_scored} scored respondent{?s} had one or more missing \\
       items, mean-imputed before scoring.",
      "i" = "The observed terms are still weighted by the full inverse covariance \\
             and referred to the same chi-square reference, so partial rows are \\
             over-flagged under inter-item correlation.",
      "i" = "Re-run on complete cases as a sensitivity check."),
    data = list(n_partial = n_partial, n_scored = n_scored), call = call
  )
  invisible(NULL)
}


#' Person-total correlation
#'
#' The Pearson correlation between a respondent's item responses and the per-item means
#' across the whole sample -- the "group-determined item difficulties" of Donlon & Fischer
#' (1968), reported as `r_pbis`. A careless pattern decouples from the group profile and
#' drives the correlation toward zero, so the suspicious tail is the lower one.
#'
#' @details
#' Item-total form: the per-item mean is taken over all respondents including the scored
#' one, which is numerically near-identical to the item-rest leave-one-out variant on real
#' data and far cheaper. Unlike the split-half consistency indices it also works on a
#' single scale.
#'
#' **It reads the responses as given, and that is not a formality.** The raw-input and
#' keyed-input versions are different statistics. Across fifteen archived questionnaire
#' datasets they gave literally identical scores on the seven that are forward-keyed
#' throughout, correlated .990 down to .779 on seven more, and reached **-0.16** (Spearman
#' -0.36) on the fifteenth -- a mixed-format instrument keyed at facet level. That is not
#' attenuation. It is a **sign reversal**, and this index's suspicious tail is
#' directional, so there the keyed input does not weaken the index: it inverts which
#' respondents it accuses. Losing a little power and flagging the wrong people are
#' different failures, and only the second is worth fixing the input over.
#'
#' The literature computes it on the responses as given. Reading it keyed would also score
#' a straightliner as strongly *consistent* -- their keyed row has non-zero variance at any
#' positive inter-item correlation, and the suspicious tail here is the lower one. On the
#' responses as given a straightliner's row is constant, so they abstain instead, at every
#' keying balance.
#'
#' A respondent answering fewer than three items, or whose answered responses have zero
#' variance, abstains, with which of the two on `$reason`. When all item means are equal
#' every respondent abstains.
#'
#' **A battery mixing response widths withdraws this index.** The item-mean vector and the
#' respondent's own row both step up at the wider block, which displaces the whole
#' distribution -- measured at about +0.5 on a 5/9 battery. Detection survives that, but the
#' conventional `< 0` rule and every comparison of levels across data sets do not, because
#' the number is no longer the registered statistic. Score each same-format block on its
#' own, or use `by = "scale"` where your scales are each of one width.
#'
#' @section What this catches:
#' Random and partial / changepoint responding, and idiosyncratic patterns (diagonal,
#' alternating) whose profile diverges from the sample's item-mean profile.
#'
#' @section What this misses:
#' Invariant responding of any flavour -- a constant row has no variance, so it abstains
#' at every keying balance. Pair it with [cier_longstring] and [cier_irv].
#'
#' @references
#' Donlon, T. F., & Fischer, F. E. (1968). An index of an individual's agreement
#' with group-determined item difficulties. *Educational and Psychological
#' Measurement*, 28(1), 105–113. \doi{10.1177/001316446802800110}
#'
#' Curran, P. G. (2016). Methods for the detection of carelessly invalid
#' responses in survey data. *Journal of Experimental Social Psychology*, 66,
#' 4–19. \doi{10.1016/j.jesp.2015.07.006}
#'
#' @name cier_person_total
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_person_total <- function(d) {
  out <- kernel_person_total(d$responses)
  list(value = out$value,
       reason = abstain_reasons(out$cause, c(
         "fewer than three answered items",
         "no variance in this respondent's answers or in the matching item means"
       )))
}


# ---- the person-fit family ---------------------------------------------------

#' Normed polytomous Guttman-error count (Gnormed)
#'
#' Each respondent's normed polytomous Guttman-error score (Emons, 2008; Molenaar, 1991).
#' Ordering the item-steps by descending popularity, a Guttman error endorses a less
#' popular step while missing a more popular one; the count is normed by the maximum
#' possible given the respondent's total step score. Aberrant patterns score high, so the
#' suspicious tail is the upper one. The score is nonparametric: it fits no item response
#' model.
#'
#' @details
#' Reverse-keyed items are reflected with `(min + max) - x` and then recoded to the
#' `0..(Ncat - 1)` contract, so supply the responses as collected and declare the reverse
#' items through `items`. The closed form scores a single category count
#' `Ncat = max - min + 1`, so every item must share the same `max - min` span -- the base
#' may differ, so a `1..5` and a `0..4` item score together. Mixed-format data is a skip
#' with a reason rather than an error.
#'
#' Item-step popularities are undefined when a scale end never occurs, so the
#' complete-case block must attain both the declared `min` and `max`.
#'
#' Computed on complete cases, so any missing cell excludes a respondent. With fewer than
#' two complete respondents, or fewer than three items, every respondent abstains.
#'
#' @section The Monte-Carlo null, and why you must ask for it:
#' This index's registered cut-off rule is `"mc_null"` (Niessen et al. 2016): a tail
#' quantile of the same statistic scored on *simulated careful respondents*, so the flag
#' rate is a finding about your sample rather than a share you chose. Only the index can
#' build that reference sample -- it needs the scored block, the category counts and the
#' rule for constant vectors -- so it is generated here and travels with the scores.
#'
#' It is **off by default**, because scoring should not pay for a cut-off you may not use:
#' generating it costs one model fit plus one scoring pass over the simulated rows, measured
#' at 17--37 ms, which is 0.2x to 1.6x the cost of scoring the sample itself. Ask for it with
#' `control = list(cier_gnormed = list(null_reps = 1000))`, and pass [cier_score()]'s `seed`
#' to fix the simulation. [cier_find_cutoff()] then offers `"mc_null"` on that column and
#' logs a refusal naming the option when the null is absent. Its cut-off is a *bagged*
#' quantile, so give [cier_find_cutoff()] a `seed` as well.
#'
#' @section Certification:
#' **This index answers for a straightliner instead of abstaining, and the answer usually
#' reads as care.** A constant keyed vector carries no information about how the
#' respondent ordered the item-steps, but the index scores it anyway: no abstention, no
#' warning. That is worse than a miss, because it reads as positive evidence, and it is
#' invisible in an abstention count. [cier_score()] records those respondents per
#' respondent in `$certified` so you can look at what it said about them.
#'
#' **Where the answer lands depends on the instrument, so look rather than assume.** When
#' the items differ little in how readily they are endorsed, a constant vector is
#' error-free against the step ordering and scores the best possible `0`. The more the
#' item popularities spread, the more inversions a constant vector accumulates: measured
#' on a 20-item, 5-option construction, a midpoint straightliner scored `0.00` with equal
#' item difficulties, `0.004` under mild spread (still the 0th sample percentile), and
#' `0.28` under strong spread -- the *most* aberrant respondent in that sample. So the
#' blind spot is real on a homogeneous instrument and can invert on a heterogeneous one.
#'
#' This is the reason the panel spans families: the consistency indices abstain on exactly
#' the rows this one answers for, and the sequence indices see them plainly.
#'
#' @section What this catches:
#' Aberrant, inconsistent patterns -- random and some patterned responding -- with many
#' Guttman reversals.
#'
#' @section What this misses:
#' Invariant responding -- and not by abstaining, which is what makes it the panel's
#' worst blind spot: see Certification. Pair it with [cier_longstring] and [cier_irv].
#'
#' @references
#' Niessen, A. S. M., Meijer, R. R., & Tendeiro, J. N. (2016). Detecting careless
#' respondents in web-based questionnaires: Which method to use? *Journal of
#' Research in Personality*, 63, 1–11. \doi{10.1016/j.jrp.2016.04.010}
#'
#' Emons, W. H. M. (2008). Nonparametric person-fit analysis of polytomous item
#' scores. *Applied Psychological Measurement*, 32(3), 224–247.
#'
#' Molenaar, I. W. (1991). A weighted Loevinger H-coefficient extending Mokken
#' scaling to multicategory items. *Kwantitatieve Methoden*, 12(37), 97–117.
#'
#' @name cier_gnormed
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_gnormed <- function(d, null_reps = 0L, seed = NULL) {
  check_count_nonneg(null_reps, "null_reps", call = d$call)
  if (!is.null(seed)) check_int(seed, "seed", call = d$call)
  items <- check_items_personfit(d$items, d$k, call = d$call,
                                 response_names = colnames(d$responses))
  keyed <- apply_split_half_keying(d$responses, items, call = d$call)
  res <- kernel_gnormed(keyed, items$ncat, items$min, d$call)
  # Certification is a property of the STEP counts, so it is read off the zero-based
  # coding the kernel scores rather than off the reflected responses: with per-item scale
  # bases the two are not the same row.
  steps <- keyed - rep(items$min, each = nrow(keyed))
  list(value = res$value, reason = gnormed_abstain_reason(res$abstain),
       certified = certified_rows(steps, res$value),
       diagnostics = list(
         ncat = items$ncat,
         null_scores = personfit_null_diagnostic(
           res, null_reps, seed, perfect = "allowed",
           score = function(null) gnormed_scores(null, res$ncat)
         )
       ))
}

gnormed_abstain_reason <- function(abstain) {
  if (is.null(abstain)) {
    return(NULL)
  }
  switch(
    abstain$kind,
    few_items = sprintf("fewer than three items (%d)", abstain$n),
    sprintf("fewer than two complete respondents (%d)", abstain$n)
  )
}

# The respondents an index ANSWERED for on a row that carried nothing for it to read: the
# scored row is constant, and the index returned a value instead of abstaining. Both
# halves are needed. The constant row is why the answer carries no information about the
# respondent; returning one anyway is what makes it invisible, since an abstention would
# have said so. What the answer then IS is left on `$value` to be looked at, deliberately:
# on a battery whose items differ little in how readily they are endorsed it is the best
# possible value, but the more the item popularities spread the further up the scale a
# constant row lands, so hard-coding "best possible" here would silently stop reporting
# the case on exactly the batteries where it behaves differently.
certified_rows <- function(steps, value) {
  rng <- matrixStats::rowRanges(steps, na.rm = TRUE)
  constant <- is.finite(rng[, 1L]) & rng[, 1L] == rng[, 2L]
  constant & !is.na(value)
}


#' Polytomous person scalability (Ht)
#'
#' Each respondent's person-scalability coefficient Ht (Sijtsma & Meijer, 1992; Molenaar,
#' 1991) -- Loevinger's scalability coefficient H in the transposed, person space.
#' Aberrant patterns scale poorly against the sample's item ordering, so the suspicious
#' tail is the lower one. The score is nonparametric: it fits no item response model.
#'
#' @details
#' A closed form in `O(n * k)` time and memory, without materialising the person-by-person
#' matrix. Reverse-keyed items are reflected with `(min + max) - x` first; only
#' reverse-keyed items need a `max`, and category counts may be heterogeneous with no
#' ceiling, so wide and mixed-width scales score directly.
#'
#' Person scalability only means something when items differ in how readily they are
#' endorsed -- that ordering is what a respondent's pattern is scaled against. Where every
#' item is endorsed about equally, Ht sits near zero for everyone and separates nobody.
#'
#' **Fewer than three items abstains**, and that floor is why: the coefficient is a ratio
#' over item *pairs*, so two items leave exactly one pair and the ratio carries no
#' scalability content -- while the arithmetic still returns a number, on a block where
#' every other index has already withdrawn. That matters at `by = "scale"`, where two-item
#' scales are common and a lone Ht value would be read as evidence rather than as the
#' artefact it is. The realised item count travels with every column, in
#' `$methods$n_items`.
#'
#' Computed on complete cases, so any missing cell excludes a respondent. A fully-answered
#' zero-variance row is structurally unscalable and abstains, which is the complement of
#' [cier_gnormed], where the same row is certified. If fewer than two respondents are
#' complete, or fewer than two vary, every respondent abstains.
#'
#' @section What this catches:
#' Aberrant, inconsistent response patterns -- random and patterned responding -- that
#' scale poorly against the sample's item ordering.
#'
#' @section What this misses:
#' Invariant responding, on which it abstains rather than scoring. Pair it with
#' [cier_longstring] and [cier_irv].
#'
#' @section Outside the evidence base:
#' This index is not scored by the evidence base behind this package's defaults, which
#' carries [cier_gnormed] as its person-fit member. So cier can say what Ht computes and
#' not how well it detects anything. The two read different things -- Ht how well a
#' respondent scales against the others, Gnormed how far their pattern departs from the
#' item-step ordering -- so neither substitutes for the other, and a disagreement between
#' them is not evidence that one is right.
#'
#' @references
#' Niessen, A. S. M., Meijer, R. R., & Tendeiro, J. N. (2016). Detecting careless
#' respondents in web-based questionnaires: Which method to use? *Journal of
#' Research in Personality*, 63, 1–11. \doi{10.1016/j.jrp.2016.04.010}
#'
#' Sijtsma, K., & Meijer, R. R. (1992). A method for investigating the
#' intersection of item response functions in Mokken's nonparametric IRT model.
#' *Applied Psychological Measurement*, 16(2), 149–157.
#'
#' Molenaar, I. W. (1991). A weighted Loevinger H-coefficient extending Mokken
#' scaling to multicategory items. *Kwantitatieve Methoden*, 12(37), 97–117.
#'
#' @name cier_ht
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_ht <- function(d, null_reps = 0L, seed = NULL) {
  check_count_nonneg(null_reps, "null_reps", call = d$call)
  if (!is.null(seed)) check_int(seed, "seed", call = d$call)
  items <- check_items_ht(d$items, d$k, call = d$call,
                          response_names = colnames(d$responses))
  # Person scalability is a ratio over item PAIRS, so two items leave exactly one pair and
  # the ratio has no scalability content left in it -- yet the arithmetic still returns a
  # number where every other index on a two-item block abstains. On a short scale that
  # number would be the only one on the record, which reads as evidence rather than as the
  # artefact it is. The floor is a property of the index, so it binds at every resolution.
  if (d$k < 3L) {
    return(list(
      value = rep(NA_real_, d$n),
      reason = sprintf(paste("fewer than three items (%d); person scalability is a ratio",
                             "over item pairs and two items leave one"), d$k)
    ))
  }
  # forward_range = FALSE: the kernel zero-bases globally and tolerates heterogeneous
  # category counts, so only a reverse item's declared range is a contract.
  keyed <- apply_split_half_keying(d$responses, items, call = d$call,
                                   forward_range = FALSE)
  res <- kernel_ht(keyed, call = d$call)
  list(value = res$value, reason = ht_reason(res),
       # Ht flags LOW scalability, and a constant vector is unscalable rather than
       # maximally scalable, so its null excludes perfect vectors where Gnormed's allows
       # them. The two are not interchangeable nulls.
       diagnostics = list(
         null_scores = personfit_null_diagnostic(
           res, null_reps, seed, perfect = "excluded", score = ht_scores
         )
       ))
}

# One sentence for the whole column where the block itself could not be built, and one per
# respondent where it could: the two are alternatives, since a column nobody was scored in
# has no per-respondent causes to distinguish.
ht_reason <- function(res) {
  if (!is.null(res$abstain)) {
    return(ht_abstain_reason(res$abstain))
  }
  abstain_reasons(res$cause, c(
    "this respondent left an item unanswered (person scalability is scored complete-case)",
    "no variance in this respondent's keyed answers"
  ))
}

ht_abstain_reason <- function(abstain) {
  if (is.null(abstain)) {
    return(NULL)
  }
  switch(
    abstain$kind,
    few_items = sprintf("fewer than two items (%d)", abstain$n),
    few_complete = sprintf("fewer than two complete respondents (%d)", abstain$n),
    sprintf("fewer than two respondents vary (%d)", abstain$n)
  )
}


# ---- the timing family -------------------------------------------------------

#' Total survey completion time
#'
#' The whole-survey completion time in seconds, one per respondent (Ward & Meade, 2023;
#' Huang et al., 2012). Low totals flag speeding, so the suspicious tail is the lower one.
#' There is no response matrix and no arithmetic: the value *is* the time.
#'
#' @details
#' Supply the times through [cier_score()]'s `seconds` argument, as a bare numeric vector
#' with one strictly positive entry per respondent; `NA` abstains. A percentile cutoff on
#' this score is scale-invariant, but a literal one is in seconds, so confirm the export's
#' unit.
#'
#' @section What this catches:
#' Respondents who rushed the whole survey -- the canonical speeder profile, and the
#' strongest single signal on fully-careless protocols.
#'
#' @section What this misses:
#' Within-survey speeding bursts (a respondent who races only the second half keeps a
#' plausible total), and careless respondents who took their time: completion time is a
#' floor on effort, not a content check. Biemann et al. (2025) report that 46-80% of
#' whole-survey straightliners pass a 2 s/item screen. Pair it with a response-content
#' index and with [cier_page_time].
#'
#' @section Outside the evidence base:
#' Timing is not scored by the evidence base behind this package's defaults, and the
#' reason is a limit on the evidence rather than a doubt about the index. Detection
#' accuracy is measured against rows whose carelessness is known, which usually means
#' planting careless *responses* in a row -- and such a row keeps the completion time of
#' the careful person it came from. A planted design therefore holds no careless timings
#' to detect, and any accuracy it reported for a timing index would describe how the data
#' was built. Scoring timing needs data where the careless behaviour and its clock are both
#' genuine. So cier can say what this measures and not how well it detects anything.
#'
#' @references
#' Ward, M. K., & Meade, A. W. (2023). Dealing with careless responding in survey
#' data. *Annual Review of Psychology*, 74, 577-596.
#' \doi{10.1146/annurev-psych-040422-045007}
#'
#' Huang, J. L., Curran, P. G., Keeney, J., Poposki, E. M., & DeShon, R. P.
#' (2012). Detecting and deterring insufficient effort responding to surveys.
#' *Journal of Business and Psychology*, 27(1), 99-114.
#'
#' @name cier_total_time
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_total_time <- function(d) {
  check_seconds(d$seconds, call = d$call)
}


#' Rapid pages
#'
#' The number of survey pages a respondent answered too fast to be plausible: pages whose
#' mean per-item time (the page total divided by the page's item count) falls below
#' `min_seconds` (Bowling, Huang, Brower & Bragg, 2023). More rapid pages flag
#' carelessness, so the suspicious tail is the upper one.
#'
#' @details
#' Supply the payload through [cier_score()]'s `page_seconds` and `items_per_page`.
#' `page_seconds` is a respondents-by-pages matrix of per-page total times in seconds;
#' `items_per_page` gives each page's declared item count in the same column order (not
#' the number of answered cells) and divides the page total into a per-item rate -- pass
#' `rep(1, ncol())` for an already per-item rate. A page time must be non-negative (`0` is
#' maximal speeding evidence); `NA` marks an untimed page contributing no evidence, and a
#' respondent with every page untimed abstains.
#'
#' Times must be in **seconds**: a millisecond export flags no one and a minutes export
#' flags everyone, with a warning. The `2` s/item floor is an absolute rule, not an
#' empirical percentile -- a respondent below it is rapid regardless of the sample.
#'
#' A page is a contiguous block of columns, so this payload cannot be read alongside an
#' administration order that varies from respondent to respondent: every respondent then
#' saw a different partition.
#'
#' @section Control arguments:
#' Set this through [cier_score()]'s `control`.
#' * `min_seconds` -- single finite number at or above `0`; the per-item time below which
#'   a page counts as rapid. Default `2` (Bowling et al., 2023).
#'
#' @section What this catches:
#' Within-survey speeding bursts that [cier_total_time]'s whole-survey floor misses --
#' racing later pages while the whole-survey total still looks plausible.
#'
#' @section What this misses:
#' Slow careless responding, which never trips the rapid-page threshold. Pair it with a
#' response-content index and with [cier_total_time] for the whole-survey floor.
#'
#' @section Outside the evidence base:
#' Timing is not scored by the evidence base behind this package's defaults, for the
#' reason given under [cier_total_time]: a row whose responses were replaced keeps the
#' careful timings it came with, so a planted design holds no careless timings to detect.
#' So cier can say what this counts and not how well it detects anything. The `2` s/item
#' floor is a published convention applied verbatim, not a level calibrated here.
#'
#' @references
#' Bowling, N. A., Huang, J. L., Brower, C. K., & Bragg, C. B. (2023). The quick
#' and the careless: The construct validity of page time as a measure of
#' insufficient effort responding to surveys. *Organizational Research Methods*,
#' 26(2), 323-352. \doi{10.1177/10944281211056520}
#'
#' Huang, J. L., Curran, P. G., Keeney, J., Poposki, E. M., & DeShon, R. P.
#' (2012). Detecting and deterring insufficient effort responding to surveys.
#' *Journal of Business and Psychology*, 27(1), 99-114.
#'
#' @name cier_page_time
#' @family cier methods
#' @seealso [cier_score()], which computes it
NULL

score_page_time <- function(d, min_seconds = 2) {
  check_number(min_seconds, "min_seconds", lower = 0, call = d$call)
  page_seconds <- check_page_seconds(d$page_seconds, call = d$call)
  items_per_page <- check_items_per_page(d$items_per_page, ncol(page_seconds),
                                         call = d$call)
  value <- kernel_page_time(page_seconds, items_per_page, min_seconds)
  warn_all_pages_rapid(value, min_seconds, call = d$call)
  value
}

# Warn when EVERY scored respondent raced at least one page. At 100% the usual cause is
# not a careless sample but a unit mismatch -- times exported in minutes put every
# per-item mean below the threshold. Read off the score rather than off a flag rate, so
# it fires where the mistake is, before any cutoff is chosen.
warn_all_pages_rapid <- function(value, min_seconds, call = rlang::caller_env()) {
  scored <- !is.na(value)
  if (!any(scored) || !all(value[scored] >= 1)) {
    return(invisible(NULL))
  }
  hint <- if (min_seconds == 2) {
    "This usually means the times are not in seconds -- minutes or another unit \\
     make every per-item mean fall below {.arg min_seconds}. Check the export's \\
     unit; per-page totals are expected in seconds."
  } else {
    "With {.arg min_seconds} set to {min_seconds}, either the times are not in \\
     seconds (a unit mismatch pushes every per-item mean below the threshold) or \\
     {min_seconds} s per item is high relative to your page times. Check the \\
     export's unit -- per-page totals are expected in seconds -- and that \\
     {.arg min_seconds} is the threshold you intend."
  }
  cier_warn(
    "cier_warning_all_flagged",
    c("Every scored respondent raced at least one page.", "i" = hint),
    data = list(n_scored = sum(scored)), call = call
  )
  invisible(NULL)
}
