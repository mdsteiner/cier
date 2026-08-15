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
#                   only names a cause it actually knows.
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
# Keying stays inside the scorer that keys, not in the routing, because the same
# validator owns both: `items` is read for `scale` / `ncat` / `min` / `max` and for the
# range contract in one pass, and splitting the reflection away from the validation that
# licenses it would leave two places to disagree about what a reverse item is.
#
# NO SCORER RESOLVES A CUTOFF, and none returns a flag. A score and a threshold are
# separate decisions; apply_flag() is the only producer of flags.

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
#' @section What this catches:
#' Predictable, repetitive responding of every kind -- straightlining, locking,
#' diagonal-lining, and seesaw / alternating patterns.
#'
#' @section What this misses:
#' Random responding of any flavour, which lands at the low, safe end by design. Pair it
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
  kernel_lazr(d$responses, call = d$call)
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
#' no scale blocking. Low variability flags carelessness, so the suspicious tail is the
#' lower one.
#'
#' @details
#' Blank items are dropped. A respondent with fewer than two answered items has no defined
#' standard deviation and abstains; a constant respondent with at least two items scores
#' `0`.
#'
#' On a battery mixing response widths the row mean sits between the blocks, so every
#' respondent picks up the level gap as variability -- score homogeneous subsets
#' separately there.
#'
#' @section What this catches:
#' Straightlining and midpoint responding, which compress the response range.
#'
#' @section What this misses:
#' Random responding, which inflates variability rather than compressing it, and
#' marginal-preserving random responding with ordinary variance.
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
#' @section What this catches:
#' Random, alternating, and opposite-pattern responding whose within-scale halves diverge.
#'
#' @section What this misses:
#' Invariant responding -- pure straightlining and midpoint locking abstain on a constant
#' keyed row rather than scoring. Catch those with [cier_longstring] and [cier_irv].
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
  kernel_even_odd(keyed, blocks)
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
#' abstains. With exactly two scorable blocks the correlation is `+1` or `-1` by
#' construction, returned with a typed warning.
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
  if (resample) {
    kernel_rpr(keyed, blocks, n_resamples, seed)
  } else {
    kernel_personal_reliability(keyed, blocks)
  }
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
#' `critical_r` is a property of the inventory: on broad personality inventories the
#' strongest inter-item correlations can fall below `0.60`, so no pair qualifies and every
#' respondent abstains with a warning. A respondent with fewer than three complete pairs,
#' or with zero-variance pair values, also abstains.
#'
#' **On a contaminated sample** the inter-item correlations shrink and no pair clears
#' `critical_r`, so the index abstains exactly when carelessness is highest. `reference`
#' discovers the pairs on a clean source while every respondent is still scored on the
#' full sample. Because `0.60` is strict, such workflows usually relax `critical_r` too.
#' [cier_synonym_pairs()] lists the qualifying pairs and [cier_psychsyn_critval()] sweeps
#' the threshold.
#'
#' @section Control arguments:
#' Set these through [cier_score()]'s `control`.
#' * `critical_r` -- the inter-item correlation a pair must exceed, a number in `(0, 1)`.
#'   Default `0.60` (Meade & Craig, 2012).
#' * `reference` -- optional clean source for pair discovery only. `NULL` (default)
#'   discovers pairs on the scored sample. Otherwise a logical mask or integer row
#'   indices selecting a clean subset, or a separate clean sample with the same items and
#'   at least three rows.
#'
#' @section What this catches:
#' Random, and partial or changepoint responding.
#'
#' @section What this misses:
#' Invariant responding -- a constant row abstains rather than scoring. It also needs
#' genuine synonym pairs to exist. Pair it with [cier_longstring] and [cier_irv].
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

score_psychsyn <- function(d, critical_r = 0.60, reference = NULL) {
  score_pairing(d, critical_r, reference, "syn")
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
#' warning; so does a respondent with fewer than three complete pairs or zero-variance pair
#' values. `reference` moves pair discovery to a clean source, as for [cier_psychsyn].
#'
#' @section Control arguments:
#' Set these through [cier_score()]'s `control`.
#' * `critical_r` -- positive magnitude in `(0, 1)` applied to the negative tail. Default
#'   `0.60` (Meade & Craig, 2012).
#' * `reference` -- optional clean source for pair discovery only, as for
#'   [cier_psychsyn].
#'
#' @section What this catches:
#' Random, and partial or changepoint responding.
#'
#' @section What this misses:
#' Invariant responding -- a constant row abstains. It also needs genuine antonym pairs to
#' exist, which usually means forward / reverse item pairs. Pair it with [cier_longstring]
#' and [cier_irv].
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

score_psychant <- function(d, critical_r = 0.60, reference = NULL) {
  score_pairing(d, critical_r, reference, "ant")
}

# The shared body of the two pairing indices: one correlation matrix serves discovery and
# scoring, and a zero-pair sample abstains with the actionable no-pairs warning rather
# than silently returning a vector of NAs. `n_pairs` travels as a diagnostic because it is
# the number a reader needs to judge the score -- a correlation over three pairs and one
# over forty are not the same evidence.
score_pairing <- function(d, critical_r, reference, pairing) {
  check_open_unit(critical_r, "critical_r", call = d$call)
  cor_mat <- resolve_pairing_cor(d$responses, reference, d$call)
  pairs <- find_item_pairs(d$responses, critical_r, pairing, cor_mat = cor_mat)
  value <- kernel_psychsyn(d$responses, critical_r, pairing, pairs = pairs)
  reason <- if (nrow(pairs) == 0L) {
    warn_no_pairs(pairing, critical_r, cor_mat, call = d$call)
  } else if (nrow(pairs) < 3L) {
    # A correlation needs three points, so a threshold clearing one or two pairs is a
    # different failure from clearing none -- and a caller reading "no score for this
    # respondent" would look at their respondents rather than at `critical_r`.
    sprintf("only %d pair%s clear critical_r; a within-person correlation needs three",
            nrow(pairs), if (nrow(pairs) == 1L) "" else "s")
  }
  list(value = value, reason = reason,
       diagnostics = list(n_pairs = nrow(pairs), critical_r = critical_r))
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
#' **Read it with its sample size.** \eqn{D^2} obeys \eqn{D^2_i \le (n-1)^2/n}, so against
#' an expectation of \eqn{J(n-1)/n} its usable range on a 50-item survey is only about
#' 2, 5 and 10 times the expectation at *n* = 100, 250 and 500. The compression is an
#' artefact of small *n*, not a property of the index. Computing it per scale rather than
#' per survey buys back most of the range.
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
#' direction in Mahalanobis units -- plus whatever the careless group hides from itself:
#' the centroid and the covariance are estimated from the same sample being screened, so a
#' largely careless sample weakens the index against its own majority.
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

score_mahalanobis <- function(d) {
  res <- kernel_mahalanobis(d$responses)
  reason <- NULL
  if (!identical(res$status, "ok")) {
    reason <- mahalanobis_abstain_reason(res$status)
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
       diagnostics = list(n_items = ncol(d$responses)))
}

# Why Mahalanobis could answer for nobody, in the words of the failure that stopped it.
mahalanobis_abstain_reason <- function(status) {
  switch(
    status,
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
#' keyed-input versions are different statistics, correlating about 1.00, .64 and .59 at
#' inter-item correlations of 0, .25 and .50. The literature computes it on the responses
#' as given: reading it keyed would score a straightliner as strongly *consistent* --
#' their keyed row has non-zero variance at any positive correlation, and the suspicious
#' tail here is the lower one. On the responses as given a straightliner's row is constant,
#' so they abstain instead, at every keying balance.
#'
#' A respondent answering fewer than three items, or whose answered responses have zero
#' variance, abstains. When all item means are equal every respondent abstains.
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
  # The kernel returns NA below three answered items and on zero variance.
  kernel_person_total(d$responses)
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

score_gnormed <- function(d) {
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
       diagnostics = list(ncat = items$ncat))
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

score_ht <- function(d) {
  items <- check_items_ht(d$items, d$k, call = d$call,
                          response_names = colnames(d$responses))
  # forward_range = FALSE: the kernel zero-bases globally and tolerates heterogeneous
  # category counts, so only a reverse item's declared range is a contract.
  keyed <- apply_split_half_keying(d$responses, items, call = d$call,
                                   forward_range = FALSE)
  res <- kernel_ht(keyed, call = d$call)
  list(value = res$value, reason = ht_abstain_reason(res$abstain))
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
