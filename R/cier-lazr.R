#' Laz.R first-order Markov predictability C/IER index
#'
#' Computes each respondent's Laz.R score (Biemann, Koch-Bayram, Meier-Barthold &
#' Aguinis, 2025): the count-weighted average probability with which the previous
#' answer predicts the next. Over each response sequence it builds the
#' transition-count matrix \eqn{T} and its row-normalised probability matrix \eqn{P}:
#' \deqn{\mathrm{Laz.R} = \frac{\sum_{i,j} P_{ij}\,T_{ij}}{n_{\mathrm{trans}}}}
#' A respondent who repeats a predictable pattern (straightlining, locking,
#' diagonal-lining, seesaw) scores high, so high values flag carelessness. Computed on
#' the raw response row in administration order -- no reverse-keying or scale blocking.
#'
#' @details
#' **Cutoff.** Respondents at or above the resolved cutoff are flagged. The default is
#' the upper `fpr` quantile of the scores (95th percentile, the Biemann et al.
#' convention); this flags at least `fpr` of respondents, not a calibrated
#' false-positive rate. Override mutually exclusively with `fpr`, a literal `cutoff`,
#' or `cutoff_method = "chord"` (the sample-specific knee their companion app deploys:
#' sort the scores, draw the chord from the lowest to the highest, and cut at the score
#' furthest below it). On a strongly bimodal sample the knee can flag a majority --
#' legitimate for a low-quality panel, but cier warns when it flags more than half; for
#' a fixed top-tail share prefer `fpr`.
#'
#' **Integer anchors.** Laz.R is a first-order Markov chain over discrete anchors, so
#' responses must be integer-coded (non-integer input errors). Invariant to anchor
#' count and scale base.
#'
#' **Missing data.** A transition counts only when both endpoints are present; a
#' missing response drops the two transitions it touches, and the denominator is the
#' valid-transition count. A respondent with fewer than two valid transitions abstains
#' (`value`, `flagged` are `NA`), since a lone transition gives the uninformative `1`.
#' Recode numeric missing codes (`99`, `-9`) to `NA` first, else they score as anchors.
#'
#' **Assumptions.** Columns are read as an ordered sequence on a common response scale,
#' so the index is meaningful only in administration order with the same options
#' throughout. Biemann et al. recommend at least 20 items; score each same-format block
#' of a mixed-format survey in a separate call.
#'
#' Not part of the default battery. It needs no payload beyond `responses`, so nothing
#' signals intent -- opt in with `cier_screen(methods = )`, where it shares the
#' `straightlining` vote with [cier_longstring()], [cier_irv()] and
#' [cier_autocorrelation()] rather than adding a fourth reading of the same construct.
#'
#' @section What this catches:
#' Predictable / repetitive responding -- straightlining, locking, diagonal-lining,
#' seesaw / alternating patterns. Not useful against uniform random responding (low
#' Laz.R by design); pair it with [cier_irv()], [cier_mahalanobis()], or
#' [cier_psychsyn()].
#'
#' @param responses Numeric matrix (or data.frame / tibble, coerced internally) of
#'   integer-coded responses, one row per respondent, one column per item, in
#'   administration order. `NA` marks a missing response.
#' @param fpr Optional upper-tail mass for the percentile cutoff; `NULL` (default) uses
#'   `0.05`, else a finite number in `(0, 1)`. Mutually exclusive with `cutoff`,
#'   `cutoff_method = "chord"`.
#' @param cutoff Optional literal cutoff on the Laz.R score, finite in `[0, 1]`.
#'   Mutually exclusive with `fpr`, `cutoff_method = "chord"`. Or `"none"` for scores
#'   with no cutoff at all.
#' @param cutoff_method How to cut when no literal `cutoff` is given: `"percentile"`
#'   (default, the upper `fpr` quantile) or `"chord"`, the sample-specific knee of the
#'   sorted scores -- the score of maximum distance below the chord joining the lowest
#'   and highest score, the rule Biemann et al.'s companion app deploys. `"chord"`
#'   abstains (`NA` cutoff, with a warning) when fewer than three finite scores remain
#'   or all scores are equal, and is mutually exclusive with `fpr` and `cutoff`.
#'
#' @template return-cier-index
#'
#' @references
#' Biemann, T., Koch-Bayram, I. F., Meier-Barthold, M., & Aguinis, H. (2025).
#' Using Markov chains to detect careless responding in survey research.
#' *Organizational Research Methods*, 28(4), 543-568.
#' \doi{10.1177/10944281251334778}
#'
#' @seealso [cier_autocorrelation()], [cier_longstring()]
#' @family indirect indices
#' @export
#' @examples
#' # The 44 BFI items are the first 44 columns of the bundled example data.
#' out <- cier_lazr(bfi_careless[, 1:44])
#' out
#' head(as.data.frame(out))
cier_lazr <- function(responses, fpr = NULL, cutoff = NULL,
                      cutoff_method = "percentile") {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  check_integer_responses(responses, call = call)
  check_choice(cutoff_method, "cutoff_method", c("percentile", "chord"), call = call)
  use_chord <- identical(cutoff_method, "chord")
  # Validate each cutoff knob, then reject any pair (the three are mutually exclusive).
  if (!is.null(fpr)) check_open_unit(fpr, "fpr", call = call)
  check_cutoff(cutoff, lower = 0, upper = 1, call = call)
  knobs <- list(fpr = fpr, cutoff = cutoff,
                cutoff_method = if (use_chord) cutoff_method else NULL)
  assert_single_cutoff(knobs, call = call)
  row <- cier_method_spec("cier_lazr")
  value <- kernel_lazr(responses, call = call)
  if (cutoff_none(cutoff)) {
    return(score_only_index(value, row))
  }
  # Literal `cutoff` or the chord knee is an explicit override; `NULL` lets the shared
  # percentile tail resolve the `fpr` default.
  override <- if (!is.null(cutoff)) {
    cutoff
  } else if (use_chord) {
    resolve_chord_cutoff(value, call = call)
  } else {
    NULL
  }
  # The chord knee arrives as `cutoff`, so tag its provenance explicitly.
  provenance <- if (use_chord) list(method = "chord", rate = NA_real_) else NULL
  resolve_index_cutoff(value, row, fpr, override, provenance = provenance,
                       call = call)
}
