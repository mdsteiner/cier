#' Normed polytomous Guttman-error (Gnormed) C/IER index
#'
#' Computes each respondent's normed polytomous Guttman-error score (Emons, 2008;
#' Molenaar, 1991). Ordering the item-steps by descending popularity, a Guttman error
#' endorses a less popular step while missing a more popular one; the count is normed
#' by the maximum possible given the respondent's total step score. Aberrant patterns
#' score high -- high values flag carelessness. The score is nonparametric: it fits no
#' item response model (the default cutoff does -- see Details).
#'
#' @details
#' **Computation.** Item-step popularity positions normed by an n-independent max-plus
#' knapsack maximum. Reverse-keyed items (`items$reverse_keyed`) are reverse-scored
#' with `(min + max) - x` (`min` defaults to `1`), then recoded to the `0..(Ncat - 1)`
#' contract; supply raw responses and declare reverse items through `items`. Scores a
#' single category count (`Ncat = max - min + 1`), so every item must share the same
#' `max - min` span (the base may differ: a `1..5` and a `0..4` item score together).
#' Mixed-format data raises a typed error with a dedicated subclass, so [cier_screen()]
#' skips Gnormed rather than aborting the battery -- score homogeneous subsets
#' separately.
#'
#' **Cutoff -- a Monte-Carlo null.** A percentile rule always cuts the worst `share` of
#' a sample, whether or not anyone in it responded carelessly. This cutoff instead
#' marks the score that would be surprising for a careful respondent: it fits a
#' response model to your data -- matching each item's answer distribution and the
#' correlations between items -- simulates careful respondents from it, scores them the
#' same way, and cuts at their upper `alpha` tail. The share of your sample flagged is
#' then a finding about the sample, not a quantity you set. With `seed = NULL` the
#' cutoff and flags can vary run to run; pass an integer `seed` to fix them. Override
#' with one of `alpha` or `cutoff`.
#'
#' **How closely `alpha` is met.** On simulated samples with no careless respondents,
#' `alpha = 0.05` flagged 4.4% of them on average (2.4-7.7% across batteries of 20-60
#' items, 4-7 response options, and samples of 300 or 2000). The simulated careful
#' respondents are modelled on the sample being screened, so genuine careless answering
#' makes that model looser and the cutoff more lenient: with 5%, 20% and 40% of a
#' sample careless, the share of its *careful* respondents flagged fell to 4.1%, 3.2%
#' and 2.1%. Read `alpha` as the rate to expect on a clean sample, and a conservative
#' one on a contaminated sample -- not as a guaranteed false-positive rate.
#'
#' **The sample must span the declared scale.** Item-step popularities are undefined
#' when a scale end never occurs, so the complete-case block must attain both the
#' declared `min` and `max`. Otherwise a typed error is raised (same subclass as the
#' mixed-format case, so [cier_screen()] skips rather than aborts).
#'
#' **Abstention.** Computed on complete cases, so any missing cell excludes a
#' respondent (`value`, `flagged` are `NA`). With fewer than two complete respondents
#' or fewer than three items, every `value` is `NA`, a warning is emitted, and no one
#' is flagged.
#'
#' @section What this catches:
#' Aberrant, inconsistent patterns -- random and some patterned responding -- with
#' many Guttman reversals. Blind spot: straightlining scores a low, non-aberrant value
#' rather than abstaining, so it evades this index -- pair with [cier_longstring()] and
#' [cier_irv()].
#'
#' @template responses
#' @param items Item-metadata data.frame, one row per item aligned to the columns of
#'   `responses`. Needs an integer `max` column (largest response option) on every
#'   item, all sharing the span `max - min` (`Ncat = max - min + 1 >= 2`). Optional
#'   logical `reverse_keyed` (default none) and integer `min` (scale base, default
#'   `1`). When `responses` has column names, an optional `item` column (or matching
#'   row names) is cross-checked, so a reordered frame is a typed error.
#' @param alpha Optional nominal level for the Monte-Carlo null cutoff, a number in
#'   `(0, 1)`; `NULL` (default) uses `0.05`. Unlike the percentile family's `share`
#'   this is a calibrated level: it is read off the simulated null, not off your
#'   sample, so the realised flag rate is free to differ (see above). Mutually
#'   exclusive with `cutoff`.
#' @param cutoff Optional literal cutoff on the score, a number in `[0, 1]`;
#'   respondents at or above it are flagged. Or `"none"` for scores with no cutoff at
#'   all -- which skips the Monte-Carlo null, most of the cost of this call. Or a
#'   [cier_cutoff()] spec, to cut by a named rule instead.
#' @param seed Optional integer making the Monte-Carlo null reproducible; applied
#'   locally and restores the session's random state. `NULL` (default) draws from the
#'   ambient random stream, so cutoff and flags can vary. Ignored when `cutoff` is
#'   supplied.
#'
#' @template return-cier-index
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
#' @seealso [cier_longstring()], [cier_irv()]
#' @family person-fit indices
#' @export
#' @examples
#' # Columns 1:44 are the BFI items (5-point, 1..5); a trailing "_R" marks reverse.
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(reverse_keyed = grepl("_R$", nm), max = 5L)
#' out <- cier_gnormed(bfi_careless[, 1:44], items, seed = 1)
#' out
#' head(as.data.frame(out))
cier_gnormed <- function(responses, items, alpha = NULL, cutoff = NULL,
                         seed = NULL) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  inform_if_unkeyed(items, ncol(responses))
  items <- check_items_personfit(items, ncol(responses), call = call,
                                 response_names = colnames(responses))
  # Spelt out rather than routed through check_percentile_overrides(): Gnormed cuts
  # against a simulated null, so its rate is a calibrated `alpha`, not a `share`.
  if (!is.null(alpha)) check_open_unit(alpha, "alpha", call = call)
  check_cutoff(cutoff, lower = 0, upper = 1, call = call)
  assert_single_cutoff(list(alpha = alpha, cutoff = cutoff), call = call)
  if (!is.null(seed)) check_int(seed, "seed", call = call)
  row <- cier_method_spec("cier_gnormed")
  # Reverse-score keyed items, then score the complete-case block. The kernel returns
  # per-respondent values (NA on abstention) plus the zero-based block the
  # Monte-Carlo null regenerates from.
  responses <- apply_split_half_keying(responses, items, call = call)
  res <- kernel_gnormed(responses, items$ncat, items$min, call = call)
  # Score-only: return before the Monte-Carlo null, which is ~80% of this call's cost.
  if (cutoff_none(cutoff)) {
    return(score_only_index(res$value, row))
  }
  # The Monte-Carlo null is built from the scored block, so a spec naming it resolves
  # through a bridge rather than from the score vector.
  resolved <- spec_cutoff(cutoff, res$value, row, call = call,
                          bridges = list(mc_null = function(rate) {
                            resolve_gnormed_cutoff(res, rate, NULL, rate, seed,
                                                   call = call)
                          }))
  cutoff_value <- if (!is.null(resolved)) {
    resolved$cutoff
  } else {
    resolve_gnormed_cutoff(res, alpha, cutoff, row$default_cutoff_value, seed,
                           call = call)
  }
  flag_and_assemble(res$value, cutoff_value, row, cutoff, "mc_null",
                    if (is.null(alpha)) row$default_cutoff_value else alpha,
                    tie = resolved_tie(resolved),
                    provenance = resolved$provenance, call = call)
}
