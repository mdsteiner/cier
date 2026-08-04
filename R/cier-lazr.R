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
#' the 95th sample percentile (the Biemann et al. convention). Override mutually
#' exclusively with `share`, a literal `cutoff`, or `cutoff_method = "chord"` (the
#' sample-specific knee their companion app deploys: sort the scores, draw the chord from
#' the lowest to the highest, and cut at the score furthest below it). On a strongly
#' bimodal sample the knee can flag a majority -- legitimate for a low-quality panel, but
#' cier warns when it flags more than half; for a fixed top-tail share prefer `share`.
#' The knee is read off a curve, and `grid` says which one -- a choice that moves the cut,
#' so the grid walked is recorded on the result rather than left to the call.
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
#' @templateVar rivals `cutoff` and `cutoff_method = "chord"`
#' @template share-cutoff
#' @param cutoff Optional literal cutoff on the Laz.R score, finite in `[0, 1]`.
#'   Mutually exclusive with `share`, `cutoff_method = "chord"`. Or `"none"` for scores
#'   with no cutoff at all. Or a [cier_cutoff()] spec, to
#'   cut by a named rule instead.
#' @param cutoff_method How to cut when no literal `cutoff` is given: `"percentile"`
#'   (default, the upper `share` quantile) or `"chord"`, the sample-specific knee of the
#'   sorted scores -- the score of maximum distance below the chord joining the lowest
#'   and highest score, the rule Biemann et al.'s companion app deploys. `"chord"`
#'   abstains (`NA` cutoff, with a warning) when fewer than three finite scores remain
#'   or all scores are equal, and is mutually exclusive with `share` and `cutoff`.
#' @param grid,n_grid Which sorted score curve `cutoff_method = "chord"` reads its knee
#'   off: `"all"` every finite score (the default), `"unique"` the distinct scores, or
#'   `"thin"` `n_grid` evenly spaced ranks (`2000` by default, and only then). They need
#'   `cutoff_method = "chord"` -- on any other cutoff path there is no curve to grid, and
#'   supplying them is a typed error. The choice moves the cut, sometimes by a lot, so
#'   the grid actually walked is recorded on the result and shown by `print()`. See
#'   [cier_cutoff()] for the size of the effect.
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
cier_lazr <- function(responses, share = NULL, cutoff = NULL,
                      cutoff_method = "percentile", grid = NULL, n_grid = NULL) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  check_integer_responses(responses, call = call)
  check_choice(cutoff_method, "cutoff_method", c("percentile", "chord"), call = call)
  use_chord <- identical(cutoff_method, "chord")
  # Validate each cutoff knob, then reject any pair (the three are mutually exclusive).
  if (!is.null(share)) check_open_unit(share, "share", call = call)
  check_cutoff(cutoff, lower = 0, upper = 1, call = call)
  knobs <- list(share = share, cutoff = cutoff,
                cutoff_method = if (use_chord) cutoff_method else NULL)
  assert_single_cutoff(knobs, call = call)
  # The grid picks which curve the knee is read off, so it means nothing on any other
  # cutoff path -- and a spec brings its own, which honouring this one would silently
  # override.
  grid_knobs <- c(if (!is.null(grid)) "grid", if (!is.null(n_grid)) "n_grid")
  if (length(grid_knobs) > 0L && !use_chord) {
    cier_abort(
      "cier_error_input",
      c("{cli::qty(grid_knobs)}{.arg {grid_knobs}} choose{?s/} the curve the knee is \\
         read off, so {?it needs/they need} {.code cutoff_method = \"chord\"}.",
        "i" = "A {.fn cier_cutoff} spec carries its own grid: pass \\
               {.code cutoff = cier_cutoff(\"chord\", grid = )} instead."),
      # `observed` is the offending input, as everywhere else -- not `cutoff_method`,
      # which on the spec and literal paths is only its own untouched default.
      data = list(arg = "grid", method = "cier_lazr", observed = grid_knobs),
      call = call
    )
  }
  # Validated by the same helper the spec form uses, so the two spellings of one rule
  # cannot drift. Only on the chord path: the guard above already proved both knobs are
  # NULL on every other, where the helper can only return the NA pair it starts from.
  # Bound once: the row is read twice on this path (the grid knobs, then the eligibility
  # rules), and fetching it validates the whole selector registry each time.
  chord_row <- if (use_chord) cier_cutoff_spec_row("chord")
  grids <- if (use_chord) {
    # No `params`: chord takes no hyperparameters, so nothing can raise its grid floor.
    cutoff_spec_grid(chord_row, grid, n_grid, list(), call)
  } else {
    no_grid()
  }
  row <- cier_method_spec("cier_lazr")
  value <- kernel_lazr(responses, call = call)
  if (cutoff_none(cutoff)) {
    return(score_only_index(value, row))
  }
  # Literal `cutoff` or the chord knee is an explicit override; `NULL` lets the shared
  # percentile tail resolve the `share` default. The knee goes through the same eligibility
  # wrapper a spec goes through: `cutoff_method = "chord"` and `cutoff =
  # cier_cutoff("chord")` are two spellings of one rule and must not answer differently
  # about whether the scores can carry a knee at all.
  knee <- if (use_chord) {
    cut_chord <- function(v) {
      resolve_chord_cutoff(v, grids$grid, grids$n_grid, call = call)
    }
    support_vetoed_resolver(cut_chord, value, chord_row, call)(value)
  }
  override <- if (!is.null(cutoff)) {
    cutoff
  } else if (use_chord) {
    knee$cutoff
  } else {
    NULL
  }
  # The chord knee arrives as `cutoff`, so tag its provenance explicitly -- including the
  # curve it was read off, which is the whole of what makes the knee reproducible.
  provenance <- if (use_chord) {
    cutoff_provenance("chord", NA_real_, knee$grid, knee$n_grid)
  }
  resolve_index_cutoff(value, row, share, override, provenance = provenance,
                       call = call)
}
