# The cier_gate_spec object: a validated, printable description of WHICH gates license a
# cut and on what terms, built by cier_gate() and accepted as cier_cutoff()'s `gate`
# argument. Mirrors R/cutoff-spec.R -- every knob a gate takes lives here, so gating adds
# no argument to any index wrapper.

new_cier_gate_spec <- function(stages, rule, alpha, min_count, min_prop, min_sep,
                               B, frac, min_jaccard, seed, max_n, fallback_share) {
  structure(
    list(stages = stages, rule = rule, alpha = alpha, min_count = min_count,
         min_prop = min_prop, min_sep = min_sep, B = B, frac = frac,
         min_jaccard = min_jaccard, seed = seed, max_n = max_n,
         fallback_share = fallback_share),
    class = "cier_gate_spec"
  )
}

is_cier_gate_spec <- function(x) {
  inherits(x, "cier_gate_spec")
}

# Validate `stages`: a non-empty, duplicate-free subset of the gate vocabulary. Order does
# not matter -- the gated path applies them in its own fixed order -- so it is normalised
# here and two specs naming the same gates are identical().
gate_spec_stages <- function(stages, call) {
  known <- cier_gate_stages()
  # Everything but the opt-in resampling check, which refits the selector B times.
  stages <- stages %||% setdiff(known, "stability")
  ok <- is.character(stages) && length(stages) > 0L && !anyNA(stages) &&
    anyDuplicated(stages) == 0L
  if (!ok) {
    cier_abort(
      "cier_error_input",
      c("{.arg stages} must name at least one gate, without repeats.",
        "i" = "Available gates: {.val {known}}. For no gating at all pass \\
               {.code gate = FALSE} to {.fn cier_cutoff} instead."),
      data = list(arg = "stages", observed = stages), call = call
    )
  }
  reject_unknown_keys(stages, known, "stages", "gate", call = call)
  known[known %in% stages]
}

# Refuse a knob whose gate this spec does not run. Same policy as cier_cutoff()'s unknown
# hyperparameters, for the same reason: a setting that cannot bite is indistinguishable
# from a typo, and silently ignoring it leaves the call saying one thing and the gate
# doing another. `any = TRUE` for a knob that bites if ANY of its gates runs -- `seed`
# serves both of the ones that draw.
gate_spec_relevant <- function(value, name, needed, stages, call, any = FALSE) {
  runs <- if (any) base::any(needed %in% stages) else all(needed %in% stages)
  if (is.null(value) || runs) {
    return(invisible(NULL))
  }
  cier_abort(
    "cier_error_input",
    c("{.arg {name}} sets the {.val {needed}} gate{?s}, which this spec does not run.",
      "i" = "This spec runs {.val {stages}}."),
    data = list(arg = name, observed = stages), call = call
  )
}

#' Describe which gates license a cut
#'
#' Builds a `cier_gate_spec`: a portable description of the checks a cutoff must pass
#' before it is allowed to stand. Pass it as [cier_cutoff()]'s `gate` argument, or pass
#' `gate = TRUE` for these defaults.
#'
#' @details
#' **A gate is neither an index nor a cutoff.** It produces no score and no threshold. It
#' answers one prior question -- *is a separable careless mode present at all?* -- and its
#' only power is to withhold permission to cut. Gating is a property of the *spec* rather
#' than of a selector, so "does gating help here?" is one argument changed on an otherwise
#' identical call.
#'
#' **The gated path.** The cutoff rule you named is resolved first. Then:
#'
#' 1. the **shape licence** (`"dip"`, `"bic"`) asks whether the scores hold more than one
#'    mode at all;
#' 2. the **minimum-tail veto** (`"min_tail"`) asks whether the flag set that cutoff
#'    produces is big enough, and stands clear enough of the bulk, to act on;
#' 3. the **stability check** (`"stability"`) asks whether the same respondents are
#'    flagged when the sample is resampled.
#'
#' Where any of them says no, cier cuts the `fallback_share` percentile instead and
#' records that it did -- `print()` says so, and the index carries `fallback_used`. So a
#' gated cut is one of two things and never silently either: the rule you asked for, or a
#' review budget standing in for it.
#'
#' | gate | asks | needs |
#' |---|---|---|
#' | `"dip"` | do the scores reject unimodality at `alpha`? | **diptest** |
#' | `"bic"` | does a two-component normal mixture beat a one-component fit? | **mclust** |
#' | `"min_tail"` | is the flagged tail large enough and separated enough? | -- |
#' | `"stability"` | does the cut reproduce under resampling? | -- |
#'
#' **What gating costs.** A cutoff that flags nobody fails the minimum-tail test, so
#' gating a robust fence (`"mad"`, `"adjbox"`) on a clean sample replaces its honest "the
#' tail holds nobody" with a percentile cut that flags `fallback_share` of the sample.
#' That is the gated rule working as specified, and it is the reason to be able to switch
#' it off. The one case cier exempts is a cutoff that is non-finite by construction --
#' `"conformal"` when `alpha` is unattainable -- whose empty flag set is a guarantee and
#' is kept.
#'
#' **When a gate cannot be run at all**, because its engine package is not installed, the
#' cutoff is unresolved (`NA`, so every flag is `NA`) rather than falling back. Falling
#' back there would make the realised flag rate a property of which packages are installed
#' rather than of your data.
#'
#' **Three constants here have no literature behind them.** `min_count`, `min_prop` and
#' `min_sep` are heuristics, they control no error rate, and they govern the whole of the
#' minimum-tail veto. They are arguments rather than buried constants for exactly that
#' reason. `min_jaccard` is the same: Hennig's (2007) 0.7 rule of thumb was proposed for
#' cluster stability, not for threshold stability.
#'
#' **`"conformal"` can never be gated.** Reading the scores being cut in order to license
#' the cut destroys the exchangeability its guarantee rests on; `cier_cutoff("conformal",
#' gate = TRUE)` is a permanent error rather than a missing feature.
#'
#' @param stages Which gates to run: any of `"dip"`, `"bic"`, `"min_tail"`,
#'   `"stability"`. `NULL` (default) runs the first three -- `"stability"` refits the
#'   selector `B` times and is opt-in. Order is normalised; the gated path applies them in
#'   the order above.
#' @param rule How the two shape gates combine: `"any"` (default) licenses a cut when
#'   either finds a separable mode, `"all"` only when both do. Meaningful only with both
#'   `"dip"` and `"bic"` in `stages`, and a typed error otherwise.
#' @param alpha Level for the dip test of unimodality, a number in `(0, 1)` (`0.05` by
#'   default, the Hartigan convention). A calibrated level, not a review budget: it is the
#'   rate at which a genuinely unimodal sample is called multimodal.
#' @param min_count,min_prop Size floor for the flagged tail: a flag set clears it with at
#'   least `min_count` respondents (`5`) **or** at least a `min_prop` share of them
#'   (`0.005`). Count or share, because the count rule is what makes the veto sensible at
#'   n = 200 and the share rule what makes it sensible at n = 40,000.
#' @param min_sep How far the innermost flagged respondent must sit from the median, in
#'   MADs scaled to robust SDs (`3`). `0` accepts any separation, which switches this half
#'   of the veto off.
#' @param B,frac Resampling budget for `"stability"`: `B` subsamples (`200`) of `frac` of
#'   the scores (`0.5`), drawn without replacement.
#' @param min_jaccard Mean Jaccard agreement between the full-sample flag set and the
#'   resampled ones below which `"stability"` withholds its licence, in `[0, 1]` (`0.7`).
#' @param seed Seed for the gates that draw random numbers -- `"stability"`'s subsamples,
#'   and `"bic"`'s fit above 2,000 scores, where **mclust** initialises from a random
#'   subsample of its own. `NULL` (default) draws from the ambient stream, which leaves a
#'   large-sample BIC verdict free to differ between runs; pass one to reproduce. The
#'   caller's `.Random.seed` is left byte-identical either way. A typed error when
#'   `stages` runs neither of those two gates, since it could then set nothing.
#' @param max_n Cap on the number of scores `"bic"` fits, a whole number of at least 10,
#'   or `Inf` (default) for no cap. Capping makes the gate more conservative -- the
#'   two-component likelihood advantage grows with the fit size faster than its penalty
#'   does -- so it is a declared sensitivity variant rather than a speed-up.
#' @param fallback_share Review budget the percentile fallback cuts when a gate withholds
#'   its licence, a number in `(0, 1)`. `NULL` (default) matches the cutoff spec's own
#'   `share` where it has one, and is `0.05` otherwise.
#'
#' @return A `cier_gate_spec`. Pass it as `gate =` to [cier_cutoff()]; `print()` describes
#'   it.
#'
#' @references
#' Hartigan, J. A., & Hartigan, P. M. (1985). The dip test of unimodality. *The Annals of
#' Statistics*, 13(1), 70-84. \doi{10.1214/aos/1176346577}
#'
#' Hennig, C. (2007). Cluster-wise assessment of cluster stability. *Computational
#' Statistics & Data Analysis*, 52(1), 258-271. \doi{10.1016/j.csda.2006.11.025}
#'
#' Politis, D. N., Romano, J. P., & Wolf, M. (1999). *Subsampling*. Springer.
#' \doi{10.1007/978-1-4612-1554-7}
#'
#' Schwarz, G. (1978). Estimating the dimension of a model. *The Annals of Statistics*,
#' 6(2), 461-464. \doi{10.1214/aos/1176344136}
#'
#' Scrucca, L., Fop, M., Murphy, T. B., & Raftery, A. E. (2016). mclust 5: Clustering,
#' classification and density estimation using Gaussian finite mixture models. *The R
#' Journal*, 8(1), 289-317.
#'
#' @family orchestration
#' @export
#' @examples
#' # The default gated path, on an upper-tail index. The knee stands only if the
#' # scores reject unimodality (or a two-component mixture wins) and the tail it
#' # cuts is big enough to act on; otherwise the 5% percentile is cut instead --
#' # which is what happens here, and the index says so.
#' if (requireNamespace("diptest", quietly = TRUE) &&
#'     requireNamespace("mclust", quietly = TRUE)) {
#'   cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("chord", gate = TRUE))
#' }
#'
#' # The shape licence without the expensive half, and a stricter tail floor.
#' cier_gate(stages = c("dip", "min_tail"), min_count = 20, min_sep = 4)
#'
#' # Ask instead whether the cut reproduces under resampling. This refits the
#' # selector B times, which is why it is not on by default.
#' cier_gate(stages = "stability", B = 50, seed = 1)
cier_gate <- function(stages = NULL, rule = NULL, alpha = NULL, min_count = NULL,
                      min_prop = NULL, min_sep = NULL, B = NULL, frac = NULL,
                      min_jaccard = NULL, seed = NULL, max_n = NULL,
                      fallback_share = NULL) {
  call <- rlang::current_env()
  stages <- gate_spec_stages(stages, call)
  shape <- cier_gate_shape_stages()
  gate_spec_relevant(rule, "rule", shape, stages, call)
  gate_spec_relevant(alpha, "alpha", "dip", stages, call)
  gate_spec_relevant(max_n, "max_n", "bic", stages, call)
  for (nm in c("min_count", "min_prop", "min_sep")) {
    gate_spec_relevant(get(nm), nm, "min_tail", stages, call)
  }
  for (nm in c("B", "frac", "min_jaccard")) {
    gate_spec_relevant(get(nm), nm, "stability", stages, call)
  }
  gate_spec_relevant(seed, "seed", c("bic", "stability"), stages, call, any = TRUE)
  if (!is.null(rule)) check_choice(rule, "rule", cier_gate_rules(), call = call)
  if (!is.null(alpha)) check_open_unit(alpha, "alpha", call = call)
  if (!is.null(min_count)) check_count(min_count, "min_count", call = call)
  if (!is.null(min_prop)) check_open_unit(min_prop, "min_prop", call = call)
  # `0` is admitted and switches the separation half of the veto off, exactly as
  # `cier_cutoff("mad", z = 0)` is admitted and puts its fence on the median.
  if (!is.null(min_sep)) check_number(min_sep, "min_sep", lower = 0, call = call)
  if (!is.null(B)) check_count(B, "B", call = call)
  if (!is.null(frac)) check_open_unit(frac, "frac", call = call)
  if (!is.null(min_jaccard)) {
    check_number(min_jaccard, "min_jaccard", lower = 0, upper = 1, call = call)
  }
  if (!is.null(seed)) check_int(seed, "seed", call = call)
  # `Inf` is the documented "no cap" and is the default, so check_number()'s finiteness
  # requirement has to be stepped around for it rather than applied to it.
  if (!is.null(max_n) && !identical(max_n, Inf)) {
    check_number(max_n, "max_n", lower = 10, whole = TRUE, call = call)
  }
  if (!is.null(fallback_share)) {
    check_open_unit(fallback_share, "fallback_share", call = call)
  }
  new_cier_gate_spec(
    stages = stages, rule = rule %||% cier_gate_rules()[[1L]], alpha = alpha %||% 0.05,
    min_count = min_count %||% 5L, min_prop = min_prop %||% 0.005,
    min_sep = min_sep %||% 3, B = B %||% 200L, frac = frac %||% 0.5,
    min_jaccard = min_jaccard %||% 0.7, seed = seed, max_n = max_n %||% Inf,
    fallback_share = fallback_share
  )
}

# What each gate asks, in one clause, for print().
gate_spec_headline <- function(stage) {
  switch(
    stage,
    dip       = "dip: do the scores reject unimodality?",
    bic       = "bic: does a two-component mixture beat one component?",
    min_tail  = "min_tail: is the flagged tail large enough, and clear of the bulk?",
    stability = "stability: does the cut reproduce under resampling?",
    # switch must stay exhaustive over cier_gate_stages(); fail loudly.
    cier_abort(
      "cier_error_state",
      "No headline for gate {.val {stage}}.",
      data = list(arg = "stages", observed = stage)
    )
  )
}

# The settings each requested gate will run under, for print(); one line per gate, and
# nothing at all for a gate this spec does not run.
gate_spec_settings <- function(x) {
  lines <- c(
    if ("dip" %in% x$stages) sprintf("alpha = %s", format(x$alpha)),
    if ("bic" %in% x$stages && is.finite(x$max_n)) {
      sprintf("max_n = %s", format(x$max_n))
    },
    if ("min_tail" %in% x$stages) {
      sprintf("min_count = %s, min_prop = %s, min_sep = %s", format(x$min_count),
              format(x$min_prop), format(x$min_sep))
    },
    if ("stability" %in% x$stages) {
      sprintf("B = %s, frac = %s, min_jaccard = %s", format(x$B), format(x$frac),
              format(x$min_jaccard))
    }
  )
  if (length(lines) == 0L) NULL else sprintf("Set: %s.", paste(lines, collapse = "; "))
}

#' Print a cier gate spec
#'
#' @param x A `cier_gate_spec`, as returned by [cier_gate()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_gate_spec <- function(x, ...) {
  shape <- intersect(cier_gate_shape_stages(), x$stages)
  # No cutoff spec is in hand here, so an unset `fallback_share` can only be described,
  # not resolved -- the default it falls back to comes from the registry, never a literal.
  fallback <- if (is.null(x$fallback_share)) {
    paste0("a percentile instead, at the cutoff spec's own share (",
           format(percentile_default_share()), " where it has none)")
  } else {
    paste0("the ", format(x$fallback_share), " percentile instead")
  }
  settings <- gate_spec_settings(x)
  combine <- if (identical(x$rule, "any")) {
    "either gate licenses the cut"
  } else {
    "both gates must license the cut"
  }
  seed <- if (is.null(x$seed)) "NULL -- the ambient stream" else format(x$seed)
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier_gate_spec")
    cli::cli_text("Gates, in the order they are applied:")
    cli::cli_ul(vapply(x$stages, gate_spec_headline, character(1L)))
    if (length(shape) == 2L) {
      cli::cli_text("Shape rule: {x$rule} -- {combine}.")
    }
    if (!is.null(settings)) cli::cli_text("{settings}")
    cli::cli_text("Where a gate withholds its licence: cut {fallback}, and record \\
                   that it did.")
    if (any(c("bic", "stability") %in% x$stages)) {
      cli::cli_text("Draws random numbers: seed = {seed}.")
    }
    cli::cli_alert_info("Pass as {.code gate =} to {.fn cier_cutoff}.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
