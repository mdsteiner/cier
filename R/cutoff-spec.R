# The cier_cutoff_spec object: a validated, printable description of ONE cutoff rule,
# built by cier_cutoff() and accepted by every index wrapper (and cier_screen()) in
# place of the `cutoff` argument. Every knob a selector takes lives here, so adding a
# selector adds no wrapper argument. The registry (R/cutoff-registry.R) says which
# knobs each selector accepts; this file enforces it.

new_cier_cutoff_spec <- function(method, rate, rate_arg, tie, grid, n_grid, gate,
                                 params) {
  structure(
    list(method = method, rate = rate, rate_arg = rate_arg, tie = tie,
         grid = grid, n_grid = n_grid, gate = gate, params = params),
    class = "cier_cutoff_spec"
  )
}

is_cier_cutoff_spec <- function(x) {
  inherits(x, "cier_cutoff_spec")
}

# Validate the selector's level: at most one of `share` / `alpha` / a `...` rate, and it
# must be the name the selector actually uses -- naming a review budget `alpha` (or a
# calibrated level `share`) is the one confusion this package refuses to let pass.
# Returns the resolved level, defaulting to the registry's.
cutoff_spec_rate <- function(row, share, alpha, dots, call) {
  supplied <- c(list(share = share, alpha = alpha),
                dots[intersect(names(dots), cier_cutoff_rate_args())])
  supplied <- supplied[!vapply(supplied, is.null, logical(1L))]
  wrong <- setdiff(names(supplied), row$rate_arg)
  if (length(wrong) > 0L) {
    hint <- if (is.na(row$rate_arg)) {
      "{.val {row$method}} takes no level -- it reads the shape of the score \\
       distribution instead."
    } else {
      "{.val {row$method}} takes its level as {.arg {row$rate_arg}}."
    }
    cier_abort(
      "cier_error_input",
      c("{cli::qty(wrong)}{.arg {wrong}} {?is/are} not {?a level/levels} \\
         {.val {row$method}} accepts.",
        "i" = hint,
        "i" = "{.arg share} is a review budget, {.arg alpha} a calibrated level and \\
               {.arg frac} a multiplier on a sample statistic; they are different \\
               quantities and never interchangeable."),
      data = list(arg = wrong, method = row$method, observed = wrong),
      call = call
    )
  }
  if (length(supplied) == 0L) {
    return(row$default_rate)
  }
  rate <- supplied[[1L]]
  if (identical(row$rate_arg, "frac")) {
    check_fraction(rate, row$rate_arg, call = call)
  } else {
    check_open_unit(rate, row$rate_arg, call = call)
  }
  rate
}

# Validate the non-level hyperparameters passed through `...`: unknown names are a typed
# error rather than a silent no-op, so a misspelt knob cannot leave the selector running
# on its default.
cutoff_spec_params <- function(row, dots, call) {
  if (length(dots) == 0L) {
    return(list())
  }
  check_unique_names(names(dots), "...", call = call)
  allowed <- c(cier_cutoff_params(row),
               if (!is.na(row$rate_arg)) row$rate_arg else character(0L))
  reject_unknown_keys(names(dots), allowed, "...", "hyperparameter", call = call)
  # A NULL value IS the unset value (`spar = NULL` asks for the GCV default), so it is
  # dropped rather than stored -- the spec records what the caller chose, and print()
  # would otherwise report `spar = NULL` as a setting that changes nothing.
  kept <- setdiff(names(dots), cier_cutoff_rate_args())
  kept <- kept[!vapply(dots[kept], is.null, logical(1L))]
  if (length(kept) == 0L) {
    # `dots[character(0)]` keeps an empty names attribute, so two specs with no
    # hyperparameters would not be identical(). Normalise on the one empty list.
    return(list())
  }
  check_cutoff_params(row, dots[kept], call)
}

# Refuse a spec missing a hyperparameter the selector has no default for. Only conformal
# has one -- `calib` is the clean reference sample its cutoff is an order statistic of, and
# there is no sensible default for data. Caught here rather than abstained at resolution
# for the same reason a grid below a selector's own floor is: a spec that could only ever
# abstain describes no rule at all.
check_required_params <- function(row, params, call) {
  missing <- setdiff(cier_cutoff_required_params(row), names(params))
  if (length(missing) == 0L) {
    return(invisible(params))
  }
  calib <- "calib" %in% missing
  cier_abort(
    "cier_error_input",
    c("{.val {row$method}} needs {.arg {missing}}, and no default can stand in for \\
       {cli::qty(missing)}{?it/them}.",
      "i" = if (calib) {
        "{.arg calib} is this index's scores on a SEPARATE presumed-clean sample -- the \\
         conformal cutoff is an order statistic of those scores, and calibrating on the \\
         scores being cut is the leakage the guarantee is defined against."
      },
      "i" = if (calib) {
        "Score the clean sample with the same index and pass its {.field $value}: \\
         {.code cier_cutoff(\"conformal\", calib = cier_irv(clean, cutoff = \\
         \"none\")$value)}."
      }),
    data = list(arg = missing, method = row$method), call = call
  )
}

# Validate one optional hyperparameter with `fn`, which is one of the check_*() validators
# and is handed the value and its own name. An absent one is the selector's own default and
# is not a choice the caller made, so there is nothing to check.
check_param <- function(params, name, fn, ...) {
  if (!is.null(params[[name]])) {
    fn(params[[name]], name, ...)
  }
  invisible(NULL)
}

# The registry says WHICH hyperparameter names a selector accepts; this says what each
# one may BE. Selector kernels are pure and validate nothing, so a value that would break
# one -- a negative sensitivity, an inverting `z` -- has to be caught here.
check_cutoff_params <- function(row, params, call) {
  if (length(params) == 0L) {
    return(params)
  }
  switch(
    row$method,
    kneedle = {
      # S = 0 accepts any local maximum (the margin floor still bars a straight line);
      # a negative S would invert the sensitivity, demanding a RISE before a knee counts.
      check_param(params, "S", check_number, lower = 0, call = call)
      # smooth.spline() takes any finite bandwidth -- 5 flattens the curve to a constant,
      # which the kernel reports as no knee -- so only finiteness is enforced.
      check_param(params, "spar", check_number, call = call)
      check_param(params, "curve", check_choice, cier_cutoff_curves(), call = call)
    },
    # A negative `z` puts the upper fence BELOW the median, inverting the rule silently.
    mad = check_param(params, "z", check_number, lower = 0, call = call),
    # Same for `k`: a negative whisker multiplier folds the fence inside the box.
    adjbox = check_param(params, "k", check_number, lower = 0, call = call),
    mixture = {
      # An initial mixing weight is a probability, and both ends are degenerate: at 0 or 1
      # one component starts with no weight at all and the EM never gives it any.
      check_param(params, "pi_low", check_open_unit, call = call)
      check_param(params, "max_iter", check_count, call = call)
      # A RELATIVE tolerance: at 1 or above the first increment always clears it and the
      # fit stops after two sweeps, which is not convergence.
      check_param(params, "rel_tol", check_open_unit, call = call)
      check_param(params, "seed", check_int, call = call)
      # The cap must leave a fittable sample; below the kernel's own floor of ten it could
      # only ever abstain. `NULL` is the absent cap and the default; `Inf` spells the same
      # thing explicitly and is accepted, since `check_int()` would otherwise refuse the
      # very value the kernel itself defaults to.
      if (!identical(params$max_n, Inf)) {
        check_param(params, "max_n", check_number, lower = 10, whole = TRUE, call = call)
      }
    },
    # `calib` is data, not a knob. A character or factor vector would make every
    # is.finite() FALSE and reach the kernel as a silent "no calibration" abstention, so
    # the type is checked loudly here; how many of its entries are finite is a property of
    # the sample, and the kernel abstains on it.
    conformal = check_param(params, "calib", check_score_vector, call = call),
    # Three bins is the floor at which a peak, an interior and a tail end can coexist;
    # below it the rule could only ever abstain, which is not a spec a caller can use.
    triangle = check_param(params, "nbins", check_number, lower = 3, whole = TRUE,
                           call = call),
    # A fraction of the sorted scores. 1 searches the whole distribution, which is a
    # legitimate ask; 0 would search nothing.
    max_gap = check_param(params, "region", check_fraction, call = call),
    # A count of respondents, so at least one -- a search cap of zero is a rule that
    # cannot flag anybody.
    gesd = check_param(params, "max_out", check_count, call = call),
    # The quantile the tail model is fitted above: a probability, and both ends are
    # degenerate -- at 1 nothing exceeds it, at 0 the "tail" is the whole sample.
    gpd = check_param(params, "u_prob", check_open_unit, call = call),
    pelt = {
      # Only the information criteria that fix their own penalty value: the rest need one
      # supplied, and cier has no principled number to supply.
      check_param(params, "penalty", check_choice, cier_cutoff_penalties(), call = call)
      # A segment of at least one score. One is legal and over-segments badly (a
      # single-point segment costs nothing to fit), which is why the default is five.
      check_param(params, "minseglen", check_count, call = call)
    },
    # A count of scores. The floor is a judgement about when the empirical null becomes
    # trustworthy, not a hard requirement, so any positive count is allowed -- an
    # unfittable one abstains as `fit_failed` rather than being refused here.
    locfdr = check_param(params, "min_n", check_count, call = call),
    # switch must stay exhaustive over the selectors declaring `params`; falling through
    # would leave a hyperparameter nothing validates on its way to a kernel that
    # validates nothing either.
    cier_abort(
      "cier_error_state",
      "No hyperparameter validation for cutoff method {.val {row$method}}.",
      data = list(arg = "method", observed = row$method)
    )
  )
  params
}

# The fewest grid points THIS spec's selector can read a curve off: the registry's floor,
# raised when a hyperparameter the caller set makes the selector need more. Only pelt has
# one -- its segmentation needs a run of `minseglen` on each side of a shift, so the
# registry's 10 is the floor at the default `minseglen` and at no other setting. Kept in
# double, since an integer product overflows to NA at a large `minseglen`.
selector_min_grid <- function(row, params) {
  if (identical(row$method, "pelt") && !is.null(params$minseglen)) {
    return(max(row$min_grid, 2 * params$minseglen))
  }
  row$min_grid
}

# Validate the grid knobs. A selector that walks no sorted curve refuses both outright
# rather than accepting a knob it would ignore; one that does walk a curve always ends up
# with a grid recorded, defaulted when the caller named none -- an undeclared grid is what
# makes a curve selector under-specified in the first place.
cutoff_spec_grid <- function(row, grid, n_grid, params, call) {
  if (!row$supports_grid) {
    if (is.null(grid) && is.null(n_grid)) {
      return(no_grid())
    }
    cier_abort(
      "cier_error_input",
      c("{.val {row$method}} does not resolve on a grid, so {.arg grid} / \\
         {.arg n_grid} have nothing to set.",
        "i" = "Only a selector that walks a sorted score curve takes a grid."),
      data = list(arg = "grid", method = row$method), call = call
    )
  }
  grid <- grid %||% cier_cutoff_grids()[[1L]]
  check_choice(grid, "grid", cier_cutoff_grids(), call = call)
  # `n_grid` sizes the thinning and nothing else. Silently ignoring it elsewhere would
  # leave the call saying one thing and the resolver doing another.
  if (!identical(grid, "thin")) {
    if (!is.null(n_grid)) {
      cier_abort(
        "cier_error_input",
        c("{.arg n_grid} thins a sorted curve, but the {.val {grid}} grid walks \\
           it whole.",
          "i" = "Set {.code grid = \"thin\"} to thin to {.arg n_grid} points."),
        data = list(arg = "n_grid", method = row$method, observed = grid), call = call
      )
    }
    return(list(grid = grid, n_grid = no_grid()$n_grid))
  }
  n_grid <- n_grid %||% cier_cutoff_grid_points()
  # The floor is the SELECTOR's, not a shared three: chord needs three points to bend at
  # all, kneedle four for its smoothing spline, pelt two runs of its own `minseglen`. A
  # grid below the selector's own floor would build a spec that can only ever abstain.
  check_number(n_grid, "n_grid", lower = selector_min_grid(row, params), whole = TRUE,
               call = call)
  list(grid = grid, n_grid = as.integer(n_grid))
}

# Validate the comparator. A selector whose validity DEPENDS on one (conformal: strict, or
# the tie mass at the cut breaks its finite-sample guarantee) declares it in the registry
# and takes it whether or not the caller named it; asking for the other one is an error
# rather than a silent override. Everything else leaves NA, meaning "the index's default".
cutoff_spec_tie <- function(row, tie, call) {
  if (is.na(row$forced_tie)) {
    if (is.null(tie)) {
      return(NA_character_)
    }
    check_choice(tie, "tie", cier_flag_ties(), call = call)
    return(tie)
  }
  if (is.null(tie) || identical(tie, row$forced_tie)) {
    return(row$forced_tie)
  }
  cier_abort(
    "cier_error_input",
    c("{.val {row$method}} always cuts with {.code tie = \"{row$forced_tie}\"}, so it \\
       cannot be set the other way.",
      "i" = "The conformal p-value of a score sitting exactly ON the cutoff exceeds \\
             {.arg alpha}, so flagging it would break the finite-sample guarantee the \\
             method exists for -- and on a discrete index the tie mass at the cut is \\
             routinely large.",
      "i" = "Cut with {.val percentile} instead if the tie mass belongs inside the \\
             budget."),
    data = list(arg = "tie", method = row$method, observed = tie), call = call
  )
}

# Validate the gate. Gating is a spec field rather than something baked into a selector,
# so "does gating help?" stays a question you can answer by changing one argument. `FALSE`
# is ungated; `TRUE` is cier_gate()'s defaults; a cier_gate() spec is those defaults
# adjusted. One selector is barred from gating permanently rather than merely lacking a
# gate, and says so.
cutoff_spec_gate <- function(row, gate, call) {
  if (is.null(gate) || isFALSE(gate)) {
    return(FALSE)
  }
  if (isTRUE(gate)) {
    gate <- cier_gate()
  }
  if (!is_cier_gate_spec(gate)) {
    cier_abort(
      "cier_error_input",
      c("{.arg gate} must be {.val TRUE}, {.val FALSE}, or a {.fn cier_gate} spec.",
        "i" = "{.code gate = TRUE} runs {.fn cier_gate}'s defaults; build a spec to \\
               change which gates run or on what terms."),
      data = list(arg = "gate", method = row$method, observed = gate), call = call
    )
  }
  if (row$gate_forbidden) {
    cier_abort(
      "cier_error_input",
      c("{.val {row$method}} must never be gated.",
        "i" = "A shape gate reads the scores being cut to license the cut. That \\
               conditions the decision on the very data whose coverage is being \\
               guaranteed and destroys the exchangeability the guarantee rests on, so \\
               this is permanent rather than not-yet-implemented."),
      data = list(arg = "gate", method = row$method), call = call
    )
  }
  if (!row$gateable) {
    cier_abort(
      "cier_error_input",
      c("{.val {row$method}} cannot be gated.",
        "i" = "The gates read the scores being cut, and this rule's cutoff comes from \\
               a reference distribution that never inspects them -- there is nothing \\
               for a shape licence to license."),
      data = list(arg = "gate", method = row$method), call = call
    )
  }
  gate
}

# The review budget a gated spec's percentile fallback cuts: the caller's `fallback_share`
# when set, otherwise the SELECTOR's own share when it carries one, otherwise the
# percentile default. Matching the selector's share is what makes the gated and ungated
# arms of one call comparable; matching an `alpha` would not, since a calibrated level and
# a review budget are different quantities and a percentile at `alpha` is neither.
gate_fallback_share <- function(spec) {
  spec$gate$fallback_share %||%
    if (identical(spec$rate_arg, "share")) spec$rate else percentile_default_share()
}

# The percentile selector's own default share, read off the registry rather than written
# out again -- print.cier_gate_spec() names the same number before any data is seen, and
# the two must not be able to disagree.
percentile_default_share <- function() {
  .cier_cutoff_specs$default_rate[[match("percentile", .cier_cutoff_specs$method)]]
}

#' Describe one cutoff rule
#'
#' Builds a `cier_cutoff_spec`: a portable description of how to turn per-respondent
#' index scores into one threshold. Pass it as the `cutoff` argument of any index
#' function, or of [cier_screen()], in place of that index's own cutoff arguments. Every
#' knob a rule takes lives on the spec, so choosing a different rule never means learning
#' a different argument.
#'
#' @details
#' **The methods.** Each cuts at a different thing, and they are not substitutes: a
#' percentile cuts a share of *this* sample, a chi-square or Monte-Carlo tail cuts where
#' a careful respondent would be surprising, and a chord knee cuts where the sorted
#' scores bend.
#'
#' | `method` | cuts at | source |
#' |---|---|---|
#' | `"percentile"` | the `share` quantile of the observed scores | ranking convention |
#' | `"chisq"` | the chi-square tail at `alpha`, `df` = items | Tabachnick & Fidell (2014) |
#' | `"mc_null"` | the `alpha` tail of a null simulated from your data | Niessen et al. (2016) |
#' | `"chord"` | the knee furthest below the chord of the score curve | Biemann et al. (2025) |
#' | `"kneedle"` | the first knee of that curve clearing a margin | Satopaa et al. (2011) |
#' | `"mad"` | `z` robust standard deviations from the median | Iglewicz & Hoaglin (1993) |
#' | `"adjbox"` | a boxplot whisker lengthened by the sample's skew | Hubert & Vandervieren (2008) |
#' | `"mixture"` | where two fitted normal components cross | McLachlan & Peel (2000) |
#' | `"conformal"` | an `alpha` order statistic of a clean reference sample | Vovk et al. (2005) |
#' | `"triangle"` | the histogram bin furthest below the peak-to-tail chord | Zack et al. (1977) |
#' | `"otsu"` | the split that maximises the variance between two classes | Otsu (1979) |
#' | `"max_gap"` | the midpoint of the widest spacing in the tail | Dixon (1950) |
#' | `"gesd"` | the innermost extreme a repeated outlier test still rejects | Rosner (1983) |
#' | `"gpd"` | the level a fitted extreme-value tail exceeds at `share` | Coles (2001) |
#' | `"pelt"` | the last mean shift in the sorted scores | Killick et al. (2012) |
#' | `"locfdr"` | the innermost score whose local false-discovery rate hits `alpha` | Efron (2004) |
#' | `"median_relative"` | `frac` x the sample median | Leiner (2019) |
#'
#' When to use which:
#'
#' - `"percentile"` -- the default, and the safe choice: you have a review budget
#'   ("we will inspect the worst 5%") and want a rule that always produces a cutoff.
#' - `"chisq"` -- [cier_mahalanobis()] only, the one index whose score has a real
#'   reference distribution.
#' - `"mc_null"` -- the person-fit indices ([cier_gnormed()], [cier_ht()]), when the
#'   flag rate should be a finding about the sample rather than a number you set. Costs
#'   a simulation; pass the index's `seed` to make it reproducible.
#' - `"chord"` -- an upper-tail index whose sorted scores show a visible break between a
#'   careful bulk and a careless tail, and you would rather the data placed the cut. On
#'   a strongly bimodal sample the knee can flag a majority; cier warns when it does.
#' - `"kneedle"` -- the same question as `"chord"`, asked by a rule that is allowed to
#'   answer "there is no break". It smooths the sorted curve, walks the local maxima of
#'   the difference curve in order, and takes the first one the curve then drops
#'   `S / (n - 1)` below -- so it can stop well before the largest bend, and when nothing
#'   clears that margin it resolves no cutoff at all. On a straight-line score curve
#'   `"chord"` still returns its argmin (which flags everybody) and `"kneedle"` declines,
#'   which is the difference worth having. The smoothing bandwidth is load-bearing:
#'   `spar` moves the knee a long way, and the default (`NULL`, smooth.spline's GCV
#'   search) picks it from the data, so pass an explicit `spar` for an analysis that has
#'   to reproduce bit-for-bit on another machine. Upper-tail indices only.
#' - `"mad"` -- a robust fence: `median + z x MAD` on an upper-tail index, `median - z x
#'   MAD` on a lower-tail one, with the MAD scaled by 1.4826 so `z` reads as a standard
#'   deviation under normality (`z = 3.5` is Iglewicz & Hoaglin's default). Unlike a
#'   percentile it is not a budget -- it flags whatever the tail holds, which on a clean
#'   sample is often nobody -- and unlike `alpha` it is not a calibrated level either: a
#'   robust-z fence controls no error rate. It abstains when more than half the scores
#'   share one value, which a bounded index with a point mass at its extreme can do.
#' - `"adjbox"` -- the same robust-fence idea, with the whiskers stretched or shortened by
#'   the *medcouple*, a robust measure of skew. A long right tail widens the fence it is
#'   measured against instead of being flagged wholesale, which is what a plain boxplot
#'   fence gets wrong on a right-skewed C/IER index. Needs the **robustbase** package for
#'   the medcouple; without it installed the rule abstains rather than failing. Expect a
#'   narrow cut, or none: a fence that widens with the tail fires rarely on an index that
#'   has one, and at `k = 1.5` on the bundled `bfi_careless` battery it flags nobody at
#'   all on six of the eight indices that resolve (8.4% on longstring, 0.3% on
#'   Mahalanobis distance).
#' - `"mixture"` -- when the question is whether the scores hold a separable careless
#'   subpopulation at all. It fits two normals by EM and cuts where their posteriors
#'   cross; when the two do not separate -- one fitted component swallowing the other, or
#'   the fit not settling within `max_iter` -- there is no crossover and no cutoff, which
#'   is the informative answer on a clean sample. When it does resolve, expect a wide cut:
#'   the crossover sits inside the bulk rather than out in the tail, and on the bundled
#'   `bfi_careless` battery it flags between 12% and 78% of respondents depending on the
#'   index. cier warns when a cutoff flags a majority.
#' - `"conformal"` -- when you have a second, presumed-clean sample and want the flag rule
#'   to carry a stated error rate rather than a review budget. You pass that sample's
#'   scores as `calib`; the cutoff is one of their order statistics, chosen with a
#'   finite-sample rank correction so that a respondent exchangeable with the clean sample
#'   is flagged with probability at most `alpha`. It never inspects the scores it cuts, so
#'   it is the one rule here whose flag rate is not a property of the sample under review.
#'   Needs no engine. See *What conformal guarantees* below before relying on the number.
#' - `"triangle"` -- the value-domain reading of `"chord"`: it bins the scores into a
#'   histogram and cuts at the bin furthest below the straight line joining the busiest bin
#'   to the far end of the tail. It presupposes one dominant careful peak with a descending
#'   suspicious tail, and given one it always cuts -- on a flat histogram the busiest bin is
#'   arbitrary and so is the cut. Short of degenerate input, the only thing it declines on
#'   is a peak sitting at the end of the distribution, which leaves no tail to bend.
#'   `nbins` is the resolution it reads at and is the
#'   rule's one real knob: on the bundled `bfi_careless` Laz.R scores the default (Sturges,
#'   ten bins here) cuts 9.1% of respondents, 20 bins cuts 12.7% and 80 bins 13.2%. Over 500
#'   clean samples of n = 1000 it flagged 5.2% of a normal bulk and 3.8% of a lognormal one:
#'   it does not return nobody.
#' - `"otsu"` -- the single split that best separates the scores into two classes, in the
#'   sense of maximising the variance between them. Its presupposition is bimodality and it
#'   does not check it: the rule returns the best boundary whether or not there are two
#'   groups to divide. On 500 clean normal samples of n = 1000 it cut in the middle and
#'   flagged 49.9% of respondents, every time (7.4% on a lognormal bulk, where the skew
#'   gives it something to separate). Read a resolved Otsu cutoff as "if these scores are
#'   two groups, the boundary is here", never as evidence that they are -- and expect a wide
#'   cut: on the bundled `bfi_careless` battery it flags 6.3% on longstring but 39.3% on
#'   IRV and 33.4% on Ht. It evaluates its criterion exactly, on the distinct scores and
#'   their counts, so there is no grid to choose.
#' - `"max_gap"` -- the midpoint of the widest spacing between adjacent sorted scores,
#'   searched over the top `region` (half the sample by default). The picture it fits is a
#'   careless group that has come away from the bulk and left a clear space behind it, and
#'   on `bfi_careless` that is what it finds: the 18 perfect straightliners sit ten
#'   longest-string points above everyone else and the cut goes there. It is the most
#'   conservative rule here on a clean sample (0.2% of a normal bulk over 500 samples of
#'   n = 1000). It is well defined only on a score with enough resolution for one spacing to
#'   stand out: on a discrete index every spacing is a multiple of the lattice step, so the
#'   widest is routinely a many-way tie and which of the tied breaks gets cut at is an
#'   accident of ordering. cier resolves only when the widest spacing is unique and declines
#'   otherwise, rather than returning that accident as a threshold.
#' - `"gesd"` -- Rosner's test peels the most extreme scores off one at a time and keeps the
#'   largest number of them whose studentised deviates all clear a t-based critical value.
#'   `alpha` is a real level: on 500 clean normal samples of n = 1000 the rule declined 468
#'   times and flagged 0.1% of respondents overall. Weigh three things against that. The
#'   peel stops after `max_out` candidates whatever the data says -- **a review budget in
#'   disguise**, defaulting to a tenth of the sample. On the `bfi_careless` longest-string
#'   scores that default cap (39) is reached exactly, so the rule reports 39 outliers; raise
#'   it and the test itself stops at 47. The calibrated answer was truncated by an
#'   uncalibrated cap, so set `max_out` deliberately. The critical values are also
#'   normal-theory: on a lognormal bulk holding no careless respondents at all the same rule
#'   flagged 4.0% and never declined, reading skew as outliers. And the result is delivered
#'   as a threshold rather than as a list of respondents, so a tie block resting on the cut
#'   is flagged whole and the realised count can exceed `max_out`.
#' - `"gpd"` -- the extreme-value reading: fit a generalised Pareto distribution to the
#'   scores past a high quantile and cut at the level that fitted tail exceeds with
#'   probability `share`. **It needs a threshold in order to fit the tail that is supposed
#'   to give you a threshold.** `u_prob` is chosen before anything is estimated, and it is
#'   chosen from exactly the knowledge -- where the careless tail starts -- that the
#'   exercise is meant to supply; every number the rule reports is conditional on it. On
#'   the bundled `bfi_careless` Laz.R scores, `u_prob = 0.90` cuts 4.6% of respondents and
#'   `0.75` puts the cut above the score maximum, flagging nobody. Nothing downstream
#'   repairs that, which is why cier ships the rule as a demonstration of the tail-model
#'   reading rather than as a recommendation. Its `share` is a review budget and not an
#'   error rate: the tail is fitted to the *observed* scores, careless respondents
#'   included, so the level is a model-smoothed estimate of this sample's `1 - share`
#'   quantile -- over 200 clean samples of n = 1000 it flagged 0.99% of a normal bulk and
#'   1.02% of a lognormal one, which is the budget it was asked for and nothing more. It
#'   declines when `share` is at least as wide as the modelled tail (roughly `1 - u_prob`),
#'   since the cut would land where no tail was fitted. One more thing to watch: the fit is
#'   unstable when the suspicious tail runs into a hard boundary, which is the ordinary case
#'   on a **lower-tail index bounded at zero** (a variability score, a completion time). The
#'   fitted shape then heads toward -1, where the likelihood has no interior maximum and the
#'   estimate is whatever the optimiser stopped at -- on one exponential sample two
#'   optimisers of the same likelihood returned levels differing by a factor of 2.6. Read
#'   the reported `shape` before trusting a lower-tail fit. Needs the **evd** package;
#'   without it the rule abstains rather than failing.
#' - `"pelt"` -- segment the sorted scores into runs of constant mean and cut at the last
#'   shift. On a *sorted* vector this is a knee detector with extra steps: sorting has
#'   already thrown away every ordering a changepoint model was written for, and what is
#'   left is the same monotone curve `"chord"`, `"kneedle"` and `"triangle"` read. On the
#'   bundled Laz.R scores the four cut 15.7%, 15.5%, 9.1% and 7.4% of respondents -- one
#'   question asked four ways, not four lines of evidence. What the segmentation adds is a
#'   penalised model-selection criterion in place of a geometric rule, so it may answer
#'   "one run, no shift"; what it costs is that the answer now depends on the penalty too.
#'   Read a resolved cut as where the sorted curve bends, never as evidence that two groups
#'   exist: a sorted i.i.d. sample has a genuinely rising mean along its length, and over
#'   200 clean samples of n = 1000 the rule declined in none of them, flagging 8.1% of a
#'   normal bulk (0.7% of a lognormal one). cier standardises the curve before segmenting,
#'   because the engine's cost is written against a unit variance and the raw rule is
#'   otherwise a function of the index's units -- see *A changepoint cut has to be
#'   standardised* below. Needs the **changepoint** package.
#' - `"locfdr"` -- Efron's empirical-null local false-discovery rate: rescale the scores
#'   robustly, estimate the null density from the bulk of them rather than assuming one,
#'   and cut at the innermost score whose local fdr reaches `alpha`. Like `"mixture"` and
#'   `"gesd"` it is allowed to report that there is no separable careless group, and that
#'   is the informative answer on a clean sample: over 200 normal samples of n = 1000 it
#'   declined in 172 and flagged 0.02% of respondents overall. **What `alpha` controls is
#'   not a false-positive rate.** The local fdr at a score is the posterior probability
#'   that a respondent scoring there is a *careful* one, so `alpha = 0.2` asks that at most
#'   about a fifth of the respondents you flag be careful -- a statement about the flagged
#'   set, not about the careful population, and on a heavily contaminated sample the rule
#'   can flag a great many people while keeping its fdr. Its critical weakness is the one
#'   `"gesd"` has: the null it estimates is near-normal, so skew reads as signal. On a
#'   lognormal bulk holding no careless respondents at all it declined only 23 times in 200
#'   and flagged 14.2%. The empirical null is a large-N method, so the rule declines below
#'   `min_n` (200 by default) without trying -- a judgement about when the estimate becomes
#'   trustworthy rather than a property of the mathematics, which is why it is an argument
#'   you can lower. Needs the **locfdr** package.
#' - `"median_relative"` -- a lower-tail index, above all completion time: "faster than
#'   half the typical respondent". Robust to up to half the sample responding
#'   carelessly. A fraction of the median only orders scores on a positive scale, so it
#'   abstains on a signed score whose sample median is zero or below -- use a `share`
#'   tail there.
#'
#' **A curve rule is under-specified without a grid.** `"chord"`, `"kneedle"`,
#' `"triangle"`, `"max_gap"` and `"pelt"` all read the shape of the sorted scores, and
#' *which* scores they read is
#' a choice: every finite score (`grid = "all"`, the default), the distinct scores
#' (`"unique"`), or `n_grid` evenly spaced ranks (`"thin"` -- roughly what you would get by
#' reading a knee off a plot). These are three different curves, and the same rule lands in
#' a different place on each. On one public 874,434-respondent Big Five sample the chord
#' knee cuts between 5.9% and 13.5% of respondents, and the Kneedle rule between 0.2% and
#' 6.5%, by grid choice alone -- so two researchers following the same published
#' recommendation, one passing all the scores and one passing a plotting grid, can differ by
#' an order of magnitude. cier therefore records the grid it actually walked on every index
#' it cuts this way; you can read it back with `print()` or `summary()`. The grid means the
#' same thing for all five, but it bites differently: for `"triangle"` it decides which
#' scores the histogram counts (so `"unique"` histograms the *support* rather than the
#' sample), for `"max_gap"` whether the spacings measured are the sample's or the
#' support's, and for `"pelt"` whether the runs segmented are the sample's or the
#' support's.
#'
#' **A changepoint cut has to be standardised, and cier standardises it.** The normal cost
#' `"pelt"`'s engine minimises is a residual sum of squares against a *unit* variance, so
#' on raw scores the penalty is being compared with a quantity carrying the index's own
#' units, and the segmentation becomes a function of those units. Measured on the bundled
#' data: the Laz.R scores segment into one run as they stand and into seventeen when
#' multiplied by 100, and one set of completion times gives 51 changepoints in seconds and
#' 7 in minutes. cier therefore divides the walked curve by its own standard deviation
#' before segmenting and reads the cut back off the unstandardised curve, so the rule is
#' scale-equivariant and the cutoff is still an observed score. Two consequences worth
#' knowing. The scale is the sample standard deviation, which a careless tail inflates, so
#' the rule errs toward finding fewer shifts rather than more. And `penalty = "MBIC"` --
#' the default, and the least prone to over-segmenting a long curve -- adds a
#' segment-length term that breaks the inequality the pruned search relies on, so under it
#' the search is a heuristic rather than the exact minimiser: against an unpruned exact
#' segmentation it landed above the optimum on 2 of 20 samples of n = 220, where `"SIC"` /
#' `"BIC"` matched it 20 times out of 20.
#'
#' **`"chord"` and `"triangle"` are one idea read in two domains.** Both cut where a curve
#' bends furthest from the straight line joining its ends. `"chord"` reads the sorted-score
#' curve, with respondents on the x axis; `"triangle"` reads the binned histogram, with the
#' score itself on the x axis. So running both is a sensitivity check on the choice of
#' domain, not two independent lines of evidence -- and it is not a small one. On the
#' bundled `bfi_careless` data they flag 15.7% and 9.1% of respondents respectively on
#' Laz.R (Jaccard .58) and 22.6% and 6.6% on Mahalanobis distance (Jaccard .29); over 300
#' right-skewed samples of n = 1000 the median Jaccard between the two flag sets is .56.
#' When they agree, what you have learned is that the domain choice did not matter on that
#' sample.
#'
#' **`"mad"` and `"adjbox"` are not one rule with a knob moved.** Each ships at its own
#' paper's default (`z = 3.5`, `k = 1.5`); the two were never calibrated against each
#' other, and on a *clean* sample the share they flag differs by an order of magnitude --
#' in whichever direction the scores happen to be skewed. Measured over 2,000 samples of
#' n = 1000: on a normal bulk `"mad"` flags 0.03% of respondents and `"adjbox"` 0.47%; on
#' a lognormal bulk `"mad"` flags 7.9% and `"adjbox"` 1.4%. So swapping one for the other
#' changes the rule and its calibration at the same time; it is a different analysis, not
#' a sensitivity check on the same one.
#'
#' **What conformal guarantees, and what it does not.** The guarantee is
#' `P(flag) <= alpha` for a respondent *exchangeable with the calibration sample*. Read
#' literally, that means `alpha` bounds how often conformal flags someone drawn from
#' whatever `calib` actually is. If the calibration sample itself contains careless
#' respondents, `alpha` bounds exceedance of that **contaminated mixture**, and the
#' false-positive rate among genuinely careful respondents drops *below* `alpha` -- to
#' about .023 at 5% contamination and .003 at 20%, measured. Conservative, but no longer
#' the number you set: the guarantee is exact only on a calibration sample that is
#' actually clean, and how clean yours is is not something the method can check.
#'
#' Two further things a careful reader should know. First, `"conformal"` at `alpha` and
#' `"percentile"` at `share = alpha` are near-identical estimators on a continuous score:
#' the two flag sets agree at Jaccard .75 at n = 200 and .90 at n = 1000, and converge on
#' identity from there. What conformal buys is not a different cut but a *defensible* one
#' -- the rank correction and the strict comparator -- which is why it is the rule that
#' still behaves on an **integer-valued** index (longest string, a run count, whole
#' seconds), where every other rule here either fits the quantisation lattice or lands its
#' cut inside a tie block. Second, conformal never takes a shape gate, now or later:
#' inspecting the scores being cut in order to license the cut conditions the decision on
#' the very data whose coverage is guaranteed, and there is no exchangeability left after
#' that. `gate = TRUE` on a conformal spec is a permanent error, not a missing feature.
#'
#' **`share` and `alpha` are different quantities.** `share` is a review budget: the
#' cutoff is a quantile of *these* scores, so it cuts that share of this sample whatever
#' the sample's quality, and it controls no false-positive rate. `alpha` is a level read
#' off a reference distribution -- a chi-square tail, a simulated null -- so the share of
#' your sample flagged is free to differ from it. Each method takes one or the other,
#' never both, and supplying the wrong one is an error rather than a silent rename.
#'
#' **Which methods an index accepts.** A method that reads only the score vector
#' (`"percentile"`, `"chord"`, `"kneedle"`, `"mad"`, `"adjbox"`, `"mixture"`, `"triangle"`,
#' `"otsu"`, `"max_gap"`, `"gesd"`, `"gpd"`, `"pelt"`, `"locfdr"`,
#' `"median_relative"`) works on any index whose flag
#' direction it is defined for -- `"chord"` and `"kneedle"` cut an upper tail,
#' `"median_relative"` a lower one, and the rest either. `"conformal"` also cuts
#' either tail of any index, but **one index per spec**: its `calib` scores are on that
#' index's scale, so a conformal spec is a typed error as [cier_screen()]'s battery-wide
#' `cutoff` and belongs on a single index (directly, or through `control`). `"chisq"`
#' and `"mc_null"` need data only their own index has (the degrees of freedom, the scored
#' response block), so they are accepted only by the indices that own them. Anything else
#' is a typed error naming what the index can cut with.
#'
#' **A rule that reads a shape needs a score with a shape to read.** `"chord"`,
#' `"kneedle"`, `"mixture"`, `"triangle"`, `"otsu"`, `"max_gap"`, `"gesd"`, `"gpd"`,
#' `"pelt"` and `"locfdr"` all cut where the *distribution* of the scores bends, splits or
#' thins out. That question has no answer on a score that takes only a handful of values:
#' the bend is the response lattice rather than a break between careful and careless
#' respondents. So these methods require at least **20 distinct scores** and at least
#' **10 scores in the upper decile**, and abstain (`NA` cutoff, `NA` flags, a warning
#' naming the clause that failed) when a score does not reach it. The second condition
#' amounts to a floor of about 100 respondents on a continuous score.
#'
#' The condition is on the scores your sample actually produced, not on the index in the
#' abstract -- but it is the *index* that decides how often it bites, which is why the
#' longest string is the case to know: it takes 8 to 45 distinct values across published
#' datasets where every continuous C/IER index takes hundreds. On the bundled
#' `bfi_careless` it takes 15 over the first 120 respondents (so a knee abstains there) and
#' 25 over all 394 (so a knee resolves), while `"conformal"` and a `share` percentile cut
#' either without complaint -- both place the cutoff by *rank*, which is defined on any
#' support. Two further rules are checked the same way and reported under the same names:
#' `"mad"`, `"adjbox"` and `"locfdr"` need a non-zero median absolute deviation
#' (`zero_scale`), and `"conformal"` needs a calibration sample large enough for the `alpha`
#' asked of it (see *What conformal guarantees* above).
#'
#' **A literal threshold needs no spec.** Pass the number itself
#' (`cutoff = 3`), and `cutoff = "none"` for scores with no cutoff at all.
#'
#' @param method Cutoff method: one of `"percentile"`, `"chisq"`, `"mc_null"`,
#'   `"chord"`, `"kneedle"`, `"mad"`, `"adjbox"`, `"mixture"`, `"conformal"`,
#'   `"triangle"`, `"otsu"`, `"max_gap"`, `"gesd"`, `"gpd"`, `"pelt"`, `"locfdr"`,
#'   `"median_relative"` (see the table under *Details*).
#' @param share Review budget -- the share of the sample to cut, a number in `(0, 1)`.
#'   Accepted by `"percentile"` (`0.05` by default) and `"gpd"` (`0.01`), which cuts the
#'   same kind of budget through a fitted tail instead of an order statistic.
#' @param alpha Calibrated level for a reference distribution, a number in `(0, 1)`.
#'   Accepted by `"chisq"` (`0.001` by default), `"mc_null"` (`0.05`), `"conformal"`
#'   (`0.05`), `"gesd"` (`0.05`) and `"locfdr"` (`0.2` -- a local false-discovery rate,
#'   which bounds the careful share of the *flagged* set rather than a false-positive
#'   rate; see the bullet under *Details*).
#' @param grid Which sorted score curve a curve rule walks: `"all"` every finite score
#'   (default), `"unique"` the distinct scores, `"thin"` `n_grid` evenly spaced ranks.
#'   Accepted by `"chord"`, `"kneedle"`, `"triangle"`, `"max_gap"` and `"pelt"`; on any
#'   other method it is a typed error, since there is no curve to grid.
#' @param n_grid Points to thin to, a whole number. Meaningful only with
#'   `grid = "thin"` (`2000` by default); supplying it alongside another grid is a typed
#'   error rather than a knob that does nothing. Thinning a curve with fewer than `n_grid`
#'   scores keeps all of them, and the realised point count -- not the request -- is what
#'   the index records. The floor is the rule's own, not a shared number: 3 for `"chord"`,
#'   4 for `"kneedle"` and `"max_gap"`, 8 for `"triangle"`, and for `"pelt"` twice
#'   `minseglen` (10 at its default) -- below it the rule could only ever abstain, so the
#'   spec is refused rather than built.
#' @param tie How a respondent sitting exactly *on* the cutoff is treated:
#'   `"inclusive"` flags them (`>=` / `<=`), `"strict"` does not (`>` / `<`). `NULL`
#'   (default) leaves the index's own default, `"inclusive"` -- except on `"conformal"`,
#'   which is always `"strict"` and refuses to be set otherwise, because a score sitting on
#'   its cutoff has a conformal p-value above `alpha` and flagging it would break the
#'   guarantee. It matters whenever scores
#'   pile up on the cut -- a bounded index with a point mass at its extreme can put a
#'   large tie group on one side or the other. On the bundled `bfi_careless` data a 2.5%
#'   budget puts the longest-string cut on the scale maximum (44), where 18 perfect
#'   straightliners sit exactly: `"inclusive"` flags all 18, `"strict"` flags nobody at
#'   all. `print()` and `summary()` report that tie mass beside the cutoff, so the choice
#'   is never silent.
#' @param gate Whether the cutoff has to be licensed before it stands: `FALSE` / `NULL`
#'   (default) cuts unconditionally, `TRUE` runs [cier_gate()]'s default gates, and a
#'   [cier_gate()] spec chooses which run and on what terms. A gate that withholds its
#'   licence sends the cut to a percentile fallback, which the index records -- see
#'   `?cier_gate`. The index-bound rules (`"chisq"`, `"mc_null"`) cannot be gated, because
#'   their cutoff never inspects the score shape there is a licence to give; on
#'   `"conformal"` gating is an error permanently -- see *What conformal guarantees*
#'   above.
#' @param ... Further hyperparameters for `method`. An argument the chosen method does
#'   not accept is a typed error, never ignored.
#'
#'   - `"median_relative"` takes `frac`, the multiplier on the sample median (a number in
#'     `(0, 1]`, `0.5` by default).
#'   - `"kneedle"` takes `S`, the sensitivity (a non-negative number, `1` by default --
#'     the drop a candidate knee must take, in grid steps, before it counts, so a larger
#'     `S` skips candidates a smaller one accepts); `spar`, the smoothing bandwidth
#'     passed to [stats::smooth.spline()] (`NULL` by default, its GCV search; typically
#'     in `(0, 1]`, and a large value flattens the curve to the point where the rule
#'     reports no knee); and `curve`, `"convex"` (default) or `"concave"` -- the shape
#'     the sorted curve is read as. The convex reading is the right-skewed C/IER shape
#'     and places the knee near the top of the curve; the concave reading is the paper's
#'     own orientation and places it near the bottom (measured across 400 samples: the
#'     93rd against the 33rd percentile of the sorted scores on average), so on an
#'     upper-tail index it cuts a much wider tail.
#'   - `"mad"` takes `z`, the distance from the median in scaled MADs (a non-negative
#'     number, `3.5` by default; a negative one would put an upper fence *below* the
#'     median, and `0` puts it exactly on the median, which flags half the sample).
#'   - `"adjbox"` takes `k`, the whisker multiplier (a non-negative number, `1.5` by
#'     default -- the standard whisker; `3` is the conventional "extreme" fence).
#'   - `"mixture"` takes `pi_low`, the weight the EM *starts* the low (careful) component
#'     at (a number in `(0, 1)`, `0.8` by default). It is a starting point rather than a
#'     contamination prior the cutoff inherits, and where the scores hold two separable
#'     components it moves the crossover not at all -- but on a bulk with nothing to
#'     separate it moves how often the rule declines (measured over 200 clean normal
#'     samples of n = 1000: no crossover found in 73% of them at `pi_low = 0.5` and 62% at
#'     `0.99`), which is why it is an argument and not a constant. It also takes
#'     `max_iter`, the sweeps allowed before the fit counts as not having converged
#'     (`1000`), and `rel_tol`, the relative log-likelihood change it converges at
#'     (`1e-10`). `max_n` and `seed` fit a random subsample of at most `max_n` scores and
#'     apply the resulting cutoff to all of them; there is no cap by default, and setting
#'     one is a declared sensitivity variant rather than a speed-up -- the crossover sits
#'     in the dense middle of the scores, so refitting it on a subsample moves it across
#'     many respondents.
#'   - `"conformal"` takes `calib`, and cannot be built without it: the same index's
#'     scores on a **separate**, presumed-clean sample (a numeric vector; `NA`s are
#'     dropped). Score that sample with `cutoff = "none"` and pass its `$value`. It must be
#'     disjoint from the data being cut -- calibrating on the scores under review is the
#'     leakage the guarantee is defined against -- and its scale must be the index's, which
#'     is why one spec cuts one index. With fewer than `1 / alpha - 1` finite calibration
#'     scores no order statistic carries a tail as small as `alpha`; the cutoff is then
#'     `Inf` (or `-Inf` on a lower-tail index) and flags nobody, which is the honest answer
#'     rather than an abstention, and cier warns and says how many scores the level needs.
#'   - `"triangle"` takes `nbins`, the number of equal-width histogram bins (a whole number
#'     of at least 3). `NULL` by default, which takes Sturges' count with a floor of eight
#'     and a cap at the number of scores counted. It is the rule's resolution, and it moves
#'     the cut -- see the bullet above.
#'   - `"max_gap"` takes `region`, the fraction of the sorted scores searched from the
#'     suspicious end (a number in `(0, 1]`, `0.5` by default; `1` searches the whole
#'     distribution for the globally widest spacing).
#'   - `"gesd"` takes `max_out`, the most respondents the test is allowed to flag (a
#'     positive whole number). `NULL` by default, which is a tenth of the sample -- a
#'     budget, not a level, and worth setting on purpose.
#'   - `"gpd"` takes `u_prob`, the quantile the tail model is fitted above (a number in
#'     `(0, 1)`, `0.90` by default). It is the rule's load-bearing choice, not a tuning
#'     detail: everything estimated is conditional on it, and it has to be picked before
#'     the estimate that would tell you where to pick it. The rule declines when fewer
#'     than fifteen scores lie past it, and when `share` is at least as wide as the tail
#'     it leaves.
#'   - `"pelt"` takes `penalty`, the information criterion the segmentation pays per
#'     changepoint -- `"MBIC"` (default), `"SIC"`, `"BIC"` (the same penalty as `"SIC"`),
#'     `"AIC"` or `"Hannan-Quinn"`. Only criteria that fix their own penalty value are
#'     offered, since cier has no principled value to supply for the rest. It also takes
#'     `minseglen`, the fewest scores a run may contain (a positive whole number, `5` by
#'     default); a `minseglen` of one lets a single score be its own segment, which
#'     over-segments badly.
#'   - `"locfdr"` takes `min_n`, the fewest scores it will attempt an empirical null on (a
#'     positive whole number, `200` by default). Efron's null is read off the shape of many
#'     simultaneous scores and there is no bulk to read at small n, so the floor is real --
#'     but 200 is a judgement about when the estimate becomes trustworthy rather than a
#'     property of the mathematics, which is why you can lower it. Below it the rule
#'     declines without trying; lower it and the fit becomes the thing to distrust, with a
#'     failed fit reported as its own abstention.
#'
#' @return A `cier_cutoff_spec`. Pass it as `cutoff =` to any index function or to
#'   [cier_screen()]; `print()` describes it.
#'
#' @references
#' Biemann, T., Koch-Bayram, I. F., Meier-Barthold, M., & Aguinis, H. (2025).
#' Using Markov chains to detect careless responding in survey research.
#' *Organizational Research Methods*, 28(4), 543-568.
#' \doi{10.1177/10944281251334778}
#'
#' Balkema, A. A., & de Haan, L. (1974). Residual life time at great age. *The
#' Annals of Probability*, 2(5), 792-804. \doi{10.1214/aop/1176996548}
#'
#' Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme Values*.
#' Springer. \doi{10.1007/978-1-4471-3675-0}
#'
#' Dixon, W. J. (1950). Analysis of extreme values. *The Annals of Mathematical
#' Statistics*, 21(4), 488-506. \doi{10.1214/aoms/1177729747}
#'
#' Efron, B. (2004). Large-scale simultaneous hypothesis testing: The choice of a
#' null hypothesis. *Journal of the American Statistical Association*, 99(465),
#' 96-104. \doi{10.1198/016214504000000089}
#'
#' Greszki, R., Meyer, M., & Schoen, H. (2015). Exploring the effects of removing
#' "too fast" responses and respondents from web surveys. *Public Opinion
#' Quarterly*, 79(2), 471-503.
#'
#' Hubert, M., & Vandervieren, E. (2008). An adjusted boxplot for skewed
#' distributions. *Computational Statistics & Data Analysis*, 52(12), 5186-5201.
#' \doi{10.1016/j.csda.2007.11.008}
#'
#' Iglewicz, B., & Hoaglin, D. C. (1993). *How to Detect and Handle Outliers*.
#' ASQC Quality Press.
#'
#' Killick, R., Fearnhead, P., & Eckley, I. A. (2012). Optimal detection of
#' changepoints with a linear computational cost. *Journal of the American
#' Statistical Association*, 107(500), 1590-1598.
#' \doi{10.1080/01621459.2012.737745}
#'
#' Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J., & Wasserman, L. (2018).
#' Distribution-free predictive inference for regression. *Journal of the American
#' Statistical Association*, 113(523), 1094-1111. \doi{10.1080/01621459.2017.1307116}
#'
#' Leiner, D. J. (2019). Too fast, too straight, too weird: Non-reactive
#' indicators for meaningless data in internet surveys. *Survey Research Methods*,
#' 13(3), 229-248.
#'
#' McLachlan, G. J., & Peel, D. (2000). *Finite Mixture Models*. Wiley.
#' \doi{10.1002/0471721182}
#'
#' Niessen, A. S. M., Meijer, R. R., & Tendeiro, J. N. (2016). Detecting careless
#' respondents in web-based questionnaires: Which method to use? *Journal of
#' Research in Personality*, 63, 1-11. \doi{10.1016/j.jrp.2016.04.010}
#'
#' Otsu, N. (1979). A threshold selection method from gray-level histograms.
#' *IEEE Transactions on Systems, Man, and Cybernetics*, 9(1), 62-66.
#' \doi{10.1109/TSMC.1979.4310076}
#'
#' Pickands, J. (1975). Statistical inference using extreme order statistics.
#' *The Annals of Statistics*, 3(1), 119-131. \doi{10.1214/aos/1176343003}
#'
#' Rosner, B. (1983). Percentage points for a generalized ESD many-outlier
#' procedure. *Technometrics*, 25(2), 165-172. \doi{10.1080/00401706.1983.10487848}
#'
#' Satopaa, V., Albrecht, J., Irwin, D., & Raghavan, B. (2011). Finding a "kneedle"
#' in a haystack: Detecting knee points in system behavior. *2011 31st International
#' Conference on Distributed Computing Systems Workshops*, 166-171.
#' \doi{10.1109/ICDCSW.2011.20}
#'
#' Tabachnick, B. G., & Fidell, L. S. (2014). *Using Multivariate Statistics*
#' (6th ed.). Pearson New International Edition.
#'
#' Vovk, V., Gammerman, A., & Shafer, G. (2005). *Algorithmic Learning in a Random
#' World*. Springer. \doi{10.1007/b106715}
#'
#' Zack, G. W., Rogers, W. E., & Latt, S. A. (1977). Automatic measurement of sister
#' chromatid exchange frequency. *Journal of Histochemistry & Cytochemistry*, 25(7),
#' 741-753. \doi{10.1177/25.7.70454}
#'
#' Zhang, N. R., & Siegmund, D. O. (2007). A modified Bayes information criterion
#' with applications to the analysis of comparative genomic hybridization data.
#' *Biometrics*, 63(1), 22-32. \doi{10.1111/j.1541-0420.2006.00662.x}
#'
#' @family orchestration
#' @export
#' @examples
#' # A wider review budget on one index.
#' cier_cutoff("percentile", share = 0.10)
#'
#' # The chord knee -- let the data place the cut -- on an upper-tail index.
#' cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("chord"))
#'
#' # The same knee read off the distinct scores instead of all of them. The grid
#' # is part of the rule, and the printed cutoff records which one was walked.
#' cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("chord", grid = "unique"))
#'
#' # Satopaa's Kneedle asks the same question but may answer "no knee". The
#' # smoothing bandwidth is load-bearing: on these scores the GCV default cuts
#' # 15.5% of respondents and spar = 0.05 cuts 4.6%, so pin it to reproduce.
#' cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("kneedle", spar = 0.05))
#'
#' # A robust fence is not a review budget. 3.5 scaled MADs below the median IRV
#' # score sits below every observed score, so this flags nobody -- where a 5%
#' # share would have flagged 20 respondents.
#' cier_irv(bfi_careless[, 1:44], cutoff = cier_cutoff("mad"))
#'
#' # Skew-adjusting the same fence is a different rule, not the same rule tuned.
#' # On the right-skewed Laz.R scores the MAD fence flags 30 respondents; scaling
#' # the whiskers by the sample's skew puts the fence at 1.15, above the score
#' # maximum of 1, so it flags none. The medcouple comes from robustbase, and the
#' # rule abstains rather than failing when that is not installed.
#' if (requireNamespace("robustbase", quietly = TRUE)) {
#'   cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("adjbox"))
#' }
#'
#' # Two components, or none: the mixture rule cuts where a fitted careful and a
#' # fitted careless component cross, and resolves no cutoff at all when the two
#' # do not separate.
#' cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("mixture"))
#'
#' # The same bend read in the value domain instead of the rank domain. It is the
#' # chord rule's sibling, not a second opinion on it -- and on these scores the
#' # domain choice alone moves the cut from 15.7% of respondents to 9.1%.
#' cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("triangle"))
#'
#' # Otsu always finds a boundary, whether or not there are two groups to divide.
#' # On IRV it puts one through the middle of the bulk and flags 39% of the sample.
#' cier_irv(bfi_careless[, 1:44], cutoff = cier_cutoff("otsu"))
#'
#' # The widest spacing in the upper half of the sorted scores: the 18 perfect
#' # straightliners sit ten longest-string points clear of everyone else.
#' cier_longstring(bfi_careless[, 1:44], cutoff = cier_cutoff("max_gap"))
#'
#' # GESD's alpha is a level, but max_out is a budget wearing its clothes. The
#' # default cap -- a tenth of the sample, 39 here -- is reached exactly, so 39 is
#' # the cap talking; lifted, the test itself stops at 47.
#' cier_longstring(bfi_careless[, 1:44], cutoff = cier_cutoff("gesd"))
#' cier_longstring(bfi_careless[, 1:44],
#'                 cutoff = cier_cutoff("gesd", max_out = 100))
#'
#' # An extreme-value tail fitted above the 90th percentile, cut where that tail
#' # is exceeded 1% of the time. Moving the threshold moves everything: at
#' # u_prob = 0.75 the same rule puts the cut above the score maximum and flags
#' # nobody, which is the circularity in one line.
#' if (requireNamespace("evd", quietly = TRUE)) {
#'   cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("gpd"))
#'   cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("gpd", u_prob = 0.75))
#' }
#'
#' # The sorted-curve bend again, scored by a penalised segmentation instead of a
#' # geometric rule -- 7.4% here where the chord knee cuts 15.7%.
#' if (requireNamespace("changepoint", quietly = TRUE)) {
#'   cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("pelt"))
#' }
#'
#' # An empirical null estimated from the scores themselves. On a sample with no
#' # separable careless group it resolves no cutoff at all, which is the answer.
#' if (requireNamespace("locfdr", quietly = TRUE)) {
#'   cier_lazr(bfi_careless[, 1:44], cutoff = cier_cutoff("locfdr"))
#' }
#'
#' # Ties at the cutoff: a 2.5% budget puts the longest-string cut on the scale
#' # maximum, where 18 perfect straightliners sit. "strict" flags none of them.
#' cier_longstring(bfi_careless[, 1:44],
#'                 cutoff = cier_cutoff("percentile", share = 0.025))
#'
#' # Split-conformal: calibrate on a clean reference sample, then cut a second
#' # sample at a stated error rate. Here the two halves stand in for a clean
#' # pilot and the data under review -- in practice `calib` should be a sample
#' # you have reason to believe is attentive.
#' resp <- as.matrix(bfi_careless[, 1:44])
#' storage.mode(resp) <- "double"
#' clean <- cier_longstring(resp[1:200, ], cutoff = "none")$value
#' cier_longstring(resp[201:394, ],
#'                 cutoff = cier_cutoff("conformal", alpha = 0.05, calib = clean))
#'
#' # alpha = 0.01 needs 99 calibration scores. With 40 there is no order
#' # statistic small enough, so the cutoff is Inf and flags nobody -- reported,
#' # not silently rounded to something attainable.
#' cier_longstring(resp[201:394, ],
#'                 cutoff = cier_cutoff("conformal", alpha = 0.01,
#'                                      calib = clean[1:40]))
#'
#' # The same rule across the whole battery, including the indices whose own
#' # default is not a percentile.
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' cier_screen(bfi_careless[, 1:44], items, seed = 1,
#'             cutoff = cier_cutoff("percentile", share = 0.10))
#'
#' # Flag respondents faster than half the sample median.
#' secs <- c(420, 412, 505, 388, 470, 401, 440, 415, 380, 460, 95, 47, 88, 110)
#' cier_total_time(secs, cutoff = cier_cutoff("median_relative", frac = 0.5))
cier_cutoff <- function(method, share = NULL, alpha = NULL, grid = NULL,
                        n_grid = NULL, tie = NULL, gate = NULL, ...) {
  call <- rlang::current_env()
  row <- cier_cutoff_spec_row(method, user_only = TRUE, call = call)
  dots <- list(...)
  rate <- cutoff_spec_rate(row, share, alpha, dots, call)
  params <- cutoff_spec_params(row, dots, call)
  check_required_params(row, params, call)
  grids <- cutoff_spec_grid(row, grid, n_grid, params, call)
  new_cier_cutoff_spec(
    method = row$method, rate = rate, rate_arg = row$rate_arg,
    tie = cutoff_spec_tie(row, tie, call), grid = grids$grid, n_grid = grids$n_grid,
    gate = cutoff_spec_gate(row, gate, call), params = params
  )
}

# What each selector cuts at, in one clause, for print(). Deliberately duplicates none
# of cutoff_descriptor(): that renders a RESOLVED cutoff (whose direction and realised
# position are known), this describes a rule that has not met any data yet.
cutoff_spec_headline <- function(method) {
  switch(
    method,
    percentile      = "the requested quantile of the observed scores",
    fixed           = "a fraction of the item count",
    chisq           = "the chi-square tail at the requested level",
    mc_null         = "the tail of a null simulated from your data",
    chord           = "the sorted-score knee: furthest below the chord joining the ends",
    kneedle         = "the first sorted-score knee that clears its sensitivity margin",
    mad             = "a distance from the median, in MADs scaled to robust SDs",
    adjbox          = "a boxplot whisker whose length is scaled by the sample's skew",
    mixture         = "the crossover between two normal components fitted to the scores",
    conformal       = "an order statistic of a clean reference sample, rank-corrected",
    triangle        = "the histogram bin furthest below the peak-to-tail-end chord",
    otsu            = "the split of the scores that maximises between-class variance",
    max_gap         = "the midpoint of the widest spacing in the tail of the scores",
    gesd            = "the innermost extreme the generalised ESD test calls an outlier",
    gpd             = "the level a fitted extreme-value tail exceeds at the requested share",
    pelt            = "the last mean shift in the sorted scores",
    locfdr          = "the innermost score whose local false-discovery rate clears the level",
    median_relative = "a multiple of the sample median",
    literal         = "the threshold you supplied",
    # switch must stay exhaustive over cier_cutoff_methods(); fail loudly.
    cier_abort(
      "cier_error_state",
      "No headline for cutoff method {.val {method}}.",
      data = list(arg = "method", observed = method)
    )
  )
}

# What the spec's level means, spelt out so `share` is never read as an error rate.
cutoff_spec_rate_line <- function(x) {
  if (is.na(x$rate_arg) || is.na(x$rate)) {
    # What such a rule DOES read is already on the headline line above -- a curve's
    # shape, a robust scale -- so this only has to say there is no level to set.
    return("Level: none -- the cutoff comes from the scores, not from a level you set.")
  }
  meaning <- switch(
    x$rate_arg,
    share = "a review budget: it cuts this share of the sample whatever its quality",
    alpha = "a calibrated level: the realised flag rate is free to differ",
    frac  = "a multiplier on the sample statistic the rule cuts against"
  )
  sprintf("Level: %s = %s -- %s.", x$rate_arg, format(x$rate), meaning)
}

# Which sorted curve the rule will walk, for print(). NULL for a rule that walks none.
# The count is the REQUEST -- no data has been seen yet, so the realised grid (which the
# resolved index carries) can be smaller.
cutoff_spec_grid_line <- function(x) {
  if (is.na(x$grid)) {
    return(NULL)
  }
  what <- switch(
    x$grid,
    all    = "every finite score",
    unique = "the distinct scores",
    thin   = sprintf("up to %d evenly spaced ranks", x$n_grid),
    # switch must stay exhaustive over cier_cutoff_grids(); fail loudly.
    cier_abort(
      "cier_error_state",
      "No description for evaluation grid {.val {x$grid}}.",
      data = list(arg = "grid", observed = x$grid)
    )
  )
  sprintf("Grid: %s -- walks %s.", x$grid, what)
}

# How a seeded selector's draw is fixed, for print(); NULL when this spec will draw
# nothing. The two seeded selectors take their seed from different places -- mc_null draws
# from the owning index's stream, mixture draws its capped fit sample under the spec's own
# -- and mixture only draws when a cap was asked for, so an uncapped spec must not be
# announced as random.
cutoff_spec_seed_line <- function(x) {
  switch(
    x$method,
    mc_null = "Draws random numbers: pass the index's `seed` to fix it.",
    # A FINITE cap, not merely a present one: `max_n = Inf` is the explicit spelling of
    # "no cap", and it draws exactly as little as leaving it unset does.
    mixture = if (is.null(x$params$max_n) || !is.finite(x$params$max_n)) {
      NULL
    } else {
      "Draws random numbers: the capped fit sample is drawn under this spec's `seed`."
    },
    # switch must stay exhaustive over the selectors the registry marks seeded.
    cier_abort(
      "cier_error_state",
      "No seed description for cutoff method {.val {x$method}}.",
      data = list(arg = "method", observed = x$method)
    )
  )
}

# The hyperparameters the caller actually set, for print(); NULL when none. Only what was
# supplied: the spec does not carry a selector's own defaults, so printing them would be
# reporting a choice nobody made.
cutoff_spec_params_line <- function(x) {
  if (length(x$params) == 0L) {
    return(NULL)
  }
  shown <- vapply(names(x$params), function(nm) {
    value <- x$params[[nm]]
    # A hyperparameter that is DATA (conformal's `calib`) is reported by size: printing a
    # thousand calibration scores would bury every other line of the spec.
    if (length(value) > 1L) {
      sprintf("%s = <%d scores>", nm, length(value))
    } else {
      paste0(nm, " = ", format(value))
    }
  }, character(1L))
  sprintf("Set: %s.", paste(shown, collapse = ", "))
}

#' Print a cier cutoff spec
#'
#' @param x A `cier_cutoff_spec`, as returned by [cier_cutoff()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_cutoff_spec <- function(x, ...) {
  row <- cier_cutoff_spec_row(x$method)
  tie <- if (is.na(x$tie)) {
    "inclusive (the index default)"
  } else if (!is.na(row$forced_tie)) {
    paste0(x$tie, " (fixed -- the rule is only valid with it)")
  } else {
    x$tie
  }
  headline <- cutoff_spec_headline(x$method)
  rate_line <- cutoff_spec_rate_line(x)
  grid_line <- cutoff_spec_grid_line(x)
  params_line <- cutoff_spec_params_line(x)
  seed_line <- if (row$seeded) cutoff_spec_seed_line(x) else NULL
  side <- if (is.na(row$direction)) NULL else row$direction
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier_cutoff_spec")
    cli::cli_text("Method: {x$method} -- cuts at {headline}.")
    cli::cli_text("{rate_line}")
    if (!is.null(params_line)) cli::cli_text("{params_line}")
    if (!is.null(grid_line)) cli::cli_text("{grid_line}")
    cli::cli_text("Ties at the cutoff: {tie}.")
    if (!is.null(side)) cli::cli_text("Applies to {side}-tail indices only.")
    if (!is.null(seed_line)) cli::cli_text("{seed_line}")
    if (is_cier_gate_spec(x$gate)) {
      cli::cli_text("Gated by {.val {x$gate$stages}}; \\
                     {.code print()} the {.fn cier_gate} spec for its terms.")
    }
    cli::cli_alert_info("Pass as {.code cutoff =} to an index or {.fn cier_screen}.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
