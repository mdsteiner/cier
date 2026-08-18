# The cier_cutoff_spec object: a validated, printable description of ONE cutoff rule,
# built by cier_cutoff() and read by cier_find_cutoff(), in
# place of the `cutoff` argument. Every knob a selector takes lives here, so adding a
# selector adds no wrapper argument. The registry (R/cutoff-registry.R) says which
# knobs each selector accepts; this file enforces it.

new_cier_cutoff_spec <- function(method, rate, rate_arg, tie, grid, n_grid, params) {
  structure(
    list(method = method, rate = rate, rate_arg = rate_arg, tie = tie,
         grid = grid, n_grid = n_grid, params = params),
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
  # A NULL value IS the unset value, so it is dropped rather than stored -- the spec
  # records what the caller chose, and print() would otherwise report a knob that changes
  # nothing as a setting. This is why no knob's own default can be NULL: Kneedle's `spar`
  # was, which left the GCV search unaskable once it stopped being the default, and it is
  # spelled `"gcv"` for that reason.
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

# Kneedle's bandwidth: a finite number, or the string asking for smooth.spline()'s GCV
# search instead. smooth.spline() takes any finite bandwidth -- 5 flattens the curve to a
# constant, which the kernel reports as no knee -- so only finiteness is enforced, and the
# string is named in the message because it is the one value a reader would not guess.
check_spar <- function(x, arg, call = rlang::caller_env()) {
  if (identical(x, cier_kneedle_gcv())) {
    return(invisible(x))
  }
  if (!isTRUE(checkmate::check_number(x, finite = TRUE))) {
    cier_abort(
      "cier_error_input",
      "{.arg {arg}} must be a single finite number, or \\
       {.val {cier_kneedle_gcv()}} for the cross-validated search.",
      data = list(arg = arg, observed = x), call = call
    )
  }
  invisible(x)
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
      check_param(params, "spar", check_spar, call = call)
      check_param(params, "curve", check_choice, cier_cutoff_curves(), call = call)
    },
    # A negative `z` puts the upper fence BELOW the median, inverting the rule silently.
    mad = check_param(params, "z", check_number, lower = 0, call = call),
    # Same for `k`: a negative whisker multiplier folds the fence inside the box.
    adjbox = check_param(params, "k", check_number, lower = 0, call = call),
    # `calib` is data, not a knob. A character or factor vector would make every
    # is.finite() FALSE and reach the kernel as a silent "no calibration" abstention, so
    # the type is checked loudly here; how many of its entries are finite is a property of
    # the sample, and the kernel abstains on it.
    conformal = check_param(params, "calib", check_score_vector, call = call),
    # A fraction of the sorted scores. 1 searches the whole distribution, which is a
    # legitimate ask; 0 would search nothing.
    max_gap = check_param(params, "region", check_fraction, call = call),
    # The object the published number was calibrated on. A whole survey and a single scale
    # are different objects, so a threshold applied to the other one is a different rule
    # and the record says so.
    fixed = check_param(params, "unit", check_choice, cier_score_resolutions(),
                        call = call),
    literal = {
      # The threshold itself, in the score's own units, so any finite number is a
      # legitimate one -- a signed consistency index is cut at a negative value.
      check_param(params, "value", check_number, call = call)
      check_param(params, "unit", check_choice, cier_score_resolutions(), call = call)
    },
    # A count of respondents, so at least one -- a search cap of zero is a rule that
    # cannot flag anybody.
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

# Validate the grid knobs. A selector that walks no sorted curve refuses both outright
# rather than accepting a knob it would ignore; one that does walk a curve always ends up
# with a grid recorded, defaulted when the caller named none -- an undeclared grid is what
# makes a curve selector under-specified in the first place.
cutoff_spec_grid <- function(row, grid, n_grid, call) {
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
  # all, kneedle four for its smoothing spline, max_gap four for a spacing to stand out
  # from its neighbours. A grid below the selector's own floor would build a spec that can
  # only ever abstain.
  check_number(n_grid, "n_grid", lower = row$min_grid, whole = TRUE, call = call)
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

#' Describe one cutoff rule
#'
#' Builds a `cier_cutoff_spec`: a portable description of how to turn per-respondent
#' index scores into one threshold. Pass it to [cier_find_cutoff()], in
#' place of naming a rule and its knobs separately. Every
#' knob a rule takes lives on the spec, so choosing a different rule never means learning
#' a different argument.
#'
#' @details
#' **The methods.** Each cuts at a different thing, and they are not substitutes: a
#' percentile cuts a share of *this* sample, a chi-square or Monte-Carlo tail cuts where
#' a careful respondent would be surprising, and a chord knee cuts where the sorted
#' scores bend.
#'
#' | `method` | family | cuts at |
#' |---|---|---|
#' | `"percentile"` | review_budget | the `share` quantile of the observed scores |
#' | `"fixed"` | conventional | `frac` times the item count, rounded up |
#' | `"literal"` | conventional | the threshold you supply as `value` |
#' | `"chisq"` | conventional | the chi-square tail at `alpha`, `df` = items |
#' | `"mc_null"` | calibrated | the `alpha` tail of a null simulated from your data |
#' | `"chord"` | shape_gap | the knee furthest below the chord of the score curve |
#' | `"kneedle"` | shape_gap | the first knee of that curve clearing a margin |
#' | `"mad"` | robust_tail | `z` robust standard deviations from the median |
#' | `"adjbox"` | robust_tail | a boxplot whisker lengthened by the sample's skew |
#' | `"conformal"` | calibrated | an `alpha` order statistic of a clean reference sample |
#' | `"max_gap"` | shape_gap | the midpoint of the widest spacing in the tail |
#'
#' Those are the labels [cier_find_cutoff()] puts on `$cutoffs$family`, spelled the same
#' way, so the table and the record read against each other. Note that a family is not a
#' level: `review_budget` names what the rule promises, `share` names the argument it
#' takes, and the two are never interchangeable.
#'
#' **The family is what the rule promises, and it is the first thing to compare two rules
#' on** -- ahead of accuracy, because a rule that cannot decide that nobody is careless is
#' answering a different question from one that can. A *conventional* rule promises
#' comparability with the studies that used the number. A *review_budget* rule promises
#' your workload and nothing else. A *robust_tail* rule promises "unusual relative to the
#' bulk of this sample". A *shape_gap* rule promises "there is a visible break between two
#' groups". A *calibrated* rule promises a stated error rate under a named null. Only the
#' conventional family transports a number between questionnaires; every other rule is
#' refitted inside each dataset, which is why what travels is the algorithm and not the
#' threshold. The promise is carried on the resolved record itself, in
#' `cier_find_cutoff()`'s `promises` column, so it is read beside the number.
#'
#' Two of them can never answer "nobody": `"percentile"` cuts its share whatever the
#' sample's quality, and `"chord"` takes a global argmax and so always returns a point.
#' The rest can, and a zero-flag result from them is a finding rather than a failure --
#' provided the cutoff itself was attainable (below).
#'
#' **Where each rule comes from.** Where two entries differ, the first states the
#' construction and the second is the source the number cier ships was read from.
#'
#' | `method` | introduced by | and read from |
#' |---|---|---|
#' | `"percentile"` | no source: an empirical quantile | -- |
#' | `"fixed"` | the number you quote, or the index's registered one | -- |
#' | `"literal"` | the number you quote; there is no fall-back | -- |
#' | `"chisq"` | Mahalanobis (1936) | Tabachnick & Fidell (2014); Meade & Craig (2012) |
#' | `"mc_null"` | Niessen et al. (2016) | -- |
#' | `"chord"` | Biemann et al. (2025) | -- |
#' | `"kneedle"` | Satopaa et al. (2011) | -- |
#' | `"mad"` | Hampel (1974) | Iglewicz & Hoaglin (1993); Leys et al. (2013) |
#' | `"adjbox"` | Hubert & Vandervieren (2008) | -- |
#' | `"conformal"` | Vovk et al. (2005) | Lei et al. (2018), the split form |
#' | `"max_gap"` | Dixon (1950) | -- |
#'
#' `"chord"` and `"kneedle"` are the one pair where attribution needs care: Biemann et
#' al. (2025) name their rule after Satopaa et al.'s Kneedle algorithm but deploy the
#' chord construction, which is a different procedure. cier ships both, each under the
#' paper whose construction it implements.
#'
#' When to use which:
#'
#' - `"percentile"` -- the default, and the safe choice: you have a review budget
#'   ("we will inspect the worst 5%") and want a rule that always produces a cutoff.
#' - `"fixed"` and `"literal"` -- the published number, verbatim, so your burden is
#'   comparable with the studies that used it. `"fixed"` states it as a fraction of the
#'   scoring unit's item count, rounded up to a whole item (a longest string over half the
#'   questionnaire); `"literal"` states it outright, in the score's own units, and cannot be
#'   built
#'   without a `value`. Both take a `unit`: a published number was calibrated on a whole
#'   survey or on a single scale, and applying it to the other is a different rule, so the
#'   object it was calibrated on travels with it and cier says so when the two differ.
#'   Neither has a two-sided form -- a published cut-off is a one-sided number and there
#'   is no principled way to invent its mirror -- so neither is offered on an index whose
#'   suspicious tail is both.
#' - `"chisq"` -- [cier_mahalanobis] only, the one index whose score has a real
#'   reference distribution.
#' - `"mc_null"` -- the person-fit indices ([cier_gnormed], [cier_ht]), when the
#'   flag rate should be a finding about the sample rather than a number you set. It cuts
#'   against a reference sample only the owning index can simulate, so **it has to be asked
#'   for at scoring time**: score with
#'   `control = list(cier_gnormed = list(null_reps = 1000))` and the rule becomes available
#'   on that column; without it, [cier_find_cutoff()] logs a refusal saying so. Pass
#'   [cier_find_cutoff()]'s `seed` too -- the cutoff is a bagged quantile and resamples.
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
#'   `spar` moves the knee a long way, and smooth.spline's own GCV search picks it from
#'   the data with an optimum that is not reproducible across BLAS builds. cier fixes it
#'   at `0.1` -- the centre of that search's own optimum over 720 real score curves --
#'   and leaves the search reachable as `spar = "gcv"`. Upper-tail indices only.
#' - `"mad"` -- a robust fence: `median + z x MAD` on an upper-tail index, `median - z x
#'   MAD` on a lower-tail one, with the MAD scaled by 1.4826 so `z` reads as a standard
#'   deviation under normality (`z = 3.5` is Iglewicz & Hoaglin's default). Unlike a
#'   percentile it is not a budget -- it flags whatever the tail holds, which on a clean
#'   sample is often nobody -- and unlike `alpha` it is not a calibrated level either: a
#'   robust-z fence controls no error rate. The shape to watch for is a bounded index with
#'   a point mass at its extreme: more than half the scores on one value collapses the MAD.
#' - `"adjbox"` -- the same robust-fence idea, with the whiskers stretched or shortened by
#'   the *medcouple*, a robust measure of skew. A long right tail widens the fence it is
#'   measured against instead of being flagged wholesale, which is what a plain boxplot
#'   fence gets wrong on a right-skewed C/IER index. Needs the **robustbase** package for
#'   the medcouple; without it installed the rule abstains rather than failing. Expect a
#'   narrow cut, or none: a fence that widens with the tail fires rarely on an index that
#'   has one, and at `k = 1.5` on the bundled `bfi_careless` battery it flags nobody at all
#'   on five of the eight indices whose fence resolves, and 8.4%, 5.3% and 0.3% on the
#'   longest string, the autocorrelation and the Mahalanobis distance. On a *bounded* index
#'   the same widening can carry the fence past what the score can reach; the fence was
#'   built from these scores and every one of them was evaluated against it, so cier keeps
#'   the cut and marks the row `fence_beyond_support` rather than reporting a bare zero.
#'   `$diagnostics$mc_regime` says how far out the paper's fit was read: `"fitted"` inside
#'   the medcouple range the exponents were chosen on, `"extrapolated"` past `0.6`, and
#'   `"saturated"` at the bound, where the medcouple reports only that it ran out of room
#'   while still stretching one whisker 20-fold and collapsing the other.
#' - `"conformal"` -- when you have a second, presumed-clean sample and want the flag rule
#'   to carry a stated error rate rather than a review budget. You pass that sample's
#'   scores as `calib`; the cutoff is one of their order statistics, chosen with a
#'   finite-sample rank correction so that a respondent exchangeable with the clean sample
#'   is flagged with probability at most `alpha`. It never inspects the scores it cuts, so
#'   it is the one rule here whose flag rate is not a property of the sample under review.
#'   Needs no engine. See *What conformal guarantees* below before relying on the number.
#' - `"max_gap"` -- the midpoint of the widest spacing between adjacent sorted scores,
#'   searched over the top `region` (half the sample by default). The picture it fits is a
#'   careless group that has come away from the bulk and left a clear space behind it, and
#'   on `bfi_careless` that is what it finds: the 18 perfect straightliners sit ten
#'   longest-string points above everyone else and the cut goes there. It cuts narrowly on
#'   a clean sample -- 0.2% of a normal bulk over 500 samples of n = 1000, between
#'   `"mad"`'s 0.03% and `"adjbox"`'s 0.47% on the same construction. It is well defined
#'   only on a score with enough resolution for one spacing to
#'   stand out: on a discrete index every spacing is a multiple of the lattice step, so the
#'   widest is routinely a many-way tie and which of the tied breaks gets cut at is an
#'   accident of ordering, which cier declines rather than returning as a threshold.
#'
#' **When each rule declines.** A rule that cannot cut resolves `NA`, carries the reason,
#' and leaves every flag it would have produced `NA`. It is a return value, not an error,
#' and the rest of the call still runs.
#'
#' | `method` | declines when |
#' |---|---|
#' | `"percentile"` | too few finite scores for the budget, or a tail so tied it sits on one value |
#' | `"fixed"`, `"literal"`, `"chisq"` | never on their own |
#' | `"mc_null"` | the index cannot simulate its null, or the null holds no finite score |
#' | `"chord"` | fewer than three finite scores, all equal, too few grid points, or coarse support |
#' | `"kneedle"` | as `"chord"` (four scores), and when no knee clears the `S` margin |
#' | `"mad"` | fewer than two finite scores, or a zero median absolute deviation |
#' | `"adjbox"` | fewer than five finite scores, all equal, a zero scale, or no **robustbase** |
#' | `"conformal"` | the calibration sample you passed holds no finite score |
#' | `"max_gap"` | fewer than four finite scores, all equal, coarse support, or a tied gap |
#'
#' "Coarse support" is the shape rules' own admissibility clause, spelled out below.
#' `"mc_null"` names the owning index's failure: too few items, too few complete cases or
#' too few varying respondents.
#'
#' Passing **no** calibration sample at all is a different outcome and not in this table:
#' `cier_cutoff("conformal")` cannot be built without `calib`, and a `cier_find_cutoff()`
#' call that supplies none logs conformal as a refusal with no row at all. The row above is
#' the abstention -- a sample that arrived and turned out to carry nothing to calibrate on.
#'
#' Every rule can also decline where the cutoff it resolved lies outside the range the score
#' can reach (below).
#'
#' **A curve rule is under-specified without a grid.** `"chord"`, `"kneedle"` and
#' `"max_gap"` all read the shape of the sorted scores, and
#' *which* scores they read is
#' a choice: every finite score (`grid = "all"`, the default), the distinct scores
#' (`"unique"`), or `n_grid` evenly spaced ranks (`"thin"` -- roughly what you would get by
#' reading a knee off a plot). These are three different curves, and the same rule lands in
#' a different place on each, so two researchers following the same published recommendation
#' -- one passing every score, one passing a plotting grid -- can cut materially different
#' shares of the same sample. cier therefore records the grid it actually walked on every index
#' it cuts this way, in `$cutoffs$grid` and `$cutoffs$n_grid`; `summary()` reports it beside
#' the rule. The grid means the
#' same thing for all three, but it bites differently: for the two knees it decides how
#' finely the curve they bend is drawn, and for `"max_gap"` whether the spacings measured
#' are the sample's or the support's.
#'
#' **`"chord"` and `"kneedle"` are not duplicates, and the difference is the point.**
#' Given a curve it can read, `"chord"` takes a global argmax, so it always finds a knee --
#' it has no way to answer *there is no break here*. `"kneedle"` walks the candidates in
#' order against a margin and can answer exactly that. Running both is what makes "how
#' often does a shape rule decline to cut on clean data?" answerable at all, with
#' `"chord"`'s rate pinned at zero as the contrast. Neither is exempt from the abstentions
#' every selector has: too few finite scores, scores that are all equal, a grid that leaves
#' too few points, or a support too coarse for a shape rule (below) still leave both with
#' no cutoff and every flag `NA`.
#'
#' Because `"chord"` cannot decline, what it has to say about whether there *is* a break is
#' in the number rather than in the decision: it reports its realised **depth** -- how far
#' the curve falls below the chord, in the normalised unit square, larger the sharper the
#' bend -- beside the cutoff and the grid it was read off. A depth of `0` means the curve
#' never falls below its chord at all (a straight line, or one bending the other way), and
#' the cut is then the sample minimum and flags everybody. No
#' threshold is registered on that depth, because the source paper supplies none and any
#' number cier put there would be cier's own rather than a calibrated level. Read it as a
#' description of *this* curve's shape and not as a contamination score: which way the depth
#' moves when careless respondents are added turns out to depend on the index, and on two of
#' the seven this package will put a chord on it moves *down*.
#'
#' `"kneedle"`'s sensitivity ships at Satopää et al.'s published default `S = 1`, used as
#' published and not calibrated against anything here. **At that default it declined on none
#' of 360 clean simulated score vectors** -- the same rate as `"chord"`, which cannot
#' decline at all. So the contrast the two are kept for is live in principle (on a straight
#' line `"kneedle"` reports no knee and `"chord"` still returns its argmin) and was not live
#' on clean data at applied sample sizes: what the two differed in there was *where* they
#' cut, at a median 8.0% of the sample against `"chord"`'s 12.7%. `S` has to be raised an
#' order of magnitude before the decline appears at all -- no declines at `S` = 1, 2, 3 or
#' 5, two of 360 at `S` = 10, 12.8% at `S` = 25 and 26.1% at `S` = 50 -- which is worth
#' knowing before treating a knee as evidence that a break exists.
#'
#' **A cutoff outside the range the statistic can reach is never a clean zero.** Some
#' scores are bounded by arithmetic rather than by the data: a longest string cannot exceed
#' the item count, a correlation cannot leave \eqn{[-1, 1]}, IRV cannot exceed the
#' variability the response scale allows, and a classical Mahalanobis distance obeys
#' \eqn{(n-1)^2/n}. A rule can still cut past that bound -- a published threshold longer
#' than the questionnaire does, and so, less obviously, does a *data-driven* fence, because
#' a robust whisker widened by a skewed sample can pass the arithmetic maximum. It then
#' flags nobody whatever the respondents answered, which is a fact about the threshold and
#' not a clean bill of health for the sample. Six of the eleven rules can land there:
#' `"fixed"`, `"literal"`, `"chisq"`, `"conformal"`, `"mad"` and `"adjbox"`. The other five
#' read a quantile, a knee or a spacing of the scores being cut, so their cut is inside the
#' observed range and inside the attainable one with it.
#'
#' cier answers the six in two ways, because they are two different situations.
#' `"fixed"`, `"literal"`, `"chisq"` and `"conformal"` take their number from *outside*
#' this sample -- a published cut-off, a number you typed, a quantile on the item count,
#' another sample's scores -- so a number this design cannot reach means the rule never
#' applied here: the cutoff is withdrawn with `status` `"threshold_outside_attainable_range"`
#' and every flag is `NA`. `"mad"` and `"adjbox"` build their fence from the scores of the
#' very respondents being judged, so a fence past the bound is a statement about those
#' respondents -- their tail is too heavy for the rule to call anybody unusual. The cut-off
#' stands, `status` is `"fence_beyond_support"`, and every scored respondent is evaluated
#' against it and gets a genuine `FALSE`. Either way the bound, what fixed it and the
#' realised multiple of it are on the record's `$diagnostics`.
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
#' `P(flag) <= alpha` for a respondent *exchangeable with the calibration sample*. It rests
#' on two conditions, and **cier can check neither of them**.
#'
#' *One: the rows must be exchangeable.* The finite-sample rank correction assumes the
#' calibration scores and the score being cut are draws from one exchangeable sequence. A
#' second administration of the same person does not merely perturb the estimate the way it
#' would for `"percentile"` -- it voids the coverage this rule advertises. cier carries no
#' respondent id and so cannot see a repeated respondent; screen one row per person.
#'
#' *Two: whatever `calib` is, is what the level holds against.* Read literally, `alpha`
#' bounds how often conformal flags someone drawn from the calibration sample's own
#' distribution -- and in a screening problem that sample is usually drawn from the very
#' data being screened. Then the level holds against the **contaminated mixture**, not
#' against the careful respondents the phrase "false positive" suggests. How clean your
#' calibration sample is decides what the number means, and it is not something the method,
#' or cier, can tell you.
#'
#' Measured at `alpha = 0.05` on simulated data, the rate against the mixture stays near
#' the level it was set at (.044 clean, .044 at 5% and 10% contamination, .037 at 20%),
#' while the rate among the *genuinely careful* falls away beneath it: .044, .032, .023,
#' .013 at 0%, 5%, 10% and 20%. Conservative, then -- but no longer the number you set, and
#' not one number either: at 20% contamination it ran from .001 to .058 across six index
#' and tail combinations in the same design, because how far the level drifts depends on
#' how well that index separates careless respondents from careful ones. The guarantee is
#' exact only on a calibration sample that is actually clean, and how clean yours is is not
#' something the method can check.
#'
#' A calibration sample drawn from *clean* data behaves the other way round, and this is
#' the trade to see: the rate among careful respondents then holds near `alpha` (.044 to
#' .041 across the same range) while the rate against the screened sample as a whole climbs
#' with contamination (.045 to .092), which is what a flag rate tracking the sample's
#' quality looks like.
#'
#' One more way exchangeability breaks, and it needs no contamination at all: an index that
#' estimates its reference *from the sample* -- item means, a centroid, an item-popularity
#' ordering -- gives a respondent a different score depending on which block they were
#' scored in. Score the calibration and screening halves separately and the two sets of
#' scores are no longer exchangeable, whatever the respondents did. Measured on clean data
#' at `alpha = 0.05`, [cier_person_total] came out at .058 that way and at .049 when the
#' halves were scored together and split afterwards; [cier_mahalanobis] held the level under
#' both. Score the two halves in one call and split them afterwards where you can.
#'
#' One further thing a careful reader should know: `"conformal"` at `alpha` and
#' `"percentile"` at `share = alpha` are near-identical estimators on a continuous score:
#' the two flag sets agree at Jaccard .75 at n = 200 and .90 at n = 1000, and converge on
#' identity from there. What conformal buys is not a different cut but a *defensible* one
#' -- the rank correction and the strict comparator -- which is why it is the rule that
#' still behaves on an **integer-valued** index (longest string, a run count, whole
#' seconds), where every other rule here either fits the quantisation lattice or lands its
#' cut inside a tie block.
#'
#' **`share` and `alpha` are different quantities.** `share` is a review budget: the
#' cutoff is a quantile of *these* scores, so it cuts that share of this sample whatever
#' the sample's quality, and it controls no false-positive rate. `alpha` is a level read
#' off a reference distribution -- a chi-square tail, a simulated null -- so the share of
#' your sample flagged is free to differ from it. Each method takes one or the other,
#' never both, and supplying the wrong one is an error rather than a silent rename.
#'
#' **Which methods an index accepts.** A method that reads only the score vector
#' (`"percentile"`, `"chord"`, `"kneedle"`, `"mad"`, `"adjbox"`, `"max_gap"`)
#' works on any index whose flag
#' direction it is defined for -- `"chord"` and `"kneedle"` cut an upper tail,
#' and the rest either. `"conformal"` also cuts
#' either tail of any index, but **one index per spec**: its `calib` scores are on that
#' index's scale, so a conformal spec cannot cut a whole battery and belongs on a
#' single index. `"literal"` cuts any index too, since a threshold you supply reads no
#' data at all. `"chisq"`, `"fixed"`
#' and `"mc_null"` need data only their own index has (the degrees of freedom, the item
#' count, the scored response block), so they are accepted only by the indices that own
#' them. Anything else is a typed error naming what the index can cut with.
#'
#' An index suspicious in **both** tails ([cier_irv]) narrows that further: it admits only
#' the rules with a defined two-sided form -- `"percentile"`, `"mad"`, `"adjbox"` and
#' `"max_gap"` -- and cuts each of them once per tail, splitting a review budget in half
#' between the two. Naming a one-sided rule there is a typed error rather than a cut that
#' quietly leaves one end unevaluated.
#'
#' **A rule that reads a shape needs a score with a shape to read.** `"chord"`,
#' `"kneedle"` and `"max_gap"`
#' all cut where the *distribution* of the scores bends, splits or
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
#' `"mad"` and `"adjbox"` need a non-zero median absolute deviation
#' (`zero_scale`), and `"conformal"` needs a calibration sample large enough for the `alpha`
#' asked of it (see *What conformal guarantees* above).
#'
#' **A literal threshold needs no spec.** Pass the number itself
#' (`cutoff = 3`), and `cutoff = "none"` for scores with no cutoff at all.
#'
#' @param method Cutoff method: one of `"percentile"`, `"fixed"`, `"literal"`, `"chisq"`,
#'   `"mc_null"`, `"chord"`, `"kneedle"`, `"mad"`, `"adjbox"`, `"conformal"`, `"max_gap"`
#'   (see the table under *Details*).
#' @param share Review budget -- the share of the sample to cut, a number in `(0, 1)`.
#'   Accepted by `"percentile"` (`0.05` by default), and by no other method: it is the
#'   only rule here that cuts a budget rather than reading a level or a shape. On an index
#'   suspicious in both tails it is halved and each half resolved on its own tail, which
#'   makes it a floor on the workload rather than the workload: two rounded-up tail
#'   quantiles need not sum back to it, and a tie mass on either cut is spent whole.
#' @param alpha Calibrated level for a reference distribution, a number in `(0, 1)`.
#'   Accepted by `"chisq"` (`0.001` by default), `"mc_null"` (`0.05`) and `"conformal"`
#'   (`0.05`).
#' @param grid Which sorted score curve a curve rule walks: `"all"` every finite score
#'   (default), `"unique"` the distinct scores, `"thin"` `n_grid` evenly spaced ranks.
#'   Accepted by `"chord"`, `"kneedle"` and `"max_gap"`; on any
#'   other method it is a typed error, since there is no curve to grid.
#' @param n_grid Points to thin to, a whole number. Meaningful only with
#'   `grid = "thin"` (`2000` by default); supplying it alongside another grid is a typed
#'   error rather than a knob that does nothing. Thinning a curve with fewer than `n_grid`
#'   scores keeps all of them, and the realised point count -- not the request -- is what
#'   the index records. The floor is the rule's own, not a shared number: 3 for `"chord"`,
#'   4 for `"kneedle"` and `"max_gap"` -- below it the rule could only ever abstain, so
#'   the spec is refused rather than built.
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
#'   all. `print()` and `summary()` of the [cier_find_cutoff()] record both report that tie
#'   mass beside the cut, so the choice is never silent.
#' @param ... Further hyperparameters for `method`. An argument the chosen method does
#'   not accept is a typed error, never ignored.
#'
#'   - `"kneedle"` takes `S`, the sensitivity (a non-negative number, `1` by default --
#'     the drop a candidate knee must take, in grid steps, before it counts, so a larger
#'     `S` skips candidates a smaller one accepts); `spar`, the smoothing bandwidth
#'     passed to [stats::smooth.spline()] (`0.1` by default; typically in `(0, 1]`, and a
#'     large value flattens the curve to the point where the rule reports no knee, while
#'     `spar = "gcv"` hands the choice to the spline's cross-validated search, whose
#'     optimum differs between machines); and `curve`, `"convex"` (default) or
#'     `"concave"` -- the shape the sorted curve is read as. The convex reading is the
#'     right-skewed C/IER shape and places the knee near the top of the curve; the
#'     concave reading is the paper's
#'     own orientation and places it near the bottom (measured across 400 samples: the
#'     93rd against the 33rd percentile of the sorted scores on average), so on an
#'     upper-tail index it cuts a much wider tail.
#'   - `"mad"` takes `z`, the distance from the median in scaled MADs (a non-negative
#'     number, `3.5` by default; a negative one would put an upper fence *below* the
#'     median, and `0` puts it exactly on the median, which flags half the sample).
#'   - `"adjbox"` takes `k`, the whisker multiplier (a non-negative number, `1.5` by
#'     default -- the standard whisker; `3` is the conventional "extreme" fence).
#'   - `"conformal"` takes `calib`, and cannot be built without it: the same index's
#'     scores on a **separate**, presumed-clean sample (a numeric vector; `NA`s are
#'     dropped). Score that sample with `cutoff = "none"` and pass its `$value`. It must be
#'     disjoint from the data being cut -- calibrating on the scores under review is the
#'     leakage the guarantee is defined against -- and its scale must be the index's, which
#'     is why one spec cuts one index. With fewer than `1 / alpha - 1` finite calibration
#'     scores no order statistic carries a tail as small as `alpha`; the cutoff is then
#'     `Inf` (or `-Inf` on a lower-tail index) and flags nobody, which is the honest answer
#'     rather than an abstention, and cier warns and says how many scores the level needs.
#'   - `"max_gap"` takes `region`, the fraction of the sorted scores searched from the
#'     suspicious end (a number in `(0, 1]`, `0.5` by default; `1` searches the whole
#'     distribution for the globally widest spacing).
#'   - `"fixed"` and `"literal"` take `unit`, the object the published number was
#'     calibrated on: `"survey"` (default) or `"scale"`. It is recorded and reported, never
#'     enforced -- applying a survey-level number per scale is a decision you may want to
#'     make, and cier's part is to say that the result is a different rule from the
#'     published one. `"literal"` also takes `value`, the threshold itself in the score's
#'     own units, and cannot be built without it: there is no number cier could invent.
#'     `"fixed"`'s level is `frac`, and where you set none the index's own registered
#'     convention stands in.
#'
#' @return A `cier_cutoff_spec`. Pass it to [cier_find_cutoff()] as a rule to cut by;
#'   `print()` describes it.
#'
#' @section Outside the evidence base:
#' **One of the eleven rules: `"conformal"`.** The other ten are inside the evidence base
#' behind this package's defaults; no screening protocol in it cuts with `"conformal"`. So
#' cier can say what that rule computes and what its guarantee is conditional on, and not
#' how well it detects anything. What has been measured for it is whether its stated level
#' survives contamination -- the drift figures under *What conformal guarantees* -- and a
#' level that holds is not a detection result.
#'
#' @references
#' Biemann, T., Koch-Bayram, I. F., Meier-Barthold, M., & Aguinis, H. (2025).
#' Using Markov chains to detect careless responding in survey research.
#' *Organizational Research Methods*, 28(4), 543-568.
#' \doi{10.1177/10944281251334778}
#'
#' Dixon, W. J. (1950). Analysis of extreme values. *The Annals of Mathematical
#' Statistics*, 21(4), 488-506. \doi{10.1214/aoms/1177729747}
#'
#' Hampel, F. R. (1974). The influence curve and its role in robust estimation.
#' *Journal of the American Statistical Association*, 69(346), 383-393.
#'
#' Hubert, M., & Vandervieren, E. (2008). An adjusted boxplot for skewed
#' distributions. *Computational Statistics & Data Analysis*, 52(12), 5186-5201.
#' \doi{10.1016/j.csda.2007.11.008}
#'
#' Iglewicz, B., & Hoaglin, D. C. (1993). *How to Detect and Handle Outliers*.
#' ASQC Quality Press.
#'
#' Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J., & Wasserman, L. (2018).
#' Distribution-free predictive inference for regression. *Journal of the American
#' Statistical Association*, 113(523), 1094-1111. \doi{10.1080/01621459.2017.1307116}
#'
#' Leys, C., Ley, C., Klein, O., Bernard, P., & Licata, L. (2013). Detecting
#' outliers: Do not use standard deviation around the mean, use absolute deviation
#' around the median. *Journal of Experimental Social Psychology*, 49(4), 764-766.
#'
#' Mahalanobis, P. C. (1936). On the generalised distance in statistics.
#' *Proceedings of the National Institute of Sciences of India*, 2(1), 49-55.
#'
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437-455. \doi{10.1037/a0028085}
#'
#' Niessen, A. S. M., Meijer, R. R., & Tendeiro, J. N. (2016). Detecting careless
#' respondents in web-based questionnaires: Which method to use? *Journal of
#' Research in Personality*, 63, 1-11. \doi{10.1016/j.jrp.2016.04.010}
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
#' @family orchestration
#' @export
#' @examples
#' # A wider review budget.
#' cier_cutoff("percentile", share = 0.10)
#'
#' # The published number, verbatim, carrying the object it was calibrated on: a longest
#' # string over half the questionnaire, calibrated on whole surveys.
#' cier_cutoff("fixed", frac = 0.5, unit = "survey")
#'
#' # Or the number itself, in the score's own units.
#' cier_cutoff("literal", value = 12)
#'
#' # The chord knee -- let the data place the cut -- and the same knee read off the
#' # distinct scores instead of all of them. The grid is part of the rule, and the
#' # resolved cutoff records which one was walked.
#' cier_cutoff("chord")
#' cier_cutoff("chord", grid = "unique")
#'
#' # Satopaa's Kneedle asks the same question but may answer "no knee". The smoothing
#' # bandwidth is load-bearing, so cier pins it at 0.1 rather than searching for it; a
#' # smaller one keeps more of the curve's shape.
#' cier_cutoff("kneedle", spar = 0.05)
#'
#' # A robust fence is not a review budget: it cuts where the scores stop looking like
#' # the bulk of the sample, which on some data is nobody.
#' cier_cutoff("mad")
#'
#' # Skew-adjusting the same fence is a different rule, not the same rule tuned. The
#' # medcouple comes from robustbase, and the rule abstains rather than failing when
#' # that is not installed.
#' cier_cutoff("adjbox")
#'
#' # The widest spacing in the upper half of the sorted scores.
#' cier_cutoff("max_gap")
#'
#' # Ties at the cutoff: on a coarse score a percentile can land exactly on a value
#' # many respondents share, and the comparator then decides all of them at once.
#' cier_cutoff("percentile", share = 0.025, tie = "strict")
#'
#' # Split-conformal calibrates against a clean reference sample and cuts at a stated
#' # error rate. `calib` holds that sample's scores, on the scored index's own scale, so
#' # a conformal spec cuts one index rather than a battery.
#' clean <- cier_score(bfi_careless[1:200, 1:44],
#'                     methods = "cier_longstring")$value[, 1L]
#' cier_cutoff("conformal", alpha = 0.05, calib = clean)
#'
#' # alpha = 0.01 needs 99 calibration scores. With 40 there is no order statistic small
#' # enough, so the cutoff is Inf and flags nobody -- reported, not silently rounded to
#' # something attainable.
#' cier_cutoff("conformal", alpha = 0.01, calib = clean[1:40])
cier_cutoff <- function(method, share = NULL, alpha = NULL, grid = NULL,
                        n_grid = NULL, tie = NULL, ...) {
  call <- rlang::current_env()
  row <- cier_cutoff_spec_row(method, user_only = TRUE, call = call)
  dots <- list(...)
  rate <- cutoff_spec_rate(row, share, alpha, dots, call)
  params <- cutoff_spec_params(row, dots, call)
  check_required_params(row, params, call)
  grids <- cutoff_spec_grid(row, grid, n_grid, call)
  new_cier_cutoff_spec(
    method = row$method, rate = rate, rate_arg = row$rate_arg,
    tie = cutoff_spec_tie(row, tie, call), grid = grids$grid, n_grid = grids$n_grid,
    params = params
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
    conformal       = "an order statistic of a clean reference sample, rank-corrected",
    max_gap         = "the midpoint of the widest spacing in the tail of the scores",
    literal         = "the threshold you supplied, in the score's own units",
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
  if (identical(x$method, "literal")) {
    return(sprintf("Level: none -- the cutoff is %s, the number you supplied.",
                   format(x$params$value)))
  }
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
# nothing. Only the Monte-Carlo null draws, and it draws TWICE from two different streams:
# the index simulates the reference sample under `cier_score()`'s seed, and the selector
# bags a tail quantile of it under `cier_find_cutoff()`'s. Both have to be fixed, so the
# sentence names both rather than sending the reader to one. The switch stays because the
# registry's `seeded` column is what decides whether this is called at all, and a selector
# added there needs a sentence here.
cutoff_spec_seed_line <- function(x) {
  switch(
    x$method,
    mc_null = paste("Draws random numbers twice: pass `cier_score()`'s `seed` to fix the",
                    "simulated null and `cier_find_cutoff()`'s to fix the bagged quantile."),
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
    cli::cli_alert_info("Pass to {.fn cier_find_cutoff} as a rule to cut by.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
