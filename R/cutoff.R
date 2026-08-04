# The cutoff -> flag -> assemble tail of the percentile indices: resolve_cutoff() turns
# index values into one numeric cutoff, apply_flag() into logical flags,
# resolve_index_cutoff() composes both with new_cier_index().
#
# These resolvers TRUST their inputs (the wrapper validated the rate and literal
# `cutoff`; method/direction come from the method spec). The only conditions are the
# runtime abstention (cier_warning_insufficient_items; cutoff is NA_real_, so every
# flag is NA) and the saturation diagnostic (cier_warning_saturated_cutoff; warns but
# resolves).
#
# PAYLOAD CONTRACT -- every cier_warning_insufficient_items raised anywhere in the package
# (here, the person-fit null resolvers, warn_no_pairs) must carry `reason`: a short lower-
# case cause phrase, printed verbatim by cier_screen() as "* <method>: <reason>" and stored
# in $unresolved. Add `n_used` / `n_required` only when the cause IS a score count, since
# print renders them as "(n_used available, n_required needed)" beside the reason. Omitting
# `reason` is not an error -- it silently degrades to a generic string.

# Finite scores a `share` tail needs before a percentile cutoff exists. Vectorised over
# `share`, because cier_audit() asks it of a whole grid of review budgets before any score
# exists and the resolver asks it of one afterwards -- the abstention the audit predicts
# has to be the abstention the resolver makes.
#
# round() before ceiling() neutralises sub-1e-9 IEEE noise in 1 / share so a reciprocal a
# hair above an integer is not pushed up.
percentile_min_n <- function(share) {
  ceiling(round(1 / share, 9L))
}

# Empirical-percentile cutoff at the requested tail mass -- a share of the sample, not a
# calibrated rate. Upper flags the high tail (probs = 1 - share), lower the low tail
# (probs = share). Drops non-finite values, then three degeneracy guards abstain.
resolve_percentile_cutoff <- function(values, direction, share, call) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  min_n <- percentile_min_n(share)
  if (n_used < min_n) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a percentile cutoff at share = {share}: only {n_used} \\
         finite score{?s} (at least {min_n} are needed for a {share} tail).",
        "i" = "Returning {.val NA} as the cutoff; no respondent is evaluated \\
               against it, so every flag is {.val NA}."),
      # `reason` is the short machine-readable cause cier_screen() records in
      # $unresolved; `status` is the same cause in the selector's declared abstention
      # vocabulary (cier_cutoff_specs()$abstains); the counts travel alongside them.
      data = list(reason = "too few finite scores to cut the share tail",
                  status = "too_few_scores",
                  n_used = n_used, n_required = min_n, share = share), call = call
    )
    return(NA_real_)
  }
  upper <- identical(direction, "upper")
  probs <- if (upper) 1 - share else share
  cutoff <- as.numeric(stats::quantile(finite, probs = probs, names = FALSE,
                                       type = 7L))
  flags_all <- if (upper) cutoff <= min(finite) else cutoff >= max(finite)
  if (flags_all) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a percentile cutoff: the scores are effectively \\
         constant, so every scored respondent would be flagged.",
        "i" = "Returning {.val NA} as the cutoff; no respondent is evaluated \\
               against it, so every flag is {.val NA}."),
      data = list(reason = "the scores are effectively constant",
                  status = "constant_scores", n_used = n_used), call = call
    )
    return(NA_real_)
  }
  on_extreme <- if (upper) cutoff == max(finite) else cutoff == min(finite)
  if (on_extreme) {
    extreme <- if (upper) "maximum" else "minimum"
    cier_warn(
      "cier_warning_saturated_cutoff",
      c("The percentile cutoff ({.val {cutoff}}) equals the score {extreme}; \\
         a tie mass at the cutoff flags more than share = {share} of respondents.",
        "i" = "Ties at the cutoff can substantially exceed the requested share \\
               (the documented ranking convention). Inspect the realised flag \\
               rate, or set an explicit {.arg cutoff}."),
      data = list(cutoff = cutoff, share = share, direction = direction),
      call = call
    )
  }
  cutoff
}

# Median-relative cutoff: flag respondents below `frac` of the sample median (Leiner
# 2019 Relative Speed Index; Greszki et al. 2015). Drops non-finite values, then two
# guards abstain.
resolve_median_cutoff <- function(value, frac, call = rlang::caller_env()) {
  finite <- value[is.finite(value)]
  if (length(finite) == 0L) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a median-relative cutoff: no finite values remain.",
        "i" = "Returning {.val NA} as the cutoff; every flag is {.val NA}."),
      data = list(reason = "no finite values remain", status = "no_finite_values",
                  n_used = 0L), call = call
    )
    return(NA_real_)
  }
  med <- stats::median(finite)
  # "Below `frac` of the median" is only a fraction of the median on a positive scale.
  # At a negative median, multiplying by frac moves the cutoff TOWARD zero, so a
  # SMALLER frac cuts a BIGGER tail -- measured on a signed consistency score, frac 0.5
  # flagged 254 of 376 where frac 0.9 flagged 206. At a zero median every frac gives the
  # same cutoff. Both are inverted rather than merely lenient, so abstain rather than
  # return a number that reads like a speed ratio. (Inert on completion time, whose
  # values the wrapper already forces strictly positive.)
  if (med <= 0) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a median-relative cutoff: the sample median is \\
         {.val {med}}.",
        "i" = "A fraction of the median only orders scores on a positive scale; at a \\
               median of zero or below, a smaller {.arg frac} cuts a larger tail.",
        "i" = "Returning {.val NA} as the cutoff; every flag is {.val NA}. Use a \\
               {.arg share} tail on a signed score."),
      data = list(reason = "the sample median is not positive",
                  status = "nonpositive_median", n_used = length(finite),
                  median = med), call = call
    )
    return(NA_real_)
  }
  frac * med
}

# Whether an optional scalar knob was left unset: NULL (a direct internal call, or a field
# an older object never carried), or a scalar NA (a spec whose selector declares no such
# knob). Deliberately NOT a catch-all for "malformed" -- defaulting a vector argument would
# silently discard it, where leaving it alone carries it to the validator that names what
# is wrong with it.
is_unset <- function(x) {
  is.null(x) || (length(x) == 1L && is.na(x))
}

# The realised-grid pair of a selector that walked no curve. One definition, because every
# record carrying the pair -- a resolver's return, an abstention, a provenance record, a
# spec for a selector with no curve -- has to agree on what "no grid" looks like, and
# new_cier_index() rejects a half-filled one.
no_grid <- function() {
  list(grid = NA_character_, n_grid = NA_integer_)
}

# The sorted score curve a curve selector actually walks. "all" is every finite score,
# "unique" the distinct scores, "thin" `n_grid` evenly spaced RANKS of the sorted vector
# (both endpoints kept). The three are different curves: thinning by rank keeps the shape
# of the rank-domain curve and only coarsens it, while collapsing to unique values
# re-spaces the x axis by distinct value, which moves the knee wherever the scores are
# unevenly repeated. `sorted` must already be sorted ascending; the return is a subset of
# it, so any cutoff read off the grid is still an observed score.
curve_grid <- function(sorted, grid, n_grid) {
  # switch() errors untyped on a non-scalar EXPR, so the shape is checked before it; the
  # fallthrough below then covers the other way in -- a grid added to the vocabulary
  # without a branch here.
  if (!rlang::is_string(grid)) {
    cier_abort(
      "cier_error_state",
      "An evaluation grid must be a single string, not {.cls {class(grid)}} of \\
       length {length(grid)}.",
      data = list(arg = "grid", observed = grid)
    )
  }
  switch(
    grid,
    all    = sorted,
    unique = unique(sorted),
    thin   = sorted[unique(as.integer(round(
      seq(1, length(sorted), length.out = min(n_grid, length(sorted)))
    )))],
    # switch must stay exhaustive over cier_cutoff_grids(); fail loudly. Falling through
    # would return NULL, which the caller's point-count guard reads as an empty curve and
    # reports as a degenerate sample rather than an unknown grid.
    cier_abort(
      "cier_error_state",
      "No curve for evaluation grid {.val {grid}}.",
      data = list(arg = "grid", observed = grid)
    )
  )
}

# Maximum-distance-to-chord knee (Biemann et al. 2025) for a convex increasing curve --
# the right-skewed C/IER distribution. The knee is the point of greatest distance below
# the chord joining the sorted endpoints: normalise both axes to [0, 1], take the value
# where `y_norm - x_norm` is most negative. Walks whatever curve it is handed, so the
# caller's grid choice is the whole of the grid effect. Precondition: `values` finite,
# length >= 3, non-constant (resolve_chord_cutoff guarantees this).
chord_knee <- function(values) {
  sorted <- sort(values)
  n <- length(sorted)
  x_norm <- (seq_len(n) - 1L) / (n - 1L)
  y_norm <- (sorted - sorted[[1L]]) / (sorted[[n]] - sorted[[1L]])
  sorted[[which.min(y_norm - x_norm)]]
}

# Integer flag-rate percent for the saturation message; reaches 100 only when EVERY
# scored respondent is flagged (plain round() would show 100% for 999/1000).
saturation_pct <- function(n_flagged, n_scored) {
  pct <- round(100 * n_flagged / n_scored)
  if (pct >= 100 && n_flagged < n_scored) 99 else pct
}

# Warn -- but do NOT abstain -- when a resolved cutoff flags more than half the scored
# respondents. A true-majority low-quality panel should still be flagged; what the
# diagnostic catches is the strongly bimodal sample where the cut lands at or below the
# careful bulk. Shared by the selectors that place their own cut from the shape of the
# scores -- the two knees and the mixture crossover -- since every one of them can land
# there.
#
# The rate is counted through the SAME comparator apply_flag() will use -- a tie mass on
# the cutoff is exactly what saturates it, so assuming `>=` would report a majority the
# strict comparator never flags. Strict `> 0.5` leaves the exact-half boundary unwarned.
#
# `finite` is the already-filtered score vector, which every caller has in hand by the
# time it has a cutoff -- re-filtering here would be a second pass over a vector that can
# run to hundreds of thousands of scores.
warn_saturated_cutoff <- function(cutoff, finite, direction, what, tie, call) {
  n_scored <- length(finite)
  n_flagged <- sum(flag_comparator(direction, tie)$fn(finite, cutoff))
  rate <- n_flagged / n_scored
  if (rate <= 0.5) {
    return(invisible(NULL))
  }
  pct <- saturation_pct(n_flagged, n_scored)
  cier_warn(
    "cier_warning_saturated_cutoff",
    c("The {what} ({.val {cutoff}}) flags {n_flagged} of {n_scored} scored \\
       respondents ({pct}%) -- more than half.",
      "i" = "A majority flag rate can reflect a genuinely low-quality sample, but \\
             also arises when the cut lands at or below the careful bulk of a \\
             strongly bimodal distribution. Inspect the realised rate, or set a \\
             fixed top-tail share with {.arg share}."),
    data = list(cutoff = cutoff, n_flagged = n_flagged, n_scored = n_scored,
                rate = rate),
    call = call
  )
}

# ---- the pure-kernel selector contract ---------------------------------------
#
# A selector kernel (R/cutoff-<selector>.R) is PURE: it validates nothing -- the spec
# constructor did -- raises nothing, and returns list(cutoff, status, diagnostics) with
# the same diagnostic keys on every return path. It never returns `flagged`: only
# apply_flag() produces flags, so the abstention doctrine lives in one place. The two
# record helpers below turn a kernel result into the record the resolution layer reads;
# has_engine() is the seam an engine-backed kernel asks before reaching for its engine.

# The record an abstaining selector returns. `cutoff = NA` forces every flag to NA, and
# the grid pair is empty because a selector that resolved nothing walked no curve it can
# stand behind -- what it *did* walk before giving up is in the kernel's diagnostics.
abstain_record <- function() {
  c(list(cutoff = NA_real_), no_grid())
}

# The record a resolved selector returns, taking the realised grid from the kernel's own
# diagnostics so the cutoff and the curve it was read off travel together.
kernel_record <- function(result) {
  list(cutoff = result$cutoff, grid = result$diagnostics$grid,
       n_grid = result$diagnostics$n_grid)
}

# The index positions a kernel that caps its fit sample fits on: a seeded simple random
# subsample of `max_n` of the `n_used` finite scores, sorted. One definition for the two
# kernels that cap (the mixture crossover, the BIC gate), because the part that must never
# drift between them is the RNG discipline -- with_local_seed() leaves the caller's
# `.Random.seed` byte-identical, and `seed = NULL` passes through to the ambient stream.
# Each caller keeps its own guard for a slice that comes out constant: the abstentions
# differ, the draw does not.
capped_fit_draw <- function(n_used, max_n, seed) {
  with_local_seed(seed, function() sort(sample.int(n_used, as.integer(max_n))))
}

# Whether a selector's Suggests engine is installed. One named seam rather than a bare
# requireNamespace() per selector: every engine-backed selector has to answer this the same
# way -- absent engine, `engine_unavailable` abstention, never an error -- and the seam is
# also what a test can replace to exercise the absent-engine path on a machine that has the
# package.
has_engine <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

# The one warning an abstaining selector owes the user. Each selector supplies only its
# own `cause` -- `reason`, the short phrase cier_screen() prints in $unresolved; `hint`,
# the sentence explaining it; and `count`, the pair of counts to render beside it when
# the cause IS a count (see the payload contract at the top of this file) -- so the
# message shape, the `status` the registry validates, and the payload keys are written
# once rather than once per selector.
#
# `reason` and `hint` are interpolated as VALUES, so cli markup inside them is not
# re-parsed: a cause phrase spells an argument with backticks, not {.arg}.
warn_selector_abstention <- function(what, cause, status, call) {
  cier_warn(
    "cier_warning_insufficient_items",
    c("Cannot resolve a {what} cutoff: {cause$reason}.",
      "i" = "{cause$hint}",
      "i" = "Returning {.val NA} as the cutoff; no respondent is evaluated against \\
             it, so every flag is {.val NA}."),
    data = c(list(reason = cause$reason, status = status), cause$count),
    call = call
  )
}

# Wrap a selector's resolver in the R-SUPPORT veto: the cut still runs, and is withdrawn
# when it lands on a support too coarse to carry it. Returns `resolve` untouched for a
# selector the registry gives no such rule -- every rule that does not read the shape of
# the scores in the value domain -- and for scores that clear the rule.
#
# THREE DECISIONS, all load-bearing.
#
# It wraps here rather than inside each kernel because a kernel is the PUBLISHED ALGORITHM,
# and declining to run it on data it is perfectly well defined for is cier's policy, not
# Rosner's or Otsu's -- the kernels are what the oracles pin, and they should keep saying
# what the paper says. spec_cutoff() is also the only place a SELECTOR meets an INDEX,
# which is what an eligibility rule is about: R/eligibility.R's rules describe cells.
#
# The verdict is taken ONCE, from `values` -- the scores this index produced -- and never
# from whatever vector the wrapped resolver is later handed. The stability gate re-cuts
# `frac` subsamples through this same resolver, and a subsample is smaller than the sample
# by construction, so re-asking a rule with an n floor of its own would veto every re-cut
# and report `unstable` for a cut that reproduced perfectly: measured on a bimodal n = 150
# sample, all 75-score subsamples fail the upper-decile clause, mean Jaccard falls to 0 and
# the gate swaps the kneedle cut at 1.60 for the percentile fallback at 4.30. Eligibility
# is a property of the cell, so it is asked of the cell.
#
# The veto is applied AFTER the resolver, over a cutoff that resolved, because a selector's
# own abstention is both more specific and better advice. "The scores are all equal" beats
# "the support is too coarse", and this rule's hint -- cut a rank-based rule instead -- is
# right for a coarse lattice and wrong for a constant score, where every rule abstains. A
# saturation diagnostic about a cut that is being withdrawn would only mislead, so it is
# muffled on the path that withdraws one. (A coarse cell short-circuits inside
# gated_cutoff() at `selector_abstained` before the stability stage, so the wrapper is
# never the thing that decides a subsample.)
support_vetoed_resolver <- function(resolve, values, spec_row, call) {
  if (length(cell_enforced_rules(spec_row)) == 0L) {
    return(resolve)
  }
  verdict <- support_resolution(values)
  if (isTRUE(verdict$eligible)) {
    return(resolve)
  }
  function(v) {
    resolved <- withCallingHandlers(
      resolve(v),
      cier_warning_saturated_cutoff = function(w) invokeRestart("muffleWarning")
    )
    if (is.na(resolved$cutoff)) {
      return(resolved)
    }
    warn_selector_abstention(spec_row$method,
                             support_abstention_cause(verdict$diagnostics),
                             "insufficient_support_resolution", call)
    abstain_record()
  }
}

# The one abstention cause every curve selector shares: the requested grid left fewer
# points than the selector can read a curve off. Written once because the three that have
# it differ only in how many points they need and in whether they walk or count them. The
# `count` list must keep naming the GRID's point total rather than the score total, so
# print() renders it beside the matching required number rather than two quantities in one
# clause; getting that wrong in one copy and right in the others is what this prevents.
grid_abstention_cause <- function(diagnostics, n_required, word,
                                  verb = "walks") {
  list(
    reason = paste0("the ", diagnostics$grid, " grid leaves fewer than ", word,
                    " points"),
    hint = paste0("A wider grid (grid = \"all\") ", verb, " every score."),
    count = list(n_used = diagnostics$n_grid, n_required = n_required,
                 grid = diagnostics$grid)
  )
}

# The knobs every curve selector shares, defaulted only where genuinely unset. Anything
# malformed travels on to curve_grid()'s typed state error instead of being quietly
# replaced by the default -- `is_unset()` is deliberately not a catch-all.
curve_selector_knobs <- function(grid, n_grid, tie) {
  list(
    grid = if (is_unset(grid)) cier_cutoff_grids()[[1L]] else grid,
    n_grid = if (is_unset(n_grid)) cier_cutoff_grid_points() else n_grid,
    tie = if (is_unset(tie)) cier_flag_ties()[[1L]] else tie
  )
}

# Chord-knee cutoff for an upper-tail index (cutoff_method = "chord"). Drops non-finite
# values, abstains when fewer than three remain, all are equal, or the requested grid
# leaves fewer than three points. Otherwise resolves the knee, warning
# (cier_warning_saturated_cutoff; warn but resolve) when it flags more than half the
# scored respondents -- the bimodal case where the knee sits at or below the careful bulk.
#
# Returns the RECORD form of a resolver's return, list(cutoff, grid, n_grid): the knee is
# only defined relative to the curve it was read off, so the realised grid travels with
# the number it produced rather than being reconstructible from the call. `grid` /
# `n_grid` are NA on abstention -- no curve was walked. `tie` is read for the saturation
# diagnostic only; it does not move the knee.
resolve_chord_cutoff <- function(value, grid = NULL, n_grid = NULL, tie = NULL,
                                 call = rlang::caller_env()) {
  knobs <- curve_selector_knobs(grid, n_grid, tie)
  grid <- knobs$grid
  n_grid <- knobs$n_grid
  finite <- value[is.finite(value)]
  # `||` short-circuits, so min/max are never taken on a < 3-length vector; for
  # length >= 3, `min == max` is the all-equal test.
  if (length(finite) < 3L || min(finite) == max(finite)) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a chord cutoff: fewer than three finite scores, or \\
         all scores equal -- the sorted curve has no knee.",
        "i" = "Returning {.val NA} as the cutoff; every flag is {.val NA}."),
      # No n_required: the same abstention covers "all scores equal", where a required
      # count of 3 would contradict the n_used it sits beside. `status` keeps the two
      # causes apart even though one message covers both.
      data = list(reason = "fewer than three finite scores, or all equal",
                  status = if (length(finite) < 3L) {
                    "too_few_scores"
                  } else {
                    "constant_scores"
                  },
                  n_used = length(finite)), call = call
    )
    return(abstain_record())
  }
  points <- curve_grid(sort(finite), grid, n_grid)
  # Reachable from `grid = "unique"` alone: "thin" keeps at least three ranks (n_grid is
  # validated >= 3) and "all" cannot thin a non-constant vector below three. Two distinct
  # values put both grid points ON the chord, so the argmin is the first of them -- the
  # sample minimum, which flags everybody. That is a degenerate answer, not a knee.
  if (length(points) < 3L) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a chord cutoff: the {.val {grid}} grid leaves \\
         {length(points)} point{?s}, and a curve needs three to bend.",
        "i" = "Returning {.val NA} as the cutoff; every flag is {.val NA}. A wider \\
               grid ({.code grid = \"all\"}) walks every score."),
      data = list(reason = paste0("the ", grid, " grid leaves fewer than three points"),
                  status = "too_few_grid_points", n_used = length(points),
                  n_required = 3L, grid = grid), call = call
    )
    return(abstain_record())
  }
  knee <- chord_knee(points)
  warn_saturated_cutoff(knee, finite, "upper", "chord knee", knobs$tie, call)
  list(cutoff = knee, grid = grid, n_grid = length(points))
}

# Resolve a fixed cutoff. With `n_items` the value is a fraction of the item count
# (`ceiling(value * n_items)`); without it a literal threshold. Rounds before `ceiling()`
# to remove IEEE-754 noise (0.28 * 25 == 7.0000000000000009 -> 7).
resolve_fixed_cutoff <- function(value, n_items) {
  if (is.null(n_items)) {
    return(as.numeric(value))
  }
  ceiling(round(as.numeric(value) * n_items, 9L))
}

# Normalise a resolver's return into the record every caller reads. A selector that walks
# no curve returns the scalar cutoff alone (there is no grid to declare); a curve selector
# returns list(cutoff, grid, n_grid) -- see resolve_chord_cutoff.
as_cutoff_record <- function(x) {
  if (is.list(x)) {
    x
  } else {
    c(list(cutoff = x), no_grid())
  }
}

# Resolve a flagging cutoff from per-respondent index values. Dispatch goes through the
# selector registry: every argument a selector might read is assembled into one bundle
# and handed to that selector's resolver, so adding a selector adds a registry row and a
# resolver, never a branch here. Returns list(cutoff, grid, n_grid); `cutoff` is NA_real_
# when the resolver abstains, and the grid pair is NA for every selector that walks no
# sorted curve.
resolve_cutoff_record <- function(values = NULL, direction = "upper",
                                  method = "percentile", share = NULL,
                                  df = NULL, alpha = NULL, value = NULL,
                                  n_items = NULL, frac = NULL, grid = NULL,
                                  n_grid = NULL, tie = NULL, params = list(),
                                  call = rlang::caller_env()) {
  resolver <- .cier_cutoff_resolvers[[method]]
  # NULL covers both an unknown method and a registered one with no value-only resolver
  # (mc_null is null-referenced). Neither can be resolved here, and resolve_cutoff() is
  # internal -- the wrappers validate what a user supplied -- so both are a state error.
  if (is.null(resolver)) {
    cier_abort(
      "cier_error_state",
      c("Cutoff method {.val {method}} is not resolved by {.fn resolve_cutoff}.",
        "i" = "Null-referenced cutoffs (e.g. {.val mc_null}) are resolved at \\
               their bridge from the scored response block, not the value-only path."),
      data = list(arg = "method", observed = method), call = call
    )
  }
  # A level the caller did not name falls back to the SELECTOR's own, read off the registry
  # rather than from a literal in this signature: one shared default cannot be right for
  # percentile (0.05), chisq (0.001), gpd (0.01) and locfdr (0.2) at once, and a signature
  # default silently overrides the registry row that is supposed to be the single source of
  # truth. NA (a rate-free selector, or a spec carrying none) stays NA, which every
  # resolver reads through is_unset() as "use my own default".
  rate <- .cier_cutoff_specs$default_rate[[match(method, .cier_cutoff_specs$method)]]
  as_cutoff_record(
    resolver(list(values = values, direction = direction, share = share %||% rate,
                  alpha = alpha %||% rate, value = value, n_items = n_items, df = df,
                  frac = frac %||% rate, grid = grid, n_grid = n_grid, tie = tie,
                  params = params, call = call))
  )
}

# The cutoff alone, for the callers that cut with a selector declaring no grid.
resolve_cutoff <- function(...) {
  resolve_cutoff_record(...)$cutoff
}

# ---- cutoff specs on an index ------------------------------------------------

# Every cutoff method one index can be cut with: the value-based selectors defined for
# its flag direction, plus the index-bound ones it owns. It is also what the error for
# an illegal spec lists, so the message names exactly what would have worked.
index_cutoff_methods <- function(row) {
  specs <- cier_cutoff_specs()
  usable <- specs$user_selectable &
    (is.na(specs$direction) | specs$direction == row$flag_direction) &
    (resolvable_from_values(specs$input) |
       specs$method %in% cier_method_cutoff_methods(row$method))
  specs$method[usable]
}

# Whether a selector cuts from the score vector alone, needing nothing only the owning
# index carries. `values_calib` counts: its calibration scores ride on the spec, so
# resolve_cutoff() has everything it needs and the selector cuts any index.
resolvable_from_values <- function(input) {
  input %in% c("values", "values_calib")
}

# Reject a cier_cutoff_spec this index cannot honour, for the two reasons a selector can
# be wrong for an index: it is defined for the other tail, or it needs data only its own
# index carries. Returns the selector's registry row.
check_spec_for_index <- function(spec, row, call) {
  spec_row <- cier_cutoff_spec_row(spec$method, call = call)
  usable <- index_cutoff_methods(row)
  if (!is.na(spec_row$direction) &&
        !identical(spec_row$direction, row$flag_direction)) {
    cier_abort(
      "cier_error_input",
      c("{.val {spec$method}} cuts an {spec_row$direction} tail, but \\
         {.fn {row$method}} flags the {row$flag_direction} one.",
        "i" = "Cutoff methods for this index: {.val {usable}}."),
      data = list(arg = "cutoff", method = row$method, observed = spec$method),
      call = call
    )
  }
  if (!spec$method %in% usable) {
    cier_abort(
      "cier_error_input",
      c("{.fn {row$method}} cannot cut with {.val {spec$method}}.",
        "i" = "{.val {spec$method}} needs data only its own index carries.",
        "i" = "Cutoff methods for this index: {.val {usable}}."),
      data = list(arg = "cutoff", method = row$method, observed = spec$method),
      call = call
    )
  }
  spec_row
}

# The cutoff a cier_cutoff_spec resolves to on one index's scores, with the provenance
# and comparator to record beside it -- or NULL when `cutoff` is not a spec, so every
# caller keeps the branch it already had.
#
# `bridges` maps a selector id to a `function(rate)` for the index-bound selectors the
# owning wrapper resolves itself (the chi-square reference, the person-fit Monte-Carlo
# null); everything else resolves from the score vector alone.
spec_cutoff <- function(cutoff, value, row, bridges = list(),
                        call = rlang::caller_env()) {
  if (!is_cier_cutoff_spec(cutoff)) {
    return(NULL)
  }
  spec_row <- check_spec_for_index(cutoff, row, call)
  bridge <- bridges[[cutoff$method]]
  # An index-bound selector reaches here only for an index that owns it, and such an
  # index must hand over the bridge -- resolve_cutoff() would otherwise run the selector
  # without the df / block only the wrapper has, and fail untyped inside the resolver
  # rather than saying what is wrong.
  if (!resolvable_from_values(spec_row$input) && !is.function(bridge)) {
    cier_abort(
      "cier_error_state",
      c("{.fn {row$method}} accepts {.val {cutoff$method}} but supplied no resolver \\
         for it.",
        "i" = "A selector reading anything but the score vector needs a \\
               {.arg bridges} entry from the wrapper that owns it."),
      data = list(arg = "cutoff", method = row$method, observed = cutoff$method),
      call = call
    )
  }
  if (is.function(bridge)) {
    # A bridged selector reads its own index's reference distribution, never a curve --
    # and the registry bars it from gating, so this branch has no gated form.
    resolved <- as_cutoff_record(bridge(cutoff$rate))
    return(spec_cutoff_record(resolved, cutoff, spec_row))
  }
  # One rate under whichever name this selector's resolver reads it by; the registry
  # already guaranteed only one of them is meaningful. The eligibility wrapper reads this
  # index's own scores to decide, then wraps -- see support_vetoed_resolver().
  resolve <- support_vetoed_resolver(function(values) {
    resolve_cutoff_record(values = values, direction = row$flag_direction,
                          method = cutoff$method, share = cutoff$rate,
                          alpha = cutoff$rate, frac = cutoff$rate,
                          grid = cutoff$grid, n_grid = cutoff$n_grid,
                          tie = cutoff$tie, params = cutoff$params, call = call)
  }, value, spec_row, call)
  if (!is_cier_gate_spec(cutoff$gate)) {
    return(spec_cutoff_record(resolve(value), cutoff, spec_row))
  }
  share <- gate_fallback_share(cutoff)
  resolved <- gated_cutoff(value, row$flag_direction, cutoff$gate,
                           tie = if (is_unset(cutoff$tie)) {
                             cier_flag_ties()[[1L]]
                           } else {
                             cutoff$tie
                           },
                           resolve = resolve, fallback_share = share, call = call)
  spec_cutoff_record(resolved, cutoff, spec_row, fallback_share = share)
}

# Turn a resolver record into what every wrapper reads back from a spec: the cutoff, the
# provenance to record beside it, and the comparator the spec asked for. A cut the gate
# sent to the percentile fallback records `percentile` and the fallback's share, because
# that IS what cut -- the gate record is what says the fallback is why.
spec_cutoff_record <- function(resolved, spec, spec_row, fallback_share = NULL) {
  fell_back <- isTRUE(resolved$fallback_used)
  provenance <- if (fell_back) {
    cutoff_provenance("percentile", fallback_share, gate = resolved$gate)
  } else {
    cutoff_provenance(spec_row$provenance, spec$rate, resolved$grid, resolved$n_grid,
                      gate = resolved$gate)
  }
  list(cutoff = resolved$cutoff, provenance = provenance,
       tie = if (is.na(spec$tie)) NULL else spec$tie)
}

# The comparator a resolved spec asks for, or the package default when it names none
# (and when there was no spec at all). For the wrappers that flag outside
# resolve_index_cutoff().
resolved_tie <- function(resolved) {
  resolved$tie %||% cier_flag_ties()[[1L]]
}

# The comparator a (direction, tie) pair flags with: `fn` applies it, `symbol` is how
# print / summary render it. One row per pair, each pairing the operator with its own
# rendering, so the flags and the sentence describing them cannot drift apart. A missing
# `tie` (a hand-built cier_index) reads as the default, "inclusive".
flag_comparator <- function(direction, tie) {
  strict <- identical(tie, "strict")
  if (identical(direction, "upper")) {
    if (strict) list(fn = `>`, symbol = ">") else list(fn = `>=`, symbol = ">=")
  } else {
    if (strict) list(fn = `<`, symbol = "<") else list(fn = `<=`, symbol = "<=")
  }
}

# Apply a resolved cutoff to index values: "upper" flags values past the cutoff on the
# high side, "lower" on the low side; `tie = "inclusive"` (the default) flags a
# respondent sitting exactly on it, `"strict"` does not. Returns a logical vector the
# length of `values`. NA values are never flagged.
#
# An NA cutoff -- the resolver abstained -- leaves every flag NA, not FALSE: nobody was
# evaluated, and an all-FALSE vector is indistinguishable from "evaluated everyone,
# flagged nobody". The two are told apart by `cutoff_method` (an abstaining resolver
# keeps its provenance), never by the flags.
apply_flag <- function(values, cutoff, direction, tie = cier_flag_ties()[[1L]],
                       call = rlang::caller_env()) {
  check_choice(direction, "direction", cier_flag_directions(), call = call)
  check_choice(tie, "tie", cier_flag_ties(), call = call)
  if (is.na(cutoff)) {
    return(rep(NA, length(values)))
  }
  comparator <- flag_comparator(direction, tie)$fn
  !is.na(values) & comparator(values, cutoff)
}

# Score-only mode: `cutoff = "none"` asks an index for values and nothing else, so no
# resolver runs. That is NOT an abstention. Both leave every flag NA -- nobody was
# evaluated either way -- and the provenance is what separates them: "the cutoff could
# not be resolved" keeps the strategy it tried (`cutoff_method` / `cutoff_rate` / `tie`),
# score-only records none at all. cier_screen() tells the two apart the same way
# (is_score_only), so an unrequested cutoff is never reported as unresolved.
#
# WHERE THE SENTINEL IS CAUGHT. A wrapper that assigns its cutoff to a local
# (`cutoff_value` / `override`) returns via score_only_index() BEFORE that assignment, so
# no numeric-typed local ever holds the string -- R would compare it silently rather than
# error (`"none" <= 2` is FALSE). The wrappers that hand `cutoff` straight to
# resolve_index_cutoff() are caught by its guard instead.
cutoff_none <- function(cutoff) {
  identical(cutoff, "none")
}

score_only_index <- function(value, row) {
  new_cier_index(value, rep(NA, length(value)), row$method, NA_real_,
                 row$flag_direction)
}

# The cutoff provenance record every cier_index carries: how the cutoff was cut, at what
# rate, off which sorted curve, and -- for a gated spec -- what the gates made of it. The
# grid pair defaults to NA because only a selector that walks a curve has one to declare,
# and `gate` to NULL because only a gated spec has one -- built here rather than inline so
# a wrapper cannot hand new_cier_index() a record missing half of it.
cutoff_provenance <- function(method, rate, grid = no_grid()$grid,
                              n_grid = no_grid()$n_grid, gate = NULL) {
  list(method = method, rate = rate, grid = grid, n_grid = n_grid, gate = gate)
}

# The provenance of a wrapper's own cutoff: a literal `cutoff` override is "literal" (no
# rate), otherwise the index's default strategy + rate. Neither walks a curve.
index_provenance <- function(cutoff, default_method, default_rate) {
  if (!is.null(cutoff)) {
    cutoff_provenance("literal", NA_real_)
  } else {
    cutoff_provenance(default_method, default_rate)
  }
}

# Assemble a cier_index for a wrapper that resolved its own cutoff: derive the
# provenance (literal override vs default strategy) and construct. `provenance` is the
# already-derived pair a caller that cut some other way supplies -- a cier_cutoff_spec,
# or one of the override resolvers -- and wins over the derivation.
new_cier_index_provenance <- function(value, flagged, method, cutoff_value,
                                      direction, cutoff, default_method,
                                      default_rate, tie = cier_flag_ties()[[1L]],
                                      provenance = NULL) {
  prov <- provenance %||% index_provenance(cutoff, default_method, default_rate)
  new_cier_index(value, flagged, method, cutoff_value, direction,
                 cutoff_method = prov$method, cutoff_rate = prov$rate, tie = tie,
                 grid = prov$grid, n_grid = prov$n_grid, gate = prov$gate)
}

# Flag via apply_flag() then assemble with provenance: the shared flag -> assemble tail
# of the wrappers that resolve their own cutoff. (cier_page_time and cier_attention keep
# an explicit apply_flag(): their all-flagged warning reads `flagged` before assembly.)
flag_and_assemble <- function(value, cutoff_value, row, cutoff,
                              default_method, default_rate, tie = cier_flag_ties()[[1L]],
                              provenance = NULL, call = rlang::caller_env()) {
  # Backstop only: every wrapper reaching here already returned on `cutoff = "none"`.
  if (cutoff_none(cutoff)) {
    return(score_only_index(value, row))
  }
  flagged <- apply_flag(value, cutoff_value, row$flag_direction, tie, call = call)
  new_cier_index_provenance(value, flagged, row$method, cutoff_value,
                            row$flag_direction, cutoff, default_method,
                            default_rate, tie = tie, provenance = provenance)
}

# Resolve the cutoff and assemble the cier_index for a percentile index -- the shared
# cutoff -> flag -> assemble tail of cier_irv, cier_even_odd, cier_person_total,
# cier_personal_reliability. A `cier_cutoff_spec` cuts by the rule it names, a literal
# `cutoff` passes through verbatim, otherwise the empirical percentile cuts a `share`
# tail. `provenance` optionally overrides the recorded label/rate (total_time / lazr
# pass it for their median-relative / chord overrides, which arrive as `cutoff`);
# `bridges` carries the index-bound resolvers a spec may name (see spec_cutoff).
resolve_index_cutoff <- function(value, row, share, cutoff, provenance = NULL,
                                 tie = cier_flag_ties()[[1L]], bridges = list(),
                                 call = rlang::caller_env()) {
  # Score-only for the wrappers that pass `cutoff` straight through (irv, even-odd,
  # person-total, personal reliability, psychsyn, psychant, autocorrelation); the rest
  # return before they assign a cutoff local.
  if (cutoff_none(cutoff)) {
    return(score_only_index(value, row))
  }
  resolved <- spec_cutoff(cutoff, value, row, bridges, call = call)
  if (!is.null(resolved)) {
    # A spec carries its own comparator; an unset one leaves the index's default.
    cutoff_value <- resolved$cutoff
    provenance <- resolved$provenance
    tie <- resolved$tie %||% tie
  } else {
    rate <- if (is.null(share)) row$default_cutoff_value else share
    cutoff_value <- if (!is.null(cutoff)) {
      cutoff
    } else {
      resolve_cutoff(values = value, direction = row$flag_direction,
                     method = row$default_cutoff_method, share = rate, call = call)
    }
    provenance <- provenance %||%
      index_provenance(cutoff, row$default_cutoff_method, rate)
  }
  flagged <- apply_flag(value, cutoff_value, row$flag_direction, tie, call = call)
  new_cier_index(value, flagged, row$method, cutoff_value, row$flag_direction,
                 cutoff_method = provenance$method, cutoff_rate = provenance$rate,
                 tie = tie, grid = provenance$grid, n_grid = provenance$n_grid,
                 gate = provenance$gate)
}
