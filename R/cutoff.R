# The cutoff -> flag tail: resolve_cutoff() turns a score vector into one numeric cutoff,
# apply_flag() turns that cutoff into logical flags. They are two steps and stay two --
# scoring and cutting are separate decisions taken by separate verbs, so nothing here
# assembles a record or reads one. R/cier-find-cutoff.R and R/cier-flag.R are the verbs
# that do.
#
# EVERY RESOLVER RETURNS list(cutoff, grid, n_grid, diagnostics), normalised by
# as_cutoff_record(). `cutoff` is NA_real_ on abstention; the grid pair is NA for a
# selector that walks no sorted curve; `diagnostics` is whatever the selector's kernel
# computed -- the fence, the medcouple, the calibration rank -- and travels on the
# abstaining path too, because what the rule computed before withdrawing is what says why
# it withdrew.
#
# These resolvers TRUST their inputs (the caller validated the rate and literal `cutoff`;
# method/direction come from the method spec). The only conditions are the runtime
# abstention (cier_warning_insufficient_items; cutoff is NA_real_, so every flag is NA)
# and the saturation diagnostic (cier_warning_saturated_cutoff; warns but resolves).
#
# A RESOLVER CUTS ONE TAIL. An index registered suspicious in BOTH (cier_index_tails())
# resolves each tail through this layer separately, so nothing here has to know that a
# rule is being read at two ends: what makes the pair a rule rather than an improvisation
# is the registry's `two_sided` column, and what splits a review budget between the tails
# is the caller that knows there are two.
#
# THREE VETOES WRAP EVERY CUT, all applied AFTER a resolver that resolved, because a
# selector's own abstention is the more specific advice and there is nothing to veto until
# a number exists. support_vetoed_resolver() withdraws a shape rule on a support too coarse
# to carry it; range_vetoed_resolver() judges any cut that landed where the statistic cannot
# go (R/attainable-range.R); unscored_vetoed_resolver() withdraws any cut over a column on
# which no respondent was scored.
#
# THE RANGE VETO IS THE ONE THAT DOES NOT ALWAYS WITHDRAW. An imported threshold this design
# cannot reach abstains, because the rule never applied here; a robust fence built from
# these very scores keeps its cut and is marked `fence_beyond_support`, because the rule did
# measure every scored respondent and cleared them. R/attainable-range.R holds the branch,
# keyed on the selector's registry family.
#
# THE LAST TWO ARE THE ONES THE ABSTENTION DOCTRINE COULD NOT REACH ON ITS OWN, and they
# fail the same way: the flags were already NA, but the reported BURDEN was 0, so a rule
# nobody could have tripped read as a rule that cleared everybody. They are composed in
# spec_resolve() rather than inside any selector, so a selector added later inherits both --
# which is also why their statuses belong to the module and are spelled by no selector's
# cause function (unscored_abstention_cause, attainable_abstention_cause,
# fence_beyond_support_cause).
#
# PAYLOAD CONTRACT -- every cier_warning_insufficient_items raised anywhere in the package
# (here, the person-fit null resolvers, warn_no_pairs) must carry `reason`: a short lower-
# case cause phrase, rendered as "<method>: <reason>". A warning naming SEVERAL methods
# carries one phrase per method, aligned with `method`; every other raiser carries one.
# Add `n_used` / `n_required` only when the cause IS a score count, since it renders as
# "(n_used available, n_required needed)" beside the reason. Omitting `reason` is not an
# error -- it silently degrades to a generic string.

# Finite scores a `share` tail needs before a percentile cutoff exists. Vectorised over
# `share`, because cier_prepare() asks it of a whole grid of review budgets before any score
# exists and the resolver asks it of one afterwards -- the abstention the audit predicts
# has to be the abstention the resolver makes.
#
# THE FLOOR IS "AT LEAST ONE EXPECTED RESPONDENT IN THE TAIL", n >= 1 / share, and what it
# buys is BURDEN FIDELITY rather than a cutoff that exists. The quantile is defined far
# below it -- type-7 never extrapolates, so the cut lands strictly inside the observed range
# at every n, and the realised tail always holds at least one respondent. What degrades is
# the relation between the budget asked for and the burden delivered: at the floor the
# realised burden is the requested share exactly, and below it the rule overshoots, by
# 3.3-fold at n = 61 against a 0.5% request.
#
# The order-statistic reading -- the expected mass beyond the observed maximum is 1/(n + 1),
# so a tail of mass `share` first fits inside the observed range at n >= 1/share - 1 -- puts
# the floor one respondent lower. The two therefore disagree at exactly one n per share
# (9, 19, 39, 79, 99, 199 for the shares this package reports), and cier takes the stricter
# of them.
#
# It is also what makes a TWO-SIDED budget cost double. Half the share goes to each tail, so
# each tail asks for 2 / share and a two-sided 1% rule needs 200 scores where the one-sided
# rule needs 100 -- so it abstains at n = 121 and at n = 199 and resolves at n = 200.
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
      # `reason` is the short machine-readable cause a caller records beside the
      # unresolved cutoff; `status` is the same cause in the selector's declared
      # abstention vocabulary (cier_cutoff_specs()$abstains); the counts travel alongside.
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
# spec for a selector with no curve -- has to agree on what "no grid" looks like; a
# half-filled pair would report a grid nobody walked.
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

# Maximum-distance-to-chord knee for a convex increasing curve -- the right-skewed C/IER
# distribution. The knee is the point of greatest distance below the chord joining the
# sorted endpoints: normalise both axes to [0, 1], take the value where `y_norm - x_norm`
# is most negative. Walks whatever curve it is handed, so the caller's grid choice is the
# whole of the grid effect. Precondition: `values` finite, length >= 3, non-constant
# (resolve_chord_cutoff guarantees this).
#
# ATTRIBUTION: the DEPLOYED procedure is Biemann et al.'s (2025); the algorithm that paper
# names -- Kneedle -- is Satopaa et al.'s (2011) and is a different construction, shipped
# separately as `kneedle`.
#
# IT CANNOT DECLINE, and that is a property to report rather than one to repair: a global
# argmin exists on any non-constant curve, so its no-cut rate is 0 BY CONSTRUCTION.
#
# `depth` is what a decline threshold would have thrown away -- the realised distance below
# the chord, larger the sharper the bend -- and it is reported continuously rather than
# turned into a rule, because the source paper supplies no threshold on it. A depth of 0
# says the curve never falls below its chord at all, so the knee is the first point and the
# cut is the sample minimum, which flags everybody.
chord_knee <- function(values) {
  sorted <- sort(values)
  n <- length(sorted)
  x_norm <- (seq_len(n) - 1L) / (n - 1L)
  y_norm <- (sorted - sorted[[1L]]) / (sorted[[n]] - sorted[[1L]])
  gap <- y_norm - x_norm
  at <- which.min(gap)
  list(cutoff = sorted[[at]], depth = -gap[[at]], knee_index = at)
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
# scores -- the two knees and the widest gap -- since every one of them can land there.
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
#
# WHERE A KERNEL MUST ABSTAIN THOUGH THE PUBLISHED RULE RETURNS A NUMBER. A selector's
# job is to answer "where is the cut", and an algorithm that always answers is not
# thereby always right. Three cases decided this way, kept because the reasoning is
# general and the next selector will meet it again:
#
#   * An iterative fit that exhausts its iteration budget has landed wherever the last
#     sweep left it. That cutoff is a function of the budget rather than of the sample,
#     so it is an abstention even where the published procedure substitutes the last
#     iterate.
#   * A rule looking for a boundary between two fitted components must abstain when
#     there is no boundary -- one component containing the other rather than sitting
#     beside it. Substituting something nearby (an inter-mean midpoint) reports a
#     quantity that is not the one the rule is defined as, and hides the finding: these
#     scores hold no separable careless group.
#   * A rule that PRESUPPOSES two classes and always finds a boundary between them
#     answers "if these scores are two groups, the boundary is here" -- never "these
#     scores are two groups". On a clean unimodal sample such a rule cuts near the
#     middle and flags roughly half, and it is right to, because the question it was
#     asked has an answer there. What it cannot do is carry the second question, and no
#     amount of downstream reporting repairs a rule whose output does not mean what its
#     reader takes it to mean.

# The record an abstaining selector returns. `cutoff = NA` forces every flag to NA, and
# the grid pair is empty because a selector that resolved nothing walked no curve it can
# stand behind -- what it *did* walk before giving up is in the kernel's diagnostics,
# which travel either way: the fence it computed before withdrawing is what tells a reader
# why it withdrew.
abstain_record <- function(diagnostics = list()) {
  c(list(cutoff = NA_real_), no_grid(), list(diagnostics = diagnostics))
}

# The record a resolved selector returns, taking the realised grid from the kernel's own
# diagnostics so the cutoff and the curve it was read off travel together. A selector that
# walks no curve leaves the grid pair empty and still carries its diagnostics.
kernel_record <- function(result) {
  list(cutoff = result$cutoff,
       grid = result$diagnostics$grid %||% no_grid()$grid,
       n_grid = result$diagnostics$n_grid %||% no_grid()$n_grid,
       diagnostics = result$diagnostics)
}

# The one shape every kernel-backed selector's resolver has: a non-"ok" status becomes the
# package's abstention warning and an abstaining record, an "ok" one becomes the record
# carrying the cutoff. `what` names the rule in the warning and `cause` is the selector's
# own status -> cause map. Written once because five selectors differ only in those two.
kernel_cutoff_record <- function(result, what, cause, call) {
  if (!identical(result$status, "ok")) {
    warn_selector_abstention(what, cause(result$status, result$diagnostics),
                             result$status, call)
    return(abstain_record(result$diagnostics))
  }
  kernel_record(result)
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
# own `cause` -- `reason`, the short phrase printed beside an unresolved cutoff; `hint`,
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
# Satopaa's or Dixon's -- the kernels are what the oracles pin, and they should keep saying
# what the paper says. spec_resolve() is also where a SELECTOR meets an INDEX's scores,
# which is what an eligibility rule is about: R/eligibility.R's rules describe cells.
#
# The verdict is taken ONCE, from `values` -- the scores this index produced -- and never
# from whatever vector the wrapped resolver is later handed. A caller that re-cuts
# subsamples through the same resolver hands it vectors that are smaller than the sample by
# construction, so re-asking a rule with an n floor of its own would veto every re-cut and
# report instability for a cut that reproduced perfectly. Eligibility is a property of the
# cell, so it is asked of the cell.
#
# The veto is applied AFTER the resolver, over a cutoff that resolved, because a selector's
# own abstention is both more specific and better advice. "The scores are all equal" beats
# "the support is too coarse", and this rule's hint -- cut a rank-based rule instead -- is
# right for a coarse lattice and wrong for a constant score, where every rule abstains. A
# saturation diagnostic about a cut that is being withdrawn would only mislead, so it is
# muffled on the path that withdraws one.
support_vetoed_resolver <- function(resolve, values, spec_row, call) {
  force(resolve)
  if (length(cell_enforced_rules(spec_row)) == 0L) {
    return(resolve)
  }
  # The distinct-value floor is the SELECTOR's declared clause, not a shared constant read
  # behind its back: R-SUPPORT decides whether a shape rule exists as a cell at all, and on
  # a maximum statistic that verdict moves with n, so which number was applied has to be
  # traceable to the row that asked for it.
  verdict <- support_resolution(values, min_distinct = spec_row$min_distinct)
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

# Wrap a resolver in the attainable-range veto: the cut still runs, and a cut landing where
# the statistic cannot go is either withdrawn or kept and marked, according to the
# selector's family (R/attainable-range.R states the branch and says why the two differ).
# Returns `resolve` untouched where no range is registered for the index.
#
# APPLIED AFTER THE RESOLVER, over a cutoff that resolved, for the same reason the support
# veto is: a selector's own abstention is the more specific advice, and there is nothing to
# check until a number exists. Nothing is muffled here, unlike the support veto -- the only
# saturation diagnostic that can co-occur with an out-of-range cut is the one saying the cut
# sits on the score extreme, which is not noise beside this outcome but its explanation.
#
# BOTH ANSWERS CARRY THE SAME EVIDENCE. The bounds, what fixed them and the realised
# multiplier travel on the diagnostics either way, because a fence at several times the
# arithmetic maximum is what a reader needs and is invisible in the cutoff alone -- and a
# kept fence needs it MORE than a withdrawn one, since its row otherwise reads as a rule
# that looked at everybody and found nothing.
range_vetoed_resolver <- function(resolve, range, spec_row, direction, call) {
  # Forced before the closure captures it: the caller composes the two vetoes onto one
  # variable, so an unforced promise would resolve to the wrapper itself.
  force(resolve)
  if (is.null(range)) {
    return(resolve)
  }
  function(v) {
    resolved <- resolve(v)
    if (cutoff_is_attainable(resolved$cutoff, range, direction)) {
      return(resolved)
    }
    evidence <- c(resolved$diagnostics,
                  range_diagnostics(resolved$cutoff, range, direction))
    if (range_veto_abstains(spec_row$family)) {
      warn_selector_abstention(
        spec_row$method, attainable_abstention_cause(resolved$cutoff, range, direction),
        .cier_range_status, call
      )
      return(abstain_record(evidence))
    }
    warn_fence_beyond_support(
      spec_row$method, resolved$cutoff,
      fence_beyond_support_cause(resolved$cutoff, range, direction), call
    )
    resolved$diagnostics <- evidence
    resolved
  }
}

# The one diagnostic a fence beyond support owes the user. A warning rather than an
# abstention, on the same grounds as conformal's unattainable alpha: the rule resolved,
# every scored respondent was evaluated against it, and "nobody is unusual by this fence"
# is the honest answer here -- but a silent zero burden is indistinguishable from a clean
# sample, so it is said out loud.
#
# The payload carries `status` and NOT `reason`, which is what puts
# `fence_beyond_support` in the record's `status` column while leaving `reason` NA, as it
# must be beside a cutoff that resolved.
warn_fence_beyond_support <- function(what, cutoff, cause, call) {
  cier_warn(
    "cier_warning_fence_beyond_support",
    c("{what} cut beyond the range the score can reach: {cause$finding}.",
      "i" = "{cause$hint}",
      "i" = "The cut-off stands, so every scored respondent is evaluated against it \\
             and their flags are {.val FALSE} rather than {.val NA}."),
    data = list(status = .cier_fence_status, cutoff = cutoff),
    call = call
  )
}

# Wrap a resolver in the EVALUATED-NOBODY veto: a threshold resolved over a column on which
# no respondent was scored is withdrawn, because it could not have evaluated anyone.
#
# THIS CATCHES THE VALUE-BLIND SELECTORS AND ONLY THEM, WHICH IS WHY IT IS NEEDED. A rule
# that reads the scores has already abstained on an empty column in its own vocabulary
# (`too_few_scores`). A rule that reads none -- a published threshold, a literal, a chi-square
# quantile on the item count -- resolves a perfectly good number, is applied to a column of
# `NA`, and reports a burden of ZERO out of zero scored. That zero is arithmetically
# indistinguishable from "the threshold cleared everybody", and it is not hypothetical: on a
# `lost` administration order the whole sequence family is `NA`, and a published LongString
# cut-off would report a 0.0 % burden with a healthy status on the study's own registered
# arm. The flags were already `NA`; it was the reported burden that said otherwise.
#
# Composed in one place beside the range veto, so a selector added later inherits it.
unscored_vetoed_resolver <- function(resolve, values, spec_row, call) {
  force(resolve)
  if (any(is.finite(values))) {
    return(resolve)
  }
  function(v) {
    resolved <- resolve(v)
    if (is.na(resolved$cutoff)) {
      return(resolved)                      # the selector already declined, in its own words
    }
    warn_selector_abstention(spec_row$method, unscored_abstention_cause(),
                             "no_finite_values", call)
    abstain_record(resolved$diagnostics)
  }
}

# What the evaluated-nobody veto says. Named rather than built inline, so the message is
# reachable from a test the way the range veto's is: this status belongs to the MODULE and
# is spelled by no selector's cause function, which is exactly what makes it easy to leave
# unchecked.
unscored_abstention_cause <- function() {
  list(reason = "no respondent was scored on this column",
       hint = "The cut-off resolved, but there is nothing here for it to evaluate, so a
               burden of zero would say the threshold cleared everybody rather than that
               nobody was assessed.",
       count = list(n_used = 0L, n_required = 1L))
}

# What the range veto records beside a withdrawn cut: the bounds it was judged against, why
# they are what they are, and how far past them the cut landed.
range_diagnostics <- function(cutoff, range, direction) {
  list(range_min = range$min, range_max = range$max, range_basis = range$basis,
       range_multiple = attainable_multiple(cutoff, range, direction))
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
  warn_saturated_cutoff(knee$cutoff, finite, "upper", "chord knee", knobs$tie, call)
  # The one selector with no kernel of its own, so its record is assembled here rather
  # than by kernel_record() -- and it carries the same diagnostics the others do, plus the
  # realised `depth`, which is family 4's calibration quantity (see chord_knee).
  kernel_record(list(cutoff = knee$cutoff,
                     diagnostics = list(n_used = length(finite), grid = grid,
                                        n_grid = length(points), depth = knee$depth,
                                        knee_index = knee$knee_index)))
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

# Normalise a resolver's return into the record every caller reads,
# list(cutoff, grid, n_grid, diagnostics). A selector with no kernel behind it (a
# quantile, a chi-square tail, a threshold the caller supplied) returns the scalar cutoff
# alone: there is no curve to declare and nothing computed on the way to report.
as_cutoff_record <- function(x) {
  if (is.list(x)) {
    x
  } else {
    c(list(cutoff = x), no_grid(), list(diagnostics = list()))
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
  # percentile (0.05) and chisq (0.001) at once, and a signature default silently overrides
  # the registry row that is supposed to be the single source of truth. NA (a rate-free
  # selector, or a spec carrying none) stays NA, which every resolver reads through
  # is_unset() as "use my own default".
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

# Every cutoff method one index can be cut with: the selectors that cut its tail (or BOTH
# of them) and read nothing only another index carries, plus the index-bound ones it owns.
# It is also what the error for an illegal spec lists, so the message names exactly what
# would have worked.
#
# ADMISSIBILITY IS REGISTERED, never decided at run time, and its grain is
# (index, resolution, tail): the tail comes off the index's `flag_direction`, the
# resolution decides which units exist to ask about, and every unit of one index inherits
# the same answer. A two-sided index admits only the selectors with a defined two-sided
# form, which is what keeps the pair of cuts a rule rather than an improvisation.
index_cutoff_methods <- function(row) {
  specs <- cier_cutoff_specs()
  usable <- specs$user_selectable & selector_cuts_tail(specs, row$flag_direction) &
    (cuts_any_index(specs$input) |
       specs$method %in% cier_method_cutoff_methods(row$method))
  specs$method[usable]
}

# Whether each selector can cut an index registered for `direction`. A two-sided index asks
# a different question -- has this rule a two-sided form? -- rather than a looser version of
# the one-tailed one.
selector_cuts_tail <- function(specs, direction) {
  if (identical(direction, "both")) {
    return(specs$two_sided)
  }
  is.na(specs$direction) | specs$direction == direction
}

# Whether a selector cuts from the score vector alone, needing nothing only the owning
# index carries. `values_calib` counts: its calibration scores ride on the spec, so
# resolve_cutoff() has everything it needs and the selector cuts any index.
resolvable_from_values <- function(input) {
  input %in% c("values", "values_calib")
}

# Whether every index admits the selector, as opposed to only the ones that own it. Wider
# than resolvable_from_values() by exactly one case: a threshold the CALLER supplies reads
# no data at all, so it is defined on any score even though it needs a bridge to reach the
# number.
cuts_any_index <- function(input) {
  resolvable_from_values(input) | input == "none"
}

# Reject a cier_cutoff_spec this index cannot honour, for the two reasons a selector can
# be wrong for an index: it is defined for the other tail (or for one tail where the index
# has two), or it needs data only its own index carries. Returns the selector's registry
# row.
check_spec_for_index <- function(spec, row, call) {
  spec_row <- cier_cutoff_spec_row(spec$method, call = call)
  usable <- index_cutoff_methods(row)
  if (identical(row$flag_direction, "both") && !spec_row$two_sided) {
    cier_abort(
      "cier_error_input",
      c("{.fn {row$method}} is suspicious in BOTH tails, and {.val {spec$method}} has no \\
         two-sided form.",
        "i" = "A two-sided index needs a rule that resolves a cutoff per tail; cutting \\
               one tail alone would leave the other unevaluated without saying so.",
        "i" = "Cutoff methods for this index: {.val {usable}}."),
      data = list(arg = "cutoff", method = row$method, observed = spec$method),
      call = call
    )
  }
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
  spec_resolve(cutoff, value, spec_row, row$flag_direction, bridge, call = call)
}

# Resolve one spec on one score vector, with the two vetoes and the provenance the caller
# records beside the number. Split from spec_cutoff() because a cut can be asked for on
# scores that belong to no registered index -- a bare numeric vector, whose tail the caller
# names -- and there is no index row to check the spec against there. Everything downstream
# of that check is the same cut.
#
# `direction` is ONE TAIL here, never an index's "both": a two-sided rule is two cuts, and
# the caller that knows the index resolves each of them through this.
#
# THE RANGE VETO WRAPS EVERY PATH, the bridged one included, because a published threshold
# longer than the questionnaire and a fence past the arithmetic maximum both put a cut where
# nobody could have tripped it. What the veto then says about the two differs, and the
# bridged path carries the case -- a chi-square quantile on more items than were asked --
# that must still abstain.
spec_resolve <- function(spec, value, spec_row, direction, bridge = NULL, range = NULL,
                         call = rlang::caller_env()) {
  resolve <- if (is.function(bridge)) {
    # A bridged selector reads its own index's reference distribution or a number the
    # caller supplied, never a curve.
    function(values) as_cutoff_record(bridge(spec$rate))
  } else {
    # One rate under whichever name this selector's resolver reads it by; the registry
    # already guaranteed only one of them is meaningful. The eligibility wrapper reads
    # these scores to decide, then wraps -- see support_vetoed_resolver().
    support_vetoed_resolver(function(values) {
      resolve_cutoff_record(values = values, direction = direction,
                            method = spec$method, share = spec$rate,
                            alpha = spec$rate, frac = spec$rate,
                            grid = spec$grid, n_grid = spec$n_grid,
                            tie = spec$tie, params = spec$params, call = call)
    }, value, spec_row, call)
  }
  vetoed <- range_vetoed_resolver(resolve, range, spec_row, direction, call)
  vetoed <- unscored_vetoed_resolver(vetoed, value, spec_row, call)
  spec_cutoff_record(vetoed(value), spec, spec_row)
}

# Turn a resolver record into what every caller reads back from a spec: the cutoff, the
# provenance to record beside it, the comparator the spec asked for, and whatever the
# selector's kernel computed on the way.
spec_cutoff_record <- function(resolved, spec, spec_row) {
  list(cutoff = resolved$cutoff,
       provenance = cutoff_provenance(spec_row$provenance, spec$rate, resolved$grid,
                                      resolved$n_grid),
       tie = if (is.na(spec$tie)) NULL else spec$tie,
       diagnostics = resolved$diagnostics %||% list())
}

# The comparator a resolved spec asks for, or the package default when it names none
# (and when there was no spec at all).
resolved_tie <- function(resolved) {
  resolved$tie %||% cier_flag_ties()[[1L]]
}

# The comparator a (direction, tie) pair flags with: `fn` applies it, `symbol` is how it
# is rendered. One row per pair, each pairing the operator with its own rendering, so the
# flags and the sentence describing them cannot drift apart. An unset `tie` reads as the
# default, "inclusive".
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
# length of `values`.
#
# THIS IS THE ONLY PRODUCER OF FLAGS in the package, which is what keeps the abstention
# doctrine in one place, and it produces NA on BOTH ways of not being evaluated. An NA
# cutoff -- the resolver abstained -- leaves every flag NA, because nobody was measured
# against anything. An NA value -- the index abstained on that respondent -- leaves that
# flag NA, because a FALSE there says the rule looked at them and cleared them, which is
# the one thing that did not happen. Either way an all-FALSE column would be
# indistinguishable from "evaluated everyone, flagged nobody", and the combination rule
# one layer up counts the difference.
apply_flag <- function(values, cutoff, direction, tie = cier_flag_ties()[[1L]],
                       call = rlang::caller_env()) {
  check_choice(direction, "direction", cier_flag_directions(), call = call)
  check_choice(tie, "tie", cier_flag_ties(), call = call)
  if (is.na(cutoff)) {
    return(rep(NA, length(values)))
  }
  flag_comparator(direction, tie)$fn(values, cutoff)
}

# The cutoff provenance record that travels with a resolved cutoff: how it was cut, at
# what rate, and off which sorted curve. The grid pair defaults to NA because only a
# selector that walks a curve has one to declare -- built here rather than inline so a
# caller cannot assemble a record missing half of it.
cutoff_provenance <- function(method, rate, grid = no_grid()$grid,
                              n_grid = no_grid()$n_grid) {
  list(method = method, rate = rate, grid = grid, n_grid = n_grid)
}
