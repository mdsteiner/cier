# The gate layer: the contract every gate honours, the shape-licence combiner, and the
# gated cut itself. One gate per file (R/gate-<name>.R), mirroring R/cutoff.R and
# R/cutoff-<selector>.R.
#
# ---- what a gate IS ----------------------------------------------------------
#
# A GATE answers one question -- "is a separable careless mode present at all?" -- and is
# NEITHER AN INDEX NOR A CUTOFF. It reads scores and produces no score, no threshold and
# no flag. It only decides whether drawing a threshold is licensed in the first place.
#
# A gate kernel is PURE, exactly as a selector kernel is: it validates nothing (the spec
# constructor did), raises no condition, and returns
#
#   list(proceed, diagnostics)
#
#     proceed      TRUE   licensed -- go ahead and cut
#                  FALSE  not licensed -- the gate RAN and found no evidence of a
#                         separable mode, which includes too little data to look for one
#                  NA     the gate DID NOT RUN (engine absent, or skipped)
#     diagnostics  the same key set, in the same order, on every return path, always
#                  including `status` from cier_gate_statuses()
#
# THE NA IS THE WHOLE REASON A GATE IS NOT A SELECTOR, and it is the same doctrine
# `flagged = NA` enforces one layer down. FALSE is a verdict about the data -- constant
# scores really are unimodal, so there really is nothing to separate. NA is the absence of
# a verdict. Collapsing them would let a machine without `diptest` report "no separable
# mode" for a sample nothing was ever tested on, and would make the flag rate a function
# of which packages are installed -- the failure cier's engine doctrine exists to prevent.
# So the gated path treats an NA licence as an unresolved cutoff (NA cutoff, NA flags),
# never as a licence withheld.
#
# Degenerate-data guards run BEFORE the engine guard in every gate, so an installation
# without `diptest` or `mclust` still returns a real FALSE on the cases that never needed
# an engine.

# The record for a stage that did not run: the orchestrator's, not a gate's, so it carries
# only the status. `"not_requested"` = the spec never asked for this gate; `"skipped"` =
# the other shape gate already fixed the licence (see gate_shape_licence).
gate_skipped <- function(status = "not_requested") {
  list(proceed = NA, diagnostics = list(status = status))
}

# ---- the shape licence -------------------------------------------------------

# Whether one dip verdict already fixes the licence whatever the BIC gate would say:
# under `"any"` a TRUE dip does (the licence is a disjunction), under `"all"` a FALSE dip
# does (a conjunction). This is the study's short-circuit and it exists for cost --
# gate_bic runs an EM over the whole column and is the expensive one by two orders of
# magnitude (~1.05 s at n = 38,600 against ~0.008 s for the dip). It changes no licence
# and no flag set; it only leaves the BIC gate unevaluated, which is RECORDED as
# `proceed = NA` with status `"skipped"` and never as a fabricated FALSE.
gate_shape_decided <- function(dip, rule) {
  if (identical(rule, "any")) isTRUE(dip) else identical(dip, FALSE)
}

# Combine the requested shape verdicts under `rule`, three-valued: a TRUE settles `"any"`
# and a FALSE settles `"all"` however many gates were skipped, and only an otherwise
# undecided licence comes back NA. `%in% TRUE` rather than `isTRUE()` so an NA element
# never leaks into the comparison.
gate_combine_shape <- function(verdicts, rule) {
  if (identical(rule, "any")) {
    if (any(verdicts %in% TRUE)) TRUE else if (anyNA(verdicts)) NA else FALSE
  } else {
    if (any(verdicts %in% FALSE)) FALSE else if (anyNA(verdicts)) NA else TRUE
  }
}

# Run the shape gates this spec asked for and combine them. Returns the licence plus both
# gate records, so the index can report which gate said what. A spec that asked for NEITHER
# shape gate gets an unconditional licence: the question was not put, so nothing withholds
# an answer to it -- distinct from an NA licence, which means it was put and went
# unanswered.
gate_shape_licence <- function(values, gate) {
  wants_dip <- "dip" %in% gate$stages
  wants_bic <- "bic" %in% gate$stages
  if (!wants_dip && !wants_bic) {
    return(list(licence = TRUE, dip = gate_skipped(), bic = gate_skipped()))
  }
  dip <- if (wants_dip) dip_unimodality(values, alpha = gate$alpha) else gate_skipped()
  bic <- if (!wants_bic) {
    gate_skipped()
  } else if (wants_dip && gate_shape_decided(dip$proceed, gate$rule)) {
    gate_skipped("skipped")
  } else {
    bic_separation(values, seed = gate$seed, max_n = gate$max_n)
  }
  requested <- c(if (wants_dip) dip$proceed, if (wants_bic) bic$proceed)
  list(licence = gate_combine_shape(requested, gate$rule), dip = dip, bic = bic)
}

# ---- the gated cut -----------------------------------------------------------

# What a gated index records: which gates ran, what each said, and -- the part that cannot
# be reconstructed from anything else -- whether the threshold in hand is the selector's
# own or the percentile fallback. Without `fallback_used` a gated fallback cut is
# indistinguishable from an ordinary percentile cut.
gate_provenance <- function(shape, min_tail, stability, outcome, fallback_used,
                            fallback_share, gate) {
  list(stages = gate$stages, rule = gate$rule,
       dip = shape$dip$diagnostics$status, dip_proceed = shape$dip$proceed,
       bic = shape$bic$diagnostics$status, bic_proceed = shape$bic$proceed,
       licence = shape$licence,
       min_tail = min_tail$diagnostics$status, min_tail_proceed = min_tail$proceed,
       stability = stability$diagnostics$status,
       stability_proceed = stability$proceed,
       outcome = outcome, fallback_used = fallback_used,
       fallback_share = fallback_share)
}

# The one warning a gated cut owes the user when the fallback is what actually cut. The
# gated path is a COMPOUND rule -- cut with the selector, and where the cut is not
# licensed cut a review budget instead -- so a fallback is the rule working, not failing.
# It is still reported, because the number that comes back is a percentile and the call
# said something else. `cause` is the abstaining selector's own reason when there was one.
warn_gate_fallback <- function(outcome, share, cause, call) {
  why <- switch(
    outcome,
    no_separable_mode = "the shape gate found no separable careless mode",
    selector_abstained = paste0("the selector resolved no cutoff (", cause, ")"),
    gate_veto = "the flagged tail is too small, or too close to the bulk to act on",
    unstable = "the cut did not reproduce under resampling",
    # switch must stay exhaustive over the outcomes that reach the fallback.
    cier_abort(
      "cier_error_state",
      "No fallback message for gate outcome {.val {outcome}}.",
      data = list(arg = "outcome", observed = outcome)
    )
  )
  cier_warn(
    "cier_warning_gate_fallback",
    c("The gate did not license this cut: {why}.",
      "i" = "Cutting the {.arg fallback_share} percentile instead ({share}), which is \\
             what the gated rule falls back to. The index records it as a percentile \\
             cutoff with {.field fallback_used} set.",
      "i" = "Set {.code gate = FALSE} for the selector's own cut, whatever the gate \\
             thinks of it."),
    data = list(status = outcome, share = share, reason = why), call = call
  )
}

# A gate that could not be run leaves the compound rule unresolvable, so the cutoff is NA
# and every flag with it. Deliberately NOT the percentile fallback: substituting a review
# budget because a Suggests package is absent would make the realised flag rate a property
# of the installation, which is exactly what the engine doctrine forbids.
# `cause` is the selector's own abstention reason when it also abstained -- held back at
# the top of gated_cutoff() and named here rather than dropped, since a user who installs
# the engine and re-runs would otherwise meet it for the first time then.
warn_gate_unavailable <- function(shape, cause, call) {
  missing <- c(if (identical(shape$dip$diagnostics$status, "engine_unavailable")) "dip",
               if (identical(shape$bic$diagnostics$status, "engine_unavailable")) "bic")
  cier_warn(
    "cier_warning_insufficient_items",
    c("Cannot resolve a gated cutoff: the {.val {missing}} shape gate{?s} could not be \\
       run, so whether a separable careless mode is present is unknown.",
      "i" = "Install the gate's engine, or drop it from {.code cier_gate(stages = )}. \\
             Falling back to a percentile here would make the flag rate a property of \\
             which packages are installed rather than of your data.",
      "i" = if (!is.null(cause)) {
        "The selector resolved no cutoff either: {cause}."
      },
      "i" = "Returning {.val NA} as the cutoff; no respondent is evaluated against it, \\
             so every flag is {.val NA}."),
    data = list(reason = "a shape gate could not be run",
                status = "gate_unavailable", gate = missing),
    call = call
  )
}

# Resolve a gated cutoff: run the selector, ask the gates whether its cut may stand, and
# cut the percentile fallback where it may not. `resolve` re-cuts THIS selector on a score
# vector (the stability gate needs to re-cut subsamples without knowing which selector it
# is wrapping); `fallback_share` is the review budget the fallback cuts.
#
# Returns list(cutoff, grid, n_grid, gate, fallback_used) -- the resolver record plus the
# gate provenance. The order of the decisions below is load-bearing and is commented where
# it is not obvious.
gated_cutoff <- function(values, direction, gate, tie, resolve, fallback_share,
                         call = rlang::caller_env()) {
  # The selector's abstention warning says "every flag is NA", which stops being true the
  # moment the gate substitutes the fallback. Hold it back and fold its reason into the
  # fallback warning instead of letting two messages contradict each other.
  held <- NULL
  resolved <- withCallingHandlers(
    as_cutoff_record(resolve(values)),
    cier_warning_insufficient_items = function(w) {
      held <<- w
      invokeRestart("muffleWarning")
    }
  )
  none <- gate_skipped()
  keep <- function(shape, min_tail, stability, outcome) {
    c(resolved,
      list(gate = gate_provenance(shape, min_tail, stability, outcome, FALSE,
                                  fallback_share, gate),
           fallback_used = FALSE))
  }

  # FIRST, before any gate: a valid non-finite cutoff is a decision to flag NOBODY (only
  # conformal's `alpha_unattainable` produces one, and conformal is barred from gating --
  # this is the general rule, not that one case). Routing an empty flag set through the
  # min-tail veto vetoes it by construction and the fallback then flags MORE people than
  # the rule that already answered "nobody", inverting its guarantee. Keep the empty set,
  # and record the gates as not run rather than inventing verdicts for them.
  if (!is.na(resolved$cutoff) && !is.finite(resolved$cutoff)) {
    return(keep(list(licence = NA, dip = none, bic = none), none, none,
                "cut_flags_none"))
  }

  shape <- gate_shape_licence(values, gate)
  if (is.na(shape$licence)) {
    warn_gate_unavailable(shape, cier_condition_data(held)$reason, call)
    return(c(abstain_record(),
             list(gate = gate_provenance(shape, none, none, "gate_unavailable", FALSE,
                                         fallback_share, gate),
                  fallback_used = FALSE)))
  }

  fall_back <- function(shape, min_tail, stability, outcome) {
    # Every abstaining selector carries a `reason`, but the payload contract calls it
    # optional, so one shipping without it must not leave an empty clause in the message.
    cause <- cier_condition_data(held)$reason %||% "no reason given"
    warn_gate_fallback(outcome, fallback_share, cause, call)
    cutoff <- resolve_percentile_cutoff(values, direction, fallback_share, call)
    c(list(cutoff = cutoff), no_grid(),
      list(gate = gate_provenance(shape, min_tail, stability,
                                  if (is.na(cutoff)) "fallback_unresolved" else outcome,
                                  TRUE, fallback_share, gate),
           fallback_used = TRUE))
  }

  if (!shape$licence) {
    return(fall_back(shape, none, none, "no_separable_mode"))
  }
  if (is.na(resolved$cutoff)) {
    return(fall_back(shape, none, none, "selector_abstained"))
  }

  min_tail <- if ("min_tail" %in% gate$stages) {
    min_tail_veto(values, resolved$cutoff, direction, min_count = gate$min_count,
                  min_prop = gate$min_prop, min_sep = gate$min_sep)
  } else {
    none
  }
  if (identical(min_tail$proceed, FALSE)) {
    return(fall_back(shape, min_tail, none, "gate_veto"))
  }

  stability <- if ("stability" %in% gate$stages) {
    # The stability gate re-cuts subsamples, on which an abstention is an ordinary outcome
    # rather than something to tell the user about -- and an engine selector may error on
    # a pathological slice. Both come back as NA, which the gate scores as a Jaccard of 0.
    quiet_cut <- function(v, d) {
      suppressWarnings(tryCatch(as_cutoff_record(resolve(v))$cutoff,
                                error = function(e) NA_real_))
    }
    stability_jaccard(values, quiet_cut, direction = direction, tie = tie,
                      cutoff = resolved$cutoff, B = gate$B, frac = gate$frac,
                      min_jaccard = gate$min_jaccard, seed = gate$seed)
  } else {
    none
  }
  if (identical(stability$proceed, FALSE)) {
    return(fall_back(shape, min_tail, stability, "unstable"))
  }
  keep(shape, min_tail, stability, "ok")
}
