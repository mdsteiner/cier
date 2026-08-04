# Internal orchestration + vote-combiner helpers behind cier_screen(). Indices sharing
# a vote group (the method-spec default, or the caller's `vote_group` map) collapse
# into one vote firing when any member flagged the respondent (OR, NA -> FALSE).
# `flags` keeps NA, `votes` does not; agreement runs on the collapsed votes, never the
# raw flags.

# Resolve the run set, in method-spec order. `methods = NULL` takes the default battery
# plus every index whose standalone payload the caller supplied -- a payload adds its
# vote, nothing else does, so the two sequence indices (which need only `responses`) are
# reachable through `methods` alone. A named id the registry does not know aborts; a
# named id whose payload is absent is a skip, not an error (see screen_skip_reason).
screen_resolve_methods <- function(methods, payloads, call) {
  specs <- cier_method_specs()
  if (is.null(methods)) {
    supplied <- names(payloads)[!vapply(payloads, is.null, logical(1L))]
    return(specs$method[specs$screen_default | specs$payload %in% supplied])
  }
  if (!is.character(methods) || anyNA(methods) || length(methods) == 0L) {
    cier_abort(
      "cier_error_input",
      "{.arg methods} must be {.val NULL} or a character vector of method ids.",
      data = list(arg = "methods"), call = call
    )
  }
  bad <- setdiff(methods, specs$method)
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{cli::qty(bad)}Unknown method{?s}: {.val {bad}}.",
        "i" = "Screenable methods: {.val {specs$method}}."),
      data = list(arg = "methods", observed = bad), call = call
    )
  }
  specs$method[specs$method %in% methods]        # method-spec order
}

# Validate the standalone payloads against `responses`: each carries one row per
# respondent, and `page_seconds` / `checks` each need their partner argument, so half a
# pair is a mistake rather than an absent payload. The index wrappers own the rest of
# the contract (positivity, coding, pass-set shape); this pins only what the screen
# itself relies on to lay flags out side by side.
screen_check_payloads <- function(responses, seconds, page_seconds, items_per_page,
                                  checks, pass, call) {
  screen_check_payload_pair(page_seconds, items_per_page, "page_seconds",
                            "items_per_page", "cier_page_time", call)
  screen_check_payload_pair(checks, pass, "checks", "pass", "cier_attention", call)
  n <- nrow(responses)
  screen_check_payload_rows(seconds, "seconds", n, call)
  screen_check_payload_rows(page_seconds, "page_seconds", n, call)
  screen_check_payload_rows(checks, "checks", n, call)
  list(seconds = seconds, page_seconds = page_seconds,
       items_per_page = items_per_page, checks = checks, pass = pass)
}

screen_check_payload_pair <- function(a, b, a_arg, b_arg, method, call) {
  if (is.null(a) == is.null(b)) {
    return(invisible(NULL))
  }
  have <- if (is.null(a)) b_arg else a_arg
  want <- if (is.null(a)) a_arg else b_arg
  cier_abort(
    "cier_error_input",
    c("{.arg {have}} was supplied without {.arg {want}}.",
      "i" = "{.fun {method}} needs both -- give the pair, or neither."),
    data = list(arg = want), call = call
  )
}

screen_check_payload_rows <- function(payload, arg, n, call) {
  if (is.null(payload) || NROW(payload) == n) {
    return(invisible(NULL))
  }
  cier_abort(
    "cier_error_input",
    c("{.arg {arg}} must carry one entry per respondent.",
      "x" = "Got {NROW(payload)} for the {n} respondent{?s} in {.arg responses}.",
      "i" = "Subset every payload to the same respondents, in the same order."),
    data = list(arg = arg, observed = NROW(payload), expected = n), call = call
  )
}

# Resolve the method -> vote-group map over `selected`: `NULL` takes the registry,
# otherwise a user map keyed by method id. Every selected method must be covered and
# every name must be a registered id, so a typo cannot silently leave an index voting
# on its own. Extra entries for methods that are not running are harmless.
screen_resolve_vote_group <- function(vote_group, selected, call) {
  specs <- cier_method_specs()
  if (is.null(vote_group)) {
    return(stats::setNames(specs$vote_group[match(selected, specs$method)], selected))
  }
  if (!is.character(vote_group) || anyNA(vote_group) ||
        any(!nzchar(vote_group))) {
    cier_abort(
      "cier_error_input",
      c("{.arg vote_group} must be a named character vector mapping method ids \\
         to group labels.",
        "i" = "e.g. {.code c(cier_longstring = \"straightlining\", \\
               cier_irv = \"straightlining\")}."),
      data = list(arg = "vote_group"), call = call
    )
  }
  nms <- names(vote_group)
  check_unique_names(nms, "vote_group", call = call)
  reject_unknown_keys(nms, specs$method, "vote_group", "method id", call = call)
  uncovered <- setdiff(selected, nms)
  if (length(uncovered) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg vote_group} does not cover every method being run: \\
         {.val {uncovered}}.",
        "i" = "Give every selected method a group, even a group of its own."),
      data = list(arg = "vote_group", observed = uncovered), call = call
    )
  }
  vote_group[selected]
}

# Validate the per-index control list: a named list keyed by selected methods, each
# element an argument list. Names are checked against the selected set before skipping,
# so an override for an index that later skips is allowed.
screen_check_control <- function(control, selected, call) {
  if (!is.list(control)) {
    cier_abort(
      "cier_error_input",
      "{.arg control} must be a named list of per-method argument lists.",
      data = list(arg = "control"), call = call
    )
  }
  if (length(control) == 0L) {
    return(invisible(NULL))
  }
  nms <- names(control)
  check_unique_names(nms, "control", call = call)
  if (!all(vapply(control, is.list, logical(1L)))) {
    cier_abort(
      "cier_error_input",
      "Each {.arg control} entry must be a list of arguments for one index.",
      data = list(arg = "control"), call = call
    )
  }
  bad <- setdiff(nms, selected)
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg control} names method{?s} not selected to run: {.val {bad}}.",
        # Naming a payload-gated index in `methods` alone only turns it into a
        # skip, so point at the payload instead of sending the caller in a circle.
        "i" = "Supply its payload ({.arg seconds}, {.arg page_seconds}, \\
               {.arg checks}), or add it to {.arg methods}, or remove the \\
               override."),
      data = list(arg = "control", observed = bad), call = call
    )
  }
  for (nm in nms) {
    check_control_args(nm, control[[nm]], call)
  }
  invisible(NULL)
}

# Validate one control entry's arguments against the target index's formals: every
# element named, every name a real argument (excluding the ones the screen supplies
# itself). Turns a typo into a typed error rather than an opaque do.call failure.
check_control_args <- function(method, args, call) {
  if (length(args) == 0L) {
    return(invisible(NULL))
  }
  nms <- names(args)
  check_unique_names(nms, "control", call = call)
  allowed <- setdiff(names(formals(match.fun(method))),
                     cier_method_payload_args(method))
  bad <- setdiff(nms, allowed)
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      # qty(bad) pins the plural quantity: two vectors interpolate, so {?s} cannot
      # infer which drives it.
      c("Unknown {cli::qty(bad)}{.arg control} argument{?s} for \\
         {.val {method}}: {.val {bad}}.",
        "i" = "Valid arguments: {.val {allowed}}."),
      data = list(arg = "control", method = method, observed = bad), call = call
    )
  }
  invisible(NULL)
}

# Everything cier_screen() can hand an index, keyed by argument name. The skip test and
# the call builder both read the run set out of this, so they cannot disagree about what
# was supplied.
screen_supplied_args <- function(responses, items, payloads) {
  c(list(responses = responses, items = items), payloads)
}

# How a skip names the payload it wanted, keyed by the payload kind -- which is also the
# name of the argument that leads it (see .cier_payload_args).
.cier_payload_labels <- c(items = "item metadata", seconds = "completion times",
                          page_seconds = "page times", checks = "attention checks")

# The payload skip reason for one method, or NA when its data is all present. A payload the
# caller did not supply gates its index -- item metadata, completion times, page times,
# attention checks -- so a member named in `methods` without its data is recorded with a
# reason rather than aborting the battery. A malformed payload is NOT a skip (the
# index's error propagates).
#
# cier_screen() no longer calls this directly: it reads the reason off the design, which
# is built from this. One derivation, so `$skipped` and `$design$indices` cannot disagree
# about which member ran.
screen_skip_reason <- function(method, responses, items, payloads) {
  supplied <- screen_supplied_args(responses, items, payloads)
  needed <- cier_method_payload_args(method)
  absent <- needed[vapply(supplied[needed], is.null, logical(1L))]
  if (length(absent) == 0L) {
    return(NA_character_)
  }
  # The pair payloads arrive whole or not at all (screen_check_payload_pair), so the
  # first absent argument is always the payload kind's leading one.
  sprintf("needs %s (%s = NULL)", .cier_payload_labels[[absent[[1L]]]], absent[[1L]])
}

# One-line note for a "0 / 0" pair-index line, from the captured cier_warning_no_pairs
# payload (`data`; the pairing kind comes from the payload, not the method id).
screen_no_pairs_note <- function(data) {
  antonym <- isTRUE(data$antonym)
  noun  <- if (antonym) "antonym" else "synonym"
  sweep <- if (antonym) {
    "cier_psychsyn_critval(antonym = TRUE)"
  } else {
    "cier_psychsyn_critval()"
  }
  sprintf(
    "no %s pairs at critical_r = %s (strongest in-tail r = %s); see %s",
    noun, format(data$critical_r), format(round(data$strongest_r, 3)), sweep
  )
}

# One-line note for an index whose gate sent its cut to the percentile fallback, from the
# captured cier_warning_gate_fallback payload. Without it a gated fallback is invisible on
# the screen: the flag rate reads as an ordinary percentile one, and the cutoff record
# says `percentile` because a percentile is what cut.
screen_gate_fallback_note <- function(data) {
  sprintf("the gate did not license this cut (%s); the %s percentile was cut instead",
          data$reason, format(data$share))
}

# Every per-index argument that decides a cutoff: the ones that set it, plus `grid` /
# `n_grid`, which choose the curve a knee is read off and so decide where it lands.
# Splicing a battery-wide knob alongside any of them would trip the wrapper's
# mutually-exclusive guard -- and a battery-wide spec carries its own grid, so a per-index
# one is a second answer to a question already answered.
.cier_cutoff_args <- c("share", "alpha", "frac", "frac_median", "cutoff_method",
                       "cutoff", "grid", "n_grid")

# Which of `which` the control entry `args` actually sets: `cutoff_method = "percentile"`
# names a knob without setting a cutoff, so it does not count.
cutoff_args_set <- function(args, which) {
  present <- args[intersect(names(args), which)]
  if (identical(present$cutoff_method, "percentile")) present$cutoff_method <- NULL
  names(present)[!vapply(present, is.null, logical(1L))]
}

# Forward a battery-wide `share` to percentile-default indices only; the calibrated levels
# (Mahalanobis and Gnormed `alpha`), longstring `frac` and the page-time / attention counts
# stay on their own scales. A per-index `control` `share` (or a rival cutoff knob) wins.
# Validated here, before the wrapper sees it.
screen_apply_share <- function(control, selected, share, call) {
  if (is.null(share)) {
    return(control)
  }
  check_open_unit(share, "share", call = call)
  rivals <- setdiff(.cier_cutoff_args, "share")
  for (m in intersect(selected, cier_percentile_methods())) {
    args <- control[[m]]
    if (is.null(args$share) && length(cutoff_args_set(args, rivals)) == 0L) {
      args$share <- share
      control[[m]] <- args
    }
  }
  control
}

# Reject a battery-wide cutoff spec that some selected index cannot honour, before any
# index runs -- a spec is checked per index at resolution, and dying on the tenth member
# after nine have been scored is a worse answer than refusing the call.
screen_check_cutoff_spec <- function(spec, selected, call) {
  # A selector carrying calibration DATA on its spec cuts one index, not a battery: those
  # scores are on one index's scale, exactly as a bare threshold is. Same refusal, same
  # remedy -- through `control`.
  spec_row <- cier_cutoff_spec_row(spec$method, call = call)
  if (identical(spec_row$input, "values_calib")) {
    cier_abort(
      "cier_error_input",
      c("{.val {spec$method}} calibrates against scores on one index's scale, so it \\
         cannot cut the whole battery.",
        "i" = "The indices are on unrelated scales (a run length, a correlation, a \\
               squared distance, seconds), so one calibration sample across them is not \\
               a quantity that exists.",
        "i" = "Put it on individual indices through {.arg control}, each with that \\
               index's own {.arg calib}."),
      # No `method` key: it names the INDEX everywhere else in this payload, and this
      # refusal binds the whole battery rather than one member.
      data = list(arg = "cutoff", observed = spec$method), call = call
    )
  }
  usable <- vapply(selected, function(m) {
    spec$method %in% index_cutoff_methods(cier_method_spec(m))
  }, logical(1L))
  if (all(usable)) {
    return(invisible(NULL))
  }
  bad <- selected[!usable]
  cier_abort(
    "cier_error_input",
    c("{.val {spec$method}} cannot cut {cli::qty(bad)}{?this index/these \\
       indices}: {.val {bad}}.",
      "i" = "A rule defined for one tail cannot cut the other, and a rule bound to \\
             one index cannot cut another.",
      "i" = "Narrow the battery with {.arg methods}, or set the rule on individual \\
             indices through {.arg control}."),
    data = list(arg = "cutoff", observed = bad), call = call
  )
}

# Battery-wide cutoff mode: splice `cutoff` into every selected index, so the whole
# battery either scores without cutting (`"none"`) or cuts by one named rule (a
# cier_cutoff() spec). Unlike `share` this is a mode, not a tuning -- a per-index
# cutoff knob would leave half the battery on a different rule, so the clash is a typed
# error rather than a silent per-index win.
#
# A bare number is refused: the indices are on unrelated scales (a run length, a
# correlation, a squared distance, seconds), so one threshold across them is not a
# quantity that exists. Per-index thresholds go through `control`.
screen_apply_cutoff <- function(control, selected, cutoff, call) {
  if (is.null(cutoff)) {
    return(control)
  }
  if (!cutoff_none(cutoff) && !is_cier_cutoff_spec(cutoff)) {
    cier_abort(
      "cier_error_input",
      c("{.arg cutoff} must be {.code NULL}, the string {.val none}, or a \\
         {.fn cier_cutoff} spec.",
        "i" = "{.code cutoff = \"none\"} scores every index and resolves no \\
               cutoff; a cutoff spec cuts every index by one rule.",
        "i" = "A single literal threshold has no meaning across indices on \\
               different scales -- put one through {.arg control}."),
      data = list(arg = "cutoff", observed = cutoff), call = call
    )
  }
  score_only <- cutoff_none(cutoff)
  if (!score_only) {
    screen_check_cutoff_spec(cutoff, selected, call)
  }
  for (m in selected) {
    clash <- cutoff_args_set(control[[m]], .cier_cutoff_args)
    if (length(clash) > 0L) {
      cier_abort(
        "cier_error_input",
        # qty() per element: cli resolves plurals within one message element, so the
        # second bullet needs its own quantity.
        c("The battery-wide {.arg cutoff} conflicts with the {.arg control} \\
           {cli::qty(clash)}entr{?y/ies} for {.val {m}}: {.val {clash}}.",
          "i" = if (score_only) {
            "Score-only mode resolves no cutoff at all -- drop the \\
             {cli::qty(clash)}per-index cutoff argument{?s}, or drop {.arg cutoff}."
          } else {
            "One rule cuts the whole battery -- drop the \\
             {cli::qty(clash)}per-index cutoff argument{?s}, or drop {.arg cutoff}."
          }),
        data = list(arg = "cutoff", method = m, observed = clash), call = call
      )
    }
    control[[m]] <- c(control[[m]], list(cutoff = cutoff))
  }
  control
}

# Call one index wrapper with its base arguments plus the user's control overrides.
# Returns list(result, note, abstention): `result` is the cier_index, or a character skip
# reason when the index aborted on a typed backend limit; `note` is a character vector of
# one-line annotations (or NULL) -- the "0 / 0" no-pairs line and the gated-fallback line;
# `abstention` is the muffled cutoff-abstention payload (or NULL), which the caller turns
# into an $unresolved row.
# First abstention wins: an index that emits a specific cause (no qualifying pairs) before
# the generic percentile one must not have it overwritten by the generic follow-up.
capture_abstention <- function(cap, w) {
  if (is.null(cap$abstention)) {
    cap$abstention <- cier_condition_data(w)
  }
  invisible(NULL)
}

# Run the selected indices in method-spec order, returning the per-index objects plus the
# skip / note / unresolved rows build_cier_screen() binds. Extracted from cier_screen() so
# the whole battery can run inside one with_local_seed().
#
# The skip decision is the DESIGN's, not this loop's -- it covers the payload a caller did
# not supply and the backend limit a mixed lattice puts on Gnormed, both knowable before
# anything runs. The typed-backend-limit catch inside screen_call_index() stays as the
# backstop for the limits the design cannot see in advance (an `items` frame whose `max`
# the audit could not read), and reports the same reason when it fires.
screen_run_indices <- function(selected, design, responses, items, payloads, control,
                               call) {
  indices <- list()
  skipped <- list()
  notes <- list()
  unresolved <- list()
  for (m in selected) {
    reason <- design_skip_reason(design, m)
    if (is.na(reason)) {
      # screen_call_index returns list(result, note, abstention): `result` is the index,
      # or a character skip reason on a typed backend limit (any other error propagates);
      # `note` is the captured annotations (no-pairs, gated fallback); `abstention` the
      # muffled cutoff-abstention payload.
      out <- screen_call_index(m, responses, items, payloads, control[[m]], call)
      if (!is.character(out$result)) {
        indices[[m]] <- out$result
        if (!is.null(out$note)) {
          # `method` recycles over a multi-note index, one row each.
          notes[[length(notes) + 1L]] <-
            data.frame(method = m, note = out$note, stringsAsFactors = FALSE)
        }
        # Keyed off the resolved cutoff, not off the warning class, so an NA arriving
        # from any resolver (percentile, Monte-Carlo null, median-relative, chord) is
        # recorded -- including the paths that abstain without warning. Score-only mode
        # asked for no cutoff, so its NA is not an abstention.
        if (is.na(out$result$cutoff) && !is_score_only(out$result)) {
          unresolved[[length(unresolved) + 1L]] <-
            screen_unresolved_row(m, out$abstention)
        }
        next
      }
      reason <- out$result
    }
    skipped[[length(skipped) + 1L]] <-
      data.frame(method = m, reason = reason, stringsAsFactors = FALSE)
  }
  list(indices = indices, skipped = skipped, notes = notes,
       unresolved = unresolved)
}

screen_call_index <- function(method, responses, items, payloads, args, call) {
  supplied <- screen_supplied_args(responses, items, payloads)
  # Positional: .cier_payload_args holds each index's argument order.
  base <- unname(supplied[cier_method_payload_args(method)])
  # Environment accumulator captures the handler payloads without `<<-`.
  cap <- new.env(parent = emptyenv())
  cap$note <- NULL
  cap$abstention <- NULL
  # The screen owns the abstention narrative: it muffles the two abstention warnings
  # (cutoff could not be resolved -> insufficient_items; percentile cutoff on a tie mass
  # -> saturated_cutoff) and re-reports the first as a printed marker plus an $unresolved
  # row. Targeted, not a blanket suppressWarnings (a singular-covariance warning still
  # propagates), and only around the screen's call; a direct index call still warns.
  #
  # A typed backend limit (cier_error_backend_limit, e.g. Gnormed's single-Ncat contract
  # on mixed formats) must not abort the battery: catch it and return its reason so the
  # caller records a skip. Every other error -- malformed `items` included -- propagates.
  result <- tryCatch(
    withCallingHandlers(
      do.call(method, c(base, args)),
      # Capture the no-pairs abstention for the "0 / 0" annotation, then muffle. It is
      # also a cier_warning_insufficient_items, so record its payload as the abstention.
      cier_warning_no_pairs = function(w) {
        cap$note <- screen_no_pairs_note(cier_condition_data(w))
        capture_abstention(cap, w)
        invokeRestart("muffleWarning")
      },
      cier_warning_insufficient_items = function(w) {
        capture_abstention(cap, w)
        invokeRestart("muffleWarning")
      },
      # A gated cut sent to the percentile fallback is the same kind of narrative event:
      # muffle it and carry it as a note, or the screen reports a percentile flag rate
      # with nothing anywhere saying the rule the user asked for is not what cut.
      # APPENDED, not assigned -- an index can raise both this and the no-pairs note.
      cier_warning_gate_fallback = function(w) {
        cap$note <- c(cap$note,
                      screen_gate_fallback_note(cier_condition_data(w)))
        invokeRestart("muffleWarning")
      },
      cier_warning_saturated_cutoff = function(w) invokeRestart("muffleWarning"),
      # The missing-reverse_keyed message fires once at the screen level; muffle the
      # per-index repeats.
      cier_message_forward_keyed = function(m) invokeRestart("muffleMessage")
    ),
    cier_error_backend_limit = function(e) {
      reason <- cier_condition_data(e)$reason
      if (is.null(reason)) "backend limit" else reason
    },
    # Every other index error belongs to the screen the user called, not to this
    # internal runner: re-raise it against the screen's frame, class chain and payload
    # untouched. The added bullet keeps the member's identity, which the call no longer
    # carries -- most index preconditions bind one index, not the whole battery. Listed
    # after the backend-limit handler, which is a cier_error too: tryCatch takes the
    # first matching handler in argument order.
    cier_error = function(e) {
      cier_reraise(e, call,
                   c("i" = cli::format_inline("Raised by {.fun {method}}.")))
    }
  )
  list(result = result, note = cap$note, abstention = cap$abstention)
}

# One $unresolved row for an index whose cutoff came back NA. `data` is the muffled
# abstention payload, or NULL when the resolver returned NA without warning -- the
# fallback keeps an unresolved cutoff recorded even then, since the row is keyed off
# is.na(cutoff), not off the warning.
#
# Counts stay DOUBLE, not integer: a percentile `n_required` is ceiling(1 / share), which
# leaves the integer range for a tiny `share` (as.integer() would then warn -- leaking out
# of the screen -- and silently record NA).
screen_unresolved_row <- function(method, data) {
  data <- if (is.null(data)) list() else data
  as_count <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  data.frame(
    method     = method,
    reason     = data$reason %||% "the cutoff resolver returned no cutoff",
    n_used     = as_count(data$n_used),
    n_required = as_count(data$n_required),
    stringsAsFactors = FALSE
  )
}

# A data.frame with `n` rows and no columns: the empty flag / vote table when no index
# ran. Keeping the row count lets `rowSums()` yield one zero per respondent, and
# `ncol == 0` signals "no agreement".
empty_n_row_df <- function(n) {
  as.data.frame(matrix(nrow = n, ncol = 0L))
}

# The methods that ran and share vote group `g`, in `vote_group` order. The one spelling
# of vote-group membership: the collapse, the null rate and the dead-vote test all read it
# from here, so a change to how groups are represented lands in one place.
vote_members <- function(vote_group, g) {
  names(vote_group)[vote_group == g]
}

# Fold each vote group's member flag columns into one logical column. `cell` maps a
# member's flags to the per-respondent contribution the OR accumulates. Group order is the
# first-appearance order of `vote_group` across the flag columns. The votes table and its
# eligibility twin walk membership through here, so they cannot disagree about which
# indices belong to a group or about column order.
collapse_by_group <- function(flags, vote_group, cell) {
  methods <- names(flags)
  if (length(methods) == 0L) {
    return(empty_n_row_df(nrow(flags)))
  }
  groups <- unique(unname(vote_group[methods]))
  out <- lapply(groups, function(g) {
    acc <- rep(FALSE, nrow(flags))
    for (m in vote_members(vote_group, g)) {
      acc <- acc | cell(flags[[m]])
    }
    acc
  })
  names(out) <- groups
  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

# Collapse a per-index flag table to per-vote-group votes by OR, with NA -> FALSE.
collapse_votes <- function(flags, vote_group) {
  collapse_by_group(flags, vote_group, function(f) !is.na(f) & f)   # abstain -> no flag
}

# The eligibility twin of collapse_votes: TRUE where the vote COULD have fired for that
# respondent, i.e. at least one member produced a flag rather than an NA. It carries the
# one thing the OR above deliberately cannot -- an abstaining member becomes FALSE there,
# so "this vote ran and did not fire" and "this vote never ran" are the same cell. A vote
# whose every member abstained is FALSE in both tables, and only this one says why.
collapse_eligible <- function(flags, vote_group) {
  collapse_by_group(flags, vote_group, function(f) !is.na(f))
}

# The per-index status table: `flags` with every cell named, and the three ways a flag can
# be NA told apart. Two of them are properties of the whole index -- it resolved no cutoff,
# or none was asked for -- so they fill the column; the third is this respondent's own
# abstention. Read off `flags`, not `$value`, so it describes the same table the votes do.
screen_index_status <- function(indices, flags, unresolved_methods) {
  if (length(indices) == 0L) {
    return(empty_n_row_df(nrow(flags)))
  }
  n <- nrow(flags)
  out <- lapply(names(indices), function(m) {
    if (is_score_only(indices[[m]])) {
      return(rep("not_requested", n))
    }
    if (m %in% unresolved_methods) {
      return(rep("unresolved", n))
    }
    f <- flags[[m]]
    status <- ifelse(f, "flagged", "cleared")
    status[is.na(f)] <- "abstained"
    status
  })
  names(out) <- names(indices)
  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

# Per-respondent evidence, counted over VOTES rather than raw indices: a construct the
# battery measures four times must not count as four pieces of evidence. `n_eligible` is
# the number of votes that could have fired for that respondent, `n_flagging` the number
# that did, `n_abstained` the rest.
#
# A vote that fires is necessarily an eligible one, so n_flagging <= n_eligible -- which
# is why `k` changes only what the screen refuses to call cleared, never who is flagged.
screen_evidence <- function(votes, eligible, k) {
  n_eligible <- as.integer(rowSums(as.matrix(eligible)))
  n_flagging <- as.integer(rowSums(as.matrix(votes)))
  data.frame(
    respondent  = seq_len(nrow(votes)),
    n_eligible  = n_eligible,
    n_flagging  = n_flagging,
    n_abstained = ncol(votes) - n_eligible,
    # Too few votes could speak to apply the rule at all: not evaluable, and in
    # particular not cleared.
    status = ifelse(n_eligible < k, "partial_evidence",
                    ifelse(n_flagging >= k, "flagged", "cleared")),
    stringsAsFactors = FALSE
  )
}

# Resolve `rule` / `k` to the one vote threshold the combiner applies: "any" IS
# k_of_eligible at k = 1. `k` under "any" is a typed error rather than a silent no-op --
# a caller passing k = 3 there means to require three votes. Validated before the clash
# test, so a bad `k` is named as such (mirrors cier_screen()'s other knobs).
screen_resolve_k <- function(rule, k, call) {
  check_choice(rule, "rule", cier_screen_rules(), call = call)
  if (!is.null(k)) {
    check_count(k, "k", call = call)
  }
  if (identical(rule, "any")) {
    if (!is.null(k)) {
      cier_abort(
        "cier_error_input",
        c("{.arg k} applies only to {.code rule = \"k_of_eligible\"}.",
          "i" = "{.code rule = \"any\"} flags a respondent at one vote; pass \\
                 {.code rule = \"k_of_eligible\"} to require several."),
        data = list(arg = "k", observed = k), call = call
      )
    }
    return(1L)
  }
  if (is.null(k)) 2L else as.integer(k)
}

# Whether the whole screen ran in score-only mode: at least one index ran and every one of
# them was asked for scores alone. Nobody was evaluated by design there, so the evidence
# layer has nothing to report and nothing to warn about -- the same is_score_only()
# discriminator $unresolved already uses, lifted to the battery.
screen_is_score_only <- function(indices) {
  length(indices) > 0L && all(vapply(indices, is_score_only, logical(1L)))
}

# No respondent had enough eligible votes for the rule to reach a verdict. The flagged set
# is then empty for want of evidence, not for want of carelessness, and a caller reading
# `cier_flagged_cases()` alone cannot tell -- which is the misread $evidence exists to
# prevent, so it is worth a condition rather than a printed line only.
#
# Silent under `cutoff = "none"`: score-only asked for no cutoff anywhere, so "nobody was
# evaluated" is the answer, not a problem with the data.
warn_if_no_evidence <- function(x, call) {
  if (screen_is_score_only(x$indices) ||
        !all(x$evidence$status == "partial_evidence")) {
    return(invisible(NULL))
  }
  cier_warn(
    "cier_warning_no_evidence",
    c("No respondent has {x$k} vote{?s} able to evaluate them, so the screen \\
       reached no verdict for anyone.",
      "i" = "Every respondent is recorded as {.val partial_evidence} in \\
             {.code $evidence}; an empty flagged set here is absent evidence, not \\
             evidence of attentiveness.",
      "i" = "See {.code $unresolved} and {.code $skipped} for what did not run."),
    data = list(k = x$k, rule = x$rule, n_votes = ncol(x$votes)), call = call
  )
  invisible(NULL)
}

# The calibrated null nominal per vote group, for flag_agreement()'s per-vote excess.
# A singleton null-referenced vote carries that index's nominal (`alpha` on Mahalanobis
# and Gnormed, or Ht's `share` when opted into "mc_null"), honouring a control override of
# method, rate, or a literal `cutoff`. Percentile votes are tautological -> NA.
# Null-referenced indices are singletons, so a multi-member group's NA never bites.
#
# A nominal is only reported where the null behind it is measured to deliver roughly that
# rate on careless-free data -- dev/calibrate-personfit.R is the instrument, and the
# person-fit nulls earn it there (Gnormed 4.4% mean at a nominal 5%). Reporting a nominal
# a null does not deliver turns `excess` into a fabricated carelessness signal.
screen_null_rate <- function(groups, vote_group, control) {
  vapply(groups, function(g) {
    members <- vote_members(vote_group, g)
    if (length(members) != 1L) {
      return(NA_real_)
    }
    row <- cier_method_spec(members)
    args <- control[[members]]
    # A cutoff spec IS the strategy in force, so read the nominal off it; only the
    # null-referenced rules carry one, and a percentile spec is as tautological as the
    # default percentile.
    if (is_cier_cutoff_spec(args$cutoff)) {
      spec <- args$cutoff
      return(if (spec$method %in% c("chisq", "mc_null")) spec$rate else NA_real_)
    }
    # Honour a control `method` override (Ht's opt-in "mc_null"), not just the static
    # default -- else a control-calibrated Ht vote is mis-reported as percentile.
    method <- args$method %||% row$default_cutoff_method
    # A literal `cutoff` flags on an absolute threshold, unhooked from any calibrated
    # null -> NA, like the percentile votes.
    if (!is.null(args$cutoff)) {
      NA_real_
    } else if (identical(method, "chisq")) {
      if (is.null(args$alpha)) row$default_cutoff_value else args$alpha
    } else if (identical(method, "mc_null")) {
      # Gnormed names the nominal `alpha`, Ht (opted in) `share`; only one is ever a
      # formal of the index in hand, so whichever is set is the override.
      args$alpha %||% args$share %||% row$default_cutoff_value
    } else {
      NA_real_
    }
  }, numeric(1L))
}

# `empty` is the zero-row prototype: rbind() of an empty list gives NULL, not a typed
# frame, so the schema has to come from somewhere.
rbind_rows <- function(rows, empty) {
  if (length(rows) == 0L) empty else do.call(rbind, rows)
}

# The vote-group names that could fire for at least one respondent, in `eligible` column
# order. A vote no respondent was eligible for is not evidence of non-carelessness, so the
# agreement baseline drops it; a group with one live member still votes.
#
# Read off the eligibility table rather than off cutoff state: "every member resolved no
# cutoff" is only the commonest way a vote dies, not the definition. A member can resolve a
# cutoff and still evaluate nobody -- Mahalanobis keeps its chi-square cutoff on a singular
# covariance where every score is NA -- and such a vote used to reach the baseline carrying
# a realised rate of 0, the measured-looking zero the exclusion exists to prevent.
screen_live_votes <- function(eligible) {
  colnames(eligible)[colSums(as.matrix(eligible)) > 0L]
}

# Assemble the cier_screen: build the per-index flag and status tables, collapse to votes
# and to per-respondent evidence, run the agreement diagnostic on the votes that resolved a
# cutoff (NULL when none did), bind the skip / note / unresolved rows, and decide the half
# of the design that needed the scores to exist.
build_cier_screen <- function(indices, design, skipped_rows, notes_rows,
                              unresolved_rows, control, vote_group, n, rule, k) {
  ran <- names(indices)
  vote_group <- vote_group[ran]
  flags <- if (length(indices) > 0L) {
    as.data.frame(lapply(indices, function(ix) ix$flagged), check.names = FALSE)
  } else {
    empty_n_row_df(n)
  }
  votes <- collapse_votes(flags, vote_group)
  # Which votes could fire for whom: the denominator behind $evidence, and the test that
  # decides which votes the agreement baseline may rest on. An unresolved or score-only
  # index flags NA throughout, so its vote falls out of both here.
  eligible <- collapse_eligible(flags, vote_group)
  unresolved <- rbind_rows(
    unresolved_rows,
    data.frame(method = character(0L), reason = character(0L),
               n_used = integer(0L), n_required = integer(0L),
               stringsAsFactors = FALSE)
  )
  status <- screen_index_status(indices, flags, unresolved$method)
  evidence <- screen_evidence(votes, eligible, k)
  live <- screen_live_votes(eligible)
  agreement <- if (length(live) > 0L) {
    null_rate <- screen_null_rate(live, vote_group, control)
    flag_agreement(as.matrix(votes[, live, drop = FALSE]),
                   null_rate = unname(null_rate))
  } else {
    NULL
  }
  skipped <- rbind_rows(
    skipped_rows,
    data.frame(method = character(0L), reason = character(0L),
               stringsAsFactors = FALSE)
  )
  notes <- rbind_rows(
    notes_rows,
    data.frame(method = character(0L), note = character(0L),
               stringsAsFactors = FALSE)
  )
  # The scores exist now, so the cells R-SUPPORT and R-SCALE could not decide at audit time
  # are decided here -- against the values this screen produced, which are the values a
  # cutoff would have been asked to cut.
  design <- design_resolve(design, lapply(indices, function(ix) ix$value))
  new_cier_screen(indices, design, flags, status, vote_group, votes, evidence,
                  agreement, skipped, notes, unresolved, rule, k, n)
}
