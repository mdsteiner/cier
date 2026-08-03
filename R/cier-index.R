# The shared `cier_index` S3 record (value/flagged vectors + cutoff metadata) and its
# print / as.data.frame methods. Flag count and rate are derived on print, never stored.

# Assemble a cier_index. The five provenance fields describe how the cutoff was cut:
# `cutoff_method` is the resolution strategy (a cier_index_cutoff_provenance() label),
# `cutoff_rate` its rate (share / alpha / nominal / fraction, NA for rate-free
# strategies), `tie` the comparator the flags were produced with (a cier_flag_ties()
# label), and `grid` / `n_grid` the sorted curve a curve selector realised -- the grid
# method and the number of points it actually walked, which is what makes a chord knee
# reproducible. `cutoff_method` / `cutoff_rate` / `tie` are NA only in score-only mode,
# where no cutoff was asked for; an abstaining resolver still records the strategy it
# tried. The grid pair is additionally NA for every selector that walks no curve, and for
# one that abstained before walking.
# `gate` is NULL unless the spec asked for one, and otherwise carries what each gate said
# and whether the threshold in hand is the selector's own or the percentile fallback it
# was sent to. Nothing else records that: a gated fallback cut IS a percentile cut, and
# `cutoff_method` alone cannot tell it from one that was asked for.
new_cier_index <- function(value, flagged, method, cutoff, direction,
                           cutoff_method = NA_character_,
                           cutoff_rate = NA_real_, tie = NA_character_,
                           grid = NA_character_, n_grid = NA_integer_,
                           gate = NULL) {
  validate_new_cier_index(value, flagged, method, cutoff, direction,
                          cutoff_method, cutoff_rate, tie, grid, n_grid, gate)
  flagged[is.na(value)] <- NA               # abstention: NA value => NA flag
  structure(
    list(value = value, flagged = flagged, method = method,
         cutoff = cutoff, direction = direction,
         cutoff_method = cutoff_method, cutoff_rate = cutoff_rate, tie = tie,
         grid = grid, n_grid = as.integer(n_grid), gate = gate),
    class = "cier_index"
  )
}

# Contract guard for new_cier_index(): `flagged` must be logical and length(value),
# checked BEFORE the abstention assignment, which would otherwise grow a short `flagged`.
validate_new_cier_index <- function(value, flagged, method, cutoff, direction,
                                    cutoff_method = NA_character_,
                                    cutoff_rate = NA_real_,
                                    tie = NA_character_,
                                    grid = NA_character_,
                                    n_grid = NA_integer_,
                                    gate = NULL) {
  ok <- all(c(
    is.numeric(value),
    is.logical(flagged),
    length(flagged) == length(value),
    rlang::is_string(method),
    is.numeric(cutoff) && length(cutoff) == 1L,
    identical(direction, "upper") || identical(direction, "lower"),
    # cutoff_method / tie / grid: NA or a vocabulary label; cutoff_rate: length-1 numeric.
    is_na_or_label(cutoff_method, cier_index_cutoff_provenance()),
    is.numeric(cutoff_rate) && length(cutoff_rate) == 1L,
    is_na_or_label(tie, cier_flag_ties()),
    is_na_or_label(grid, cier_cutoff_grids()),
    is.numeric(n_grid) && length(n_grid) == 1L,
    # Both or neither: a point count with no grid method names no curve, and a method
    # with no count says a curve was walked without saying how much of it.
    is.na(grid) == is.na(n_grid),
    is_gate_record(gate)
  ))
  if (!ok) {
    cier_abort(
      "cier_error_state",
      c("Invalid {.cls cier_index} construction (internal contract).",
        "i" = "Expected numeric {.field value}, a logical {.field flagged} of the \\
               same length, a scalar {.field method} / numeric {.field cutoff}, \\
               and {.field direction} in {.val {c(\"upper\", \"lower\")}}.",
        "i" = "The {.field cutoff_method} must be NA or one of \\
               {.val {cier_index_cutoff_provenance()}}, {.field tie} NA or one of \\
               {.val {cier_flag_ties()}}, and {.field cutoff_rate} a scalar numeric.",
        "i" = "The realised grid is {.field grid} (NA or one of \\
               {.val {cier_cutoff_grids()}}) plus a scalar numeric {.field n_grid}; \\
               a selector that walked no curve leaves both NA."),
      data = list(cutoff_method = cutoff_method, cutoff_rate = cutoff_rate,
                  tie = tie, grid = grid, n_grid = n_grid)
    )
  }
  invisible(NULL)
}

# A provenance field: a scalar NA, or one label from its controlled vocabulary.
is_na_or_label <- function(x, vocabulary) {
  (length(x) == 1L && is.na(x)) ||
    (rlang::is_string(x) && x %in% vocabulary)
}

# A gate record: absent (no gate was asked for), or every field gate_provenance() fills.
# Each one is something print() dispatches on, so none may be missing or NA -- an outcome
# with no `fallback_used` beside it leaves the one fact the record exists to carry
# unreadable, and an NA outcome would build an index that print() then aborts on.
is_gate_record <- function(gate) {
  if (is.null(gate)) {
    return(TRUE)
  }
  # Before any `$`, which errors outright on an atomic vector.
  if (!is.list(gate)) {
    return(FALSE)
  }
  fallback <- gate$fallback_used
  all(c(
    rlang::is_string(gate$outcome),
    isTRUE(gate$outcome %in% cier_gate_outcomes()),
    is.character(gate$stages),
    length(gate$stages) > 0L,
    is.logical(fallback) && length(fallback) == 1L,
    !anyNA(fallback)
  ))
}

# Respondents sitting exactly ON the cutoff -- the tie mass the comparator decides, and
# the whole of the difference between `tie = "inclusive"` and `"strict"`. `==` against an
# NA cutoff or an NA score is NA, which is the answer wanted in both cases: nobody was
# compared to anything, and a FALSE there would read as "checked, not on the cut".
index_boundary <- function(x) {
  x$value == x$cutoff
}

#' Coerce a cier index to a data frame
#'
#' @details
#' `boundary` marks the respondents sitting exactly *on* the cutoff -- the tie mass the
#' `tie` comparator decides. `sum(boundary, na.rm = TRUE)` is how many flags would move if
#' it were set the other way; where it is zero, `tie` changes nothing. It is `NA` wherever
#' `flagged` is: an unscored respondent, and an index that resolved no cutoff, were
#' compared against nothing.
#'
#' @param x A `cier_index` object.
#' @param ... Ignored.
#' @return A data frame with one `value`, `flagged` and `boundary` column per respondent.
#' @export
as.data.frame.cier_index <- function(x, ...) {
  out <- data.frame(value = x$value, flagged = x$flagged,
                    boundary = index_boundary(x))
  # A named value vector would become row labels; force the plain row index.
  rownames(out) <- NULL
  out
}

# Cutoff rounded for display (signif 3) plus a "~" mark when rounding dropped precision.
# Shared by print and summary. NA cutoff -> NA, no mark.
cutoff_display <- function(cutoff) {
  value <- signif(cutoff, 3)
  mark <- if (!is.na(cutoff) && !isTRUE(all.equal(value, cutoff))) "~" else ""
  list(value = value, mark = mark)
}

# Whether the object carries cutoff provenance (a non-NA vocabulary label); print and
# summary omit it when NA.
has_provenance <- function(x) {
  length(x$cutoff_method) == 1L && !is.na(x$cutoff_method)
}

# Whether the index ran in score-only mode (`cutoff = "none"`): no cutoff AND no
# provenance, since every resolver records its strategy even when it abstains. Print,
# summary and cier_screen() all key "cutoff not requested" off this, so it never reads as
# "cutoff could not be resolved".
is_score_only <- function(x) {
  is.na(x$cutoff) && !has_provenance(x)
}

# Why an index has no flag rate to report -- no cutoff was asked for, or none could be
# resolved -- or NULL when one is in hand. Nobody was evaluated in either case, so print
# and summary replace the count and rate with "--" and this cause; a "0 of 40 (0.0%)"
# there reads as a measured rate for an index that never cut anything.
no_cutoff_cause <- function(x) {
  if (is_score_only(x)) {
    "cutoff not requested"
  } else if (is.na(x$cutoff)) {
    "cutoff unresolved"
  } else {
    NULL
  }
}

# English ordinal for a percentile position (1st, 2nd, ...), with the 11/12/13
# exception. A fractional position rounds to the whole percentile -- EXCEPT where that
# would land on 0 or 100, which name the sample minimum and maximum rather than where
# the cutoff sits: share = 0.001 cuts at the 0.1th percentile, not "the 0th". The
# 0 / 100 ends are what makes this percentile-specific rather than a general ordinal.
percentile_ordinal <- function(n) {
  whole <- round(n)
  # isTRUE(): an NA / NaN position must not abort the `if`. The construction guard
  # permits cutoff_method = "percentile" with an NA rate, so print() can reach it.
  if (isTRUE(whole != n) && (isTRUE(whole <= 0) || isTRUE(whole >= 100))) {
    return(paste0(format(n, scientific = FALSE), "th"))
  }
  n <- as.integer(whole)
  suffix <- if (n %% 100L %in% 11:13) {
    "th"
  } else {
    switch(as.character(n %% 10L),
           "1" = "st", "2" = "nd", "3" = "rd", "th")
  }
  paste0(n, suffix)
}

# Render the cutoff provenance into a human phrase, split into a `position` clause and an
# optional `rate_phrase` so print (separate line) and summary (inline) punctuate it
# differently. The round() to 9 digits neutralises IEEE noise on a clean fraction;
# percentile_ordinal() decides how much of what is left survives to the page.
cutoff_descriptor <- function(method, rate, direction) {
  none <- function(position) list(position = position, rate_phrase = "")
  switch(
    method,
    percentile = {
      tail <- if (identical(direction, "upper")) 1 - rate else rate
      q <- round(100 * tail, 9L)
      list(position = paste0(percentile_ordinal(q), " sample percentile"),
           rate_phrase = paste0("share = ", format(rate)))
    },
    chisq = list(position = "chi-square tail",
                 rate_phrase = paste0("alpha = ", format(rate))),
    mc_null = list(position = "Monte-Carlo null",
                   rate_phrase = paste0("nominal = ", format(rate))),
    fixed_fraction = none(paste0("fixed fraction ", format(rate),
                                 " of the item count")),
    median_relative = none(paste0(format(rate), " x the sample median")),
    fixed_count = none("fixed count"),
    chord = none("maximum-distance-to-chord knee"),
    kneedle = none("Kneedle knee"),
    # The fence's `z` is a hyperparameter rather than a rate, so it is not on the
    # provenance record to render; the side it cuts is.
    mad = none(paste0("z scaled MADs ",
                      if (identical(direction, "upper")) "above" else "below",
                      " the median")),
    adjbox = none(paste0("skew-adjusted ",
                         if (identical(direction, "upper")) "upper" else "lower",
                         " boxplot whisker")),
    mixture = none("two-component mixture crossover"),
    conformal = list(position = "split-conformal calibration",
                     rate_phrase = paste0("alpha = ", format(rate))),
    # `nbins` and `region` are hyperparameters rather than rates, so like mad's `z` they
    # are not on the provenance record to render; the side each cuts is.
    triangle = none("triangle histogram elbow"),
    otsu = none("maximum between-class-variance split"),
    max_gap = none(paste0("midpoint of the widest ",
                          if (identical(direction, "upper")) "upper" else "lower",
                          "-tail gap")),
    gesd = list(position = "generalised ESD tail test",
                rate_phrase = paste0("alpha = ", format(rate))),
    # `share` and not `alpha`: the tail is fitted to the observed scores, so the level it
    # is read at is an estimate of a quantile of THIS sample -- a model-smoothed budget.
    gpd = list(position = "generalised-Pareto return level",
               rate_phrase = paste0("share = ", format(rate))),
    # `penalty` and `minseglen` are hyperparameters rather than rates, so like mad's `z`
    # they are not on the provenance record to render; the shift it cuts at is.
    pelt = none(paste0(if (identical(direction, "upper")) "last" else "first",
                       " mean shift in the sorted scores")),
    locfdr = list(position = "empirical-null local-fdr cut",
                  rate_phrase = paste0("alpha = ", format(rate))),
    literal = none("user-supplied threshold"),
    # switch must stay exhaustive over cier_index_cutoff_provenance(); fail loudly.
    cier_abort(
      "cier_error_state",
      "No display descriptor for cutoff_method {.val {method}}.",
      data = list(arg = "cutoff_method", observed = method)
    )
  )
}

# The sorted curve a curve selector actually walked, as one clause -- NULL when the
# selector walks none, or abstained before walking one. Reports the REALISED point count,
# not the request: `grid = "thin"` at n_grid = 2000 on 800 scores walks 800.
#
# Both halves go through is_unset(), which tolerates an ABSENT field as well as an NA one:
# print() is a public method and must survive a cier_index that this version's constructor
# did not build (one saved before the grid pair existed, or rebuilt downstream). Testing
# only one half leaves `is.na(NULL)` -> logical(0) to turn the `if` into an NA and abort.
cutoff_grid_phrase <- function(x) {
  if (is_unset(x$grid) || is_unset(x$n_grid)) {
    return(NULL)
  }
  switch(
    x$grid,
    all    = sprintf("grid: all %d scores", x$n_grid),
    unique = sprintf("grid: %d unique scores", x$n_grid),
    thin   = sprintf("grid: %d thinned points", x$n_grid),
    # switch must stay exhaustive over cier_cutoff_grids(); fail loudly. Falling through
    # drops the clause, losing exactly the provenance the grid is recorded for.
    cier_abort(
      "cier_error_state",
      "No display phrase for evaluation grid {.val {x$grid}}.",
      data = list(arg = "grid", observed = x$grid)
    )
  )
}

# One gate's verdict in a word. A skipped or unrun gate says so rather than reporting a
# verdict it never reached -- the same distinction `proceed = NA` carries in R/gate.R. A
# refusal reached on the data itself is a bare "no"; one reached before the gate got that
# far names the reason, since "no" and "could not look" are different findings.
gate_verdict_word <- function(proceed, status) {
  if (is.na(proceed)) {
    if (identical(status, "skipped")) "skipped" else "not run"
  } else if (proceed) {
    "yes"
  } else if (identical(status, "ok")) {
    "no"
  } else {
    paste0("no (", status, ")")
  }
}

# How the gated path ended, in one clause. The share is named on every fallback branch
# because the number the index reports is a percentile and the call asked for something
# else.
gate_outcome_phrase <- function(gate) {
  instead <- paste0("; cut the ", format(gate$fallback_share), " percentile instead")
  switch(
    gate$outcome,
    ok = "the cut stands",
    cut_flags_none = "not run -- the cutoff already flags nobody, and that is kept",
    no_separable_mode = paste0("no separable careless mode", instead),
    selector_abstained = paste0("the selector resolved no cutoff", instead),
    gate_veto = paste0("the flagged tail is too small, or too close to the bulk",
                       instead),
    unstable = paste0("the cut did not reproduce under resampling", instead),
    fallback_unresolved = paste0("no licence, and the ", format(gate$fallback_share),
                                 " percentile fallback resolved no cutoff either"),
    gate_unavailable = "a gate could not be run, so no cutoff was resolved",
    # switch must stay exhaustive over cier_gate_outcomes(); fail loudly.
    cier_abort(
      "cier_error_state",
      "No display phrase for gate outcome {.val {gate$outcome}}.",
      data = list(arg = "outcome", observed = gate$outcome)
    )
  )
}

# What the gates made of this cut -- NULL when none was asked for. The `fallback_used`
# half is the part that can be read off nothing else on the record: a gated fallback cut
# IS a percentile cut, and `cutoff_method` alone cannot tell it from one you asked for.
gate_phrase <- function(x) {
  if (!is.list(x$gate)) {
    return(NULL)
  }
  gate <- x$gate
  # Driven off the record's own stage list rather than one branch per gate, so a gate
  # added to cier_gate_stages() cannot go missing from print() by omission.
  verdicts <- vapply(gate$stages, function(stage) {
    paste(stage, gate_verdict_word(gate[[paste0(stage, "_proceed")]], gate[[stage]]))
  }, character(1L))
  sprintf("Gate: %s -- %s.", paste(verdicts, collapse = ", "),
          gate_outcome_phrase(gate))
}

# The provenance clauses that qualify the cutoff -- its rate, the curve it was read off --
# in the order print and summary both render them.
cutoff_qualifiers <- function(x, d) {
  c(if (nzchar(d$rate_phrase)) d$rate_phrase, cutoff_grid_phrase(x))
}

# Provenance as one plain phrase for print's "Cutoff method:" line; NULL when no
# provenance (cutoff_method = NA).
cutoff_method_phrase <- function(x) {
  if (!has_provenance(x)) {
    return(NULL)
  }
  d <- cutoff_descriptor(x$cutoff_method, x$cutoff_rate, x$direction)
  qualifiers <- cutoff_qualifiers(x, d)
  if (length(qualifiers) == 0L) {
    return(d$position)
  }
  paste0(d$position, " (", paste(qualifiers, collapse = "; "), ")")
}

# Cutoff rendered with provenance inline in parentheses, for summary's single Cutoff
# line. `disp` is the already-rounded display value with its "~" mark.
cutoff_inline_phrase <- function(x, disp) {
  base <- paste0("Cutoff: ", disp)
  if (!has_provenance(x)) {
    return(base)
  }
  d <- cutoff_descriptor(x$cutoff_method, x$cutoff_rate, x$direction)
  inner <- paste(c(d$position, cutoff_qualifiers(x, d)), collapse = "; ")
  paste0(base, " (", inner, ")")
}

# The tie mass at the cutoff and what the comparator does with it. A tie mass IS the
# difference between `tie = "inclusive"` and `"strict"`, so reporting the realised cutoff
# without it leaves the flag count unreproducible wherever scores pile up on the cut --
# a bounded index cutting at its own extreme can move a large group either way.
#
# NULL when nobody was evaluated (no cutoff resolved, or no respondent scored) -- a "none"
# there would read as a measured finding about a sample nothing was measured on, the same
# failure no_cutoff_cause() exists to prevent. Also NULL, unless `report_zero`, when the
# mass is genuinely zero: print stays quiet (that line on every index is noise), summary --
# the fuller view -- says so, because "the comparator is irrelevant here" is the answer.
tie_mass_phrase <- function(x, report_zero = FALSE) {
  n_scored <- sum(!is.na(x$value))
  if (is.na(x$cutoff) || n_scored == 0L) {
    return(NULL)
  }
  n_tied <- sum(index_boundary(x), na.rm = TRUE)
  if (n_tied == 0L) {
    return(if (report_zero) {
      "Tie mass at the cutoff: none -- the tie rule does not move any flag."
    })
  }
  # The comparator in force and the one the reader would get by switching, as the pair
  # flag_comparator() already keys on -- so the count and the sentence cannot disagree.
  strict <- identical(x$tie, "strict")
  sprintf(
    "Tie mass at the cutoff: %d of %d scored, %s; tie = \"%s\" would flag %d %s.",
    n_tied, n_scored, tie_side_word(x$tie),
    if (strict) "inclusive" else "strict", n_tied, if (strict) "more" else "fewer"
  )
}

# Whether a respondent sitting exactly on the cutoff is flagged, in words. One definition
# for both renderings of a tie mass (an index's own print / summary, and cier_screen()'s
# per-index lines), so the two cannot describe one fact two ways.
tie_side_word <- function(tie) {
  if (identical(tie, "strict")) "not flagged" else "flagged"
}

#' Print a cier index
#'
#' Flag count and rate are computed over scored respondents; abstaining respondents
#' (`value = NA`) are excluded and reported separately.
#'
#' @param x A `cier_index` object, as returned by e.g. [cier_longstring()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_index <- function(x, ...) {
  n         <- length(x$value)
  n_abstain <- sum(is.na(x$value))
  n_scored  <- n - n_abstain
  n_flagged <- sum(x$flagged, na.rm = TRUE)
  dir_word   <- if (identical(x$direction, "upper")) "higher" else "lower"
  comparator <- flag_comparator(x$direction, x$tie)$symbol
  score_only <- is_score_only(x)
  cause <- no_cutoff_cause(x)             # NULL when a cutoff was resolved
  # Only reached when a cutoff resolved (`cause` is NULL there), so the sole guard left
  # is a literal cutoff over an all-abstaining sample.
  # round() before sprintf keeps %.1f platform-stable (mirrors cier_screen()).
  pct <- if (n_scored == 0L) {
    "--"
  } else {
    sprintf("%.1f", round(100 * n_flagged / n_scored, 1))
  }
  disp <- cutoff_display(x$cutoff)        # signif(3) value + "~" mark
  cutoff <- disp$value
  mark <- disp$mark
  lines <- cli::cli_format_method({
    cli::cli_rule(left = x$method)
    cli::cli_text("Direction: {x$direction} -- {dir_word} values flag carelessness.")
    if (score_only) {
      cli::cli_text("Cutoff: not requested ({.code cutoff = \"none\"}).")
    } else if (is.na(cutoff)) {
      cli::cli_text("Cutoff: none (unresolved).")
    } else if (is.infinite(cutoff)) {
      # A cutoff at infinity is a decision, not an abstention: every respondent was
      # evaluated against it. Only conformal produces one, when `alpha` is unattainable at
      # the calibration size. Spelling out the comparator here would read as "value > Inf
      # are flagged", which is arithmetic rather than an answer -- and the realised count
      # is on the Flagged line below, so this says only what it can check.
      cli::cli_text("Cutoff: {cutoff} -- no finite score reaches it.")
    } else {
      cli::cli_text(
        "Cutoff: {mark}{cutoff} -- respondents with value {comparator} {mark}{cutoff} are flagged."
      )
    }
    method_phrase <- cutoff_method_phrase(x)         # NULL when no provenance
    if (!is.null(method_phrase)) {
      cli::cli_text("Cutoff method: {method_phrase}.")
    }
    gate <- gate_phrase(x)                           # NULL when no gate was asked for
    if (!is.null(gate)) {
      cli::cli_text("{gate}")
    }
    if (!is.null(cause)) {
      cli::cli_text("Flagged: -- of {n_scored} scored respondent{?s} ({cause}).")
    } else {
      cli::cli_text("Flagged: {n_flagged} of {n_scored} scored respondent{?s} ({pct}%).")
    }
    tie_mass <- tie_mass_phrase(x)
    if (!is.null(tie_mass)) {
      cli::cli_text("{tie_mass}")
    }
    if (n_abstain > 0L) {
      cli::cli_text("Abstained: {n_abstain} (no score).")
    }
    cli::cli_alert_info("Per-respondent scores in {.code $value}, flags in {.code $flagged}.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

#' Summarise a cier index
#'
#' A fuller view than [print()][print.cier_index]: the header, scored / abstained counts,
#' a five-number summary of the scored values, and the share on the flagged side (equal
#' to the flag rate). Abstaining respondents (`value = NA`) are excluded.
#'
#' @param object A `cier_index` object, as returned by e.g. [cier_irv()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_index <- function(object, ...) {
  x <- object
  scored    <- x$value[!is.na(x$value)]
  n         <- length(x$value)
  n_scored  <- length(scored)
  n_abstain <- n - n_scored
  n_flagged <- sum(x$flagged, na.rm = TRUE)
  upper     <- identical(x$direction, "upper")
  dir_word  <- if (upper) "higher" else "lower"
  # "At or above" only when a tie at the cutoff is flagged; a strict comparator excludes
  # the boundary, so the phrase would misdescribe the count beside it.
  side      <- if (identical(x$tie, "strict")) {
    if (upper) "Above" else "Below"
  } else {
    if (upper) "At or above" else "At or below"
  }
  disp      <- cutoff_display(x$cutoff)   # signif(3) value + "~" mark
  cutoff    <- disp$value
  mark      <- disp$mark
  cause     <- no_cutoff_cause(x)         # NULL when a cutoff was resolved
  lines <- cli::cli_format_method({
    cli::cli_rule(left = paste0(x$method, " (summary)"))
    cli::cli_text("Direction: {x$direction} -- {dir_word} values flag carelessness.")
    if (is_score_only(x)) {
      cli::cli_text("Cutoff: not requested ({.code cutoff = \"none\"}).")
    } else if (is.na(cutoff)) {
      # print() carries the attempted strategy on a separate "Cutoff method:" line;
      # summary has no such line, so it names it here or loses the provenance -- and
      # summary is documented as the fuller view of the two.
      tried <- cutoff_method_phrase(x)             # NULL when no provenance
      if (is.null(tried)) {
        cli::cli_text("Cutoff: none (unresolved).")
      } else {
        cli::cli_text("Cutoff: none -- {tried} could not be resolved.")
      }
    } else {
      cli::cli_text(paste0(cutoff_inline_phrase(x, paste0(mark, cutoff)), "."))
    }
    gate <- gate_phrase(x)                  # NULL when no gate was asked for
    if (!is.null(gate)) {
      cli::cli_text("{gate}")
    }
    cli::cli_text("Scored {n_scored} of {n} respondent{?s} ({n_abstain} abstained).")
    if (n_scored > 0L) {
      qs <- signif(stats::quantile(scored, c(0, .25, .5, .75, 1),
                                   names = FALSE, type = 7L), 3)
      cli::cli_text("Score quartiles: min {qs[[1L]]} | Q1 {qs[[2L]]} | \\
                     median {qs[[3L]]} | Q3 {qs[[4L]]} | max {qs[[5L]]}.")
      if (is.null(cause)) {
        # round() before sprintf keeps %.1f platform-stable (mirrors cier_screen()).
        pct <- sprintf("%.1f", round(100 * n_flagged / n_scored, 1))
        cli::cli_text("{side} the cutoff: {n_flagged} of {n_scored} \\
                       scored ({pct}%).")
      } else {
        cli::cli_text("Flagged: -- of {n_scored} scored ({cause}).")
      }
    }
    tie_mass <- tie_mass_phrase(x, report_zero = TRUE)
    if (!is.null(tie_mass)) {
      cli::cli_text("{tie_mass}")
    }
    cli::cli_alert_info("Per-respondent scores in {.code $value}, flags in {.code $flagged}.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
