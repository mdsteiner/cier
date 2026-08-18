# cier_flag(): the flagging verb, and the `cier_flags` record. apply_flag() (R/cutoff.R)
# produces every flag here; the collapse and the combination rules are in
# R/screen-combiner.R. Nothing here scores anything or resolves a cutoff.
#
# ONE CELL PER (RESPONDENT x SCORE COLUMN), IN {1, 0, NA}, with the tail that produced it.
# NA is not a missing flag: it is the record of a respondent nobody evaluated, either
# because the index abstained on them or because the rule resolved no cutoff at all. The
# two are told apart by the cutoff's own status, never by the flags.
#
# A TWO-SIDED INDEX IS CUT AT TWO FENCES AND FUSES TO ONE CELL, through the same
# three-valued OR the components use one layer up and for the same reason: a respondent
# past either fence is flagged, one cleared by both is cleared, and one cleared by a fence
# that resolved while the other tail abstained is UNDETERMINED, because the unresolved end
# might have flagged them. WHICH END FIRED is recorded in `$tail` rather than merged away
# -- a low IRV is compressed responding and a high one is inflated responding, and they are
# different behaviours under one column. So the record carries three tables: `$fences` is
# what each individual cut did, `$flag` the per-column verdict they fuse into, and `$tail`
# the attribution. On a one-sided index the first two hold the same cells, which is what
# telling the two ends apart costs on the index where they mean different things.
#
# NOTHING COLLAPSES TO ONE VERDICT UNTIL THE USER NAMES A RULE. A cutoff record holds
# several rules per score and this verb applies one of them; the per-respondent verdict
# needs a combination rule and its threshold on top. Neither is defaulted, because both
# are the analyst's decision and a package that picks for them is making it silently.

# Assemble a cier_flags. The three flag tables are the header's; `votes` is the components
# the score columns fuse into, and `evidence` the per-respondent counts plus -- once a rule
# was named -- the verdict.
new_cier_flags <- function(flag, tail, fences, columns, votes, components, evidence, rule,
                           kappa, share, by, n) {
  validate_new_cier_flags(flag, tail, fences, columns, votes)
  structure(
    list(flag = flag, tail = tail, fences = fences, columns = columns, votes = votes,
         components = components, evidence = evidence, rule = rule, kappa = kappa,
         share = share, by = by, n = n),
    class = "cier_flags"
  )
}

# Contract guard: the flag table is three-valued and keyed by score column, its attribution
# table is the same shape, the fence table has one column per `columns` row, the vote table
# is three-valued and keyed by component, and all of them describe the same respondents.
validate_new_cier_flags <- function(flag, tail, fences, columns, votes) {
  ok <- all(c(
    is.matrix(flag), is.logical(flag), is.matrix(tail), is.character(tail),
    identical(dim(tail), dim(flag)),
    is.matrix(fences), is.logical(fences), nrow(fences) == nrow(flag),
    ncol(fences) == nrow(columns),
    identical(colnames(flag) %||% character(0), unique(columns$column)),
    is.logical(votes), nrow(votes) == nrow(flag)
  ))
  if (!ok) {
    cier_abort(
      "cier_error_state",
      c("Invalid {.cls cier_flags} construction (internal contract).",
        "i" = "{.field flag}, {.field fences} and {.field votes} are three-valued \\
               logical matrices over the same respondents, {.field tail} matches \\
               {.field flag}, and {.field flag}'s columns are the distinct \\
               {.code columns$column}.")
    )
  }
  invisible(NULL)
}

# ---- pairing the scores with their cutoffs -----------------------------------

# Refuse a cutoff record that was not taken on these scores. The fingerprint is the guard
# rather than a courtesy: cutting one sample and flagging another is the mistake that
# produces a whole table of plausible flags with nothing to show it went wrong.
check_cutoffs_match <- function(view, cutoffs, call) {
  if (!inherits(cutoffs, "cier_cutoffs")) {
    cier_abort(
      "cier_error_input",
      "{.arg cutoffs} must be a {.cls cier_cutoffs} from {.fn cier_find_cutoff}.",
      data = list(arg = "cutoffs", observed = class(cutoffs)), call = call
    )
  }
  if (!identical(cutoffs$fingerprint, rlang::hash(view$value))) {
    cier_abort(
      "cier_error_input",
      c("{.arg cutoffs} was resolved on different scores from the ones handed in.",
        "x" = "A threshold cut on one sample and applied to another flags respondents \\
               nobody measured, and nothing downstream could tell.",
        "i" = "Resolve the cutoffs on these scores: \\
               {.code cier_find_cutoff(scores)}."),
      data = list(arg = "cutoffs"), call = call
    )
  }
  invisible(NULL)
}

# The cutoff rows this call flags with: one per (score column x tail) under one chosen
# rule. A record carrying several rules per column needs `selector` -- choosing between
# them is the decision the package will not take for the user -- and a rule missing from a
# column is an error rather than a column quietly dropped, because dropping one would
# shrink the denominator the combination rule counts against.
#
# A TWO-SIDED COLUMN KEEPS BOTH ITS ROWS HERE and they fuse one step later, so which tail
# produced a flag survives into the record.
resolve_flag_rows <- function(cutoffs, selector, call) {
  rows <- cutoffs$cutoffs
  if (!is.null(selector)) {
    check_string(selector, "selector", call = call)
    # A rule that is nowhere in the record is a name to correct, not a resolution that
    # failed on every column -- so it is told apart before the per-column report.
    if (!selector %in% rows$selector) {
      cier_abort(
        "cier_error_input",
        c("{.arg cutoffs} holds no rule called {.val {selector}}.",
          "i" = "The rules on this record are {.val {unique(rows$selector)}}."),
        data = list(arg = "selector", observed = selector), call = call
      )
    }
    missing <- setdiff(unique(rows$column), rows$column[rows$selector == selector])
    if (length(missing) > 0L) {
      causes <- flag_missing_causes(cutoffs, selector, missing)
      cier_abort(
        "cier_error_input",
        c("{.val {selector}} carries no cutoff on {.val {missing}}.",
          "i" = "Cause{?s}: {.val {unique(causes)}}.",
          "i" = "Every score column has to be flagged by the same rule, or the \\
                 components a verdict counts over would not be the ones the record \\
                 describes.",
          "i" = "Cut those columns with a rule they admit, or flag the columns this \\
                 rule covers on their own."),
        data = list(arg = "selector", observed = missing, reason = causes), call = call
      )
    }
    return(rows[rows$selector == selector, , drop = FALSE])
  }
  # Counted over (column x rule), not over rows: a two-sided index contributes two rows
  # under ONE rule, and reading that as two rules would demand a choice nobody has to make.
  per_column <- table(unique(rows[, c("column", "selector")])$column)
  if (any(per_column > 1L)) {
    available <- unique(rows$selector)
    cier_abort(
      "cier_error_input",
      c("{.arg cutoffs} holds {length(available)} rules per score column, so which one \\
         flags is your decision to name.",
        "i" = "Pass {.arg selector}: {.val {available}}.",
        "i" = "The rules do not agree on how many people they remove, and picking one \\
               after seeing the burdens is a choice worth recording."),
      data = list(arg = "selector", observed = available), call = call
    )
  }
  rows
}

# Why a chosen rule has no row on a score column. NOT "it resolved no cutoff": a rule that
# looked at these scores and declined leaves a row carrying its own reason, so a column with
# no row at all was never cut here -- either the rule is not admissible on that index (a
# two-sided index admits only the rules with a two-sided form, a one-tailed rule cuts one
# tail, and three rules read data only their own index has), or it was admissible and this
# call could not supply its input, which the cutoff record already logged as a refusal.
# Naming the resolution as the failure sends a reader to the scores, where nothing is wrong.
flag_missing_causes <- function(cutoffs, selector, missing) {
  spec_row <- cier_cutoff_spec_row(selector)
  vapply(missing, function(column) {
    refusals <- cutoffs$refusals
    refused <- refusals$reason[refusals$column == column &
                                 refusals$selector == selector]
    if (length(refused) > 0L) {
      return(refused[[1L]])
    }
    method <- cutoffs$cutoffs$method[[match(column, cutoffs$cutoffs$column)]]
    if (is.na(method)) {
      return("the rule resolved no cutoff there")
    }
    row <- cier_method_spec(method)
    if (identical(row$flag_direction, "both") && !spec_row$two_sided) {
      "the index is suspicious in both tails and this rule has no two-sided form"
    } else if (!is.na(spec_row$direction) &&
                 !identical(spec_row$direction, row$flag_direction)) {
      sprintf("this rule cuts an %s tail and the index flags the %s one",
              spec_row$direction, row$flag_direction)
    } else if (!selector %in% index_cutoff_methods(row)) {
      "this rule needs data only its own index carries"
    } else {
      "the rule resolved no cutoff there"
    }
  }, character(1L), USE.NAMES = FALSE)
}

# ---- flagging ----------------------------------------------------------------

# The three tables the header describes, built in one pass. apply_flag() produces every
# cell, so an unscored respondent and an unresolved rule are both NA and neither is a FALSE.
flag_matrix <- function(view, rows) {
  n <- nrow(view$value)
  # One column per FENCE first: it is what each cut actually did, and both the fused table
  # and the per-fence counts are read off it rather than computed twice.
  fence <- vapply(seq_len(nrow(rows)), function(j) {
    at <- match(rows$column[[j]], colnames(view$value))
    apply_flag(view$value[, at], rows$cutoff[[j]], rows$direction[[j]], rows$tie[[j]])
  }, logical(n))
  fence <- matrix(fence, nrow = n)
  columns <- unique(rows$column)
  flag <- matrix(NA, n, length(columns), dimnames = list(NULL, columns))
  tail <- matrix(NA_character_, n, length(columns), dimnames = list(NULL, columns))
  for (j in seq_along(columns)) {
    at <- which(rows$column == columns[[j]])
    if (length(at) == 1L) {
      # A one-sided index has one fence, and the fused verdict IS that fence. Thirteen of
      # the fourteen indices are one-sided, so the fusion is skipped rather than run to
      # rediscover a column it was handed.
      flag[, j] <- fence[, at]
      tail[fence[, at] %in% TRUE, j] <- rows$direction[[at]]
      next
    }
    fired <- rowSums(fence[, at, drop = FALSE], na.rm = TRUE) > 0L
    flag[, j] <- ifelse(fired, TRUE,
                        ifelse(rowSums(is.na(fence[, at, drop = FALSE])) > 0L, NA, FALSE))
    for (t in at) {
      # First tail wins, which decides nothing real: both fences fire on one respondent
      # only where they have crossed, and a crossed pair is a finding the cutoff record
      # already shows as two cuts in the wrong order.
      hit <- fence[, t] %in% TRUE & is.na(tail[, j])
      tail[hit, j] <- rows$direction[[t]]
    }
  }
  list(flag = flag, tail = tail, fence = fence)
}

# Each respondent's most extreme score, standardised within its own column and oriented so
# that larger is always more suspicious -- the registered contract being the index's own
# flag direction. It breaks ties in the review-budget combination and does nothing else:
# a standardised score is comparable across columns only in the weak sense of "how far out
# for this index", which is enough to order two respondents with the same flag count and
# not enough to be a score of its own.
#
# A column with no spread standardises to zero rather than to NaN -- every respondent is
# equally unremarkable on it -- and a respondent with no scores at all sorts last.
orientation_strength <- function(view, rows) {
  if (nrow(rows) == 0L) {
    return(rep(-Inf, nrow(view$value)))
  }
  # Over the distinct COLUMNS, not the cutoff rows: a two-sided index contributes two rows
  # whose standardised scores differ only in sign, and the row maximum of a value and its
  # negation is its absolute value -- so one pass and abs() is the same answer.
  columns <- unique(rows$column)
  two_sided <- tabulate(match(rows$column, columns), length(columns)) > 1L
  z <- vapply(seq_along(columns), function(j) {
    values <- view$value[, match(columns[[j]], colnames(view$value))]
    spread <- stats::sd(values, na.rm = TRUE)
    centred <- values - mean(values, na.rm = TRUE)
    scaled <- if (!is.finite(spread) || spread == 0) centred * 0 else centred / spread
    if (two_sided[[j]]) {
      abs(scaled)
    } else if (identical(rows$direction[[match(columns[[j]], rows$column)]], "lower")) {
      -scaled
    } else {
      scaled
    }
  }, numeric(nrow(view$value)))
  out <- matrixStats::rowMaxs(matrix(z, nrow = nrow(view$value)), na.rm = TRUE)
  # A respondent with no score anywhere has no strength; rowMaxs already gives -Inf for
  # that row, and this catches the NaN an infinite score would leave behind.
  out[is.na(out)] <- -Inf
  out
}

# ---- the combination ---------------------------------------------------------

# Which rule was named, and with what. Neither knob is defaulted on its own: `kappa`
# names the threshold rule, `rule = "joint"` the review-budget one, and naming neither
# produces the flag table without a verdict.
resolve_combination <- function(rule, kappa, share, n_components, call) {
  if (is.null(rule) && !is.null(kappa)) {
    rule <- "kappa"
  }
  if (!is.null(rule)) {
    check_choice(rule, "rule", cier_combination_rules(), call = call)
  }
  # `share` BELONGS TO ONE RULE, and this is checked once for every way of not naming it --
  # no rule at all, `kappa` given so the rule is inferred, `rule = "kappa"` named outright.
  # Nested under the no-rule branch it caught only the first, so a call passing `kappa` and
  # `share` together resolved by votes and recorded `share = NA` without a word: a sweep
  # varying one argument list would then hold duplicate vote rows labelled as budget rows.
  # The mirror -- `kappa` under `rule = "joint"` -- has always aborted.
  if (!is.null(share) && !identical(rule, "joint")) {
    cier_abort(
      "cier_error_input",
      c("{.arg share} is the review budget of {.code rule = \"joint\"}, which this \\
         call did not ask for.",
        "i" = "Pass {.code rule = \"joint\"} to rank respondents by how many \\
               components flagged them and take the top {.arg share}, or drop \\
               {.arg share} to keep the rule this call did name."),
      data = list(arg = "share", observed = share), call = call
    )
  }
  if (is.null(rule)) {
    return(list(rule = NULL, kappa = NA_integer_, share = NA_real_))
  }
  # No component is not "nobody is careless": it is nothing to combine, and either rule
  # would otherwise hand back a verdict -- `joint` silently clears every respondent -- on
  # no evidence at all.
  if (n_components == 0L) {
    cier_abort(
      "cier_error_input",
      c("There is no component to combine: no score column carries a cutoff.",
        "i" = "A verdict over nothing would clear every respondent on no evidence.",
        "i" = "Cut at least one score first, or read {.code $refusals} on the cutoff \\
               record for what could not be asked."),
      data = list(arg = "rule", observed = rule), call = call
    )
  }
  if (identical(rule, "joint")) {
    if (!is.null(kappa)) {
      cier_abort(
        "cier_error_input",
        c("{.arg kappa} is a vote threshold and {.code rule = \"joint\"} sets none: it \\
           takes the top {.arg share} by flag count instead.",
          "i" = "Use {.code rule = \"kappa\"} to require a number of components."),
        data = list(arg = "kappa", observed = kappa), call = call
      )
    }
    share <- share %||% 0.05
    check_open_unit(share, "share", call = call)
    return(list(rule = rule, kappa = NA_integer_, share = share))
  }
  if (is.null(kappa)) {
    cier_abort(
      "cier_error_input",
      c("{.code rule = \"kappa\"} needs {.arg kappa}: how many components must flag a \\
         respondent.",
        "i" = "{.code kappa = 1} is the {.q any} rule -- one component is enough."),
      data = list(arg = "kappa"), call = call
    )
  }
  check_count(kappa, "kappa", call = call)
  if (kappa > n_components) {
    cier_abort(
      "cier_error_input",
      c("{.arg kappa} is {kappa}, but the record carries only {n_components} \\
         component{?s}.",
        "i" = "No respondent could reach that threshold, so the rule would clear \\
               everybody by construction."),
      data = list(arg = "kappa", observed = kappa), call = call
    )
  }
  list(rule = rule, kappa = as.integer(kappa), share = NA_real_)
}

# The per-respondent verdict, and the three-valued status naming it. `undetermined` is not
# a middle verdict: it says the unresolved components could carry this respondent either
# way, which is why the burden is reported as a bound rather than a number.
combine_verdicts <- function(evidence, strength, combination) {
  if (is.null(combination$rule)) {
    evidence$verdict <- rep(NA, nrow(evidence))
    evidence$status <- NA_character_
    return(evidence)
  }
  # `strength` is promised lazily: only the review budget breaks ties with it, and
  # standardising every score column is a full pass over the record.
  verdict <- if (identical(combination$rule, "kappa")) {
    verdict_kappa(evidence, combination$kappa)
  } else {
    verdict_joint(evidence, strength(), combination$share)
  }
  evidence$verdict <- verdict
  evidence$status <- ifelse(is.na(verdict), "undetermined",
                            ifelse(verdict, "flagged", "cleared"))
  evidence
}

# One row per component: which score columns fused into it, how often it fired, and
# whether it could speak at all. The last is the one a reader needs before believing a
# wide bound -- a component unresolved for EVERY respondent leaves every non-flagged
# verdict undetermined, and the number alone does not say which component did it.
component_table <- function(votes, columns) {
  groups <- colnames(votes)
  count <- function(fn) {
    vapply(groups, function(g) as.integer(fn(g)), integer(1L), USE.NAMES = FALSE)
  }
  # Distinct score columns, not fences: a two-sided index contributes one column to a
  # component whichever of its ends flagged.
  members <- function(g) unique(columns$column[columns$component == g])
  data.frame(
    component = groups,
    columns = vapply(groups, function(g) commas(members(g)), character(1L),
                     USE.NAMES = FALSE),
    n_columns = count(function(g) length(members(g))),
    n_positive = count(function(g) sum(votes[, g], na.rm = TRUE)),
    n_unresolved = count(function(g) sum(is.na(votes[, g]))),
    stringsAsFactors = FALSE
  )
}

#' Flag respondents from resolved cutoffs
#'
#' @description
#' Applies one chosen cutoff rule to each score, and -- when you name a combination rule
#' -- reduces the resulting flags to one verdict per respondent. Every flag is `1`, `0` or
#' `NA`, and the `NA`s are the point: a respondent nobody could evaluate is not a
#' respondent the rule cleared.
#'
#' @details
#' **Correlated indices fuse into one component.** A *vote group* is a set of indices that
#' see the same behaviour, however differently they compute it: the battery measures
#' repetitive responding four ways and that is one piece of evidence, not four. A
#' *component* is one vote group within one scoring unit -- so inside a scale the
#' correlated indices fuse, while the same index on two scales stays two components,
#' because two item blocks are two observations. `vote_group` overrides the grouping with
#' your own map from method id to group label.
#'
#' **The combination is three-valued, and the denominator never shrinks.** With `M`
#' components, `p` of them positive for a respondent and `z` unresolved, `rule = "kappa"`
#' returns `1` when `p >= kappa` (enough evidence whatever the unknowns hold), `0` when
#' `p + z < kappa` (out of reach even if every unknown were positive) and `NA` otherwise.
#' `M` is every component in the record, never the ones that happened to work for that
#' respondent. This is deliberate, and it is the reverse of dividing by each respondent's
#' own resolved total: the analysis a burden feeds is one that maps `NA` to not-flagged
#' and reports the bounds under `NA -> 0` and `NA -> 1`, and a denominator that moved with
#' each respondent's own missingness would make those two bounds incomparable between
#' respondents. `kappa = 1` is the "any" rule.
#'
#' **`rule = "joint"` is a review budget, not a threshold.** It ranks respondents by how
#' many components flagged them and takes the top `share`, so that a combination and a
#' single index can be compared at the *same workload* -- otherwise "the combination found
#' more" only says it looked at more people. The count is over resolved components and is
#' a count, never a proportion of them, with the number resolved reported beside it; ties
#' are broken by the most extreme standardised score the respondent produced, oriented by
#' each index's own tail. Ties that survive that are taken whole, so the realised burden
#' can exceed the budget, and it falls short of it when fewer respondents than the budget
#' were flagged by anything at all.
#'
#' **An index suspicious in both tails is cut at both, and which one flagged is recorded.**
#' A two-sided index (IRV) resolves one cutoff per tail, and `$tail` names the end each
#' positive came out of -- a low IRV is straightlining or adjacent alternation, a high one
#' is endpoint alternation or extreme random responding, and reporting them as one flag
#' would merge two behaviours the index exists to tell apart. The two fences fuse into one
#' three-valued verdict per score column, so a respondent one fence cleared while the other
#' abstained is `NA` rather than cleared.
#'
#' **Which component supplied each flag is recorded.** `$votes` is the per-respondent
#' component table and `$components` counts what each one contributed. Whether a
#' combination repairs a panel's blind spot depends entirely on which families are in it,
#' and a burden alone cannot say.
#'
#' **What this tells you, and where it stops.** How many people the rule removes, which
#' rules disagree, and who could not be evaluated -- that is the whole of it. Nothing here
#' says what removing those respondents would do to a mean, a reliability or a correlation.
#' That boundary is deliberate: cier reports the burden and leaves the consequences of
#' acting on it to the analysis they belong to.
#'
#' @param scores The `cier_scores` (or bare numeric vector) the cutoffs were resolved on.
#' @param cutoffs A `cier_cutoffs` from [cier_find_cutoff()], resolved on those same
#'   scores.
#' @param kappa How many components must flag a respondent for `rule = "kappa"`. Naming it
#'   selects that rule; `kappa = 1` flags at one component.
#' @param rule The combination rule: `"kappa"` for a threshold on the component count,
#'   `"joint"` for the review budget. `NULL` (default) produces the flag table and no
#'   verdict.
#' @param share The review budget for `rule = "joint"`, a number in `(0, 1)` (`0.05` by
#'   default). It belongs to that rule alone: passing it beside `kappa`, or beside
#'   `rule = "kappa"`, is a typed error rather than a silently discarded argument.
#' @param selector Which cutoff rule to flag with, when `cutoffs` holds several per score
#'   column. Required then, because choosing between rules after seeing their burdens is a
#'   decision worth recording.
#' @param vote_group Optional named character vector mapping method ids to group labels,
#'   replacing the registered grouping. Every method in the record must be covered.
#'
#' @return
#' A `cier_flags`: a list with the three-valued `flag` matrix (respondents x score
#' columns), the `tail` matrix naming which end produced each of its positives, the
#' per-fence `fences` matrix, a `columns` frame describing each fence and the cut behind
#' it, the three-valued `votes` matrix over components, a `components` frame, an `evidence`
#' frame (per respondent: `n_components`, `n_positive`, `n_unresolved`, `n_resolved`, and
#' -- once a rule was named -- `verdict` and `status`), and the rule that was applied. Use
#' [cier_flagged_cases()] for the respondents it flagged, `summary()` for what each fence
#' cut and how many components flagged each respondent, and `as.data.frame()` for the long
#' form.
#'
#' @family orchestration
#' @seealso [cier_find_cutoff()], which resolves the cutoffs this applies.
#' @export
#' @examples
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' scores <- cier_score(bfi_careless[, 1:44], items,
#'                      methods = c("cier_longstring", "cier_irv", "cier_mahalanobis"))
#' cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
#'
#' # The flag table, with no verdict: nothing collapses until you name a rule.
#' flags <- cier_flag(scores, cuts)
#' flags
#'
#' # One component is enough ("any"), then two.
#' cier_flag(scores, cuts, kappa = 1)
#' cier_flag(scores, cuts, kappa = 2)
#'
#' # The same workload as a single 5% rule, so the two are comparable.
#' joint <- cier_flag(scores, cuts, rule = "joint", share = 0.05)
#' head(cier_flagged_cases(joint))
cier_flag <- function(scores, cutoffs, kappa = NULL, rule = NULL, share = NULL,
                      selector = NULL, vote_group = NULL) {
  call <- rlang::current_env()
  view <- cutoff_score_view(scores, NULL, call, require_direction = FALSE)
  check_cutoffs_match(view, cutoffs, call)
  rows <- resolve_flag_rows(cutoffs, selector, call)
  flagged <- flag_matrix(view, rows)
  rows$component <- resolve_components(vote_group,
                                       view$methods[match(rows$column,
                                                          view$methods$column), ,
                                                    drop = FALSE], call)
  # Keyed by the FUSED columns: a two-sided index is one piece of evidence about a
  # respondent, not two, whichever of its ends they came out of.
  at_column <- match(colnames(flagged$flag), rows$column)
  votes <- collapse_components(flagged$flag, rows$component[at_column])
  combination <- resolve_combination(rule, kappa, share, ncol(votes), call)
  evidence <- combine_verdicts(component_evidence(votes),
                               function() orientation_strength(view, rows), combination)
  new_cier_flags(flagged$flag, flagged$tail, flagged$fence,
                 flag_columns(rows, flagged$fence), votes, component_table(votes, rows),
                 evidence, combination$rule, combination$kappa, combination$share,
                 cutoffs$by, nrow(view$value))
}

# What each fence contributed: one row per (score column x tail) -- the cut it was applied
# at, the tail it cuts, and how many respondents that fence flagged, cleared and could not
# evaluate. Per fence rather than per column, because on a two-sided index the two ends
# catch different behaviour and a single count would hide which one fired.
flag_columns <- function(rows, fence) {
  keep <- c("column", "method", "scale", "selector", "direction", "tie", "cutoff",
            "status", "reason", "component")
  out <- rows[, keep, drop = FALSE]
  out$n_flagged <- as.integer(colSums(fence, na.rm = TRUE))
  out$n_cleared <- as.integer(colSums(!fence, na.rm = TRUE))
  out$n_unevaluated <- as.integer(colSums(is.na(fence)))
  rownames(out) <- NULL
  out
}

# ---- reading the record ------------------------------------------------------

#' Coerce flags to a data frame
#'
#' @details
#' The long form -- one row per respondent per **fence** -- with the cut that produced each
#' flag beside it. A one-sided index has one fence per score column, so that is one row per
#' respondent per column; a two-sided index has two, and `tail` says which end each row is.
#' `flagged` is three-valued: `NA` marks a respondent the rule did not evaluate, and
#' `status` says which of the two ways it happened (`"abstained"`, no score for this
#' respondent; `"unresolved"`, no cutoff for this fence).
#'
#' The per-column verdict a two-sided index's two fences fuse into is `$flag`, and the tail
#' that produced each of its positives is `$tail`.
#'
#' @param x A `cier_flags` object, as returned by [cier_flag()].
#' @param ... Ignored.
#' @return A data frame with `respondent`, `column`, `method`, `scale`, `component`,
#'   `selector`, `tail`, `cutoff`, `flagged` and `status` columns.
#' @export
as.data.frame.cier_flags <- function(x, ...) {
  n <- nrow(x$flag)
  fences <- nrow(x$columns)
  flagged <- as.vector(x$fences)
  unresolved <- rep(is.na(x$columns$cutoff), each = n)
  out <- data.frame(
    respondent = rep(seq_len(n), times = fences),
    column = rep(x$columns$column, each = n),
    method = rep(x$columns$method, each = n),
    scale = rep(x$columns$scale, each = n),
    component = rep(x$columns$component, each = n),
    selector = rep(x$columns$selector, each = n),
    tail = rep(x$columns$direction, each = n),
    cutoff = rep(x$columns$cutoff, each = n),
    flagged = flagged,
    status = ifelse(!is.na(flagged), ifelse(flagged, "flagged", "cleared"),
                    ifelse(unresolved, "unresolved", "abstained")),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' @rdname cier_flagged_cases
#' @export
cier_flagged_cases.cier_flags <- function(x, ...) {
  if (is.null(x$rule)) {
    cier_abort(
      "cier_error_input",
      c("These flags carry no verdict, so there is no set of flagged respondents \\
         to return.",
        "i" = "One score's flags are not a verdict about a respondent: name a \\
               combination rule when you flag ({.code kappa = 1} for {.q any}, or \\
               {.code rule = \"joint\"} for a review budget)."),
      data = list(arg = "x"), call = rlang::current_env()
    )
  }
  which(x$evidence$verdict %in% TRUE)
}

# The burden as the three-valued BOUND it is. A rule that could not evaluate somebody has
# not cleared them, so the number of flagged respondents is a floor and the undetermined
# ones are the width -- reporting the floor alone would read as a burden the record does
# not support.
flags_burden_lines <- function(x) {
  n <- x$n
  status <- x$evidence$status
  share <- function(k) format_share_pct(if (n == 0L) 0 else k / n)
  low <- sum(status == "flagged")
  undecided <- sum(status == "undetermined")
  blame <- x$components[x$components$n_unresolved > 0L, , drop = FALSE]
  c(sprintf("Flagged %d of %d (%s); cleared %d; undetermined %d (%s).",
            low, n, share(low), sum(status == "cleared"), undecided, share(undecided)),
    if (undecided > 0L) {
      c(sprintf(paste("Burden is between %d (%s) and %d (%s) -- the undetermined are",
                      "not cleared."),
                low, share(low), low + undecided, share(low + undecided)),
        design_wrap(paste0("Undetermined because these components could not be ",
                           "evaluated: ",
                           commas(sprintf("%s (%d respondents)", blame$component,
                                          blame$n_unresolved)), "."),
                    indent = 0L, exdent = 2L))
    })
}

# Which component supplied each flag, and -- the line a wide bound cannot be read without
# -- which components could not speak at all. A component unresolved for EVERY respondent
# leaves every non-flagged verdict undetermined, and the bound alone does not name it.
flags_component_lines <- function(x) {
  comp <- x$components
  body <- sprintf("%-24s fired for %d, unresolved for %d   [%s]", comp$component,
                  comp$n_positive, comp$n_unresolved, comp$columns)
  dead <- comp$component[comp$n_unresolved == x$n & x$n > 0L]
  c(paste0("  ", body),
    if (length(dead) > 0L) {
      design_wrap(paste0("Unresolved for EVERY respondent: ", commas(dead),
                         ". Nothing these measure entered any verdict, so a respondent",
                         " no other component flagged is undetermined rather than",
                         " cleared."), indent = 2L, exdent = 4L)
    },
    flags_tail_lines(x))
}

# Which end flagged, on the columns that have two. A two-sided index's tails carry
# different behaviour -- compressed responding below, inflated above -- so a count that
# merged them would report one finding where there are two.
flags_tail_lines <- function(x) {
  two_sided <- unique(x$columns$column[duplicated(x$columns$column)])
  if (length(two_sided) == 0L) {
    return(character(0L))
  }
  body <- vapply(two_sided, function(column) {
    at <- match(column, colnames(x$flag))
    counts <- vapply(cier_flag_directions(), function(d) sum(x$tail[, at] %in% d),
                     integer(1L))
    sprintf("%-24s %s", column,
            paste(sprintf("%s tail flagged %d", names(counts), counts), collapse = ", "))
  }, character(1L), USE.NAMES = FALSE)
  c("  Which tail flagged, on the two-sided indices ($tail):", paste0("  ", body))
}

# How the rule was applied, in the terms the verdict has to be read in: the denominator is
# every component, and it does not move with what one respondent's data supported.
flags_rule_line <- function(x) {
  if (is.null(x$rule)) {
    return("No combination rule named, so no verdict: the flag table is per score column.")
  }
  if (identical(x$rule, "kappa")) {
    return(sprintf(paste("Rule: at least %d of %d component%s (kappa = %d).",
                         "The denominator is all %d, for every respondent."),
                   x$kappa, ncol(x$votes), if (ncol(x$votes) == 1L) "" else "s",
                   x$kappa, ncol(x$votes)))
  }
  sprintf(paste("Rule: the top %s by component count (joint review budget), ties broken",
                "by the most extreme standardised score and taken whole."),
          format_share_pct(x$share))
}

# One line per fence -- the cut it applied and what that one cut did. At scale resolution
# it collapses to one line per (method, tail) with the range over that method's scales,
# because a forty-scale battery is hundreds of fences and a line apiece is not a report.
flags_fence_lines <- function(x) {
  cols <- x$columns
  two_tailed <- length(unique(cols$direction)) > 1L
  tail_label <- function(rows) if (two_tailed) sprintf("%-6s", rows$direction) else ""
  if (identical(x$by, "scale")) {
    keys <- unique(cols[, c("method", "direction")])
    return(vapply(seq_len(nrow(keys)), function(j) {
      at <- cols[cols$method == keys$method[[j]] &
                   cols$direction == keys$direction[[j]], , drop = FALSE]
      cut <- at[!is.na(at$cutoff), , drop = FALSE]
      label <- sprintf("%-24s %s", keys$method[[j]], tail_label(keys[j, , drop = FALSE]))
      # A scale where the rule resolved nothing has no burden, so it is counted out of
      # the total rather than reported as a zero somebody was cleared by.
      if (nrow(cut) == 0L) {
        return(sprintf("%s cut on none of %d scales", label, nrow(at)))
      }
      sprintf("%s cut on %d / %d scales   flagged %d to %d per scale", label, nrow(cut),
              nrow(at), min(cut$n_flagged), max(cut$n_flagged))
    }, character(1L), USE.NAMES = FALSE))
  }
  sprintf("%-24s %s cut %-10s flagged %d, cleared %d, not evaluated %d", cols$column,
          tail_label(cols), vapply(cols$cutoff, format_cutoff, character(1L)),
          cols$n_flagged, cols$n_cleared, cols$n_unevaluated)
}

# How many components flagged each respondent: the distribution a `kappa` is chosen from,
# which neither the per-fence counts nor a single verdict shows. A respondent's count can
# only RISE where a component could not be evaluated, so the unresolved mass is said beside
# it rather than left for the reader to infer from the undetermined verdicts.
flags_vote_lines <- function(x) {
  m <- ncol(x$votes)
  counts <- tabulate(x$evidence$n_positive + 1L, nbins = m + 1L)
  share <- function(k) format_share_pct(if (x$n == 0L) 0 else k / x$n)
  body <- sprintf("%d: %d (%s)", seq_len(m + 1L) - 1L, counts,
                  vapply(counts, share, character(1L)))
  unresolved <- sum(x$evidence$n_unresolved > 0L)
  c(design_wrap(paste(body, collapse = " | "), indent = 2L, exdent = 4L),
    if (unresolved > 0L) {
      design_wrap(sprintf(paste("%d respondent%s had an unresolved component, so their",
                                "count is a floor rather than a total."),
                          unresolved, if (unresolved == 1L) "" else "s"),
                  indent = 2L, exdent = 4L)
    })
}

#' Print a cier flags record
#'
#' @param x A `cier_flags` object, as returned by [cier_flag()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_flags <- function(x, ...) {
  empty <- ncol(x$flag) == 0L
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier flags")
    if (empty) {
      cli::cli_text("No score column carries a cutoff, so nothing was flagged. \\
                     {x$n} respondent{?s} in.")
    } else {
      cli::cli_text("{ncol(x$flag)} score column{?s} in {ncol(x$votes)} component{?s}, \\
                     on {x$n} respondent{?s}, cut with \\
                     {.val {unique(x$columns$selector)}}.")
    }
    verbatim_lines(flags_rule_line(x))
    if (!is.null(x$rule)) {
      verbatim_lines(flags_burden_lines(x))
    }
    if (!empty) {
      cli::cli_text("What each component contributed ({.code $votes}):")
      verbatim_lines(flags_component_lines(x))
    }
    cli::cli_alert_info("A flag is a review decision, not a diagnosis, and this says \\
                        nothing about what removing these respondents would do to an \\
                        estimate.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

#' Summarise a cier flags record
#'
#' A fuller view than [print()][print.cier_flags]: what each individual fence cut and
#' flagged, and how many components flagged each respondent -- the distribution a `kappa`
#' is chosen from. `print()` gives one line per component and the verdict a named rule
#' produced.
#'
#' @param object A `cier_flags` object, as returned by [cier_flag()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_flags <- function(object, ...) {
  x <- object
  empty <- ncol(x$flag) == 0L
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier flags (summary)")
    if (empty) {
      cli::cli_text("No score column carries a cutoff, so nothing was flagged. \\
                     {x$n} respondent{?s} in.")
    } else {
      cli::cli_text("{nrow(x$columns)} fence{?s} on {ncol(x$flag)} score column{?s} in \\
                     {ncol(x$votes)} component{?s}, over {x$n} respondent{?s}, cut with \\
                     {.val {unique(x$columns$selector)}}.")
      cli::cli_text("What each fence cut and did ({.code $columns}):")
      verbatim_lines(paste0("  ", flags_fence_lines(x)))
      cli::cli_text("How many components flagged each respondent \\
                     ({.code $evidence$n_positive}):")
      verbatim_lines(flags_vote_lines(x))
    }
    verbatim_lines(flags_rule_line(x))
    if (!is.null(x$rule)) {
      verbatim_lines(flags_burden_lines(x))
    }
    cli::cli_alert_info("A flag is a review decision, not a diagnosis, and this says \\
                        nothing about what removing these respondents would do to an \\
                        estimate.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
