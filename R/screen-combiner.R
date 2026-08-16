# The combiner: how per-column flags fuse into COMPONENTS, and how a respondent's
# components become one verdict. cier_flag() is the verb; this is the arithmetic behind
# its `rule`.
#
# TWO INDICES THAT SEE THE SAME BEHAVIOUR ARE ONE PIECE OF EVIDENCE, however differently
# they are computed. Indices sharing a vote group (the registry's `vote_group`, or a
# caller's own map) fuse into one component, so a construct the battery measures four
# times does not count as four. A component is a (vote group x scoring unit) pair: within
# one scale, correlated indices are one piece of evidence; the same index on two scales is
# two, because two item blocks are two observations.
#
# THE COLLAPSE IS A THREE-VALUED OR, and that is what keeps the doctrine intact one level
# up. A component is POSITIVE when any member flagged; NEGATIVE only when every member
# looked and cleared; UNRESOLVED when no member flagged and at least one could not
# evaluate that respondent -- because a member that abstained might have flagged, and
# reading its silence as "did not flag" is exactly the substitution `value = NA` forces
# `flagged = NA` to prevent.
#
# THE DENOMINATOR NEVER SHRINKS. With M components, p positive and z unresolved, a
# threshold of kappa gives 1 when p >= kappa (enough evidence whatever the unknowns are),
# 0 when p + z < kappa (kappa is out of reach even if every unknown were positive), and
# `?` otherwise. M is every component the record carries, never "the ones that worked":
# the primary analysis maps `?` to not-flagged and reports the bounds under `?` -> 0 and
# `?` -> 1, and a denominator that shrank with each respondent's own missingness would
# make those bounds incomparable between two respondents.

# What a (vote group, scoring unit) pair is called. The same `@` spelling a score column
# uses, because it is the same distinction: a label with no unit is the whole instrument.
component_key <- function(group, scale) {
  as.character(ifelse(is.na(scale), group, paste0(group, "@", scale)))
}

# Each score column's component. `vote_group` is NULL for the registry's own grouping, or
# a caller's map keyed by method id; every method in the record must be covered, so a typo
# cannot silently leave an index voting alone. A column with no registered index (a bare
# score vector) is its own component -- there is nothing to fuse it with.
resolve_components <- function(vote_group, methods, call) {
  labels <- if (is.null(vote_group)) {
    specs <- cier_method_specs()
    specs$vote_group[match(methods$method, specs$method)]
  } else {
    check_vote_group_map(vote_group, methods$method, call)
    unname(vote_group[methods$method])
  }
  component_key(ifelse(is.na(labels), methods$column, labels), methods$scale)
}

check_vote_group_map <- function(vote_group, used, call) {
  if (!is.character(vote_group) || anyNA(vote_group) || any(!nzchar(vote_group))) {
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
  reject_unknown_keys(nms, cier_method_specs()$method, "vote_group", "method id",
                      call = call)
  uncovered <- setdiff(stats::na.omit(used), nms)
  if (length(uncovered) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg vote_group} does not cover every method in the record: \\
         {.val {uncovered}}.",
        "i" = "Give every method a group, even a group of its own."),
      data = list(arg = "vote_group", observed = uncovered), call = call
    )
  }
  invisible(NULL)
}

# Fuse the flag columns of each component into one three-valued column. Columns keep the
# order of their first appearance, so the component table reads in the order the score
# record does.
collapse_components <- function(flag, component) {
  groups <- unique(component)
  out <- vapply(groups, function(g) {
    members <- flag[, component == g, drop = FALSE]
    fired <- rowSums(members, na.rm = TRUE) > 0L
    # Kleene: TRUE wins outright, and an abstaining member leaves the rest undecided.
    ifelse(fired, TRUE, ifelse(rowSums(is.na(members)) > 0L, NA, FALSE))
  }, logical(nrow(flag)))
  matrix(out, nrow = nrow(flag), dimnames = list(NULL, groups))
}

# Per-respondent evidence over components: how many fired, how many could not be
# evaluated, and how many are in play at all. `n_components` is the same number for every
# respondent, which is the point of it.
component_evidence <- function(votes) {
  n_positive <- as.integer(rowSums(votes, na.rm = TRUE))
  n_unresolved <- as.integer(rowSums(is.na(votes)))
  data.frame(respondent = seq_len(nrow(votes)), n_components = ncol(votes),
             n_positive = n_positive, n_unresolved = n_unresolved,
             n_resolved = ncol(votes) - n_unresolved, stringsAsFactors = FALSE)
}

# The three-valued verdict at threshold `kappa`, over a fixed denominator.
verdict_kappa <- function(evidence, kappa) {
  ifelse(evidence$n_positive >= kappa, TRUE,
         ifelse(evidence$n_positive + evidence$n_unresolved < kappa, FALSE, NA))
}

# The review-budget combination: rank respondents by how many components flagged them and
# take the top `share`. It exists so a combination and a single index can be compared at
# the SAME WORKLOAD -- otherwise "the combination found more" only says it looked at more
# people.
#
# THE COUNT IS OVER RESOLVED COMPONENTS ONLY and is a COUNT, never a proportion of them:
# dividing by each respondent's own resolved total is the shrinking denominator this
# module exists to refuse. How many were resolved is reported beside the count instead.
#
# Ties are broken by the strongest standardised score the respondent produced, oriented so
# that larger is more suspicious on either tail. Ties the tie-break cannot separate are
# taken WHOLE: cutting inside them would decide two identical respondents differently by
# their row position, so the realised burden can exceed the budget (and falls short of it
# when fewer respondents were flagged by anything at all -- the budget is a cap, not a
# quota, and a rule that flags on evidence cannot manufacture some to fill it).
verdict_joint <- function(evidence, strength, share) {
  n <- nrow(evidence)
  n_take <- min(ceiling(share * n), sum(evidence$n_positive > 0L))
  if (n_take == 0L) {
    # Nothing fired anywhere, so there is no line to draw -- but a respondent with an
    # unresolved component is still not someone the rule cleared.
    return(ifelse(evidence$n_unresolved > 0L, NA, FALSE))
  }
  key <- order(evidence$n_positive, strength, decreasing = TRUE)
  boundary <- c(evidence$n_positive[key[[n_take]]], strength[key[[n_take]]])
  # The line sits inside the positives by construction, so nobody with a zero count can
  # clear it. A respondent below it whose unresolved components could carry them over is
  # undetermined rather than cleared; the line itself is held where the resolved evidence
  # put it.
  taken <- joint_at_or_above(evidence$n_positive, strength, boundary)
  reachable <- joint_at_or_above(evidence$n_positive + evidence$n_unresolved, strength,
                                 boundary)
  ifelse(taken, TRUE, ifelse(reachable, NA, FALSE))
}

# Lexicographic "at least as suspicious as the boundary": more positives, or the same
# number and at least as extreme a score.
joint_at_or_above <- function(count, strength, boundary) {
  count > boundary[[1L]] | (count == boundary[[1L]] & strength >= boundary[[2L]])
}
