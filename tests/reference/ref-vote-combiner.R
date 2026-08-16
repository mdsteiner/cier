# Independent reference for cier's vote combiner: the three-valued collapse of score
# columns into components, and the three-valued verdict a threshold reaches over them.
#
# This replaces an earlier oracle for a two-valued collapse (an OR reading an abstaining
# member as "did not flag") and a verdict divided by each respondent's own eligible
# count. THE DEFINITION MOVED FIRST, on its own grounds -- a flag of FALSE where the index
# never evaluated the respondent is the substitution the abstention doctrine exists to
# prevent, and a denominator that shrinks with one respondent's missingness makes two
# respondents' bounds incomparable -- and the oracle followed it. Neither rule was
# adjusted to match an implementation.
#
# The derivations below are deliberately unlike production's. Production collapses column
# blocks with rowSums()/ifelse() and reaches a verdict with a vectorised comparison; this
# loops per respondent and reads the three-valued OR and the threshold straight off their
# truth tables. The two share the specification, not the implementation.

# Three-valued OR over a component's member flags, per respondent.
#
# TRUE  at least one member flagged -- whatever the others did.
# FALSE every member looked and cleared.
# NA    no member flagged and at least one could not evaluate: a member that abstained
#       might have flagged, so the component's answer is unknown rather than negative.
#
# Args:
#   flags     - matrix/data.frame, respondents x score columns, logical (NA allowed).
#   component - character, one component label per column.
# Returns: a logical matrix, respondents x components (first-appearance order), with NA.
ref_collapse_components <- function(flags, component) {
  flags <- as.data.frame(flags, stringsAsFactors = FALSE)
  groups <- unique(component)
  out <- lapply(groups, function(g) {
    members <- which(component == g)
    vapply(seq_len(nrow(flags)), function(i) {
      vals <- vapply(members, function(j) flags[[j]][[i]], logical(1L))
      if (any(vals %in% TRUE)) {
        TRUE
      } else if (any(is.na(vals))) {
        NA
      } else {
        FALSE
      }
    }, logical(1L))
  })
  names(out) <- groups
  as.matrix(as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE))
}

# The three-valued verdict at threshold kappa, over a denominator that never shrinks.
#
#   p >= kappa      -> TRUE   enough evidence whatever the unknowns hold
#   p + z < kappa   -> FALSE  out of reach even if every unknown were positive
#   otherwise       -> NA     genuinely undetermined
#
# Derived per respondent by ENUMERATING the unknowns rather than by the p + z shortcut:
# a component that is NA could resolve either way, so the verdict is TRUE when every
# completion clears kappa, FALSE when none does, and NA when the completions disagree.
# That is the definition the shortcut implements, checked the long way round.
#
# Args:
#   votes - logical matrix, respondents x components, NA for unresolved.
#   kappa - the number of positive components required.
# Returns: a three-valued logical vector, one per respondent.
ref_verdict_kappa <- function(votes, kappa) {
  votes <- as.matrix(votes)
  vapply(seq_len(nrow(votes)), function(i) {
    known <- sum(votes[i, ] %in% TRUE)
    unknown <- sum(is.na(votes[i, ]))
    # Every completion of the unknowns, from all-negative to all-positive.
    reached <- vapply(0:unknown, function(extra) known + extra >= kappa, logical(1L))
    if (all(reached)) TRUE else if (!any(reached)) FALSE else NA
  }, logical(1L))
}
