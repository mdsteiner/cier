# Independent reference for the cier_screen() vote combiner.
#
# cier_screen() is an orchestrator, not a new statistic: it runs the index
# battery, lays out a per-index flag table, and then COLLAPSES correlated
# indices to one vote before counting agreement. The only genuinely new logic is
# that collapse + count, so this reference re-derives it from scratch and never
# calls the production combiner (`collapse_votes()` / `cier_screen()`).
#
# The collapse rule: indices sharing a `vote_group` fuse into one vote that fires
# when ANY member flagged the respondent (logical OR); an abstaining member
# (`NA`) contributes FALSE (it did not flag), never TRUE. The per-respondent
# flag count is then the number of vote groups that fired.
#
# This oracle uses a DIFFERENT algorithm from production on purpose: production
# (`collapse_votes()`) walks each vote group's members column-by-column with a
# logical-OR accumulator and an explicit `f[is.na(f)] <- FALSE`. This oracle
# instead loops per respondent and reads the OR-with-NA-as-FALSE straight off
# `any(member_values, na.rm = TRUE)` (all-NA / all-FALSE -> FALSE; any TRUE ->
# TRUE). The two derivations share only the spec (the collapse rule and the
# group first-appearance order), not the implementation, so their agreement in
# the screen tests is independent evidence rather than a lock-step copy.
#
# The Poisson-binomial agreement itself is already pinned by its own enumeration
# oracle (ref-poisson-binomial-enumeration.R); the screen tests reuse the proven
# `flag_agreement()` on these independently-collapsed votes, so this file owns
# only the collapse + count.

# Collapse a per-index flag table to per-vote-group votes by OR, with NA -> FALSE.
# Args:
#   flags      - matrix/data.frame, respondents x indices, logical (NA allowed),
#                column names are method ids.
#   vote_group - named character map (names = method ids) giving each index's
#                vote group; members sharing a group fuse to one vote.
# Returns: a data.frame, respondents x vote groups (group first-appearance order
#   across the flag columns), logical with no NA.
ref_collapse_votes <- function(flags, vote_group) {
  flags <- as.data.frame(flags, stringsAsFactors = FALSE)
  methods <- colnames(flags)
  groups <- unique(unname(vote_group[methods]))           # first-appearance order
  n <- nrow(flags)
  votes <- lapply(groups, function(g) {
    members <- methods[vote_group[methods] == g]
    # Per respondent: the group fires iff any member flagged this row. na.rm = TRUE
    # is exactly the OR-with-NA-as-FALSE rule by an independent route.
    vapply(seq_len(n), function(i) {
      member_vals <- vapply(members, function(mth) flags[[mth]][[i]], logical(1L))
      any(member_vals, na.rm = TRUE)
    }, logical(1L))
  })
  names(votes) <- groups
  as.data.frame(votes, stringsAsFactors = FALSE, check.names = FALSE)
}

# Per-respondent count of vote groups that fired (the agreement count input).
ref_screen_n_flags <- function(votes) {
  as.integer(rowSums(as.data.frame(votes, stringsAsFactors = FALSE)))
}

# Per-respondent evidence denominators, re-derived from the flag table alone.
#
# The rule: a vote group is ELIGIBLE for a respondent when at least one of its members
# produced a flag (TRUE or FALSE) rather than an NA; it FIRES when at least one member
# produced TRUE. `n_abstained` is the remaining groups -- those no member could evaluate.
# The verdict then needs `k` votes: fewer than `k` eligible is "partial_evidence" (the
# rule cannot be applied), `k` or more firing is "flagged", anything else "cleared".
#
# Independent of production by the same device as ref_collapse_votes(): a per-respondent
# loop reading `all(is.na(.))` / `any(., na.rm = TRUE)` off the member values, rather than
# production's column-wise predicate-OR accumulator.
#
# Args:
#   flags      - matrix/data.frame, respondents x indices, logical (NA allowed).
#   vote_group - named character map (names = method ids) giving each index's group.
#   k          - the vote threshold ("any" is k = 1).
# Returns: a data.frame with respondent, n_eligible, n_flagging, n_abstained, status.
ref_screen_evidence <- function(flags, vote_group, k = 1L) {
  flags <- as.data.frame(flags, stringsAsFactors = FALSE)
  methods <- colnames(flags)
  groups <- unique(unname(vote_group[methods]))
  n <- nrow(flags)
  per_respondent <- lapply(seq_len(n), function(i) {
    seen <- vapply(groups, function(g) {
      members <- methods[vote_group[methods] == g]
      vals <- vapply(members, function(mth) flags[[mth]][[i]], logical(1L))
      c(eligible = !all(is.na(vals)), fired = any(vals, na.rm = TRUE))
    }, c(eligible = FALSE, fired = FALSE))
    n_eligible <- sum(seen["eligible", ])
    n_flagging <- sum(seen["fired", ])
    data.frame(
      respondent = i, n_eligible = as.integer(n_eligible),
      n_flagging = as.integer(n_flagging),
      n_abstained = length(groups) - as.integer(n_eligible),
      status = if (n_eligible < k) {
        "partial_evidence"
      } else if (n_flagging >= k) {
        "flagged"
      } else {
        "cleared"
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, per_respondent)
}
