# The vote combiner: how per-index flags collapse into per-construct votes, and how those
# votes become per-respondent evidence.
#
# TWO INDICES THAT SEE THE SAME BEHAVIOUR ARE ONE PIECE OF EVIDENCE, however differently
# they are computed. Indices sharing a vote group (the registry's `vote_group`, or a
# caller's own map) collapse into one vote, which fires when any member flagged the
# respondent. A construct the battery measures four times must not count as four.
#
# The collapse is deliberately lossy in one direction, so its eligibility twin carries
# what it cannot: under the OR an abstaining member becomes FALSE, which makes "this vote
# ran and did not fire" and "this vote never ran" the same cell. collapse_eligible() is
# the only thing that tells them apart, and screen_evidence() is why it has to.

# A data.frame with `n` rows and no columns: the empty flag / vote table when no index
# ran. Keeping the row count lets `rowSums()` yield one zero per respondent, and
# `ncol == 0` signals "no agreement".
empty_n_row_df <- function(n) {
  as.data.frame(matrix(nrow = n, ncol = 0L))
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

# Per-respondent evidence, counted over VOTES rather than raw indices. `n_eligible` is
# the number of votes that could have fired for that respondent, `n_flagging` the number
# that did, `n_abstained` the rest.
#
# A vote that fires is necessarily an eligible one, so n_flagging <= n_eligible -- which
# is why `k` changes only what the rule refuses to call cleared, never who is flagged.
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
# test, so a bad `k` is named as such.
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
