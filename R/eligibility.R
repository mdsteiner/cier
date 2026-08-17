# The eligibility module: the four frozen structural rules deciding whether an
# (index x selector) CELL is well defined at all. Consulted by the cutoff layer where an
# index meets a selector, and by cier_prepare() before anything is computed, so the two
# cannot disagree about which cells exist.
#
# ---- what an eligibility rule IS ---------------------------------------------
#
# A rule is a PRECONDITION ON THE DATA, and is neither an index nor a cutoff. A selector's
# own abstention is a verdict reached by looking: it ran on scores whose support carries
# its cut, and reports that this sample has no knee, no gap, no second component. A rule
# asks the prior question -- whether the cut is DEFINED here at all -- and is answered from
# the support and the scale before any selector runs. Failing one is not evidence about
# carelessness in either direction: it is a statement about the design or the scale, not
# about respondents.
#
# A rule kernel is PURE, exactly as a selector kernel is: it validates nothing, raises no
# condition, and returns
#
#   list(rule, eligible, status, diagnostics)
#
#     eligible  TRUE   the cell is well defined
#               FALSE  it is not, and `status` names why
#               NA     the rule was NOT EVALUATED -- its input was not supplied (no
#                      calibration sample, no item count). The absence of a verdict
#                      rather than a verdict of no -- the doctrine `value = NA` forces
#                      `flagged = NA` by.
#
# ---- the four rules ----------------------------------------------------------
#
#   R-SUPPORT  >= 20 distinct values and >= 10 scores in the upper decile
#   R-SCALE    a non-degenerate robust scale (MAD > 0)
#   R-CALIB    the calibration split can attain the requested tail
#   R-DIM      n >= 5k for an index that reads a covariance
#
# TWO OF THE FOUR ARE NOT NEW ABSTENTIONS, and writing them as if they were is the one
# mistake this module exists to prevent. `zero_scale` is the status the robust fences
# already raise, and `alpha_unattainable` is conformal's own resolved-but-flags-nobody
# outcome (a decision, not a failure to reach one -- which is why it is deliberately
# absent from cier_cutoff_statuses()). Naming a fifth status beside either would make
# cier disagree with itself about one condition. R-SUPPORT is the only rule that adds a
# status, and R-DIM's is reported rather than raised.
#
# ---- the substantive case ----------------------------------------------------
#
# On an integer-valued index the shape selectors are ineligible BY DESIGN, not by accident.
# With 8 distinct values the second difference of the sorted curve is dominated by the
# quantisation lattice, so a "knee" is a tie-block artefact rather than a break in the
# data, and the widest spacing is a multiple of the lattice step rather than a space the
# careless left behind them. Conformal survives there precisely because it is rank-based,
# and that is a finding rather than a footnote. Measured across an archived corpus: longest
# string takes 8 to 45 distinct values where every continuous index takes 317 to 2477.

# rule -> the status a failure reports. Frozen, and deliberately reusing two statuses the
# package already owns (see the header).
.cier_eligibility_status <- c("R-SUPPORT" = "insufficient_support_resolution",
                              "R-SCALE"   = "zero_scale",
                              "R-CALIB"   = "alpha_unattainable",
                              "R-DIM"     = "singular_or_illconditioned")

# Where each rule is checked at cut time -- a property of the RULE, not of any selector,
# and read by the cutoff layer rather than restated there.
#
#   "cell"      checked where a cut is resolved (spec_resolve), because the
#               quantity it tests is one no selector computes for itself: how finely the
#               score's support is resolved. R-SUPPORT is the only one.
#   "selector"  checked by the selector's own kernel, because the quantity IS one it
#               computes -- the MAD a robust fence is built in, the rank a conformal
#               cutoff is read at. Those kernels call this module's predicate, so there is
#               one arithmetic and one verdict rather than two that can drift.
#   "design"    never gates a cut. R-DIM is a property of n and k, so what it impugns is
#               the SCORE; refusing to cut a score cier was willing to compute would put
#               that objection one layer too late. cier_prepare() reports it instead.
.cier_eligibility_enforcement <- c("R-SUPPORT" = "cell", "R-SCALE" = "selector",
                                   "R-CALIB" = "selector", "R-DIM" = "design")

# The rules the cutoff layer enforces itself for a selector, which is R-SUPPORT and only
# ever R-SUPPORT -- derived from the map above rather than named at the call site, so a
# rule cannot change hands without this following it.
cell_enforced_rules <- function(spec_row) {
  rules <- split_registry_field(spec_row$eligibility)
  rules[.cier_eligibility_enforcement[rules] == "cell"]
}

# One rule's verdict. `status` is derived rather than passed, so a rule cannot report a
# status belonging to another rule.
#
# `isTRUE`/`isFALSE` rather than a test against NA: a comparison in a rule kernel returns
# a zero-length logical from a zero-length input, and `if (is.na(logical(0)))` is base R's
# untyped "argument is of length zero" from a module whose kernels raise nothing. Anything
# that is not a scalar TRUE or FALSE is the absence of a verdict, and is normalised to one.
eligibility_verdict <- function(rule, eligible, diagnostics = list()) {
  if (isTRUE(eligible)) {
    return(list(rule = rule, eligible = TRUE, status = "ok",
                diagnostics = diagnostics))
  }
  if (isFALSE(eligible)) {
    return(list(rule = rule, eligible = FALSE,
                status = .cier_eligibility_status[[rule]],
                diagnostics = diagnostics))
  }
  list(rule = rule, eligible = NA, status = "not_evaluated",
       diagnostics = diagnostics)
}

# ---- the four rule kernels ---------------------------------------------------

# R-SUPPORT. Whether the score's support is finely enough resolved for a rule that reads
# the SHAPE of the distribution -- a curve's bend, a spacing in the tail. The two clauses
# carry different content:
#
#   >= 20 distinct values     the lattice must be finer than the shape being read (see the
#                             header for what happens when it is not).
#   >= 10 in the upper decile the region the cut lands in must hold enough respondents to
#                             be more than sampling noise. On a continuous score this is
#                             an n floor of about 91; on a tie-heavy one the first clause
#                             binds long before it.
#
# The two floors are read from one accessor rather than written as literals here, because
# cier_prepare() names them in the sentence that reports the refusal ("the scores take 15
# distinct values, where a shape rule needs 20") and a report quoting a number the rule
# does not use would be worse than no report.
#
# The distinct-value floor is also declared per selector, in the registry's `min_distinct`
# column, and the cut passes that number in rather than letting this default stand. The
# registry says why.
cier_support_floors <- function() {
  c(distinct = 20L, upper_tail = 10L)
}

support_resolution <- function(values = NULL,
                               min_distinct = cier_support_floors()[["distinct"]],
                               min_upper_tail = cier_support_floors()[["upper_tail"]]) {
  if (is.null(values)) {
    return(eligibility_verdict("R-SUPPORT", NA))
  }
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  n_distinct <- length(unique(finite))
  # A COUNT of scores at or above the ninth decile, so a tie mass spanning it counts once
  # per respondent rather than once per value: the clause asks how many were observed
  # there, and the distinct-value question is the other clause's.
  n_upper <- if (n_used == 0L) {
    0L
  } else {
    sum(finite >= stats::quantile(finite, 0.9, names = FALSE, type = 7L))
  }
  eligibility_verdict(
    "R-SUPPORT", n_distinct >= min_distinct && n_upper >= min_upper_tail,
    list(n_used = n_used, n_distinct = n_distinct, n_upper = n_upper,
         min_distinct = min_distinct, min_upper_tail = min_upper_tail)
  )
}

# R-SCALE. Whether a robust scale exists to build a fence in. The MAD is the scale the
# rule is defined on and the one every carrier uses.
#
# Strictly weaker than a hinge test, not merely different: a zero interquartile range puts
# both hinges on the median, so more than half the mass is tied there and the MAD is zero
# too. The converse fails, and that corner is c(rep(3, 12), 4, 4, 5, 6, 7, 8, 9, 12), where
# the hinges are apart, the MAD is zero, the medcouple saturates at 1, and the adjusted
# fence lands at 80.8 on a score whose maximum is 12.
#
# IT DOES NOT SUBSUME MEDCOUPLE SATURATION, and reading it as if it did is what left the
# out-of-range fence uncaught for so long. Saturation and a zero MAD overlap; neither
# implies the other. Measured on simulated max-LongString scores, 539 of 2,371 fences that
# CLEARED this rule were computed at a medcouple of 0.99 or more, and eighteen of those
# landed above the arithmetic maximum. That is why the attainable range is checked
# separately (R/attainable-range.R) rather than left to this rule.
scale_nondegeneracy <- function(values = NULL) {
  if (is.null(values)) {
    return(eligibility_verdict("R-SCALE", NA))
  }
  finite <- values[is.finite(values)]
  scale <- if (length(finite) == 0L) {
    NA_real_
  } else {
    stats::mad(finite, constant = 1.4826)
  }
  eligibility_verdict("R-SCALE", is.finite(scale) && scale > 0,
                      list(n_used = length(finite), mad = scale))
}

# R-CALIB. Whether the calibration split can attain the requested tail. The conformal
# cutoff is the rank_k-th order statistic of the calibration scores with
# rank_k = ceiling((1 - alpha)(m + 1)), and once rank_k > m no order statistic carries a
# tail of mass <= alpha.
#
# NOT A NEW ABSTENTION: cutoff_conformal already implements this check and answers it with
# a +/-Inf cutoff that flags nobody. The rule describes that outcome ahead of time rather
# than adding a second one beside it, and it reads the SAME arithmetic --
# conformal_min_calib() -- so the two cannot give different answers.
calibration_attainability <- function(m_calib = NULL, alpha = NULL) {
  if (is.null(m_calib) || is.null(alpha)) {
    return(eligibility_verdict("R-CALIB", NA))
  }
  m_required <- conformal_min_calib(alpha)
  eligibility_verdict("R-CALIB", m_calib >= m_required,
                      list(m_calib = m_calib, alpha = alpha, m_required = m_required))
}

# R-DIM. Whether the design carries enough respondents for an index that reads a
# covariance: k(k + 1)/2 covariances are estimated from n rows, and well before Sigma is
# singular the estimate is ill-conditioned. It still inverts, the distances still come
# back, and they are inflated by sampling error in the inverse rather than by anything
# about the respondent -- which is why this is a rule and not a kernel abstention.
#
# The only rule that is a property of the DESIGN rather than of a score, so the only one
# knowable before anything is computed.
#
# The ratio is read from an accessor for the same reason the support floors are:
# cier_prepare() names it in the sentence reporting the refusal ("R-DIM wants n >= 220"),
# and a report quoting a threshold the rule does not use would be worse than no report.
cier_dimension_ratio <- function() {
  5
}

dimension_adequacy <- function(n = NULL, k = NULL, ratio = cier_dimension_ratio()) {
  if (is.null(n) || is.null(k)) {
    return(eligibility_verdict("R-DIM", NA))
  }
  eligibility_verdict("R-DIM", n >= ratio * k,
                      list(n = n, k = k, ratio = ratio, n_required = ratio * k))
}

# ---- cells -------------------------------------------------------------------

# The rules one (index x selector) cell is subject to: the INDEX's -- what its score needs
# from the design -- and the SELECTOR's -- what its cut needs from the score. Both come
# off the registries, never a table here: the matrix reads as row constraints
# times column constraints, and this is that product. Either side may be omitted to ask
# about a whole row or column.
cell_eligibility_rules <- function(index = NULL, selector = NULL) {
  cell_rules(
    if (!is.null(index)) split_registry_field(cier_method_spec(index)$eligibility),
    if (!is.null(selector)) {
      split_registry_field(cier_cutoff_spec_row(selector)$eligibility)
    }
  )
}

# The same union over rules ALREADY read off the registries. Split out for cier_prepare(),
# which walks every cell of the index x selector grid and would otherwise re-read (and
# re-validate) both registries once per cell for two lookups that only vary by row.
#
# intersect() both de-duplicates a rule the two sides share and restores the frozen order,
# so a cell's verdicts are reported in one order whatever the registries say.
cell_rules <- function(index_rules = NULL, selector_rules = NULL) {
  intersect(cier_eligibility_rules(), c(index_rules, selector_rules))
}

# Every rule a cell declares, evaluated and named by rule -- the whole picture for
# cier_prepare(), and the input first_ineligible() takes the answer from at the cut.
eligibility_verdicts <- function(rules, values = NULL, n = NULL, k = NULL,
                                 m_calib = NULL, alpha = NULL) {
  verdicts <- lapply(rules, function(rule) {
    switch(
      rule,
      "R-SUPPORT" = support_resolution(values),
      "R-SCALE"   = scale_nondegeneracy(values),
      "R-CALIB"   = calibration_attainability(m_calib, alpha),
      "R-DIM"     = dimension_adequacy(n, k),
      # switch must stay exhaustive over cier_eligibility_rules().
      cier_abort("cier_error_state",
                 "No predicate for eligibility rule {.val {rule}}.",
                 data = list(arg = "rule", observed = rule))
    )
  })
  stats::setNames(verdicts, rules)
}

# The first rule a cell fails, or NULL when none does. Rules are preconditions rather than
# a score, so one refusal settles it -- a second reason the cut could not be made adds
# nothing to a cut that is not being made.
first_ineligible <- function(verdicts) {
  for (verdict in verdicts) {
    if (identical(verdict$eligible, FALSE)) {
      return(verdict)
    }
  }
  NULL
}

# One cell's verdict, folded out of its rules' verdicts -- what cier_prepare() reports and
# what first_ineligible() decides at the cut, in one place so the audit and the cut cannot
# report a cell differently.
#
# The three-valued answer is the point. A refusal wins outright (a precondition that fails
# settles it). Otherwise an UNEVALUATED rule leaves the cell undecided rather than eligible:
# before anything is scored, R-SUPPORT and R-SCALE have no scores to read, so nearly every
# cell is `NA` at audit time and TRUE would be a promise the audit cannot keep. Score with
# `cutoff = "none"` and hand the values back to decide them.
cell_verdict <- function(verdicts) {
  blocker <- first_ineligible(verdicts)
  if (!is.null(blocker)) {
    return(list(eligible = FALSE, status = blocker$status, rule = blocker$rule))
  }
  undecided <- Filter(function(v) is.na(v$eligible), verdicts)
  if (length(undecided) > 0L) {
    return(list(eligible = NA, status = undecided[[1L]]$status,
                rule = undecided[[1L]]$rule))
  }
  list(eligible = TRUE, status = "ok", rule = NA_character_)
}

# ---- the cut-time consult ----------------------------------------------------

# Why a structurally ineligible cut gave up, in the same shape -- and off the same
# `diagnostics` list -- as any selector's own abstention cause. Written once here rather
# than once per R-SUPPORT carrier, because no selector should be spelling a rule it merely
# carries. Which clause bound decides the counts, so print() renders the pair that actually
# failed.
support_abstention_cause <- function(diagnostics) {
  coarse <- diagnostics$n_distinct < diagnostics$min_distinct
  list(
    reason = if (coarse) {
      paste0("the scores take only ", diagnostics$n_distinct, " distinct value",
             if (diagnostics$n_distinct == 1L) "" else "s")
    } else {
      "too few scores reach the upper decile"
    },
    hint = "This rule reads the SHAPE of the score distribution -- a curve's bend, a
            spacing in the tail. On a support this coarse the shape is the response
            lattice, so the cut would be a tie-block artefact rather than a break in the
            data. Cut a rank-based rule instead (`conformal`, or a `share` percentile),
            which is defined on any support.",
    count = if (coarse) {
      list(n_used = diagnostics$n_distinct, n_required = diagnostics$min_distinct)
    } else {
      list(n_used = diagnostics$n_upper, n_required = diagnostics$min_upper_tail)
    }
  )
}
