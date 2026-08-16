# Split-conformal calibration (Vovk, Gammerman & Shafer 2005) -- selector id "conformal".
# Same shape as R/cutoff-mad.R: the pure kernel, then the resolver. Three things set it
# apart from every other selector, and each is load-bearing.
#
# IT NEEDS A SEPARATE CALIBRATION SAMPLE. The cutoff is an order statistic of `calib` --
# index scores from a presumed-clean reference sample -- never of the scores being cut.
# Calibrating on the scores under evaluation is the leakage the guarantee is defined
# against, so `calib` arrives on the spec and the registry records the selector's input
# kind as `values_calib`.
#
# THE COMPARATOR IS STRICT, AND THAT IS ARITHMETIC RATHER THAN STYLE. The conformal
# p-value of a test score s is p = (1 + #{calib beyond s}) / (m + 1), and the flag rule
# p <= alpha is exactly "s strictly beyond the rank_k-th order statistic". A score sitting
# ON the cutoff carries p >= (1 + #ties)/(m + 1) > alpha, so an inclusive `>=` absorbs the
# whole tie mass at the cut and voids the guarantee -- on a discrete index (longest string,
# integer completion time, IRV on a 5-point scale) that mass is routinely a large share of
# the calibration set. The registry forces `tie = "strict"` and cier_cutoff() refuses to
# override it.
#
# AN INFINITE CUTOFF IS A DECISION, NOT AN ABSTENTION. When no order statistic of `calib`
# attains a tail of mass <= alpha -- alpha too strict for a calibration sample this small --
# the only cutoff honouring the guarantee is +/-Inf, which flags nobody. Everyone was
# evaluated and nobody cleared the bar, so the status is `alpha_unattainable` and the cutoff
# is real: routing it to the NA-cutoff abstention would report "unresolved" for a cutoff
# that exists, and substituting a percentile fallback would invert the guarantee alpha names.
#
# What the guarantee does and does not cover on a contaminated calibration set is user-facing
# and lives in ?cier_cutoff.

# The smallest calibration size at which alpha is attainable: rank_k <= m needs
# m + 1 >= 1 / alpha. round() before ceiling() is the package's convention for taking IEEE
# noise out of a reciprocal (1 / 0.05 is 20.000000000000004 on some platforms).
#
# A double, not an integer count: `alpha` is any number in (0, 1), so a legal alpha = 1e-10
# asks for 1e10 calibration scores, which is past .Machine$integer.max -- and as.integer()
# there returns NA with a base-R warning, from a kernel that must raise none.
conformal_min_calib <- function(alpha) {
  ceiling(round(1 / alpha, 9L)) - 1
}

# The split-conformal cutoff, or a status saying why there is none. Pure -- it validates
# nothing (cier_cutoff() did) and raises no condition -- and returns list(cutoff, status,
# diagnostics) with the same diagnostic keys on every path.
#
# `calib` are index scores from a presumed-clean sample DISJOINT from `values`; only its
# finite entries count. On an upper-tail index the cutoff is the rank_k-th smallest of them,
# on a lower-tail index the rank_k-th largest -- the exact mirror, conformal on -calib.
conformal_threshold <- function(values, calib,
                                direction = cier_flag_directions()[[1L]],
                                alpha = 0.05) {
  # Respondents this cutoff will be applied to, which is every non-missing one: no test
  # score enters the cutoff, so unlike the other kernels' `n_used` this counts what will be
  # COMPARED rather than what was used. An infinite score is compared like any other -- its
  # conformal p-value is 1 / (m + 1) -- so only a missing one is dropped.
  n_used <- sum(!is.na(values))
  calib_finite <- calib[is.finite(calib)]
  m <- length(calib_finite)
  upper <- identical(direction, "upper")
  result <- function(status, cutoff = NA_real_, rank_k = NA_integer_) {
    list(cutoff = cutoff, status = status,
         diagnostics = list(n_used = n_used, m_calib = m, alpha = alpha,
                            rank_k = rank_k, m_required = conformal_min_calib(alpha)))
  }
  if (m < 1L) {
    return(result("no_calibration"))
  }
  # The finite-sample (m + 1) rank correction: rank_k is the order statistic carrying the
  # exact P(clean point flagged) <= alpha guarantee. The plain empirical quantile does not
  # -- that correction is half of what conformal buys over the alpha-th sample percentile.
  rank_k <- as.integer(ceiling(round((1 - alpha) * (m + 1), 9L)))
  if (rank_k > m) {
    return(result("alpha_unattainable", cutoff = if (upper) Inf else -Inf,
                  rank_k = rank_k))
  }
  sorted <- sort(calib_finite)
  # as.numeric(): an integer-valued index (longest string, a run count) would otherwise
  # leak its storage type out through sort() into a cutoff the record declares numeric.
  cutoff <- as.numeric(if (upper) sorted[[rank_k]] else sorted[[m - rank_k + 1L]])
  result("ok", cutoff = cutoff, rank_k = rank_k)
}

# Why an abstaining conformal cut gave up; warn_selector_abstention() turns it into the
# warning. `alpha_unattainable` is deliberately absent -- it resolves a cutoff.
conformal_abstention_cause <- function(status, diagnostics) {
  switch(
    status,
    no_calibration = list(
      reason = "the calibration sample holds no finite score",
      hint = "Conformal reads its cutoff off a presumed-clean reference sample; with
              none there is nothing to calibrate against. Pass scores from a separate
              clean sample as `calib`.",
      count = list(n_used = diagnostics$m_calib, n_required = 1L)
    ),
    # switch must stay exhaustive over the statuses the kernel abstains with.
    cier_abort(
      "cier_error_state",
      "No abstention message for conformal status {.val {status}}.",
      data = list(arg = "status", observed = status)
    )
  )
}

# alpha is unattainable at this calibration size, so the cutoff is +/-Inf and flags nobody.
# A warning rather than an abstention: the rule resolved, every respondent was evaluated
# against it, and "nobody clears the bar" is the honest answer at this alpha and this m.
# Reported because a silent zero flag rate is indistinguishable from a clean sample.
warn_unattainable_alpha <- function(diagnostics, cutoff, call) {
  cier_warn(
    "cier_warning_unattainable_alpha",
    c("alpha = {diagnostics$alpha} is unattainable with {diagnostics$m_calib} finite \\
       calibration score{?s}: the conformal cutoff is {.val {cutoff}}, which flags \\
       nobody.",
      "i" = "No calibration order statistic carries a tail of mass <= alpha at this \\
             size; at least {diagnostics$m_required} calibration scores are needed for \\
             this level. Raise {.arg alpha}, or calibrate on a larger clean sample.",
      "i" = "This is the cutoff, not a failure to find one: everyone was evaluated \\
             against it, so the flags are {.val FALSE} rather than {.val NA}."),
    # Deliberately NOT the abstention payload's `reason` / `n_used` / `n_required`: those
    # keys are what an unresolved-cutoff line renders from, and this cutoff
    # resolved.
    data = list(status = "alpha_unattainable", cutoff = cutoff,
                alpha = diagnostics$alpha, m_calib = diagnostics$m_calib,
                m_required = diagnostics$m_required, rank_k = diagnostics$rank_k),
    call = call
  )
}

# Split-conformal cutoff for either tail (cutoff_method = "conformal"). Walks no curve, so
# the record's grid pair is empty; the calibration size and the rank the cutoff was read
# at travel with it as diagnostics.
#
# No saturation diagnostic, unlike the selectors that read the shape of the scores they cut:
# the cut comes from the calibration sample, so a majority flag rate here means the sample
# genuinely does not look like the clean reference -- a finding, not a sign the rule
# mislanded on a bimodal curve.
resolve_conformal_cutoff <- function(value, direction = cier_flag_directions()[[1L]],
                                     alpha = NULL, calib = NULL,
                                     call = rlang::caller_env()) {
  if (is_unset(alpha)) alpha <- 0.05
  result <- conformal_threshold(value, calib, direction, alpha)
  # The one status that RESOLVES: +/-Inf flags nobody but evaluates everybody, so it takes
  # the resolved branch (the record carries the rank and the calibration size that made it
  # unattainable) rather than the abstaining one.
  if (identical(result$status, "alpha_unattainable")) {
    warn_unattainable_alpha(result$diagnostics, result$cutoff, call)
    return(kernel_record(result))
  }
  kernel_cutoff_record(result, "conformal", conformal_abstention_cause, call)
}
