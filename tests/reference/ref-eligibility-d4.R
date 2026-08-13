# Independent reference for the four structural eligibility rules of study plan §D4 --
# the module cier ships as R/eligibility.R.
#
# This oracle calls NONE of the production predicates and none of the base functions they
# use for the quantities that matter: the median and the ninth decile are built from the
# order statistics here, so what is pinned is WHICH median and WHICH quantile convention
# the rules are defined on, and calling stats::mad() or stats::quantile() could not check
# either. R-CALIB is written in the OTHER of its two equivalent forms on purpose (see
# below), so agreement between the two is a result rather than a restatement.
#
# The rules, from study plan §D4:
#
#   R-SUPPORT  >= 20 distinct values AND >= 10 scores in the upper decile
#              -> insufficient_support_resolution
#   R-SCALE    a non-degenerate robust scale: MAD > 0
#              -> zero_scale
#   R-CALIB    the calibration split can attain the requested tail
#              -> alpha_unattainable
#   R-DIM      n >= 5k for an index that reads a covariance
#              -> singular_or_illconditioned

# The order statistic at probability p under R's type-7 (linear interpolation on
# h = 1 + p(n - 1)), written out rather than taken from stats::quantile(): the convention
# decides how many scores the upper decile holds on a tied score, which is half of
# R-SUPPORT.
ref_quantile7 <- function(sorted, p) {
  n <- length(sorted)
  h <- 1 + p * (n - 1)
  lo <- floor(h)
  if (lo >= n) {
    return(sorted[[n]])
  }
  sorted[[lo]] + (h - lo) * (sorted[[lo + 1L]] - sorted[[lo]])
}

# The sample median from the order statistics.
ref_median <- function(sorted) {
  n <- length(sorted)
  if (n %% 2L == 1L) sorted[[(n + 1L) %/% 2L]] else mean(sorted[n / 2L + 0:1])
}

# R-SUPPORT. The upper-decile term is counted by SUBTRACTION -- how many scores fall
# strictly below the ninth decile, taken from the total -- so a tie mass straddling the
# decile is counted the opposite way round from the production predicate's `>=` scan.
ref_support <- function(values, min_distinct = 20L, min_upper_tail = 10L) {
  finite <- sort(values[is.finite(values)])
  n <- length(finite)
  if (n == 0L) {
    return(list(eligible = FALSE, n_distinct = 0L, n_upper = 0L))
  }
  n_distinct <- length(unique(finite))
  n_upper <- n - sum(finite < ref_quantile7(finite, 0.9))
  list(eligible = n_distinct >= min_distinct && n_upper >= min_upper_tail,
       n_distinct = n_distinct, n_upper = n_upper)
}

# R-SCALE. The MAD from its definition -- 1.4826 times the median absolute deviation from
# the median -- rather than from stats::mad().
ref_scale <- function(values) {
  finite <- values[is.finite(values)]
  if (length(finite) == 0L) {
    return(list(eligible = FALSE, mad = NA_real_))
  }
  centre <- ref_median(sort(finite))
  scale <- 1.4826 * ref_median(sort(abs(finite - centre)))
  list(eligible = scale > 0, mad = scale)
}

# R-CALIB, in the RANK form: the cutoff is the rank_k-th order statistic of the
# calibration scores, and it exists when rank_k is one of the m of them. cier's own
# conformal_min_calib() states the same condition as a required calibration SIZE
# (m + 1 >= 1 / alpha); the two are algebraically the same and are deliberately written
# differently here, so a test that runs both over a grid checks the algebra rather than
# echoing it.
ref_calib <- function(m_calib, alpha) {
  rank_k <- ceiling((1 - alpha) * (m_calib + 1))
  list(eligible = rank_k <= m_calib, rank_k = rank_k)
}

# R-DIM.
ref_dim <- function(n, k, ratio = 5) {
  list(eligible = n >= ratio * k, n_required = ratio * k)
}

# The verdict for one cell: the rules the index and the selector declare between them,
# checked in the frozen order, first refusal wins. A rule whose input is absent is skipped
# rather than counted against the cell.
ref_cell_status <- function(rules, values = NULL, n = NULL, k = NULL,
                            m_calib = NULL, alpha = NULL) {
  for (rule in c("R-SUPPORT", "R-SCALE", "R-CALIB", "R-DIM")) {
    if (!rule %in% rules) {
      next
    }
    verdict <- switch(
      rule,
      "R-SUPPORT" = if (!is.null(values)) ref_support(values),
      "R-SCALE"   = if (!is.null(values)) ref_scale(values),
      "R-CALIB"   = if (!is.null(m_calib) && !is.null(alpha)) ref_calib(m_calib, alpha),
      "R-DIM"     = if (!is.null(n) && !is.null(k)) ref_dim(n, k)
    )
    if (!is.null(verdict) && !verdict$eligible) {
      return(c("R-SUPPORT" = "insufficient_support_resolution",
               "R-SCALE"   = "zero_scale",
               "R-CALIB"   = "alpha_unattainable",
               "R-DIM"     = "singular_or_illconditioned")[[rule]])
    }
  }
  "ok"
}

# ---- study plan §D4's eligibility matrix, transcribed -----------------------
#
# The deliverable itself: the confirmatory selectors against the index rows the plan
# names, with its own marks. What each mark means, in the plan's words:
#
#   "check"    eligible
#   "warn"     conditional -- the cell carries a rule, and whether it binds depends on the
#              data (the plan writes the binding rule beside the mark)
#   "cross"    ineligible BY DESIGN: no data of this kind can make the cell well defined
#
# `longstring_max x kneedle` is the cross, and it is the study's headline;
# `longstring_max x conformal` is the check beside it -- the only rank-based member of
# the panel survives exactly where the shape methods die.
#
# The plan marked a mixture-crossover column too, and it is not transcribed here: the
# package ships no mixture selector, so the cell it marked does not exist to be checked.
# That is a narrowing of the transcription to the selectors in the package, not a
# disagreement with the source -- every mark below is the plan's, unchanged.
REF_D4_MATRIX <- rbind(
  c(index = "continuous", kneedle = "check", mad = "check", adjbox = "check",
    conformal = "check"),
  c(index = "cier_psychsyn", kneedle = "warn", mad = "warn", adjbox = "warn",
    conformal = "warn"),
  c(index = "cier_longstring", kneedle = "cross", mad = "warn", adjbox = "warn",
    conformal = "check"),
  c(index = "cier_mahalanobis", kneedle = "warn", mad = "warn", adjbox = "warn",
    conformal = "warn")
)

# The indices the plan's "continuous" row stands for, in cier's names. `rpr` is the
# resampled personal reliability of Goldammer et al. (2024), which cier ships as
# cier_personal_reliability(resample = TRUE).
REF_D4_CONTINUOUS <- c("cier_personal_reliability", "cier_even_odd", "cier_irv",
                       "cier_lazr")
