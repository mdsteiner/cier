# Hartigan & Hartigan's (1985) dip test of unimodality -- gate id "dip". Same shape as
# R/cutoff-mad.R: the pure kernel, and nothing else. See R/gate.R for the gate contract.
#
# The dip statistic is the largest departure of the empirical distribution function from
# the closest unimodal one, and its p-value tests H0: the scores are unimodal. REJECTING
# unimodality is what licenses a cut: one careful mode and one careless mode make two, so
# `proceed = TRUE` when `p < alpha`. Not rejecting is a licence withheld, not evidence of
# a single mode -- the test has no power to establish unimodality, only to reject it, so a
# small sample declines by default. That asymmetry is the point of gating: the gated arm
# is the conservative one.
#
# THE DIP IS NOT DIRECTIONAL. It asks how many modes there are, never which tail the
# second one sits in, so this gate takes no `direction` -- pair it with a selector to
# decide where the cut goes. (The study-side original carries `direction` for call-shape
# parity and then ignores it; an argument that changes nothing is a knob a reader has to
# rule out.)
#
# `alpha = 0.05` is the Hartigan convention, and it IS a calibrated level -- the tail of a
# reference null -- so it is named `alpha` and not `share`.

# The dip test's verdict on whether these scores hold more than one mode, or a status
# saying why there is none. Pure -- it validates nothing and raises no condition -- and
# returns list(proceed, diagnostics) with the same diagnostic keys on every path.
dip_unimodality <- function(values, alpha = 0.05) {
  # as.double() so a logical or integer score vector reaches diptest as the numeric it
  # requires; a no-op on the ordinary path.
  finite <- as.double(values[is.finite(values)])
  n_used <- length(finite)
  result <- function(proceed, status, dip = NA_real_, p_value = NA_real_) {
    list(proceed = proceed,
         diagnostics = list(n_used = n_used, alpha = alpha, dip = dip,
                            p_value = p_value, status = status))
  }
  # diptest's tabulated null starts at n = 4; below it the engine clamps to the table edge
  # and reports p ~ 1 rather than testing anything.
  if (n_used < 4L) {
    return(result(FALSE, "too_few_scores"))
  }
  # Constant scores are trivially unimodal (the dip is 0), so there is nothing to
  # separate. A real FALSE verdict about the data, reached without the engine -- which is
  # why this guard sits above the engine guard, as in every cier kernel.
  if (min(finite) == max(finite)) {
    return(result(FALSE, "constant_scores"))
  }
  if (!has_engine("diptest")) {
    return(result(NA, "engine_unavailable"))
  }
  # simulate.p.value = FALSE pins the deterministic tabulated-interpolation p-value, so
  # the gate draws no random numbers and needs no seed. suppressWarnings muffles the
  # engine's base-R note about reducing to unique values at small n -- a gate kernel
  # raises no condition of its own and must not leak one either.
  test <- suppressWarnings(
    diptest::dip.test(finite, simulate.p.value = FALSE)
  )
  result(test$p.value < alpha, "ok", dip = unname(test$statistic),
         p_value = test$p.value)
}
