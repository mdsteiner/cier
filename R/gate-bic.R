# Two- against one-component Gaussian mixture by Schwarz's BIC -- gate id "bic". Same
# shape as R/gate-dip.R: the pure kernel, and nothing else. See R/gate.R for the contract.
#
# A separable careless mode is operationalised as a two-component univariate normal
# mixture beating a one-component fit on BIC. `proceed = TRUE` when it does. The fit is
# restricted to G = 1:2 because the question is binary; mclust's "optimal G at a boundary"
# note is therefore expected and muffled.
#
# LIKE THE DIP TEST, THIS GATE IS DIRECTION-FREE. It asks how many components there are,
# never which tail the second one sits in, so it takes no `direction` -- pair it with a
# selector to decide where the cut goes. (The study-side original reports the suspicious
# component's mean as a sanity check. cier reads the BIC table straight out of
# `mclust::mclustBIC()` rather than fitting a full `Mclust` model for one diagnostic it
# does not cut with; the minimum-tail veto already checks that the flagged tail is real
# and stands clear of the bulk.)
#
# THIS IS THE EXPENSIVE GATE, by two orders of magnitude -- an EM over the whole column
# (~1.05 s at n = 38,600 against ~0.008 s for the dip). R/gate.R's short-circuit skips it
# whenever the dip verdict alone already fixes the licence, which changes no licence and
# no flag set; a skipped gate is recorded `proceed = NA`, never a fabricated FALSE.
#
# `max_n` CAPS THE FIT SAMPLE, AND SHIPS OFF (Inf), for the same reason cier_cutoff()'s
# `"mixture"` ships its own cap off: a capped fit is a declared sensitivity variant, not a
# speed-up. It is not inert here either, and in a direction worth stating -- the
# two-component log-likelihood advantage grows about linearly in the fit size while its
# BIC penalty grows only about logarithmically, so a mode that is marginal at one fit size
# can win at a larger one, and capping makes the gate MORE conservative. Study-side
# measurement at a cap of 5,000: no `separable` verdict changed on any of 110 real score
# columns above the cap. Set it when n makes the uncapped fit unaffordable, and say so.
#
# DETERMINISM. Above `mclust.options("subset")` (2,000 by default) mclust initialises from
# a random subsample drawn from the session stream, so the fit is a function of the RNG
# state unless a seed pins it. `seed` goes through with_local_seed(), which leaves the
# caller's `.Random.seed` byte-identical; `seed = NULL` is the documented pass-through and
# means the verdict on a large column can differ between runs.

# The BIC comparison's verdict on whether these scores hold two separable components, or a
# status saying why there is none. Pure -- it validates nothing and raises no condition --
# and returns list(proceed, diagnostics) with the same diagnostic keys on every path.
bic_separation <- function(values, seed = NULL, max_n = Inf) {
  finite <- values[is.finite(values)]
  n_used <- length(finite)
  result <- function(proceed, status, n_fit = NA_integer_, bic1 = NA_real_,
                     bic2 = NA_real_) {
    list(proceed = proceed,
         diagnostics = list(n_used = n_used, n_fit = n_fit, bic1 = bic1, bic2 = bic2,
                            delta_bic = bic2 - bic1, status = status))
  }
  if (n_used < 10L) {
    return(result(FALSE, "too_few_scores"))
  }
  # mclust does not converge on a zero-variance sample, and constant scores hold no second
  # component anyway. Guarded here, above the engine guard, so it is a real FALSE verdict
  # on an installation without mclust rather than an unevaluated gate.
  if (min(finite) == max(finite)) {
    return(result(FALSE, "constant_scores"))
  }
  fit_values <- finite
  if (is.finite(max_n) && n_used > max_n) {
    fit_values <- finite[capped_fit_draw(n_used, max_n, seed)]
    # Only reachable when more than `max_n` scores tie at one value: the column varies,
    # the capped slice of it does not. A distinct status keeps the cap's fingerprint
    # visible instead of reporting it as a constant column.
    if (min(fit_values) == max(fit_values)) {
      return(result(FALSE, "constant_subsample", n_fit = length(fit_values)))
    }
  }
  if (!has_engine("mclust")) {
    return(result(NA, "engine_unavailable"))
  }
  n_fit <- length(fit_values)
  bic <- bic_by_components(fit_values, seed)
  # No usable pair to compare: the G = 2 fit collapsed, or the fit failed outright. The
  # comparison is undefined, and an undefined comparison is no evidence of a second
  # component -- a FALSE verdict about the data, not an unevaluated gate.
  if (!is.finite(bic$one) || !is.finite(bic$two)) {
    return(result(FALSE, "no_two_component_fit", n_fit = n_fit, bic1 = bic$one,
                  bic2 = bic$two))
  }
  proceed <- bic$two > bic$one
  # `no_separation` -- both models fitted and the simpler one won -- is deliberately kept
  # apart from `no_two_component_fit`, where the comparison never happened. Same FALSE
  # verdict, different evidence behind it.
  result(proceed, if (proceed) "ok" else "no_separation", n_fit = n_fit,
         bic1 = bic$one, bic2 = bic$two)
}

# Best (highest -- mclust's BIC is "higher is better") BIC at one and at two components,
# across the equal- and unequal-variance models. NA where that count did not fit, or where
# the engine gave up.
#
# `mclust::mclustBIC()` rather than `Mclust()`: it is the entry point that returns exactly
# the table this gate reads, and it does not rewrite and re-evaluate its own call in the
# caller's frame the way `Mclust()` does -- a quirk that needs an unqualified `mclustBIC`
# binding planted in the calling frame to work at all when mclust is loaded but not
# attached.
bic_by_components <- function(values, seed) {
  table <- tryCatch(
    with_local_seed(seed, function() {
      # E = equal, V = unequal component variance. suppressWarnings: with G capped at 2
      # the optimum is always at a boundary, so mclust's note about it is expected.
      suppressWarnings(
        mclust::mclustBIC(values, G = 1:2, modelNames = c("E", "V"), verbose = FALSE)
      )
    }),
    error = function(e) NULL
  )
  if (is.null(table) || is.null(rownames(table))) {
    return(list(one = NA_real_, two = NA_real_))
  }
  components <- as.integer(rownames(table))
  best <- function(g) {
    row <- as.numeric(table[components == g, ])
    row <- row[is.finite(row)]
    if (length(row) > 0L) max(row) else NA_real_
  }
  list(one = best(1L), two = best(2L))
}
