# The second attentive-data route for cier_simulate(): EFAtools' factor-analytic simulator,
# behind a Suggests guard. The package's own graded response model (R/sim-attentive.R) stays
# the default and the no-engine fallback.
#
# WHY A SECOND ROUTE AT ALL. The internal GRM is an EXACT-POPULATION generator: the
# correlation structure it draws from is the one its own parameters imply, with no residual
# structure beyond sampling error. Real batteries are not like that, and a design comparing a
# simulated condition against its real-data twin has to be able to ask whether the answer
# survives model error. EFAtools' `model_error = "CB"` adds a controlled amount of it to a
# target RMSEA, and returns the population correlation matrix a population-parameter outcome
# needs.
#
# EFAtools IS A SUGGEST AND NOT AN IMPORT, and stays one. It pulls psych, ggplot2, Rcpp,
# RcppArmadillo, roptim, future.apply, progressr, clue and lifecycle behind it; cier's Imports
# is six near-base packages, and a route being the better-specified one is not a reason to
# make nine packages mandatory for a user who wants an index score. Hence the default route is
# `grm`: the package must run, and its examples and tests must pass, with no Suggests
# installed at all.
#
# ITS OWN SUBSTREAM. EFAtools restores the caller's RNG state when given a seed -- the same
# contract with_local_seed() keeps -- so handing it cier's own seed would start the generator
# and the careless plan from one state. It is keyed like every other substream instead.

# The knobs the route forwards. `model_error` and `target_rmsea` carry the reason the route
# exists, so they are the defaults rather than something a caller has to know to ask for.
sim_efa_knob_names <- function() {
  c("model_error", "target_rmsea", "target_cfi", "match")
}

# Raise where the engine is absent, in the same shape as the cut-off layer's engine guard:
# name the package, say what it is for, and name the route that needs no engine.
sim_require_efatools <- function(call) {
  if (requireNamespace("EFAtools", quietly = TRUE)) {
    return(invisible(NULL))
  }
  cier_abort(
    c("cier_error_engine_unavailable", "cier_error_input"),
    c("{.code generator = \"efa\"} needs the EFAtools package, which is not installed.",
      "i" = "Install it, or generate with {.code generator = \"grm\"}, whose graded \\
             response model needs no engine -- at the cost of an exact population, with \\
             no model error and no population correlation matrix to return."),
    data = list(arg = "generator", observed = "efa"), call = call
  )
}

# The GRM-only arguments, refused rather than ignored on this route. A caller who set a trait
# distribution and got normal traits anyway would have a silently different design.
sim_efa_reject_grm_args <- function(thresholds, trait_distribution, trait_params, call) {
  unused <- c(if (!is.null(thresholds)) "thresholds",
              if (!identical(trait_distribution, "normal")) "trait_distribution",
              if (length(trait_params) > 0L) "trait_params")
  if (length(unused) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg {unused}} {?is/are} only read by {.code generator = \"grm\"}.",
        "i" = "The EFAtools route is parameterised by loadings, factor correlations and \\
               per-item category proportions ({.arg marginals}); it draws normal factors \\
               and derives its own thresholds."),
      data = list(arg = unused), call = call
    )
  }
  invisible(NULL)
}

# Generate the attentive matrix through EFAtools, and carry back what an outcome defined
# against a TRUE population parameter needs: the population correlation matrix the data was
# drawn from, and the realised model-error fit.
#
# NO LATENT TRAITS COME BACK FROM THIS ROUTE, and the field says so rather than going absent.
# `EFAtools::efa_simulate()` returns the data and the population matrix; the factor scores it
# drew are not among its return values, so there is nothing here to hand on. An absent field
# would read as an oversight, and a caller comparing a screened estimate against the true
# trait would have to work out which route can answer them from which fields happen to exist.
#
# The loadings handed over are the EFFECTIVE ones -- reverse-keyed rows negated -- so the
# matrix is raw as-clicked and a keying-sensitive index reverse-scores it itself, exactly as
# on the GRM route. `categories` is the per-item target proportion vector `marginals` already
# resolves to, so one spelling of the category distribution serves both routes.
sim_efa_with_metadata <- function(n, items, loadings, factor_cor, marginals,
                                  generator_params, seed, validated_items, call) {
  sim_require_efatools(call)
  if (length(generator_params) > 0L) {
    check_unique_names(names(generator_params), "generator_params", call)
    reject_unknown_keys(names(generator_params), sim_efa_knob_names(),
                        "generator_params", "knob", call)
  }
  inputs <- sim_attentive_inputs(n, items, loadings, factor_cor, NULL, marginals,
                                 "normal", call, validated_items = validated_items)
  it <- inputs$items
  effective <- sim_effective_loadings(inputs$loadings, it)
  categories <- sim_resolve_marginals(marginals, it, call)
  knobs <- utils::modifyList(list(model_error = "CB", target_rmsea = 0.05),
                             generator_params)
  # `return_pop` is deliberately not passed: it means "the population INSTEAD of the data",
  # and the population matrix comes back on the ordinary call anyway.
  stream <- if (is.null(seed)) NULL else derive_stream_seed(seed, "generator:efa")
  out <- do.call(EFAtools::efa_simulate,
                 c(list(N = n, Lambda = effective, Phi = inputs$factor_cor,
                        categories = categories, seed = stream), knobs))
  responses <- sim_offset_to_range(out$data, it$min)
  storage.mode(responses) <- "integer"
  dimnames(responses) <- NULL
  list(responses = responses,
       metadata = list(generator = "efa", loadings = inputs$loadings,
                       effective_loadings = effective,
                       factor_cor = inputs$factor_cor, categories = categories,
                       population = out$population, model_error = out$model_error,
                       generator_params = knobs,
                       traits = NULL,
                       traits_reason = paste(
                         "EFAtools::efa_simulate() returns the data and the population",
                         "correlation matrix, not the factor scores it drew from."
                       )))
}
