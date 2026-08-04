# Internal (not a public registry): one row per cutoff selector -- the rules that turn a
# score vector into one threshold. `cier_method_specs()` says what each INDEX does;
# this says what each SELECTOR does, and the two are joined by `default_cutoff_method`.
#
# `rate_arg` is the name of the argument carrying the selector's level, and is also what
# that level MEANS. The three are not interchangeable: `share` is a review budget (cut
# this share of the sample -- a ranking convention controlling no error rate), `alpha` is
# a calibrated level read off a reference distribution, `frac` a multiplier on a sample
# statistic. A selector with no level at all (chord reads the curve's shape) carries NA.
#
# `input` is what the resolver needs:
#   values        resolvable from the score vector alone -- usable on any index
#   values_calib  the score vector plus calibration scores the USER puts on the spec
#                 (conformal). Usable on any index, but on ONE index per spec: the
#                 calibration scores are on that index's scale.
#   index         needs something only the owning index has (a df, an item count)
#   calibration   needs a reference sample the index generates (the person-fit null)
#   none          no data at all (a threshold the user supplied)
#
# `eligibility` names which of the four frozen structural rules (cier_eligibility_rules())
# a selector's cut is subject to, and R/eligibility.R enforces them from this column --
# so a rule binds a selector here or nowhere. A selector carries R-SUPPORT when its cut
# reads the SHAPE of the score distribution in the value domain (a curve's bend, a
# histogram's valley, a mixture's crossover, a spacing, a tail fit), R-SCALE when it is
# built in a robust scale, R-CALIB when it reads an order statistic of a calibration
# sample. The rank-domain rules carry none: a percentile and a conformal quantile are
# defined on any support, which is exactly why conformal survives on an integer-valued
# index where the shape selectors do not.
# `abstains` is the selector's OWN abstention vocabulary --
# the `status` its resolver reports when it returns no cutoff. It does not list
# `gate_unavailable`, which belongs to the gated path rather than to any selector: every
# `gateable` row can raise it, and the gate that could not run is named in the payload.

.cier_cutoff_specs <- data.frame(
  method = c(
    "percentile",
    "fixed",
    "chisq",
    "mc_null",
    "chord",
    "kneedle",
    "mad",
    "adjbox",
    "mixture",
    "conformal",
    "triangle",
    "otsu",
    "max_gap",
    "gesd",
    "gpd",
    "pelt",
    "locfdr",
    "median_relative",
    "literal"
  ),
  default_rate = c(
    0.05,
    NA_real_,
    0.001,
    0.05,
    NA_real_,
    NA_real_,
    NA_real_,
    NA_real_,
    NA_real_,
    0.05,
    NA_real_,
    NA_real_,
    NA_real_,
    0.05,
    0.01,
    NA_real_,
    0.2,
    0.5,
    NA_real_
  ),
  rate_arg = c(
    "share",
    "frac",
    "alpha",
    "alpha",
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    "alpha",
    NA_character_,
    NA_character_,
    NA_character_,
    "alpha",
    "share",
    NA_character_,
    "alpha",
    "frac",
    NA_character_
  ),
  # Extra hyperparameters beyond the level, semicolon-joined -- the names cier_cutoff()
  # accepts through `...` and check_cutoff_params() then validates. `mad`'s `z` and
  # `adjbox`'s `k` are here rather than in `rate_arg` because a robust fence's width is
  # neither a review budget nor a calibrated level; `gesd`'s `max_out` is here for the
  # opposite reason -- it caps how many respondents the test may flag, which IS a review
  # budget, and putting it under `alpha` beside the level it does not control would be
  # exactly the confusion the rate arguments exist to prevent. `gpd`'s `u_prob` is a
  # probability but not a level either: it says which part of the sample the tail model is
  # fitted to, and every quantity the rule reports is conditional on it.
  params = c(
    "",
    "",
    "",
    "",
    "",
    "S;spar;curve",
    "z",
    "k",
    "pi_low;max_iter;rel_tol;seed;max_n",
    "calib",
    "nbins",
    "",
    "region",
    "max_out",
    "u_prob",
    "penalty;minseglen",
    "min_n",
    "",
    ""
  ),
  # Hyperparameters with no default, so a spec cannot be built without them. Only
  # conformal has one: `calib` is DATA, not a knob, and a conformal spec carrying none
  # describes a rule no index could ever resolve. Must be a subset of `params`.
  required = c(
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "calib",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    ""
  ),
  input = c(
    "values",
    "index",
    "index",
    "calibration",
    "values",
    "values",
    "values",
    "values",
    "values",
    "values_calib",
    "values",
    "values",
    "values",
    "values",
    "values",
    "values",
    "values",
    "values",
    "none"
  ),
  # The tail a selector can cut. NA = either, so the index's own `flag_direction`
  # decides; a named direction means the rule is defined for that tail only.
  direction = c(
    NA_character_,
    NA_character_,
    "upper",
    NA_character_,
    "upper",
    "upper",
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    "lower",
    NA_character_
  ),
  # The comparator the selector's own validity DEPENDS on, and which a spec therefore
  # cannot override; NA leaves the choice to the caller. Only conformal has one: the
  # conformal p-value is p = (1 + #{calib >= s}) / (m + 1) and the flag rule p <= alpha is
  # exactly the STRICT comparator, so an inclusive `>=` absorbs the whole tie mass sitting
  # on the cutoff and voids the finite-sample guarantee on any discrete score.
  forced_tie = c(
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    "strict",
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_
  ),
  # Whether the selector walks a sorted score curve, and so must declare the grid it
  # walks it on. A selector with this FALSE refuses `grid` / `n_grid` outright rather
  # than accepting a knob it would ignore.
  supports_grid = c(
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    FALSE
  ),
  # Fewest grid points the selector can read a curve off, and so the floor `n_grid` is
  # validated against. Three for chord -- with two the chord IS the curve; four for
  # kneedle, whose smoothing spline needs four distinct x, and for max_gap, which needs a
  # spacing to stand out from its neighbours; eight for triangle, whose histogram needs a
  # peak, an interior and a tail end; ten for pelt, two segments at its default
  # `minseglen` of five. Without it per selector, a spec could ask for a grid smaller than
  # its own selector can use, which is a knob that can only ever abstain. NA where no
  # curve is walked.
  min_grid = c(
    NA_integer_,
    NA_integer_,
    NA_integer_,
    NA_integer_,
    3L,
    4L,
    NA_integer_,
    NA_integer_,
    NA_integer_,
    NA_integer_,
    8L,
    NA_integer_,
    4L,
    NA_integer_,
    NA_integer_,
    10L,
    NA_integer_,
    NA_integer_,
    NA_integer_
  ),
  # Whether the selector can draw random numbers. `mixture` draws only when `max_n` caps
  # the fit sample, which it does not by default; the column says what the selector CAN
  # do, and print() reports the draw only for a spec that asks for one.
  seeded = c(
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE
  ),
  # Whether a spec may carry a `gate`. TRUE for every selector a user can name that cuts
  # from the score vector alone: the gates read those scores, and the stability gate
  # re-cuts subsamples of them. FALSE for the index-bound pair -- a chi-square or
  # Monte-Carlo cutoff comes from a reference distribution that never inspects the score
  # shape, so a shape licence has nothing to license and the stability gate cannot re-cut
  # it at all -- and for conformal, which is barred outright (see `gate_forbidden`).
  gateable = c(
    TRUE,      # percentile
    FALSE,     # fixed: not user-selectable
    FALSE,     # chisq: index-bound
    FALSE,     # mc_null: index-bound
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    FALSE,     # conformal: gate_forbidden
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    FALSE      # literal: not user-selectable
  ),
  # Whether gating the selector is barred by the METHOD rather than by anything about how
  # the gates are wired -- so this column never flips, where `gateable` above is derived.
  # Conformal is the case: a shape gate reads the evaluation scores to license the cut,
  # which conditions the decision on the very data whose coverage is guaranteed and
  # destroys the exchangeability the guarantee rests on. Written here rather than only in
  # the prose so a later session cannot switch it on without deleting the reason.
  gate_forbidden = c(
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE
  ),
  # Suggests package the selector needs, or NA when it is pure base R. A selector with an
  # engine abstains `engine_unavailable` when it is missing rather than erroring, and its
  # degenerate-data abstentions run first -- so an installation without the engine still
  # resolves everything that never needed it.
  engine = c(
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    "robustbase",
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    NA_character_,
    "evd",
    "changepoint",
    "locfdr",
    NA_character_,
    NA_character_
  ),
  eligibility = c(
    # percentile, NOT R-SUPPORT: the empirical quantile is a rank, so it is defined on any
    # support and on any n its own `share` guard admits. Subjecting it to a support rule
    # would abstain the package's most-used cutoff on small samples for a coarseness that
    # never enters the arithmetic.
    "",
    "",
    "",
    # mc_null, NOT R-SUPPORT: the cutoff is a quantile of the null the INDEX simulates, so
    # the support that has to be fine enough is the null's, not the score's.
    "",
    # chord and kneedle, NOT R-SCALE: both normalise the curve by its RANGE, so a tie mass
    # that collapses the MAD leaves the construction intact -- the sorted curve of
    # c(rep(3, 12), 4, 4, 5, 6, 7, 8, 9, 12) still rises and still bends.
    "R-SUPPORT",
    "R-SUPPORT",
    "R-SCALE",
    "R-SCALE",
    "R-SUPPORT",
    "R-CALIB",
    "R-SUPPORT",
    "R-SUPPORT",
    "R-SUPPORT",
    # gesd, NOT R-SCALE: that rule tests the MAD, and GESD studentises by the standard
    # deviation. A score with more than half its mass tied has a zero MAD and a perfectly
    # good sd -- bfi_careless longstring is exactly that, and gesd resolves on it.
    "R-SUPPORT",
    "R-SUPPORT",
    "R-SUPPORT",
    # locfdr rescales by the MAD before the null is estimated, so it carries R-SCALE too.
    "R-SUPPORT;R-SCALE",
    "",
    ""
  ),
  # `insufficient_support_resolution` appears on every R-SUPPORT row because that rule is
  # enforced where an index meets a selector (spec_cutoff), over a cutoff the selector had
  # already resolved -- so it is an abstention the selector can be seen to make without
  # appearing anywhere in its own kernel. The other two enforced rules need no entry:
  # R-SCALE's `zero_scale` is already each carrier's own guard, and R-CALIB resolves a
  # cutoff rather than abstaining.
  abstains = c(
    "too_few_scores;constant_scores",
    "",
    "",
    # The first four are the owning index's generator failing (it names them itself);
    # `no_null` is the selector's own -- a null it was handed with no finite score in it.
    "too_few_items;too_few_complete;too_few_varying;degenerate_null;no_null",
    paste0("too_few_scores;constant_scores;too_few_grid_points;",
           "insufficient_support_resolution"),
    paste0("too_few_scores;constant_scores;too_few_grid_points;no_knee;",
           "insufficient_support_resolution"),
    "too_few_scores;zero_scale",
    "too_few_scores;constant_scores;zero_scale;engine_unavailable",
    paste0("too_few_scores;constant_scores;constant_subsample;not_converged;",
           "no_crossover;insufficient_support_resolution"),
    "no_calibration",
    paste0("too_few_scores;constant_scores;too_few_grid_points;no_tail;",
           "insufficient_support_resolution"),
    "too_few_scores;constant_scores;non_finite_variance;insufficient_support_resolution",
    paste0("too_few_scores;constant_scores;too_few_grid_points;no_gap;tied_gap;",
           "insufficient_support_resolution"),
    "too_few_scores;constant_scores;no_outlier;insufficient_support_resolution",
    paste0("too_few_scores;constant_scores;too_few_exceedances;",
           "share_above_threshold;fit_failed;engine_unavailable;",
           "insufficient_support_resolution"),
    paste0("too_few_scores;constant_scores;too_few_grid_points;",
           "non_finite_variance;no_changepoint;engine_unavailable;",
           "insufficient_support_resolution"),
    paste0("too_few_scores;constant_scores;zero_scale;fit_failed;",
           "no_separation;engine_unavailable;insufficient_support_resolution"),
    "no_finite_values;nonpositive_median",
    ""
  ),
  provenance = c(
    "percentile",
    "fixed_fraction",
    "chisq",
    "mc_null",
    "chord",
    "kneedle",
    "mad",
    "adjbox",
    "mixture",
    "conformal",
    "triangle",
    "otsu",
    "max_gap",
    "gesd",
    "gpd",
    "pelt",
    "locfdr",
    "median_relative",
    "literal"
  ),
  # Whether cier_cutoff() will build a spec for it. `fixed` and `literal` are already
  # spelled by a wrapper argument (`frac` / `cutoff = <number>`), so a spec form would
  # be a second spelling of one knob; they stay here because the registry describes
  # every resolution path and resolve_cutoff() dispatches through it.
  user_selectable = c(
    TRUE,
    FALSE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    FALSE
  ),
  stringsAsFactors = FALSE
)

# The resolver behind each selector, keyed by method: one function of the argument
# bundle resolve_cutoff_record() assembles, returning a scalar cutoff (NA_real_ on
# abstention) -- or, for a selector that walks a sorted curve, the record form
# list(cutoff, grid, n_grid) carrying the grid it realised. as_cutoff_record() normalises
# the two, so only a curve selector pays for the extra shape. NULL where the selector is
# not resolvable from a value vector -- mc_null cuts against a null the INDEX simulates, so
# it resolves at that index's bridge (resolve_mc_null_cutoff, handed the scored null)
# rather than from the score vector.
.cier_cutoff_resolvers <- list(
  percentile      = function(a) {
    resolve_percentile_cutoff(a$values, a$direction, a$share, a$call)
  },
  fixed           = function(a) resolve_fixed_cutoff(a$value, a$n_items),
  chisq           = function(a) as.numeric(stats::qchisq(1 - a$alpha, df = a$df)),
  mc_null         = NULL,
  chord           = function(a) {
    resolve_chord_cutoff(a$values, a$grid, a$n_grid, a$tie, call = a$call)
  },
  kneedle         = function(a) {
    resolve_kneedle_cutoff(a$values, S = a$params$S, spar = a$params$spar,
                           curve = a$params$curve, grid = a$grid, n_grid = a$n_grid,
                           tie = a$tie, call = a$call)
  },
  mad             = function(a) {
    resolve_mad_cutoff(a$values, a$direction, z = a$params$z, call = a$call)
  },
  adjbox          = function(a) {
    resolve_adjbox_cutoff(a$values, a$direction, k = a$params$k, call = a$call)
  },
  mixture         = function(a) {
    resolve_mixture_cutoff(a$values, a$direction, pi_low = a$params$pi_low,
                           max_iter = a$params$max_iter, rel_tol = a$params$rel_tol,
                           seed = a$params$seed, max_n = a$params$max_n,
                           tie = a$tie, call = a$call)
  },
  conformal       = function(a) {
    resolve_conformal_cutoff(a$values, a$direction, alpha = a$alpha,
                             calib = a$params$calib, call = a$call)
  },
  triangle        = function(a) {
    resolve_triangle_cutoff(a$values, a$direction, nbins = a$params$nbins,
                            grid = a$grid, n_grid = a$n_grid, tie = a$tie,
                            call = a$call)
  },
  otsu            = function(a) {
    resolve_otsu_cutoff(a$values, a$direction, tie = a$tie, call = a$call)
  },
  max_gap         = function(a) {
    resolve_max_gap_cutoff(a$values, a$direction, region = a$params$region,
                           grid = a$grid, n_grid = a$n_grid, tie = a$tie,
                           call = a$call)
  },
  gesd            = function(a) {
    resolve_gesd_cutoff(a$values, a$direction, alpha = a$alpha,
                        max_out = a$params$max_out, tie = a$tie, call = a$call)
  },
  gpd             = function(a) {
    resolve_gpd_cutoff(a$values, a$direction, share = a$share,
                       u_prob = a$params$u_prob, tie = a$tie, call = a$call)
  },
  pelt            = function(a) {
    resolve_pelt_cutoff(a$values, a$direction, penalty = a$params$penalty,
                        minseglen = a$params$minseglen, grid = a$grid,
                        n_grid = a$n_grid, tie = a$tie, call = a$call)
  },
  locfdr          = function(a) {
    resolve_locfdr_cutoff(a$values, a$direction, alpha = a$alpha,
                          min_n = a$params$min_n, tie = a$tie, call = a$call)
  },
  median_relative = function(a) resolve_median_cutoff(a$values, a$frac, call = a$call),
  literal         = function(a) as.numeric(a$value)
)

cier_cutoff_specs <- function() {
  validate_cier_cutoff_specs(.cier_cutoff_specs)
  .cier_cutoff_specs
}

validate_cier_cutoff_specs <- function(x) {
  validate_cier_cutoff_spec_schema(x)
  validate_cier_cutoff_spec_values(x)
  invisible(x)
}

validate_cier_cutoff_spec_schema <- function(x) {
  required <- c("method", "default_rate", "rate_arg", "params", "required", "input",
                "direction", "forced_tie", "supports_grid", "min_grid", "seeded",
                "gateable", "gate_forbidden", "engine", "eligibility", "abstains",
                "provenance", "user_selectable")
  if (!identical(names(x), required)) {
    cier_abort(
      "cier_error_state",
      "{.cls cier_cutoff_specs} columns do not match the internal schema."
    )
  }
  if (anyNA(x$method) || any(!nzchar(x$method)) || anyDuplicated(x$method) > 0L) {
    cier_abort("cier_error_state", "Selector ids must be unique and non-missing.")
  }
  # The registry IS the cutoff-method vocabulary, and every selector needs a resolver
  # entry: a selector with no entry is unreachable, an entry with no selector is dead.
  if (!identical(x$method, cier_cutoff_methods()) ||
        !identical(names(.cier_cutoff_resolvers), x$method)) {
    cier_abort(
      "cier_error_state",
      "Selector ids, {.fn cier_cutoff_methods} and the resolver table disagree."
    )
  }
  invisible(x)
}

validate_cier_cutoff_spec_values <- function(x) {
  if (anyNA(x$input) || length(setdiff(x$input, cier_cutoff_inputs())) > 0L) {
    cier_abort("cier_error_state", "Unknown selector input kind.")
  }
  # Only a value-resolvable selector may carry a resolver: the rest need data
  # resolve_cutoff() never sees, so a resolver there would run on the wrong inputs.
  has_resolver <- !vapply(.cier_cutoff_resolvers, is.null, logical(1L))
  if (!identical(unname(has_resolver), x$input != "calibration")) {
    cier_abort("cier_error_state",
               "Selector resolvers do not match the declared input kinds.")
  }
  rate_ok <- is.na(x$rate_arg) | x$rate_arg %in% cier_cutoff_rate_args()
  if (!all(rate_ok)) {
    cier_abort("cier_error_state", "Unknown selector rate argument.")
  }
  # A hyperparameter named after a level would be dropped on the way to the resolver:
  # cutoff_spec_params() strips the rate arguments, so the selector would silently run
  # on its default.
  if (length(intersect(split_registry_field(x$params),
                       cier_cutoff_rate_args())) > 0L) {
    cier_abort("cier_error_state",
               "A selector hyperparameter must not be named after a level.")
  }
  # A required hyperparameter the selector does not accept could never be supplied, so
  # the spec would be unbuildable rather than merely strict. Only the rows declaring one
  # are walked -- the column is empty for every selector but conformal.
  for (i in which(nzchar(x$required))) {
    if (length(setdiff(split_registry_field(x$required[[i]]),
                       split_registry_field(x$params[[i]]))) > 0L) {
      cier_abort("cier_error_state",
                 "A required selector hyperparameter must be one the selector accepts.")
    }
  }
  if (any(!is.na(x$forced_tie) & !x$forced_tie %in% cier_flag_ties())) {
    cier_abort("cier_error_state", "Unknown selector tie rule.")
  }
  # A default level needs an argument name to be set through. The converse does not
  # hold: `fixed` carries a level whose default is the index's, not the selector's.
  if (any(!is.na(x$default_rate) & is.na(x$rate_arg))) {
    cier_abort("cier_error_state",
               "A selector default level needs a rate argument to carry it.")
  }
  if (any(!is.na(x$direction) &
            !x$direction %in% cier_flag_directions())) {
    cier_abort("cier_error_state", "Unknown selector flag direction.")
  }
  if (length(setdiff(x$provenance, cier_index_cutoff_provenance())) > 0L) {
    cier_abort("cier_error_state",
               "Selector provenance labels are not in the display vocabulary.")
  }
  if (length(setdiff(split_registry_field(x$abstains),
                     cier_cutoff_statuses())) > 0L) {
    cier_abort("cier_error_state", "Unknown selector abstention status.")
  }
  validate_cier_cutoff_spec_eligibility(x)
  # A selector's engine and its `engine_unavailable` abstention are one fact stated twice:
  # an engine without the abstention would error where it should decline, the abstention
  # without an engine could never fire.
  wants_engine <- vapply(strsplit(x$abstains, ";", fixed = TRUE),
                         function(s) "engine_unavailable" %in% s, logical(1L))
  if (!identical(!is.na(x$engine), wants_engine)) {
    cier_abort(
      "cier_error_state",
      "A selector declares an engine exactly when it can abstain for want of one."
    )
  }
  validate_cier_cutoff_spec_flags(x)
  invisible(x)
}

# The structural rules a selector declares, and the one invariant that keeps the
# eligibility module and the abstention vocabulary from drifting apart: a rule's status is
# declared in `abstains` EXACTLY when that status is one a selector can abstain with. That
# is what stops a later session giving R-CALIB an abstention it does not have (conformal
# resolves +/-Inf, so `alpha_unattainable` is not in cier_cutoff_statuses()) or letting an
# R-SUPPORT selector abstain with a status it never declared.
validate_cier_cutoff_spec_eligibility <- function(x) {
  rules <- split_registry_field(x$eligibility)
  if (length(setdiff(rules, cier_eligibility_rules())) > 0L) {
    cier_abort("cier_error_state", "Unknown selector eligibility rule.")
  }
  for (i in seq_len(nrow(x))) {
    statuses <- .cier_eligibility_status[split_registry_field(x$eligibility[[i]])]
    wanted <- unname(statuses[statuses %in% cier_cutoff_statuses()])
    if (length(setdiff(wanted, split_registry_field(x$abstains[[i]]))) > 0L) {
      cier_abort(
        "cier_error_state",
        "A selector declares the abstention status of every eligibility rule it \\
         carries that can abstain."
      )
    }
  }
  invisible(x)
}

# The boolean columns and the grid-point floor that hangs off one of them.
validate_cier_cutoff_spec_flags <- function(x) {
  flags <- c("supports_grid", "seeded", "gateable", "gate_forbidden",
             "user_selectable")
  for (f in flags) {
    if (anyNA(x[[f]]) || !is.logical(x[[f]])) {
      cier_abort("cier_error_state", "Selector flags must be non-missing logicals.")
    }
  }
  # "A gate exists for this selector" and "gating it is barred by the method" cannot both
  # be true: the pair is what keeps "the gates do not apply here" apart from "never".
  if (any(x$gateable & x$gate_forbidden)) {
    cier_abort("cier_error_state",
               "A selector barred from gating cannot also declare a gate.")
  }
  # The gates read the score vector and re-cut subsamples of it, so a selector is gateable
  # exactly when a user can name it and it resolves from that vector -- unless the method
  # bars gating outright.
  gateable <- x$user_selectable & resolvable_from_values(x$input) & !x$gate_forbidden
  if (!identical(x$gateable, gateable)) {
    cier_abort(
      "cier_error_state",
      "A selector is gateable exactly when a user can name it, it cuts from the score \\
       vector alone, and its method does not bar gating."
    )
  }
  # Exactly the curve selectors declare a point floor: one without it would validate
  # `n_grid` against nothing, one with it but no curve would advertise a floor it never
  # applies. Three is the hard minimum -- fewer cannot bend at all.
  if (!identical(!is.na(x$min_grid), x$supports_grid) ||
        any(x$min_grid[x$supports_grid] < 3L)) {
    cier_abort("cier_error_state",
               "Only a curve selector carries a grid-point floor, and it is >= 3.")
  }
  invisible(x)
}

# Split a semicolon-joined registry field into its elements, dropping the empty entries
# an unset field leaves behind.
split_registry_field <- function(x) {
  out <- unlist(strsplit(x, ";", fixed = TRUE), use.names = FALSE)
  out[nzchar(out)]
}

# One selector's registry row, or a typed input error naming the known selectors.
# `user_only = TRUE` restricts the lookup to what cier_cutoff() will build a spec for.
cier_cutoff_spec_row <- function(method, user_only = FALSE,
                                 call = rlang::caller_env()) {
  check_string(method, "method", call = call)
  specs <- cier_cutoff_specs()
  known <- if (user_only) specs$method[specs$user_selectable] else specs$method
  if (is.na(match(method, known))) {
    msg <- if (user_only && method %in% specs$method) {
      c("{.val {method}} is not a cutoff method a spec sets.",
        "i" = "It is already spelled by an argument: pass a literal threshold as \\
               {.code cutoff = <number>}, or a fraction of the item count as \\
               {.arg frac}.")
    } else {
      c("Unknown cutoff method {.val {method}}.",
        "i" = "Available cutoff methods: {.val {known}}.")
    }
    cier_abort("cier_error_input", msg,
               data = list(arg = "method", observed = method), call = call)
  }
  specs[match(method, specs$method), , drop = FALSE]
}

# The extra hyperparameter names a selector accepts beyond its own rate argument.
cier_cutoff_params <- function(row) {
  split_registry_field(row$params)
}

# The subset of those a spec cannot be built without.
cier_cutoff_required_params <- function(row) {
  split_registry_field(row$required)
}

# The index-bound selectors one index can resolve: its own default, plus any it exposes
# as an alternative. Only Ht has one beyond its default (`mc_null` via `method =`), so
# the extras are a short keyed list rather than a method-spec column.
.cier_extra_cutoff_methods <- list(cier_ht = "mc_null")

cier_method_cutoff_methods <- function(method) {
  row <- cier_method_spec(method)
  unique(c(row$default_cutoff_method, .cier_extra_cutoff_methods[[method]]))
}
