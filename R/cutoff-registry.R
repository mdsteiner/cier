# Internal (not a public registry): one row per cutoff selector -- the rules that turn a
# score vector into one threshold. `cier_method_specs()` says what each INDEX does;
# this says what each SELECTOR does, and the two are joined by `default_cutoff_method`.
#
# `family` is WHAT THE RULE PROMISES, and it is the first thing to compare two selectors
# on -- ahead of accuracy, because a rule that cannot decide that nobody is careless is
# answering a different question from one that can. cutoff_promises() composes the
# family's promise with the selector's own level clause into the sentence a resolved
# cutoff carries, so a user reads the promise beside the number rather than in a help page
# they may never open.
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
# reads the SHAPE of the score distribution in the value domain (a curve's bend, a spacing
# in the tail, an extreme far enough out to be studentised as one), R-SCALE when it is
# built in a robust scale, R-CALIB when it reads an order statistic of a calibration
# sample. The rank-domain rules carry none: a percentile and a conformal quantile are
# defined on any support, which is exactly why conformal survives on an integer-valued
# index where the shape selectors do not.
# Adding or removing an R-SUPPORT carrier changes prose that counts them -- cier_prepare()'s
# Details says "the three shape rules" -- so that sentence moves in the same edit. No test
# pins the count; the eligibility tests assert membership, which a fourth carrier passes.
#
# `min_distinct` states R-SUPPORT's distinct-value floor AS AN ADMISSIBILITY CLAUSE the
# selector declares, rather than leaving it inside the rule's predicate. It matters because
# the clause decides whether a shape rule EXISTS as a cell at all, and on a MAXIMUM
# statistic (max LongString) how many distinct values a sample shows is a function of n --
# so a family that vanishes on a small programme and appears on a large one has done so for
# a reason about programme size, not about the index. A decline rate for those selectors is
# therefore only readable with the n it was measured at.
#
# `two_sided` is whether the selector has a DEFINED two-sided form, and it is the
# admissibility a two-sided index (cier_index_tails()) reads. Family 1 has none
# deliberately: a published cut-off is a one-sided number and there is no principled way to
# invent its mirror, so a conventional threshold is evaluated one-sided and its blindness to
# the other tail is a property of current practice rather than something cier repairs.
# `chord` and `kneedle` have none because they are registered for one tail already -- both
# read the bend in the direction the sorted curve rises, and the mirrored construction is a
# different rule with no source behind it -- so family 4's two-sided form is the gap rule.
# `conformal` has none because splitting alpha across two tails makes the realised level a
# union bound rather than the level it states, which is the one thing that selector is for.
#
# `abstains` is the selector's OWN abstention vocabulary -- the `status` its resolver
# reports when it returns no cutoff. Every row ends with `no_finite_values`, because that
# veto is applied to every resolved cutoff in one place (spec_resolve), so any selector can
# be seen to make it. It matters most to the rules that read no scores -- a published
# threshold on an all-`NA` column resolves happily and would otherwise report a burden of
# zero, which reads as "cleared everybody" rather than "assessed nobody".
#
# `threshold_outside_attainable_range` ends only the rows that can REACH it. The range veto
# is applied in the same one place, but it abstains only for a threshold imported from
# outside the sample; a fence built from these scores keeps its cut and is marked instead
# (R/attainable-range.R). Listing the abstention on a row that resolves would advertise a
# decline the selector cannot make, which is the same wrong answer as omitting one it can.

# Spelled once because the rows that can reach it all carry it; see the header.
.cier_range_status <- "threshold_outside_attainable_range"

# Every row carries this: the evaluated-nobody veto is applied to every resolved cutoff
# in one place (spec_resolve), so any selector can be seen to make that abstention.
.cier_unscored_status <- "no_finite_values"

# The other half of the range veto, and NO row carries it: a fence beyond the attainable
# range keeps its cut, so this is a resolved status rather than an abstention and belongs to
# no selector's vocabulary. Spelled once beside its siblings all the same -- the resolver
# stamps it, the record validates it and print() renders it, and a literal in three places
# is three places to drift.
.cier_fence_status <- "fence_beyond_support"

# The two an IMPORTED-threshold row ends with, joined once. A sample-referenced row ends
# with `.cier_unscored_status` alone.
.cier_imported_statuses <- paste0(.cier_range_status, ";", .cier_unscored_status)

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
    "conformal",
    "max_gap",
    "literal"
  ),
  # chisq is CONVENTIONAL, not calibrated, and that is a registration rather than a
  # nicety: with the centroid and covariance estimated from the same sample the exact null
  # is a scaled Beta, so p < .001 is a published number applied verbatim (which is what
  # practice does) and its nominal level is not an error rate anyone controls.
  family = c(
    "review_budget",
    "conventional",
    "conventional",
    "calibrated",
    "shape_gap",
    "shape_gap",
    "robust_tail",
    "robust_tail",
    "calibrated",
    "shape_gap",
    "conventional"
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
    0.05,
    NA_real_,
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
    "alpha",
    NA_character_,
    NA_character_
  ),
  # Extra hyperparameters beyond the level, semicolon-joined -- the names cier_cutoff()
  # accepts through `...` and check_cutoff_params() then validates. `mad`'s `z` and
  # `adjbox`'s `k` are here rather than in `rate_arg` because a robust fence's width is
  # neither a review budget nor a calibrated level, and `max_gap`'s `region` says which
  # part of the sorted scores is searched rather than how much of it is cut. A knob that
  # IS a budget or a level belongs under `rate_arg`, beside the meaning it carries.
  params = c(
    "",
    "unit",
    "",
    "",
    "",
    "S;spar;curve",
    "z",
    "k",
    "calib",
    "region",
    "value;unit"
  ),
  # Hyperparameters with no default, so a spec cannot be built without them. Two have one,
  # and both are DATA rather than knobs: conformal's `calib` is the reference sample its
  # cutoff is an order statistic of, and `literal`'s `value` is the published threshold
  # itself -- neither has a default that would not be cier inventing a number. Must be a
  # subset of `params`.
  required = c(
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
    "value"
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
    "values_calib",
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
    NA_character_
  ),
  # Whether the selector has a defined two-sided form (see the header). Only a selector
  # already defined for either tail can have one.
  two_sided = c(
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    TRUE,
    FALSE,
    TRUE,
    FALSE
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
    "strict",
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
    TRUE,
    FALSE
  ),
  # Fewest grid points the selector can read a curve off, and so the floor `n_grid` is
  # validated against. Three for chord -- with two the chord IS the curve; four for
  # kneedle, whose smoothing spline needs four distinct x, and for max_gap, which needs a
  # spacing to stand out from its neighbours. Without it per selector, a spec could ask
  # for a grid smaller than its own selector can use, which is a knob that can only ever
  # abstain. NA where no curve is walked.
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
    4L,
    NA_integer_
  ),
  # Whether the selector can draw random numbers. Only the Monte-Carlo null does, and it
  # draws from the owning index's stream; the column stays because it is what print()
  # reads to decide whether to announce a draw at all.
  seeded = c(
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
    FALSE
  ),
  # Suggests package the selector needs, or NA when it is pure base R. A selector with an
  # engine abstains `engine_unavailable` when it is missing rather than erroring, and its
  # degenerate-data abstentions run first -- so an installation without the engine still
  # resolves everything that never needed it.
  #
  # `robustbase` is the only one left, and adjbox's medcouple is the ONLY reason it is a
  # dependency at all: no other selector reaches for it, and no index does either. Drop
  # adjbox and robustbase goes with it.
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
    "R-CALIB",
    "R-SUPPORT",
    ""
  ),
  # R-SUPPORT's distinct-value floor, declared by the selector that needs it (see the
  # header). NA for a selector with no such clause.
  min_distinct = c(
    NA_integer_,
    NA_integer_,
    NA_integer_,
    NA_integer_,
    20L,
    20L,
    NA_integer_,
    NA_integer_,
    NA_integer_,
    20L,
    NA_integer_
  ),
  # `insufficient_support_resolution` appears on every R-SUPPORT row because that rule is
  # enforced where a cut is resolved (spec_resolve), over a cutoff the selector had
  # already resolved -- so it is an abstention the selector can be seen to make without
  # appearing anywhere in its own kernel. The other two enforced rules need no entry:
  # R-SCALE's `zero_scale` is already each carrier's own guard, and R-CALIB resolves a
  # cutoff rather than abstaining.
  abstains = c(
    paste0("too_few_scores;constant_scores;", .cier_unscored_status),
    .cier_imported_statuses,
    .cier_imported_statuses,
    # The first four are the owning index's generator failing (it names them itself);
    # `no_null` is the selector's own -- a null it was handed with no finite score in it.
    paste0("too_few_items;too_few_complete;too_few_varying;degenerate_null;no_null;",
           .cier_imported_statuses),
    paste0("too_few_scores;constant_scores;too_few_grid_points;",
           "insufficient_support_resolution;", .cier_unscored_status),
    paste0("too_few_scores;constant_scores;too_few_grid_points;no_knee;",
           "insufficient_support_resolution;", .cier_unscored_status),
    paste0("too_few_scores;zero_scale;", .cier_unscored_status),
    paste0("too_few_scores;constant_scores;zero_scale;engine_unavailable;engine_failed;",
           .cier_unscored_status),
    paste0("no_calibration;", .cier_imported_statuses),
    paste0("too_few_scores;constant_scores;too_few_grid_points;no_gap;tied_gap;",
           "insufficient_support_resolution;", .cier_unscored_status),
    .cier_imported_statuses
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
    "conformal",
    "max_gap",
    "literal"
  ),
  # Whether cier_cutoff() will build a spec for it. All of them: family 1 is current
  # practice and therefore the thing to beat, so a package that cannot cut with a published
  # number cannot compare itself against one. `fixed` takes its level as a fraction of the
  # scoring unit's item count and `literal` as the threshold itself.
  user_selectable = c(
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
    TRUE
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
  conformal       = function(a) {
    resolve_conformal_cutoff(a$values, a$direction, alpha = a$alpha,
                             calib = a$params$calib, call = a$call)
  },
  max_gap         = function(a) {
    resolve_max_gap_cutoff(a$values, a$direction, region = a$params$region,
                           grid = a$grid, n_grid = a$n_grid, tie = a$tie,
                           call = a$call)
  },
  literal         = function(a) as.numeric(a$value)
)

# ---- what each rule promises -------------------------------------------------
#
# Three clauses, composed rather than written out eleven times: the FAMILY's promise (what
# claim the rule entitles you to make, and what it assumes), the LEVEL's meaning (a review
# budget, a calibrated level or a multiplier -- three different quantities that must never
# be read as one another), and, for two selectors, a CONDITION without which the promise
# is not the promise.

.cier_cutoff_family_promises <- c(
  conventional = "the published number, verbatim, so your burden is comparable with the
                  studies that used it -- assuming the number transfers to your
                  questionnaire.",
  review_budget = "your workload, and nothing else. It cuts this share of the sample
                   whatever its quality, so it can never flag nobody and says nothing
                   about who is careless.",
  robust_tail = "unusual relative to the bulk of this sample, assuming that bulk is
                 careful and roughly unimodal. On a clean sample it often flags nobody.",
  shape_gap = "a visible break between two groups, assuming there is one to find.",
  calibrated = "a stated error rate under a named null -- which is your error rate only
                if that null is the right one."
)

.cier_cutoff_level_promises <- c(
  share = "Its level is a REVIEW BUDGET (`share`) and controls no error rate.",
  alpha = "Its level is a CALIBRATED LEVEL (`alpha`) read off a reference distribution,
           so the share of your sample flagged is free to differ from it.",
  # `fixed` is the only selector that takes one, and it multiplies the scoring unit's ITEM
  # COUNT -- a fact about the instrument, not about the sample. Calling it a sample
  # statistic would say the threshold moves with who answered, which is the one thing a
  # conventional cut-off does not do.
  frac = "Its level is a MULTIPLIER (`frac`) on the item count of the block being scored,
          so it moves with the instrument and not with the sample."
)

# A selector whose level does not mean what its argument name means elsewhere. Only
# chisq: `alpha` is arithmetically a chi-square tail probability, so no other name would
# be truthful either, and the clause has to say so where the level is read.
.cier_cutoff_level_overrides <- list(
  chisq = "Its level is a chi-square tail probability (`alpha`), applied verbatim because
           that is what practice does -- but with the centroid and covariance estimated
           from the same sample the exact null is a scaled Beta, so the number is a
           convention and NOT a calibrated level.",
  # Without this it falls through to the no-level clause, which says the cut came from the
  # shape of the scores -- the opposite of what a threshold the caller typed in is.
  literal = "It takes no level: the cutoff is the number you supplied, in the score's own
             units, and nothing about your sample moved it."
)

# A condition without which the promise is not the promise. Only conformal, and it has TWO
# -- cier can check neither, which is exactly why they travel beside the promise rather
# than in a help page.
#
# The first is the finite-sample rank correction's: it assumes exchangeable ROWS, so
# repeated administrations by one person do not perturb the estimate the way they would for
# a percentile, they void the guarantee. cier holds no respondent id.
#
# The second is larger and is the one a reader gets backwards. The calibration sample is
# whatever the analyst hands over, and in the screening problem it is normally drawn from
# the same contaminated data being screened -- so the level holds against the CONTAMINATED
# MIXTURE, not against the careful distribution the word "false positive" suggests. The
# direction is measured and is conservative rather than liberal (the realised rate among
# genuinely careful respondents falls below the nominal one as contamination rises), but it
# is no longer the number that was set, and cier has no provenance for the calibration
# sample and cannot tell.
.cier_cutoff_promise_conditions <- list(
  conformal = "The guarantee holds for a respondent EXCHANGEABLE with the calibration
               sample, which repeated administrations by one person break. And it holds
               against whatever that sample IS: calibrate on data drawn from the
               contaminated set being screened and the level is against the contaminated
               mixture, not against careful respondents. cier holds no respondent id and no
               provenance for the calibration sample, so it can check neither for you."
)

# One sentence per selector: family promise, level clause, condition. Squashed to single
# spaces so the source can wrap and the string stays one line to render.
cutoff_promises <- function(method) {
  row <- cier_cutoff_spec_row(method)
  level <- .cier_cutoff_level_overrides[[method]] %||%
    if (is.na(row$rate_arg)) {
      "It takes no level: the cut comes from the shape of the scores."
    } else {
      .cier_cutoff_level_promises[[row$rate_arg]]
    }
  text <- paste("Promises", .cier_cutoff_family_promises[[row$family]], level,
                .cier_cutoff_promise_conditions[[method]])
  trimws(gsub("[ \t\r\n]+", " ", text))
}

# Validated ONCE per session rather than once per access, as the method registry is: it is
# a package constant, so a second validation can only reach the same verdict, and cutting
# a battery with every admissible rule reads it several hundred times.
.cier_cutoff_specs_checked <- new.env(parent = emptyenv())

cier_cutoff_specs <- function() {
  if (!isTRUE(.cier_cutoff_specs_checked$ok)) {
    validate_cier_cutoff_specs(.cier_cutoff_specs)
    .cier_cutoff_specs_checked$ok <- TRUE
  }
  .cier_cutoff_specs
}

validate_cier_cutoff_specs <- function(x) {
  validate_cier_cutoff_spec_schema(x)
  validate_cier_cutoff_spec_values(x)
  invisible(x)
}

validate_cier_cutoff_spec_schema <- function(x) {
  required <- c("method", "family", "default_rate", "rate_arg", "params", "required",
                "input", "direction", "two_sided", "forced_tie", "supports_grid",
                "min_grid", "seeded", "engine", "eligibility", "min_distinct", "abstains",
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
  validate_cier_cutoff_spec_family(x)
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
  # A selector registered for ONE tail cannot have a two-sided form: the form is two cuts
  # of the same rule, and a rule defined for one end has no second cut to make.
  if (any(x$two_sided & !is.na(x$direction))) {
    cier_abort("cier_error_state",
               "A two-sided selector must be defined for either tail.")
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

# Every family must be a declared one and must have a promise sentence to compose, or a
# resolved cutoff would carry a blank where the claim it entitles you to make belongs.
validate_cier_cutoff_spec_family <- function(x) {
  known <- cier_cutoff_families()
  if (anyNA(x$family) || length(setdiff(x$family, known)) > 0L ||
        length(setdiff(known, names(.cier_cutoff_family_promises))) > 0L) {
    cier_abort("cier_error_state",
               "Unknown selector family, or a family with no promise.")
  }
  invisible(x)
}

# The structural rules a selector declares, and the one invariant that keeps the
# eligibility module and the abstention vocabulary from drifting apart: a rule's status is
# declared in `abstains` EXACTLY when that status is one a selector can abstain with. That
# is what stops a later edit giving R-CALIB an abstention it does not have (conformal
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
  flags <- c("two_sided", "supports_grid", "seeded", "user_selectable")
  for (f in flags) {
    if (anyNA(x[[f]]) || !is.logical(x[[f]])) {
      cier_abort("cier_error_state", "Selector flags must be non-missing logicals.")
    }
  }
  # Exactly the curve selectors declare a point floor: one without it would validate
  # `n_grid` against nothing, one with it but no curve would advertise a floor it never
  # applies. Three is the hard minimum -- fewer cannot bend at all.
  if (!identical(!is.na(x$min_grid), x$supports_grid) ||
        any(x$min_grid[x$supports_grid] < 3L)) {
    cier_abort("cier_error_state",
               "Only a curve selector carries a grid-point floor, and it is >= 3.")
  }
  # The distinct-value clause is R-SUPPORT's, so exactly the selectors carrying that rule
  # declare a floor -- one without the rule would advertise a clause nothing enforces, one
  # with the rule and no floor would leave the rule reading a number from nowhere.
  carries <- vapply(strsplit(x$eligibility, ";", fixed = TRUE),
                    function(s) "R-SUPPORT" %in% s, logical(1L))
  if (!identical(!is.na(x$min_distinct), carries)) {
    cier_abort("cier_error_state",
               "An R-SUPPORT selector declares a distinct-value floor, and only it.")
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
