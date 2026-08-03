# Controlled vocabularies for cier internals. Each accessor returns a fresh
# character vector; element [1] is the documented default where one exists.

# Cutoff resolution strategies -- the selector ids of cier_cutoff_specs(), in registry
# order. The registry validates this list against itself, so the two cannot drift.
cier_cutoff_methods <- function() {
  c("percentile", "fixed", "chisq", "mc_null", "chord", "kneedle", "mad", "adjbox",
    "mixture", "conformal", "triangle", "otsu", "max_gap", "gesd", "gpd", "pelt",
    "locfdr", "median_relative", "literal")
}

# What a selector's resolver needs. "values" reads the score vector alone, so it can cut
# any index; "values_calib" reads the score vector plus a reference sample the USER
# supplies on the spec (conformal), so it too can cut any index but only one at a time --
# calibration scores live on one index's scale; "index" needs something only the owning
# index has (a df, an item count); "calibration" needs a reference sample the index
# GENERATES (the Monte-Carlo null it simulates from your data, resolved at its bridge
# rather than from a value alone); "none" needs no data.
cier_cutoff_inputs <- function() {
  c("values", "values_calib", "index", "calibration", "none")
}

# The argument names a selector's level can arrive under, and what each one means.
# They are not interchangeable: "share" is a review budget (cut this share of the
# sample) controlling no error rate, "alpha" a calibrated level read off a reference
# distribution, "frac" a multiplier on a sample statistic (the item count, the median).
cier_cutoff_rate_args <- function() {
  c("share", "alpha", "frac")
}

# Why a selector returned no cutoff. Every one of these forces `flagged = NA` -- nobody
# was evaluated -- and is recorded in cier_screen()'s $unresolved. Most are properties of
# the scores; `engine_unavailable` is the one property of the installation, raised when a
# selector's Suggests engine is absent (never an error -- an uninstalled package is a
# reason not to evaluate anyone, not a reason to stop).
#
# Conformal's `alpha_unattainable` is deliberately NOT here: it resolves a cutoff of
# +/-Inf, which flags nobody but evaluates everybody. Listing it would make the one
# non-abstaining "flags nobody" outcome indistinguishable from the abstentions.
cier_cutoff_statuses <- function() {
  c("too_few_scores", "constant_scores", "too_few_grid_points", "no_knee",
    "zero_scale", "no_finite_values", "nonpositive_median", "too_few_items",
    "too_few_complete", "too_few_varying", "degenerate_null", "no_null",
    "engine_unavailable", "constant_subsample", "not_converged", "no_crossover",
    "no_calibration", "no_tail", "non_finite_variance", "no_gap", "tied_gap",
    "no_outlier", "too_few_exceedances", "share_above_threshold", "fit_failed",
    "no_changepoint", "no_separation")
}

# The penalties the PELT segmentation may be run under -- the information criteria that
# need no penalty VALUE from the caller, so cier never has to invent one. "SIC" and "BIC"
# are two names for the same 2 log(n) penalty. Element [1] is the default: MBIC
# (Zhang & Siegmund 2007) over-segments least on a long sorted curve.
cier_cutoff_penalties <- function() {
  c("MBIC", "SIC", "BIC", "AIC", "Hannan-Quinn")
}

# The shape a knee detector reads a sorted score curve as. On an always-ascending sorted
# vector the two are which END the knee is sought at: the convex reading reflects the
# curve through the centre of the unit square and lands the knee near the top (measured
# across 400 samples: the 93rd percentile of the sorted scores on average), the concave
# reading is the paper's own orientation and lands it near the bottom (the 33rd).
# Element [1] is the default -- the right-skewed C/IER shape, careless tail on top.
cier_cutoff_curves <- function() {
  c("convex", "concave")
}

# The evaluation grid a selector that walks a sorted score curve walks it on: "all" every
# finite score, "unique" the distinct scores, "thin" `n_grid` evenly spaced ranks. They
# are three different curves, not three speeds -- the same rule on the same data lands in
# a different place on each (see ?cier_cutoff), so the realised grid is recorded on every
# cier_index a curve selector produces. Element [1] is the default.
cier_cutoff_grids <- function() {
  c("all", "unique", "thin")
}

# Points `grid = "thin"` thins to by default -- roughly a plotting grid, the resolution a
# researcher reading the curve off a figure would be working at.
cier_cutoff_grid_points <- function() {
  2000L
}

# Which tail of a statistic flags carelessness.
cier_flag_directions <- function() {
  c("upper", "lower")
}

# How a respondent sitting exactly ON the cutoff is treated: "inclusive" flags them
# (>= / <=), "strict" does not (> / <). A tie mass at the cut makes the two differ by
# a lot, so the comparator that produced the flags is recorded on every cier_index.
cier_flag_ties <- function() {
  c("inclusive", "strict")
}

# Cutoff provenance recorded on each cier_index: how the cutoff in hand was cut, in the
# vocabulary print / summary render. One label per selector (cier_cutoff_specs()
# validates that), except "fixed", which splits by what its level meant -- a fraction of
# the item count or a literal count. `NA` = no provenance (score-only mode).
cier_index_cutoff_provenance <- function() {
  c("percentile", "fixed_fraction", "fixed_count", "chisq", "mc_null",
    "median_relative", "chord", "kneedle", "mad", "adjbox", "mixture", "conformal",
    "triangle", "otsu", "max_gap", "gesd", "gpd", "pelt", "locfdr", "literal")
}

# How cier_screen() turns a respondent's votes into a verdict. "any" flags at one vote;
# "k_of_eligible" flags at `k` of the votes that could evaluate that respondent, and
# refuses to call a respondent with fewer than `k` eligible votes cleared.
cier_screen_rules <- function() {
  c("any", "k_of_eligible")
}

# The per-respondent verdict a rule reaches. "partial_evidence" is not a middle verdict
# between flagged and cleared -- it says the rule could not be applied at all.
cier_evidence_statuses <- function() {
  c("flagged", "cleared", "partial_evidence")
}

# The respondent x index cell status: a cier_screen `flags` cell with its name, splitting
# the three ways a flag can be NA (this respondent has no score; the index resolved no
# cutoff; no cutoff was asked for). Anything but "flagged" / "cleared" means the index did
# not evaluate that respondent.
cier_index_statuses <- function() {
  c("flagged", "cleared", "abstained", "unresolved", "not_requested")
}

# Latent trait distributions cier_simulate draws from.
sim_trait_distributions <- function() {
  c("normal", "skew_normal", "t", "bimodal")
}
