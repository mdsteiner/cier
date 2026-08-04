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
#
# `gate_unavailable` is the gated path's own: a gate that could not be run leaves the
# COMPOUND rule (cut, then licence the cut) unresolvable, so the cutoff is NA. It belongs
# to no selector's `abstains` row -- every gateable selector can raise it, and the gate
# that failed is named in the payload.
cier_cutoff_statuses <- function() {
  c("too_few_scores", "constant_scores", "too_few_grid_points", "no_knee",
    "zero_scale", "no_finite_values", "nonpositive_median", "too_few_items",
    "too_few_complete", "too_few_varying", "degenerate_null", "no_null",
    "engine_unavailable", "constant_subsample", "not_converged", "no_crossover",
    "no_calibration", "no_tail", "non_finite_variance", "no_gap", "tied_gap",
    "no_outlier", "too_few_exceedances", "share_above_threshold", "fit_failed",
    "no_changepoint", "no_separation", "gate_unavailable",
    "insufficient_support_resolution")
}

# The four frozen structural rules that decide whether an (index x selector) cell is well
# defined at all (study plan §D4), in the order a cell's verdicts are reported. R/
# eligibility.R holds the predicates, what each rule means, and where each is enforced;
# the two registries say which rule binds which index and which selector.
cier_eligibility_rules <- function() {
  c("R-SUPPORT", "R-SCALE", "R-CALIB", "R-DIM")
}

# What an eligibility rule reports. "ok" is a rule that ran and was satisfied,
# "not_evaluated" one whose input was not supplied; the other four are the rules' failure
# statuses, one apiece. Two of them are shared with other layers on purpose -- `zero_scale`
# is the robust fences' own abstention and `alpha_unattainable` conformal's own
# flags-nobody outcome -- so an eligibility verdict and the cut it predicts name one
# condition once.
cier_eligibility_statuses <- function() {
  c("ok", "not_evaluated", "insufficient_support_resolution", "zero_scale",
    "alpha_unattainable", "singular_or_illconditioned")
}

# What a battery mixing response-category counts across items does to an index -- the
# `lattice` column of cier_method_specs(), reported per index by cier_audit(). A statement
# about the index's ARITHMETIC, not about how large the distortion is on your data:
#
#   "none"      the score does not change with a per-item change of range, or the index
#               never reads the response lattice at all.
#   "weighted"  the score pools raw response VALUES across items, so an item with more
#               options contributes larger deviations and carries more weight.
#   "alphabet"  the score reads responses as SYMBOLS from one pooled alphabet, so the same
#               code on a 5-point and a 9-point item is the same symbol -- different
#               positions on the two scales.
#   "refuses"   the index needs one category count across items and cannot be scored on a
#               mixed battery at all.
cier_lattice_exposures <- function() {
  c("none", "weighted", "alphabet", "refuses")
}

# Why cier_audit() reports an index as not computable on a design. "ok" is computable;
# the other three are the three kinds of obstacle, and they differ in what happens if you
# run the index anyway. "payload" is data the index needs that was not supplied --
# cier_screen() records exactly these as skips. "backend_limit" is otherwise-valid data a
# backend cannot score (Gnormed's single-Ncat contract), which the screen also skips, with
# the backend's own reason. "metadata" is an `items` frame that cannot serve the index: the
# screen does NOT skip it, because a malformed metadata frame is a mistake to correct
# rather than an index to leave out, so the index's own typed error surfaces.
cier_design_causes <- function() {
  c("ok", "payload", "backend_limit", "metadata")
}

# The gates a cier_gate() spec can run, in the order the gated path applies them. The
# first two are the SHAPE licence ("is a separable careless mode present at all?") and are
# combined by cier_gate_rules(); "min_tail" vetoes a flag set too small or too close to
# the bulk to act on; "stability" asks whether the cut reproduces under resampling. The
# first three are the default -- "stability" refits the selector B times and is opt-in.
cier_gate_stages <- function() {
  c("dip", "bic", "min_tail", "stability")
}

# The shape stages, which are the only ones a cier_gate_rules() rule combines.
cier_gate_shape_stages <- function() {
  c("dip", "bic")
}

# How the shape stages combine into one licence. "any" licenses a cut when either gate
# finds a separable mode, "all" only when both do. Element [1] is the default.
cier_gate_rules <- function() {
  c("any", "all")
}

# What a gate reports. "ok" is the only one carrying a verdict the gate computed from the
# data; the rest say why it could not. The three that leave `proceed = NA` -- the gate did
# not run -- are `engine_unavailable`, `skipped` and `not_requested`; every other status
# is a real FALSE verdict on the data in hand.
cier_gate_statuses <- function() {
  c("ok", "too_few_scores", "constant_scores", "constant_subsample", "no_separation",
    "no_two_component_fit", "no_candidate", "degenerate_scale", "no_cutoff",
    "no_flags", "degenerate_subsample", "engine_unavailable", "skipped",
    "not_requested")
}

# How the gated path ended: whether the selector's own cut stood, and if not, why the
# percentile fallback was cut instead. Recorded on every gated cier_index, because a
# fallback cut is otherwise indistinguishable from a plain percentile one.
cier_gate_outcomes <- function() {
  c("ok", "cut_flags_none", "no_separable_mode", "selector_abstained", "gate_veto",
    "unstable", "fallback_unresolved", "gate_unavailable")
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

# The review budgets cier_audit() reports resolvability for -- the sweep ?cier_screen
# already recommends in prose ("show the flag rate across share"), so the audit answers it
# before the sweep is run rather than after one arm of it abstains. A convention, not a
# constraint: any share at or above 1 / n resolves, which the design reports as `min_share`.
cier_review_budgets <- function() {
  c(0.01, 0.025, 0.05, 0.10)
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
