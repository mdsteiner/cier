# Controlled vocabularies for cier internals. Each accessor returns a fresh
# character vector; element [1] is the documented default where one exists.

# Cutoff resolution strategies -- the selector ids of cier_cutoff_specs(), in registry
# order. The registry validates this list against itself, so the two cannot drift.
cier_cutoff_methods <- function() {
  c("percentile", "fixed", "chisq", "mc_null", "chord", "kneedle", "mad", "adjbox",
    "conformal", "max_gap", "literal")
}

# What a selector PROMISES, and the order the families are reported in. A cutoff rule is
# usually chosen on accuracy; it should first be chosen on what claim it entitles you to
# make. R/cutoff-registry.R holds one promise sentence per family and the per-selector
# level clause that goes with it.
#
#   "conventional"   the published number, verbatim, carrying its source
#   "review_budget"  a share of THIS sample, fixing your workload and nothing else
#   "robust_tail"    a fence in a robust scale: unusual relative to the bulk
#   "shape_gap"      a break in the sorted score curve
#   "calibrated"     a threshold at a nominal error rate under a named null
cier_cutoff_families <- function() {
  c("conventional", "review_budget", "robust_tail", "shape_gap", "calibrated")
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
# distribution, "frac" a multiplier on a quantity the rule cuts against -- the item count
# of the block being scored, or the sample median.
cier_cutoff_rate_args <- function() {
  c("share", "alpha", "frac")
}

# Why a selector returned no cutoff. Every one of these forces `flagged = NA` -- nobody
# was evaluated -- and is reported with the cutoff. Most are properties of
# the scores; `engine_unavailable` is the one property of the installation, raised when a
# selector's Suggests engine is absent (never an error -- an uninstalled package is a
# reason not to evaluate anyone, not a reason to stop).
#
# `engine_failed` is the other half of that pair: the engine WAS installed, was handed a
# score vector the degenerate guards passed, and did not return a number. An engine is
# third-party code raising its own untyped conditions, so a selector that reaches for one
# owns the failure as an abstention rather than letting a foreign error abort the call --
# a battery resolving eleven selectors over forty columns must not stop because one of them
# hit a corner of one engine's iteration.
#
# TWO "FLAGS NOBODY" OUTCOMES ARE DELIBERATELY NOT HERE, because each resolves a cutoff
# everybody was evaluated against: conformal's `alpha_unattainable`, whose cut is +/-Inf,
# and `fence_beyond_support`, a robust fence past the range the score can reach. Listing
# either would make a decision indistinguishable from an abstention.
#
# `threshold_outside_attainable_range` is the one status no selector reaches by looking at
# the scores: the cut RESOLVED, and landed where the statistic cannot go. It belongs to the
# selectors whose threshold comes from OUTSIDE this sample -- a published number, a
# chi-square quantile, a conformal order statistic off another sample -- since a rule this
# design cannot reach never applied here. A fence built from these scores keeps its cut and
# takes the marker instead (R/attainable-range.R).
cier_cutoff_statuses <- function() {
  c("too_few_scores", "constant_scores", "too_few_grid_points", "no_knee",
    "zero_scale", "no_finite_values", "too_few_items",
    "too_few_complete", "too_few_varying", "degenerate_null", "no_null",
    "engine_unavailable", "engine_failed", "no_calibration", "no_gap", "tied_gap",
    "insufficient_support_resolution", "threshold_outside_attainable_range")
}

# The four frozen structural rules that decide whether an (index x selector) cell is well
# defined at all, in the order a cell's verdicts are reported. R/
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
# `lattice` column of cier_method_specs(), reported per index by cier_prepare(). A statement
# about the index's ARITHMETIC, not about how large the distortion is on your data:
#
#   "none"      the score does not change with a per-item change of range, or the index
#               never reads the response lattice at all.
#   "weighted"  the score pools raw response VALUES across items, so an item with more
#               options contributes larger deviations and carries more weight.
#   "alphabet"  the score reads responses as SYMBOLS from one pooled alphabet, so the same
#               code on a 5-point and a 9-point item is the same symbol -- different
#               positions on the two scales.
#   "refuses"   the index is withdrawn on a mixed battery: either its backend needs one
#               category count, or the number it would return is not the statistic it is
#               registered as. It comes back inside a scale of one width.
cier_lattice_exposures <- function() {
  c("none", "weighted", "alphabet", "refuses")
}

# The finest unit a method can be scored on -- the `resolution` column of
# cier_method_specs(), and the resolution a score column reports itself at. Every score is
# per respondent; what varies is the block of items the statistic is taken over.
#
#   "survey"  the whole instrument and nothing narrower. The split-half pair correlates
#             halves ACROSS a person's subscales, so within one scale it has nothing to
#             correlate; the sequence family reads runs of the PRESENTED sequence, which
#             a scale only occupies contiguously on a blocked instrument; and the timing
#             methods read no response columns at all.
#   "scale"   the statistic is defined on any block of items, so it can also be taken
#             within a scale.
cier_score_resolutions <- function() {
  c("survey", "scale")
}

# Why cier_prepare() reports an index as not computable on a design. "ok" is computable;
# the other six are the kinds of obstacle, and they differ in what happens if you score
# the index anyway. "payload" is data the index needs that was not supplied.
# "backend_limit" is otherwise-valid data a mixed response lattice withdraws the index on,
# reported with the index's own reason. "order_lost" is a sequence index on a
# battery whose presentation order was randomised and never recorded: there is no sequence
# to score. "single_scale" is an instrument that really does administer one
# undifferentiated pool, which the split-half pair cannot correlate across.
# "keying_unknown" is an `items` frame declaring an item's polarity unknown
# (`reverse_keyed = NA`), which the four indices that reflect reverse-keyed items cannot
# work around. Those five abstain with their reason and the rest of the panel is still
# scored. "metadata" is different: an `items` frame that cannot serve the index is a
# mistake to correct rather than an index to leave out, so the index's own typed error
# surfaces instead.
cier_design_causes <- function() {
  c("ok", "payload", "backend_limit", "order_lost", "single_scale", "keying_unknown",
    "metadata")
}

# What is known about the order the items were administered in. "recorded" is an integer
# `order` column on `items`, one position per item. "fixed" is the standing convention --
# the stored column order IS the administered order -- and is what an unstated order means.
# "lost" is presentation randomised and never exported, and it has to be DECLARED by the
# caller: a response matrix carries no trace of a randomiser, so nothing distinguishes it
# from "fixed" except being told. Only "fixed" and "lost" are declarable; "recorded" is
# read off `items`.
cier_order_modes <- function() {
  c("fixed", "recorded", "lost")
}

# The layouts cier_prepare()'s `order` list spec can BUILD an administration order from,
# rather than be handed one. "columns" is the identity; "blocked" gives each group one
# contiguous stretch of the sequence; "rotate" deals the groups round-robin item by item;
# "permute" draws, and `per` decides whether the sample shares one draw or every respondent
# gets their own. The first three are deterministic and the two ends of the interleaving
# figure -- "blocked" is exactly 0 and "rotate" exactly 1 -- so a caller can see what their
# own design would score before they run one.
cier_order_rules <- function() {
  c("columns", "blocked", "rotate", "permute")
}

# How many cells a row-chunked pass may hold at once, so peak allocation is bounded by the
# chunk rather than by n. Read by everything that tiles rows through lazr_row_chunks(): the
# Laz.R transition tabulate, the presented-matrix scatter, and the duplicate-position check.
# One number because they share the budget in turn, not because they are the same pass.
cier_row_chunk_cells <- function() {
  4194304L                                   # 2^22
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
# a curve selector produces. Element [1] is the default.
cier_cutoff_grids <- function() {
  c("all", "unique", "thin")
}

# Points `grid = "thin"` thins to by default -- roughly a plotting grid, the resolution a
# researcher reading the curve off a figure would be working at.
cier_cutoff_grid_points <- function() {
  2000L
}

# How far the medcouple may go before the adjusted fence is extrapolating the exponential
# Hubert & Vandervieren fitted -- the boundary `mc_regime` reports, and a convention rather
# than a bound the statistic has. R/cutoff-adjbox.R says what each side of it means.
cier_medcouple_fitted_to <- function() {
  0.6
}

# Kneedle's smoothing bandwidth. A FIXED NUMBER rather than smooth.spline()'s GCV search,
# because that search's optimum is not reproducible across BLAS/LAPACK builds and `spar`
# decides the knee -- two runs of one dataset on two machines would otherwise disagree
# about who is careless. R/cutoff-kneedle.R records the sweep 0.1 is the centre of.
cier_kneedle_spar <- function() {
  0.1
}

# How the GCV search is asked for now that it is not the default. A string because the
# alternative is a bandwidth: NULL is this layer's "unset" everywhere else, so it cannot
# also mean a choice, and a spec has to record and print the one the caller made.
cier_kneedle_gcv <- function() {
  "gcv"
}

# The review budgets cier_prepare() reports resolvability for -- the conventional ones a
# researcher sweeps to see how the flag rate moves with the budget, so the audit answers
# that before the sweep is run rather than after one arm of it abstains. A convention, not
# a constraint: any share at or above 1 / n resolves, which the design reports as
# `min_share`.
cier_review_budgets <- function() {
  c(0.01, 0.025, 0.05, 0.10)
}

# One tail of a statistic -- the unit a cutoff is resolved for and a flag is produced in.
# apply_flag() takes one of these and nothing else, so a two-sided rule is two cuts rather
# than one cut with a wider vocabulary.
cier_flag_directions <- function() {
  c("upper", "lower")
}

# Which tail (or tails) of an INDEX are suspicious -- the `flag_direction` column of
# cier_method_specs(). "both" is a registration, not a convenience: IRV is compressed by
# straightlining and adjacent alternation and inflated by endpoint alternation and extreme
# random responding, so a one-sided IRV is blind to one of those two behaviour classes
# whichever end it is cut at. A two-sided index resolves one cutoff per tail and records
# which tail produced each flag.
cier_index_tails <- function() {
  c("upper", "lower", "both")
}

# The tails a registered direction resolves a cutoff for.
index_tails <- function(direction) {
  if (identical(direction, "both")) cier_flag_directions() else direction
}

# How a respondent sitting exactly ON the cutoff is treated: "inclusive" flags them
# (>= / <=), "strict" does not (> / <). A tie mass at the cut makes the two differ by
# a lot, so the comparator that produced the flags is recorded beside every cutoff.
cier_flag_ties <- function() {
  c("inclusive", "strict")
}

# Cutoff provenance recorded beside each cutoff: how the cutoff in hand was cut, in the
# vocabulary print / summary render. One label per selector (cier_cutoff_specs()
# validates that), except "fixed", which splits by what its level meant -- a fraction of
# the item count or a literal count. `NA` = no provenance (score-only mode).
cier_index_cutoff_provenance <- function() {
  c("percentile", "fixed_fraction", "fixed_count", "chisq", "mc_null",
    "chord", "kneedle", "mad", "adjbox", "conformal", "max_gap", "literal")
}

# How several components combine into one verdict. "kappa" flags a respondent at `kappa`
# positive components out of ALL of them; "joint" ranks respondents by how many components
# flagged them and takes the top `share`, so a combination and a single index can be
# compared at the same workload.
cier_combination_rules <- function() {
  c("kappa", "joint")
}


# Latent trait distributions cier_simulate draws from.
sim_trait_distributions <- function() {
  c("normal", "skew_normal", "t", "bimodal")
}
