# Internal (not a public registry): per-method cutoff defaults, flag direction, scoring
# resolution, vote grouping, and which payload the scoring verb must be given.
#
# `payload` is what a method needs BEYOND the response matrix, and it is what decides
# whether an unasked-for method is scored: the matrix-only ones always are, the rest as
# their payload arrives. There is no default-battery column, because the package ships no
# default screening policy -- naming a preferred subset here would be one.
#
# `resolution` is the FINEST scoring unit a method supports, and it is the column
# cier_score(by = ) and cier_prepare()'s eligibility cells both read: a method registered
# "survey" is left out of a within-scale call with a logged refusal, and gets no per-scale
# eligibility row. "survey" means the whole instrument and nothing narrower. The
# split-half pair correlates halves ACROSS a person's subscales, so a within-scale call
# has nothing to correlate; a within-scale run of the sequence family is only meaningful
# where the scale's items were PRESENTED contiguously -- on a rotating instrument two
# same-scale items are almost never adjacent on screen, so the run would be one nobody
# experienced, which is a property of the data rather than of the method and which a fixed
# column cannot express, so the column takes the safe reading; and the timing methods read
# no response columns at all.
#
# WHICH of those three a survey-only method is refused FOR is derived from the other
# columns rather than stored a fourth time (method_resolution_reason): the timing family
# is the one taking a timing payload, the sequence family the order-sensitive one, and the
# split-half pair the one cier_methods_requiring_scales() names.
#
# `vote_group` fuses indices that measure one construct so it casts one vote. Measured
# phi between flag vectors, on bfi_careless / cier_simulate(prevalence = 0.2):
#   straightlining    0.70-1.00    longstring, irv, autocorrelation and lazr are one
#                                  construct (repetitive, range-compressed responding).
#                                  On bfi_careless they flag 26 distinct respondents
#                                  between them (25 / 20 / 20 / 20 apiece) -> merged
#   timing            0.39 / 0.52  total_time and page_time; phi sits at its ceiling
#                                  for these marginals because every total_time flag is
#                                  also a page_time flag on both samples -> merged
#   psychsyn-psychant 0.17 / 0.12  one pairing method, but the synonym and antonym
#                                  tails catch different people -> separate votes.
#                                  Scored at critical_r = 0.3: at the default 0.6
#                                  neither index finds a pair on either sample.
#   gnormed-ht        0.23 / 0.04  both nonparametric person-fit, yet they agree barely
#                                  above chance -> separate votes
# The `straightlining` label names the group's canonical case; autocorrelation and lazr
# also fire on alternating / diagonal patterns.

.cier_method_specs <- data.frame(
  method = c(
    "cier_longstring",
    "cier_irv",
    "cier_even_odd",
    "cier_personal_reliability",
    "cier_psychsyn",
    "cier_psychant",
    "cier_mahalanobis",
    "cier_person_total",
    "cier_gnormed",
    "cier_ht",
    "cier_autocorrelation",
    "cier_lazr",
    "cier_total_time",
    "cier_page_time"
  ),
  # The conventional threshold this index is cut at where one is published, and the level
  # that threshold takes. `fixed` reads its level as a FRACTION of the scoring unit's item
  # count and `literal` as the number itself, which is the difference between "a run over
  # half the questionnaire" and "one rapid page": the second is a count of pages and
  # multiplying it by the item count would be a different rule under the same name.
  default_cutoff_method = c(
    "fixed",
    "percentile",
    "percentile",
    "percentile",
    "percentile",
    "percentile",
    "chisq",
    "percentile",
    "mc_null",
    "percentile",
    "percentile",
    "percentile",
    "percentile",
    "literal"
  ),
  default_cutoff_value = c(
    0.5,
    0.05,
    0.05,
    0.05,
    0.05,
    0.05,
    0.001,
    0.05,
    0.05,
    0.05,
    0.05,
    0.05,
    0.05,
    1
  ),
  # Which tail of the score is suspicious (cier_index_tails()). IRV is the one index
  # registered "both", and it is a registration rather than a hedge: straightlining and
  # adjacent alternation compress a row's SD below a typical respondent's while endpoint
  # alternation and extreme random responding inflate it above, so whichever single tail
  # were registered, the index would be blind to one of those classes by construction.
  # A "both" index resolves one cutoff per tail and records which tail flagged.
  flag_direction = c(
    "upper",
    "both",
    "upper",
    "upper",
    "lower",
    "upper",
    "upper",
    "lower",
    "upper",
    "lower",
    "upper",
    "upper",
    "lower",
    "upper"
  ),
  resolution = c(
    "survey",  # cier_longstring: a run is a run of the PRESENTED sequence
    "scale",
    "survey",  # cier_even_odd: the halves correlate across scales
    "survey",  # cier_personal_reliability: likewise
    "scale",
    "scale",
    "scale",
    "scale",
    "scale",
    "scale",
    "survey",  # cier_autocorrelation: lag slices of the presented sequence
    "survey",  # cier_lazr: transitions of the presented sequence
    "survey",  # cier_total_time: one time for the whole survey
    "survey"   # cier_page_time: a page is a block of the whole survey
  ),
  vote_group = c(
    "straightlining",
    "straightlining",
    "consistency",
    "consistency",
    "cier_psychsyn",
    "cier_psychant",
    "cier_mahalanobis",
    "cier_person_total",
    "cier_gnormed",
    "cier_ht",
    "straightlining",
    "straightlining",
    "timing",
    "timing"
  ),
  payload = c(
    "responses",
    "responses",
    "items",
    "items",
    "responses",
    "responses",
    "responses",
    "responses",
    "items",
    "items",
    "responses",
    "responses",
    "seconds",
    "page_seconds"
  ),
  # The structural rules the INDEX is subject to (cier_eligibility_rules()) -- what its
  # score needs from the design, where the selector registry's own column says what a cut
  # needs from the score. A cell is subject to the union, which is how the eligibility
  # matrix reads: row constraints times column constraints.
  #
  # Only R-DIM lives here, and only Mahalanobis carries it: it inverts a k x k covariance
  # estimated from n rows, so below n = 5k the distances are inflated by sampling error in
  # the inverse rather than by anything about the respondent. The other indices read no
  # covariance -- psychsyn and psychant screen a correlation matrix to pick pairs but never
  # invert one, and their own minimum-pairs floor is the rule that binds them.
  eligibility = c(
    "",
    "",
    "",
    "",
    "",
    "",
    "R-DIM",
    "",
    "",
    "",
    "",
    "",
    "",
    ""
  ),
  # Whether the index reads the response columns as an ORDERED sequence, so permuting them
  # changes the score. Three do: longstring counts runs of adjacent cells, autocorrelation
  # correlates the row with a lag-shifted copy of itself, and Laz.R tabulates consecutive
  # transitions. This is the column that decides WHICH MATRIX a method is handed: these
  # three read the presented sequence -- the responses gathered into the order each
  # respondent saw -- and every other method reads the stored columns.
  order_sensitive = c(
    TRUE,     # cier_longstring: runs of adjacent cells
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,     # cier_autocorrelation: lag slices of the row
    TRUE,     # cier_lazr: consecutive transitions
    FALSE,
    FALSE
  ),
  # What a battery mixing response-category counts does to the index
  # (cier_lattice_exposures()). Read off each kernel's arithmetic, and measured where the
  # consequence is not obvious:
  #
  # - Mahalanobis is "none" by INVARIANCE: D^2 = (x - mu)' S^-1 (x - mu) is unchanged by
  #   any nonsingular linear map of the columns, and a per-item change of range is a
  #   diagonal one (measured on complete data: max|diff| 7.1e-14 under a random per-item
  #   rescale). The three payload indices read no responses at all.
  # - Longstring and Laz.R are "alphabet": both compare raw codes across items with no
  #   lattice map, so a run or a transition can span a range boundary whenever the codes
  #   coincide -- a coincidence of codes, not of scale positions. Laz.R additionally pools
  #   the anchor alphabet over the whole matrix, so its transition matrix is (max lattice)
  #   wide for every item.
  # - Psychsyn, psychant and Ht are "weighted": they pool raw values inside a within-person
  #   correlation, and a wider item contributes larger deviations to it.
  #
  # FIVE REFUSE, AND ONLY ONE OF THEM IS A BACKEND THAT CANNOT RUN. Gnormed's closed form
  # scores a single Ncat, so on a mixed battery there is no arithmetic to do. IRV,
  # person-total, even-odd and RPR would all return a number, and the number is not the
  # statistic they are registered as -- so returning one is the worse answer of the two.
  # Measured on three 6-item units at 5/5/9 options against all-5, n = 800 with 120
  # uniform-random careless rows:
  #   IRV             the row mean sits BETWEEN the blocks, so every respondent picks up
  #                   the level gap as variability. One-sided AUC .828 against .922, and a
  #                   respondent choosing the same relative POSITION on every item -- the
  #                   straightliner the index exists to catch -- moves from the 2.2nd
  #                   percentile to the 14.8th, out of a 5 % lower-tail budget.
  #   RPR             the across-unit correlation of half-means is dominated by the level
  #                   difference between the wide and narrow blocks rather than by
  #                   within-person consistency: AUC .778 against .900, and recall at a 5 %
  #                   review budget 10.8 % against 24.2 % -- a 55 % loss.
  #   person-total    the item-mean vector and the respondent's own row both step up at the
  #                   wider block, displacing the whole distribution by ~0.49 (clean mean
  #                   +0.531 against +0.041). Detection survives; the conventional r < 0
  #                   rule and every cross-data-set level comparison do not.
  # Even-odd is RPR's deterministic split and inherits its cause. All five come back inside
  # a scale of one width, which is where a mixed battery is scoreable at all.
  #
  # A statement about each kernel's arithmetic, not about how large the distortion is on
  # any one battery: it is the per-index answer to "does my mixed battery matter here?",
  # which cier_prepare() reports before anything is scored.
  lattice = c(
    "alphabet",
    "refuses",
    "refuses",
    "refuses",
    "weighted",
    "weighted",
    "none",
    "refuses",
    "refuses",
    "weighted",
    "weighted",
    "alphabet",
    "none",
    "none"
  ),
  stringsAsFactors = FALSE
)

# What each payload kind needs the caller to have supplied, beyond the response matrix.
# One spelling: the computability report asks which of these are NULL and the scoring verb
# reads the same answer. The LEADING element names the payload in a skip reason
# (.cier_payload_labels), so it must match the kind's own name.
.cier_payload_args <- list(
  responses    = character(0L),
  items        = "items",
  seconds      = "seconds",
  page_seconds = c("page_seconds", "items_per_page")
)

# The registry validates itself, but ONCE per session rather than once per access: it is a
# package constant, so a second validation of the same object can only reach the same
# verdict, and a single cier_score() call reads it upwards of thirty times.
.cier_method_specs_checked <- new.env(parent = emptyenv())

cier_method_specs <- function() {
  if (!isTRUE(.cier_method_specs_checked$ok)) {
    validate_cier_method_specs(.cier_method_specs)
    .cier_method_specs_checked$ok <- TRUE
  }
  .cier_method_specs
}

validate_cier_method_specs <- function(x) {
  validate_cier_method_spec_schema(x)
  validate_cier_method_spec_values(x)
  invisible(x)
}

validate_cier_method_spec_schema <- function(x) {
  required <- c("method", "default_cutoff_method", "default_cutoff_value",
                "flag_direction", "resolution", "vote_group", "payload",
                "eligibility", "order_sensitive", "lattice")
  if (!identical(names(x), required)) {
    cier_abort(
      "cier_error_state",
      "{.cls cier_method_specs} columns do not match the internal schema."
    )
  }
  if (anyNA(x$method) || any(!nzchar(x$method)) ||
        anyDuplicated(x$method) > 0L) {
    cier_abort("cier_error_state", "Method ids must be unique and non-missing.")
  }
  invisible(x)
}

validate_cier_method_spec_values <- function(x) {
  if (anyNA(x$default_cutoff_method) ||
        length(setdiff(x$default_cutoff_method, cier_cutoff_methods())) > 0L) {
    cier_abort("cier_error_state", "Unknown method cutoff strategy.")
  }
  if (anyNA(x$flag_direction) ||
        length(setdiff(x$flag_direction, cier_index_tails())) > 0L) {
    cier_abort("cier_error_state", "Unknown method flag direction.")
  }
  validate_cier_method_spec_tails(x)
  if (anyNA(x$default_cutoff_value) || any(x$default_cutoff_value <= 0)) {
    cier_abort("cier_error_state", "Method cutoff defaults must be positive.")
  }
  prob <- x$default_cutoff_method %in% c("percentile", "chisq", "mc_null")
  if (any(x$default_cutoff_value[prob] >= 1)) {
    cier_abort(
      "cier_error_state",
      "Probability cutoff defaults must be inside the open unit interval."
    )
  }
  if (anyNA(x$resolution) ||
        length(setdiff(x$resolution, cier_score_resolutions())) > 0L) {
    cier_abort("cier_error_state", "Unknown method scoring resolution.")
  }
  if (anyNA(x$payload) ||
        length(setdiff(x$payload, names(.cier_payload_args))) > 0L) {
    cier_abort("cier_error_state", "Unknown method payload kind.")
  }
  if (anyNA(x$vote_group) || any(!nzchar(x$vote_group))) {
    cier_abort("cier_error_state", "Method vote groups must be non-missing.")
  }
  validate_cier_method_spec_design(x)
  validate_cier_method_spec_eligibility(x)
  invisible(x)
}

# A two-sided index needs a selector with a defined two-sided form, and its own default has
# to be one: a default cut that could only ever read one tail would leave the other
# unevaluated without saying so.
validate_cier_method_spec_tails <- function(x) {
  two_sided <- x$flag_direction == "both"
  if (!any(two_sided)) {
    return(invisible(x))
  }
  specs <- cier_cutoff_specs()
  if (!all(specs$two_sided[match(x$default_cutoff_method[two_sided], specs$method)])) {
    cier_abort("cier_error_state",
               "A two-sided index defaults to a selector with a two-sided form.")
  }
  invisible(x)
}

# The two columns cier_prepare() reports a design against.
validate_cier_method_spec_design <- function(x) {
  if (anyNA(x$order_sensitive) || !is.logical(x$order_sensitive)) {
    cier_abort("cier_error_state",
               "Method order sensitivity must be a non-missing logical.")
  }
  if (anyNA(x$lattice) ||
        length(setdiff(x$lattice, cier_lattice_exposures())) > 0L) {
    cier_abort("cier_error_state", "Unknown method mixed-lattice exposure.")
  }
  # An index that refuses a mixed battery must actually READ the response values: the timing
  # family scores a clock, so a lattice verdict there would report an obstacle about a matrix
  # it never touches. Any other index CAN carry the refusal, whether or not `items` is one of
  # its payloads -- `items` is what declares the lattice, a caller may pass it to an index
  # that does not require it, and where it is absent the lattice is unknown and nothing is
  # reported rather than something being reported unenforced.
  if (any(x$lattice == "refuses" & x$payload %in% c("seconds", "page_seconds"))) {
    cier_abort("cier_error_state",
               "Only an index reading the responses can refuse a mixed lattice.")
  }
  invisible(x)
}

# The structural rules an index declares, which must be rules the eligibility module has a
# predicate for -- an unknown one would be silently skipped, so a cell would be reported
# eligible on a rule nobody checked.
validate_cier_method_spec_eligibility <- function(x) {
  if (anyNA(x$eligibility) ||
        length(setdiff(split_registry_field(x$eligibility),
                       cier_eligibility_rules())) > 0L) {
    cier_abort("cier_error_state", "Unknown method eligibility rule.")
  }
  invisible(x)
}

cier_method_spec <- function(method, call = rlang::caller_env()) {
  check_string(method, "method", call = call)
  specs <- cier_method_specs()
  idx <- match(method, specs$method)
  if (is.na(idx)) {
    cier_abort(
      "cier_error_input",
      c("Unknown method {.val {method}}.",
        "i" = "Available methods: {.val {specs$method}}."),
      data = list(arg = "method", observed = method),
      call = call
    )
  }
  specs[idx, , drop = FALSE]
}

cier_methods_requiring_items <- function() {
  specs <- cier_method_specs()
  specs$method[specs$payload == "items"]
}

# What the caller must have supplied for `method` to be scorable (vectorised over methods
# is not needed: every caller asks about one).
cier_method_payload_args <- function(method) {
  specs <- cier_method_specs()
  .cier_payload_args[[specs$payload[[match(method, specs$method)]]]]
}
