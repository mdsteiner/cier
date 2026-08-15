# Internal (not a public registry): per-method cutoff defaults, flag direction,
# default-battery membership, vote grouping, and which payload the screen must supply.
#
# `screen_default` is the battery cier_screen() runs unasked. The rest join it when
# their payload arrives (seconds / page times / checks) or when `methods` names them
# (the two sequence indices, which need only `responses`).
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
# also fire on seesaw / diagonal patterns. Users can override the grouping per call:
# cier_screen(vote_group = ).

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
    "cier_page_time",
    "cier_attention"
  ),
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
    "fixed",
    "fixed"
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
    1,
    1
  ),
  flag_direction = c(
    "upper",
    "lower",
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
    "upper",
    "upper"
  ),
  screen_default = c(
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
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE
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
    "timing",
    "cier_attention"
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
    "page_seconds",
    "checks"
  ),
  # The structural rules the INDEX is subject to (cier_eligibility_rules()) -- what its
  # score needs from the design, where the selector registry's own column says what a cut
  # needs from the score. A cell is subject to the union, which is how study plan §D4's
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
    "",
    ""
  ),
  # Whether the index reads the response columns as an ORDERED sequence, so permuting them
  # changes the score. Three do: longstring counts runs of adjacent cells, autocorrelation
  # correlates the row with a lag-shifted copy of itself, and Laz.R tabulates consecutive
  # transitions. cier has no way to verify that the columns ARE in administration order --
  # it is a promise the caller makes by the order they pass -- so cier_prepare() reports the
  # promise, and `items$order` is how a caller records it (or contradicts it).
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
  # - IRV is the worst case, and it is not only the extra weight the wide items carry
  #   (measured on a {5,9} battery: per-item SD 1.54 against 2.86, a factor of 1.86). The
  #   row mean sits BETWEEN the two blocks, so every respondent picks up the level gap as
  #   variability: a respondent choosing the same relative POSITION on every item scores
  #   IRV 0 on a homogeneous battery -- the 2.2nd percentile, comfortably inside a 5 %
  #   lower-tail budget -- and 1.52 on the mixed one, the 14.8th percentile, outside it.
  #   The straightliner the index exists to catch is the respondent it stops catching.
  # - Longstring and Laz.R are "alphabet": both compare raw codes across items with no
  #   lattice map, so a run or a transition can span a range boundary whenever the codes
  #   coincide -- a coincidence of codes, not of scale positions. Laz.R additionally pools
  #   the anchor alphabet over the whole matrix, so its transition matrix is (max lattice)
  #   wide for every item.
  # - The rest pool raw values inside a within-person correlation or sum.
  #
  # A statement about each kernel's arithmetic, not about how large the distortion is on
  # any one battery: it is the per-index answer to "does my mixed battery matter here?",
  # which cier_prepare() reports before anything is scored.
  lattice = c(
    "alphabet",
    "weighted",
    "weighted",
    "weighted",
    "weighted",
    "weighted",
    "none",
    "weighted",
    "refuses",
    "weighted",
    "weighted",
    "alphabet",
    "none",
    "none",
    "none"
  ),
  stringsAsFactors = FALSE
)

# The payload kinds a method spec may declare, and the arguments cier_screen() supplies
# for each: `responses` (+ `items`) from the screen's own data, or one of the standalone
# payloads. One spelling -- the call builder splices these values, the skip-reason test
# asks which are NULL, and check_control_args() excludes them from `control`.
#
# ORDER IS THE INDEX'S ARGUMENT ORDER: screen_call_index() splices the values
# positionally, so c("checks", "pass") calls cier_attention(checks, pass). The leading
# element also names the payload in a skip reason (.cier_payload_labels), so it must
# match the kind's own name.
.cier_payload_args <- list(
  responses    = "responses",
  items        = c("responses", "items"),
  seconds      = "seconds",
  page_seconds = c("page_seconds", "items_per_page"),
  checks       = c("checks", "pass")
)

cier_method_specs <- function() {
  validate_cier_method_specs(.cier_method_specs)
  .cier_method_specs
}

validate_cier_method_specs <- function(x) {
  validate_cier_method_spec_schema(x)
  validate_cier_method_spec_values(x)
  invisible(x)
}

validate_cier_method_spec_schema <- function(x) {
  required <- c("method", "default_cutoff_method", "default_cutoff_value",
                "flag_direction", "screen_default", "vote_group", "payload",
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
        length(setdiff(x$flag_direction, cier_flag_directions())) > 0L) {
    cier_abort("cier_error_state", "Unknown method flag direction.")
  }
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
  if (anyNA(x$screen_default) || !is.logical(x$screen_default)) {
    cier_abort("cier_error_state", "Method flags must be non-missing logicals.")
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
  # An index that refuses a mixed battery must be one cier_prepare() can actually see refuse:
  # the refusal is a backend limit raised from `items`, so only an index reading `items`
  # can carry it. Without this, "refuses" on a matrix-only index would report an obstacle
  # nothing enforces.
  if (any(x$lattice == "refuses" & x$payload != "items")) {
    cier_abort("cier_error_state",
               "Only an index reading item metadata can refuse a mixed lattice.")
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

# The battery cier_screen() runs when the caller names no `methods`; the remaining
# indices join it only through a supplied payload or an explicit `methods` (see
# screen_resolve_methods).
cier_default_screen_methods <- function() {
  specs <- cier_method_specs()
  specs$method[specs$screen_default]
}

cier_methods_requiring_items <- function() {
  specs <- cier_method_specs()
  specs$method[specs$payload == "items"]
}

# The arguments cier_screen() supplies itself when it calls `method` (vectorised over
# methods is not needed: every caller asks about one).
cier_method_payload_args <- function(method) {
  specs <- cier_method_specs()
  .cier_payload_args[[specs$payload[[match(method, specs$method)]]]]
}

cier_percentile_methods <- function() {
  specs <- cier_method_specs()
  specs$method[specs$default_cutoff_method == "percentile"]
}
