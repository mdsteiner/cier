# The contamination mechanisms: what each named mechanism writes, and which block producer
# and parameters it is. The producers themselves are in R/sim-patterns.R, the plan that
# decides who and where in R/contaminate-plan.R, the public verb in R/cier-contaminate.R.
#
# A MECHANISM IS A REGISTERED PARAMETERISATION OF A PRODUCER, not a second implementation of
# it. `staircase` IS the diagonal at step 1 from category 1 with the bounce on; `adjacent_mid`
# IS the alternation over a two-value grid; `random_upper` IS the uniform draw over a
# restricted range. Registering them rather than re-deriving them is what makes them
# comparable: two mechanisms differing in one parameter differ in exactly that, and each
# equivalence is checked against the parameterised call rather than described.
#
# A REGISTERED MECHANISM TAKES NO KNOBS, AND THAT IS THE POINT. Its parameters are its
# definition -- `staircase` starting at the bottom category and ascending is not a default a
# caller may vary, because the reference value a staircase is read against is not a single
# number otherwise, and a walk that started elsewhere would be read against the wrong one.
# The producer it wraps stays reachable under its own name for anyone who does want the knobs.
#
# ONE KNOB IS THE LAYER'S OWN AND NOT ANY PRODUCER'S. `break_prob` overwrites written cells
# at random after the block is in place, so it applies to whatever was written rather than
# being read by the thing that wrote it. A pattern with no break at all is a different
# detection problem from a real one -- a perfectly deterministic sequence is separable by
# anything that reads transitions -- so the break is what makes the problem graded rather
# than degenerate. It is applied in R/contaminate-plan.R and declared here.
#
# A MIXTURE IS A MEMBER LIST AND ONE WEIGHT PER MEMBER, AND THE WEIGHTS DECIDE THE SHARE OF
# THE CARELESS SET EACH BEHAVIOUR TAKES. Two mixtures are registered, and they weight
# differently. `mixed` is uniform over its three member IDS, so a behaviour's share follows
# how many ids happen to carry it: divide the straightlines into three variants and
# straightlining takes three times the share, for a reason that is a naming decision and not
# a design one. `mixed_family` draws the FAMILY first and then the variant uniformly inside
# it, so each family keeps its share whatever the number of its variants. Both fit the same
# two fields, so a caller-supplied grouping or weight vector needs no third mixture shape.
#
# PARAMETERS MAY DEPEND ON THE ITEMS AND ON THE RESPONDENTS; CALLER KNOBS MAY NOT. An
# adjacent pair is {1, 2} on a 4-option item and {1, 2} on a 7-option one, but the MIDDLE pair
# is {2, 3} and {4, 5}, and the pair has to be adjacent in each item's own categories rather
# than in some shared lattice. A `seesaw`'s two endpoints and a `moving_straightline`'s run
# length are DRAWN per person, and "drawn per person" is the definition itself -- there is no
# literal to register. So a registered mechanism's parameters are a function of the block's
# own item ranges and its row count, resolved when the block is written; a caller's knobs are
# literals, resolved once. A drawn parameter comes off the mechanism's own substream and is
# drawn for every row of the block, exactly like the ones the producers draw.

# Every mechanism a contamination arm can apply, in the order they are documented. The first
# fifteen, the two mixtures and `donor` are the registered set; the four after them are the
# block producers that carry no registered parameterisation and are reachable with their own
# knobs.
# `speeder` is a timing pattern with no content, so it plants nothing and is not here.
contaminate_mechanism_table <- function() {
  list(
    random = list(producer = "random"),
    marginal = list(producer = "marginal"),
    random_upper = list(producer = "random", params = list(range = "upper")),
    random_lower = list(producer = "random", params = list(range = "lower")),
    straightline = list(producer = "straightline"),
    straightline_uniform = list(producer = "straightline",
                                params = list(c_dist = "uniform")),
    straightline_low = list(producer = "straightline", params = list(c_dist = "low")),
    straightline_high = list(producer = "straightline", params = list(c_dist = "high")),
    alternating = list(producer = "alternating"),
    adjacent_low = list(producer = "alternating",
                        params = contaminate_adjacent_params("low")),
    adjacent_mid = list(producer = "alternating",
                        params = contaminate_adjacent_params("middle")),
    adjacent_high = list(producer = "alternating",
                         params = contaminate_adjacent_params("high")),
    staircase = list(producer = "diagonal",
                     params = list(step = 1L, start = 1L, bounce = TRUE)),
    seesaw = list(producer = "diagonal", params = contaminate_seesaw_params()),
    moving_straightline = list(producer = "diagonal",
                               params = contaminate_hold_params(2L, 10L)),
    mixed = list(mixture = c("random", "straightline_uniform", "staircase")),
    mixed_family = contaminate_family_mixture(contaminate_mechanism_families()),
    donor = list(producer = "donor"),
    midpoint = list(producer = "midpoint"),
    extreme = list(producer = "extreme"),
    diagonal = list(producer = "diagonal"),
    markov = list(producer = "markov")
  )
}

# The behaviour families, and which atomic mechanisms each one groups: answer at random, hold
# one category, alternate between two, or walk the categories in step -- each with the
# variants that differ in where on the scale it sits, how wide it is, or how long it dwells.
# A family is named for its plainest member and not for all of them, so the walks sit under
# `staircase`. The grouping holds the thirteen mechanisms that write from the item ranges
# alone. `straightline` is out because it draws its repeated
# category continuously, which gives the two endpoints half the weight of every other
# category; the four knob-bearing producers because they are not a fixed way of answering
# until a caller sets their knobs; and `marginal` and `donor` because each reads a second
# source -- the clean copy's item distributions, another occasion's answers -- and a mixture
# holding the second one could not be planted without that matrix.
contaminate_mechanism_families <- function() {
  list(
    random = c("random", "random_lower", "random_upper"),
    straightline = c("straightline_uniform", "straightline_low", "straightline_high"),
    alternating = c("alternating", "adjacent_low", "adjacent_mid", "adjacent_high"),
    staircase = c("staircase", "seesaw", "moving_straightline")
  )
}

# A hierarchical mixture: each family carries its weight and divides it evenly over its own
# variants. Equal family weights over the registered grouping give 1/12 to each of the nine
# random, straightline and walk variants and 1/16 to each of the four alternating ones -- the
# four behaviours are equally likely, and the number of variants in each decides nothing.
contaminate_family_mixture <- function(families, weights = NULL) {
  sizes <- lengths(families)
  weights <- weights %||% rep.int(1, length(families))
  list(mixture = unlist(families, use.names = FALSE),
       weights = unname(rep(weights / sum(weights) / sizes, sizes)))
}

# The adjacent-pair alternation, as a period-2 walk over a value grid computed from each
# item's own range.
contaminate_adjacent_params <- function(where) {
  function(mins, maxs, n_rows) {
    list(period = 2L, values = sim_adjacent_pair(mins, maxs, where))
  }
}

# The seesaw: a step-of-one walk that turns between two categories drawn per respondent
# rather than at the scale ends. Every unordered pair of positions is equally likely, so
# neither the width of a respondent's window nor where it sits is tilted. `staircase` is the
# same walk with the window fixed at the ends.
contaminate_seesaw_params <- function() {
  function(mins, maxs, n_rows) {
    pairs <- utils::combn(max(maxs - mins + 1L), 2L)
    drawn <- pairs[, sample.int(ncol(pairs), n_rows, replace = TRUE), drop = FALSE]
    list(step = 1L, bounce = TRUE, lo = drawn[1L, ], hi = drawn[2L, ])
  }
}

# The moving straightline: the same walk over the whole scale, holding each category for a
# run of `shortest`..`longest` presented positions drawn per respondent. Named for the RUN and
# not lo / hi, which are the walk's two turning positions and a different quantity entirely.
# Where the seesaw repeats no value at all, this one repeats every one of them, which is the
# only thing separating the two for a statistic that reads runs.
contaminate_hold_params <- function(shortest, longest) {
  function(mins, maxs, n_rows) {
    list(step = 1L, bounce = TRUE,
         hold = shortest + sample.int(longest - shortest + 1L, n_rows, replace = TRUE) - 1L)
  }
}

contaminate_mechanisms <- function() {
  names(contaminate_mechanism_table())
}

# The producers that write a fixed sequence, and can therefore have it broken. Stated as what
# is OUT, so a sequence producer added later inherits the knob: `random`, `marginal` and
# `donor` are the exceptions, because a cell overwritten at random is what those already
# write, and a break there would be a knob that changes nothing a reader could name.
contaminate_break_producers <- function() {
  setdiff(names(sim_pattern_registry()), c("random", "marginal", "donor"))
}

# The knobs each mechanism accepts. A registered parameterisation and a mixture accept none:
# their parameters ARE the mechanism, so a knob would produce something else under its name.
#
# `break_prob` IS THE ONE KNOB NO PRODUCER READS. It applies to whatever the producer wrote,
# so it is the contamination layer's (R/contaminate-plan.R) and is added here rather than to
# the producer allowlist -- which is also what makes `cier_simulate()` refuse it outright
# instead of accepting it and silently writing an unbroken pattern.
contaminate_knob_names <- function() {
  knobs <- sim_pattern_knob_names()
  breakable <- contaminate_break_producers()
  lapply(contaminate_mechanism_table(), function(entry) {
    if (is.null(entry$producer) || !is.null(entry$params)) {
      character(0L)
    } else if (entry$producer %in% breakable) {
      c(knobs[[entry$producer]], "break_prob")
    } else {
      knobs[[entry$producer]]
    }
  })
}

# Resolve a mechanism into the producer to call and the parameters to call it with, for a
# block spanning these item ranges. Never called with a mixture id: a mixture is expanded to
# one member per respondent first, and it is the member that is resolved.
contaminate_resolve_mechanism <- function(id, knobs, mins, maxs, n_rows) {
  entry <- contaminate_mechanism_table()[[id]]
  params <- entry$params
  if (is.function(params)) {
    params <- params(mins, maxs, n_rows)
  }
  list(producer = sim_block_fun(entry$producer), params = c(params, knobs))
}

# Which mechanism each respondent gets. One per person for everything except a mixture, which
# draws from its members -- because one mechanism per data set makes every data set internally
# homogeneous, and a rule combining several indices has least to offer exactly there. A
# mixture that declares no weights is uniform over its members.
#
# DRAWN FOR EVERY RESPONDENT, not for the careless ones. Which behaviour a person would show
# is theirs, so it must not depend on whether this call selected them or on where they landed
# in the careless set: a respondent careless at two prevalences, in two layouts or under two
# selection weightings straightlines in all of them or in none.
contaminate_draw_mixture <- function(id, n_rows) {
  entry <- contaminate_mechanism_table()[[id]]
  members <- entry$mixture
  if (is.null(members)) {
    return(rep(id, n_rows))
  }
  members[sample.int(length(members), n_rows, replace = TRUE, prob = entry$weights)]
}

# Which producers a set of mechanisms will actually reach, mixture members included. Read
# before anything is drawn, so a mechanism this call cannot supply -- a substitution with no
# second matrix, a chain on a battery of mixed width -- is refused up front rather than
# discovered by one arm halfway through a factorial.
contaminate_producers <- function(mechanisms) {
  entries <- contaminate_mechanism_table()
  ids <- unlist(lapply(mechanisms, function(id) c(id, entries[[id]]$mixture)))
  unique(unlist(lapply(ids, function(id) entries[[id]]$producer)))
}
