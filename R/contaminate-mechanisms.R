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
# PARAMETERS MAY DEPEND ON THE ITEMS AND CALLER KNOBS MAY NOT. An adjacent pair is {1, 2} on a
# 4-option item and {1, 2} on a 7-option one, but the MIDDLE pair is {2, 3} and {4, 5}, and
# the pair has to be adjacent in each item's own categories rather than in some shared
# lattice. So a registered mechanism's parameters are a function of the block's own item
# ranges, resolved when the block is written; a caller's knobs are literals, resolved once.

# Every mechanism a contamination arm can apply, in the order they are documented. The first
# thirteen plus `donor` are the registered set; the four after them are the block producers
# that carry no registered parameterisation and are reachable with their own knobs.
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
    mixed = list(mixture = c("random", "straightline_uniform", "staircase")),
    donor = list(producer = "donor"),
    midpoint = list(producer = "midpoint"),
    extreme = list(producer = "extreme"),
    diagonal = list(producer = "diagonal"),
    markov = list(producer = "markov")
  )
}

# The adjacent-pair alternation, as a period-2 walk over a value grid computed from each
# item's own range.
contaminate_adjacent_params <- function(where) {
  function(mins, maxs) {
    list(period = 2L, values = sim_adjacent_pair(mins, maxs, where))
  }
}

contaminate_mechanisms <- function() {
  names(contaminate_mechanism_table())
}

# The knobs each mechanism accepts. A registered parameterisation and a mixture accept none:
# their parameters ARE the mechanism, so a knob would produce something else under its name.
contaminate_knob_names <- function() {
  knobs <- sim_pattern_knob_names()
  lapply(contaminate_mechanism_table(), function(entry) {
    if (is.null(entry$producer) || !is.null(entry$params)) {
      character(0L)
    } else {
      knobs[[entry$producer]]
    }
  })
}

# Resolve a mechanism into the producer to call and the parameters to call it with, for a
# block spanning these item ranges. Never called with a mixture id: a mixture is expanded to
# one member per respondent first, and it is the member that is resolved.
contaminate_resolve_mechanism <- function(id, knobs, mins, maxs) {
  entry <- contaminate_mechanism_table()[[id]]
  params <- entry$params
  if (is.function(params)) {
    params <- params(mins, maxs)
  }
  list(producer = sim_block_fun(entry$producer), params = c(params, knobs))
}

# Which mechanism each affected respondent gets. One per person for everything except a
# mixture, which draws from its members -- because one mechanism per data set makes every
# data set internally homogeneous, and a rule combining several indices has least to offer
# exactly there.
contaminate_draw_mixture <- function(id, n_rows) {
  members <- contaminate_mechanism_table()[[id]]$mixture
  if (is.null(members)) {
    return(rep(id, n_rows))
  }
  members[sample.int(length(members), n_rows, replace = TRUE)]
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
