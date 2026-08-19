# Careless-pattern block producers for cier_simulate() and for the contamination mechanisms
# of cier_contaminate(). Each fills an n_rows x length(mins) block with one C/IER pattern in
# raw coding (min_j..max_j); R/sim-plan.R writes it into a respondent's careless span and
# R/contaminate-plan.R into their careless run. `call` is threaded so a bad parameter is
# attributed to the public caller. speeder is a pattern NAME (attentive content, careless
# times in a later layer), not a content producer.
#
# THE PRODUCER CONTRACT IS (n_rows, mins, maxs, params, call, ctx). The first five say WHAT
# to write; `ctx` says WHERE, and carries the three things the others cannot express: which
# COLUMNS the block fills, which ROWS of which unperturbed SOURCE matrix they belong to, and
# each cell's PRESENTED OFFSET along the walk. Its default is the no-order, no-source case --
# column order is presented order -- so a producer called on a bare block behaves exactly as
# it did before the context existed. An item-anchored mechanism needs the columns and the
# source (it draws from that item's own marginal); a sequence-anchored one needs the offsets,
# because a randomised presentation means column order is NOT the order the walk was walked.
# NO producer reads the block's column order -- every walk, chain and toggle is indexed by
# its own cell's offset -- so a caller may hand the columns over in any order at all.
#
# EVERY VALUE SET IS DEFINED PER ITEM, because response width varies WITHIN a battery and not
# only between batteries -- real questionnaires mix 4- and 7-option items in one sequence. A
# single lattice min(k_j) leaves the wide items' upper categories unreachable by every
# sequential pattern. So endpoints, midpoint pairs, half-ranges and walks are computed from
# each item's own min_j / max_j and applied as a deterministic map AFTER the draws: the draws
# are untouched, and on a battery whose items share one range every producer is byte-identical
# to the single-lattice version it replaces.
#
# TWO PRODUCERS CANNOT TAKE THAT MAP, and both are declarations rather than defects.
# `markov` carries one K x K transition matrix for the whole block, which cannot vary per item
# without becoming a different chain per item, so it REFUSES a mixed lattice rather than
# quietly walking the narrowest item's states. `random` already draws one variate per cell on
# that cell's own range; a single matrix draw mapped afterwards would be non-uniform on every
# item but the widest, so it keeps its per-column draw.

# ---- Where a block is being written ------------------------------------------

# The block's context. mins / maxs are promoted to n_rows x p matrices here, so a per-item
# endpoint, midpoint pair, half-range or walk is one broadcast rather than a loop; `span` is
# each item's own category count. `columns` indexes `source` (and `donor`) in item space,
# `rows` indexes them in respondent space, and `offset` is each cell's step along the walk,
# defaulting to the column index because with no order recorded that is all there is. A step
# is a non-negative whole number and need not be contiguous: the respondent may have answered
# slots this battery does not score, and the walk moved on over those too.
sim_block_context <- function(n_rows, mins, maxs, columns = seq_along(mins),
                              source = NULL, rows = NULL, offset = NULL, donor = NULL) {
  p <- length(mins)
  mn <- matrix(as.integer(mins), n_rows, p, byrow = TRUE)
  mx <- matrix(as.integer(maxs), n_rows, p, byrow = TRUE)
  list(mins = mn, maxs = mx, span = mx - mn + 1L,
       columns = columns, source = source, rows = rows, donor = donor,
       offset = offset %||% matrix(seq_len(p) - 1L, n_rows, p, byrow = TRUE))
}

# The number of steps a common walk takes before it repeats, and the grid a relative position
# is drawn on: the WIDEST item's category count. Taking the narrowest is what put a wide
# item's upper categories out of reach.
sim_walk_length <- function(ctx) {
  max(ctx$span)
}

# Every mechanism that picks BETWEEN categories -- a walk, an alternation, one half of the
# range -- needs each item to have at least two of them. Raised rather than collapsed: a walk
# that cannot move, or a "half" that is the whole item, is a quiet wrong answer, and the
# relative map has no meaning over a single category at all.
sim_require_two_categories <- function(ctx, what, call) {
  if (min(ctx$span) < 2L) {
    cier_abort("cier_error_input",
               "{what} needs at least two response categories on every item.",
               data = list(arg = "items"), call = call)
  }
  invisible(NULL)
}

# The producers that need one response width across the whole block: `markov` alone, since
# one transition matrix is one chain.
sim_single_width_producers <- function() {
  "markov"
}

# Refuse a mixed battery for those producers HERE, on the requested set, rather than leaving
# it to the block that happens to span two widths. A careless run covers part of the battery,
# so the block-level refusal would fire or not depending on where the run landed -- a
# seed-dependent error, which is worse than the capability loss it reports.
sim_check_lattice <- function(requested, mins, maxs, arg, call) {
  widths <- sort(unique(as.integer(maxs - mins + 1L)))
  refused <- intersect(requested, sim_single_width_producers())
  if (length(widths) > 1L && length(refused) > 0L) {
    cier_abort(
      c("cier_error_mixed_lattice", "cier_error_input"),
      c("{.val {refused}} cannot be planted in a battery whose items differ in response \\
         width.",
        "x" = "These items span {.val {widths}} categories.",
        "i" = "One transition matrix cannot govern items of different widths. Drop it from \\
               {.arg {arg}}, or split the battery by width."),
      data = list(arg = arg, observed = refused), call = call
    )
  }
  invisible(NULL)
}

# ---- Shared position helpers ------------------------------------------------

# Round half UP (floor(x + 0.5)): the position convention (a 4-option midpoint is the
# upper middle, 3), NOT base round()'s round-half-to-even.
sim_round_half_up <- function(x) {
  floor(x + 0.5)
}

# The n_rows x p value grid at relative position q -- one q per row, or a full grid of them:
# per cell round_half_up(min_j + q * (max_j - min_j)). Relative, so q = 0 is every item's
# minimum and q = 1 its maximum whatever their widths.
sim_ctx_grid <- function(q, ctx) {
  sim_round_half_up(ctx$mins + q * (ctx$maxs - ctx$mins))
}

# The (lo, hi) draw range per item for a `range` level, in raw coding. The halves exclude the
# central category at odd k and split evenly at even k -- ONE formula holding at both
# parities, which is what a battery mixing widths needs, since "the middle" lands differently
# in every column.
sim_half_range <- function(mins, maxs, range) {
  k <- maxs - mins + 1L
  switch(
    range,
    full = list(lo = mins, hi = maxs),
    upper = list(lo = mins + as.integer(floor((k + 1) / 2)), hi = maxs),
    lower = list(lo = mins, hi = mins + as.integer(ceiling((k + 1) / 2)) - 2L)
  )
}

# The lower member of an adjacent category pair per item, in raw coding: at the bottom, at
# the top, or straddling the middle -- {k/2, k/2 + 1} at even k, and at odd k the exact
# midpoint with the category above it (ceiling(k/2) at both parities).
sim_adjacent_pair <- function(mins, maxs, where) {
  k <- maxs - mins + 1L
  lower <- switch(where,
                  low = mins,
                  middle = mins + as.integer(ceiling(k / 2)) - 1L,
                  high = maxs - 1L)
  rbind(lower, lower + 1L, deparse.level = 0L)
}

# Resolve a per-row scalar parameter: NULL draws one per row via `draw`; otherwise a
# scalar or length-n_rows vector in [lo, hi] (whole when `whole`), recycled to n_rows.
sim_resolve_row_param <- function(value, n_rows, draw, lo, hi, whole, arg, call) {
  if (is.null(value)) {
    return(draw(n_rows))
  }
  ok <- checkmate::test_numeric(value, lower = lo, upper = hi,
                                any.missing = FALSE, finite = TRUE) &&
    (length(value) %in% c(1L, n_rows)) && (!whole || is_finite_whole(value))
  if (!ok) {
    cier_abort(
      "cier_error_input",
      "{.arg {arg}} must be a single value or one per row in [{lo}, {hi}].",
      data = list(arg = arg), call = call
    )
  }
  rep_len(value, n_rows)
}

# Resolve the straightline `value` against the common achievable range [max(min),
# min(max)] -- the values a single number can take on every item. NULL draws one whole
# number per row from it; an explicit value must be a whole number in it (out-of-range is
# a typed error, not silently clipped).
sim_resolve_value <- function(value, n_rows, mins, maxs, call) {
  lo <- max(mins)
  hi <- min(maxs)
  if (lo > hi) {
    cier_abort(
      "cier_error_input",
      c("No single value lies in every item's range.",
        "x" = "The achievable common range [{lo}, {hi}] is empty.",
        "i" = "Use {.code anchor = \"position\"} on a heterogeneous battery."),
      data = list(arg = "value"), call = call
    )
  }
  if (is.null(value)) {
    return(lo + sample.int(hi - lo + 1L, n_rows, replace = TRUE) - 1L)
  }
  ok <- is_finite_whole(value) && all(value >= lo) && all(value <= hi) &&
    (length(value) %in% c(1L, n_rows))
  if (!ok) {
    cier_abort(
      "cier_error_input",
      c("{.arg value} must be whole number(s) in every item's range [{lo}, {hi}].",
        "i" = "A value above the smallest {.field max} or below the largest \\
               {.field min} cannot be a straightline value for the battery."),
      data = list(arg = "value"), call = call
    )
  }
  as.integer(rep_len(value, n_rows))
}

# The switched-state grid for the straightline toggle: an independent Bernoulli toggle at
# each STEP of the walk, with the held position PERSISTING between switches (cumulative
# parity, not a per-cell coin). A cell's state is the parity of the toggles up to its own
# step, so a respondent switches where they switched rather than where a column happens to
# sit. switch_prob = 1 alternates along the walk; 0 never switches.
sim_switch_states <- function(ctx, switch_prob) {
  steps <- max(ctx$offset)
  n_rows <- nrow(ctx$offset)
  if (steps < 1L || switch_prob == 0) {
    return(array(FALSE, dim(ctx$offset)))
  }
  toggles <- matrix(stats::rbinom(n_rows * steps, 1L, switch_prob), n_rows, steps)
  parity <- cbind(0L, matrixStats::rowCumsums(toggles)) %% 2L == 1L
  array(parity[cbind(rep(seq_len(n_rows), ncol(ctx$offset)),
                     as.vector(ctx$offset) + 1L)],
        dim(ctx$offset))
}

# ---- Block producers --------------------------------------------------------

# random: independent uniform draws per column, over the whole of min_j..max_j or over that
# item's own upper or lower half.
sim_block_random <- function(n_rows, mins, maxs, params = list(),
                             call = rlang::caller_env(),
                             ctx = sim_block_context(n_rows, mins, maxs)) {
  range <- params$range %||% "full"
  check_choice(range, "range", c("full", "upper", "lower"), call = call)
  if (!identical(range, "full")) {
    sim_require_two_categories(ctx, "A half-range draw", call)
  }
  bounds <- sim_half_range(mins, maxs, range)
  p <- length(mins)
  cats <- bounds$hi - bounds$lo + 1L
  out <- matrix(0L, n_rows, p)
  for (j in seq_len(p)) {
    out[, j] <- sample.int(cats[[j]], n_rows, replace = TRUE) - 1L + bounds$lo[[j]]
  }
  storage.mode(out) <- "integer"
  out
}

# item-marginal random: each column drawn with replacement from the values that item actually
# carries in the UNPERTURBED matrix. Every item mean and SD survives in expectation and only
# the covariance structure is destroyed, so nothing reading marginals can see it.
#
# THE MARGINAL COMES FROM THE MATRIX HANDED IN, NEVER FROM THE ONE BEING WRITTEN. Estimating
# it from the partly-contaminated copy would make the mechanism a function of its own output,
# and the difficulty of the resulting data would then move with prevalence for a reason that
# has nothing to do with prevalence. It is the whole column, careless rows included: the
# marginal is the item's, not the selected subset's.
sim_block_marginal <- function(n_rows, mins, maxs, params = list(),
                               call = rlang::caller_env(),
                               ctx = sim_block_context(n_rows, mins, maxs)) {
  if (is.null(ctx$source)) {
    cier_abort(
      "cier_error_input",
      c("Item-marginal replacement needs the unperturbed responses to draw from.",
        "i" = "It is a contamination mechanism: {.fn cier_contaminate} supplies them."),
      data = list(arg = "mechanism"), call = call
    )
  }
  p <- length(mins)
  out <- matrix(NA, n_rows, p)
  storage.mode(out) <- storage.mode(ctx$source)
  for (j in seq_len(p)) {
    observed <- ctx$source[, ctx$columns[[j]]]
    observed <- observed[!is.na(observed)]
    # An item nobody answered has no marginal, so its cells are written missing rather than
    # given a value no respondent ever chose.
    if (length(observed) > 0L) {
      out[, j] <- observed[sample.int(length(observed), n_rows, replace = TRUE)]
    }
  }
  out
}

# donor: respondent i's own values from a second matrix -- their answers on another occasion,
# substituted for the ones here. The only mechanism that writes values it did not invent, and
# the only one whose truth depends on a caller declaration: row i of `donor` must be the same
# person as row i here, or the changed cells record ordinary between-person variation as
# damage.
sim_block_donor <- function(n_rows, mins, maxs, params = list(),
                            call = rlang::caller_env(),
                            ctx = sim_block_context(n_rows, mins, maxs)) {
  if (is.null(ctx$donor) || is.null(ctx$rows)) {
    cier_abort(
      "cier_error_input",
      c("Same-person substitution needs a second matrix to substitute from.",
        "i" = "Pass it as {.arg donor} to {.fn cier_contaminate}: the same respondents, in \\
               the same row order."),
      data = list(arg = "donor"), call = call
    )
  }
  ctx$donor[ctx$rows, ctx$columns, drop = FALSE]
}

# The repeated category c, as a relative position on the K-step grid: "uniform" gives every
# category equal probability, "low" and "high" tilt it linearly (weights K + 1 - c and c).
# Leaving c_dist unset keeps the continuous position draw, which is a DIFFERENT distribution
# over c rather than a rounding detail -- it is uniform over the interior categories but gives
# each endpoint half the weight.
sim_draw_category_q <- function(n_rows, k_walk, c_dist) {
  weights <- switch(c_dist,
                    uniform = rep(1, k_walk),
                    low = rev(seq_len(k_walk)),
                    high = seq_len(k_walk))
  (sample.int(k_walk, n_rows, replace = TRUE, prob = weights) - 1L) / (k_walk - 1L)
}

# Read the c_dist knob. It decides how q is DRAWN, so it cannot be combined with an explicit
# q or with the value anchor: either would silently win, and which category a straightliner
# repeats is the manipulated quantity in this family.
sim_resolve_c_dist <- function(params, anchor, call) {
  c_dist <- params$c_dist
  if (is.null(c_dist)) {
    return(NULL)
  }
  check_choice(c_dist, "c_dist", c("uniform", "low", "high"), call = call)
  if (!is.null(params$q) || !identical(anchor, "position")) {
    cier_abort(
      "cier_error_input",
      c("{.arg c_dist} draws the repeated category, so it cannot be combined with \\
         {.arg q} or with {.code anchor = \"value\"}.",
        "i" = "Give the category distribution or the category, not both."),
      data = list(arg = "c_dist"), call = call
    )
  }
  c_dist
}

# straightline: each row holds one relative position (anchor = "position", q in [0, 1]
# mapped per item, drawn continuously or from the category grid `c_dist` names) or one
# constant value (anchor = "value"). switch_prob toggles to the mirrored response
# (q -> 1 - q, value -> (min + max) - v) and holds until the next switch, producing
# longstring runs.
sim_block_straightline <- function(n_rows, mins, maxs, params = list(),
                                   call = rlang::caller_env(),
                                   ctx = sim_block_context(n_rows, mins, maxs)) {
  anchor <- params$anchor %||% "position"
  check_choice(anchor, "anchor", c("position", "value"), call = call)
  c_dist <- sim_resolve_c_dist(params, anchor, call)
  switch_prob <- params$switch_prob %||% 0
  check_number(switch_prob, "switch_prob", lower = 0, upper = 1, call = call)
  p <- length(mins)
  if (identical(anchor, "position")) {
    q <- if (is.null(c_dist)) {
      sim_resolve_row_param(params$q, n_rows, stats::runif, 0, 1, FALSE, "q", call)
    } else {
      sim_draw_category_q(n_rows, sim_walk_length(ctx), c_dist)
    }
    base <- sim_ctx_grid(q, ctx)
    refl <- sim_ctx_grid(1 - q, ctx)
  } else {
    v <- sim_resolve_value(params$value, n_rows, mins, maxs, call)
    base <- matrix(v, n_rows, p)
    refl <- matrix(mins + maxs, n_rows, p, byrow = TRUE) - base
  }
  switched <- sim_switch_states(ctx, switch_prob)
  base[switched] <- refl[switched]
  storage.mode(base) <- "integer"
  base
}

# midpoint: the q = 0.5 position per item, optionally jittered by an integer
# uniform on [-jitter, +jitter] and clipped back into min_j..max_j.
sim_block_midpoint <- function(n_rows, mins, maxs, params = list(),
                               call = rlang::caller_env(),
                               ctx = sim_block_context(n_rows, mins, maxs)) {
  jitter <- params$jitter %||% 0L
  if (!is_finite_whole(jitter) || length(jitter) != 1L || jitter < 0) {
    cier_abort("cier_error_input",
               "{.arg jitter} must be a single non-negative whole number.",
               data = list(arg = "jitter"), call = call)
  }
  jitter <- as.integer(jitter)
  p <- length(mins)
  mid <- sim_ctx_grid(0.5, ctx)
  if (jitter > 0L) {
    delta <- matrix(sample.int(2L * jitter + 1L, n_rows * p, replace = TRUE) -
                      jitter - 1L, n_rows, p)
    mid <- pmin(pmax(mid + delta, ctx$mins), ctx$maxs)
  }
  storage.mode(mid) <- "integer"
  mid
}

# extreme: each cell is the per-column maximum with probability p_high, else the
# minimum -- independent across cells.
sim_block_extreme <- function(n_rows, mins, maxs, params = list(),
                              call = rlang::caller_env(),
                              ctx = sim_block_context(n_rows, mins, maxs)) {
  p_high <- params$p_high %||% 0.5
  check_number(p_high, "p_high", lower = 0, upper = 1, call = call)
  p <- length(mins)
  hi <- matrix(stats::rbinom(n_rows * p, 1L, p_high), n_rows, p)
  out <- hi * ctx$maxs + (1L - hi) * ctx$mins
  storage.mode(out) <- "integer"
  out
}

# diagonal: a cyclic ramp ((start - 1) + step * offset) mod k_j + 1, or a bounce
# (triangle-wave) ramp that climbs to that item's top category and back. The walk is per
# ITEM -- an item's ramp spans its own categories, so a staircase stays a staircase, with no
# repeated value, on the narrow and the wide items of one battery alike. `start` is a
# position on the widest item's grid and wraps on the others; it defaults to a random one.
sim_block_diagonal <- function(n_rows, mins, maxs, params = list(),
                               call = rlang::caller_env(),
                               ctx = sim_block_context(n_rows, mins, maxs)) {
  step <- params$step %||% 1L
  if (!is_finite_whole(step) || length(step) != 1L || step < 1) {
    cier_abort("cier_error_input",
               "{.arg step} must be a single positive whole number.",
               data = list(arg = "step"), call = call)
  }
  step <- as.integer(step)
  bounce <- params$bounce %||% FALSE
  check_flag(bounce, "bounce", call = call)
  sim_require_two_categories(ctx, "A diagonal", call)
  k_walk <- sim_walk_length(ctx)
  # The walk repeats every `period`: k_j for the cyclic ramp, 2*(k_j - 1) for the bounce
  # triangle wave. A step that is a multiple of EVERY item's period freezes the whole block
  # (constant columns throughout), so it is rejected; a step freezing only some items is a
  # walk that stands still on those, which is what a mixed battery makes possible.
  period <- if (bounce) 2L * (ctx$span - 1L) else ctx$span
  if (all(step %% period == 0L)) {
    cier_abort(
      "cier_error_input",
      c("{.arg step} must not be a multiple of the diagonal period \\
         ({.val {sort(unique(as.vector(period)))}}).",
        "i" = "Otherwise the diagonal collapses to a constant column."),
      data = list(arg = "step"), call = call
    )
  }
  start <- sim_resolve_row_param(
    params$start, n_rows, function(n) sample.int(k_walk, n, replace = TRUE),
    1L, k_walk, TRUE, "start", call
  )
  p <- length(mins)
  raw <- matrix(start - 1L, n_rows, p) + step * ctx$offset
  m <- raw %% period
  pos <- if (bounce) ifelse(m < ctx$span, m + 1L, 2L * ctx$span - 1L - m) else m + 1L
  out <- ctx$mins + pos - 1L
  storage.mode(out) <- "integer"
  out
}

# Default alternating positions: `period` points spread over 1..K (the high/low seesaw
# c(1, K) at period 2), or a cyclic 1..K run when period > K.
sim_alternating_default <- function(period, k) {
  if (k >= period) {
    return(as.integer(sim_round_half_up(seq.int(1, k, length.out = period))))
  }
  rep_len(seq_len(k), period)
}

# The period x p grid of raw values the walk cycles through. A vector of POSITIONS in
# 1..k_walk is mapped onto each item's own range proportionally -- position 1 is every item's
# minimum and k_walk its maximum -- which is what keeps an endpoint seesaw at the endpoints
# of every item. A period x p matrix is taken as raw values per item instead, which is how an
# adjacent PAIR stays adjacent on items of different width: a proportional map would separate
# it on the wide ones and collapse it on the narrow ones.
sim_alternating_values <- function(values, period, k_walk, mins, maxs, call) {
  p <- length(mins)
  if (is.matrix(values)) {
    return(sim_check_value_grid(values, period, mins, maxs, call))
  }
  positions <- if (is.null(values)) {
    sim_alternating_default(period, k_walk)
  } else {
    sim_check_value_positions(values, period, k_walk, call)
  }
  q <- (positions - 1L) / (k_walk - 1L)
  sim_round_half_up(matrix(mins, period, p, byrow = TRUE) +
                      q * matrix(maxs - mins, period, p, byrow = TRUE))
}

sim_check_value_grid <- function(values, period, mins, maxs, call) {
  p <- length(mins)
  distinct <- apply(values, 2L, function(column) length(unique(column)))
  ok <- is_finite_whole(values) && nrow(values) == period && ncol(values) == p &&
    all(values >= rep(mins, each = period) & values <= rep(maxs, each = period)) &&
    all(distinct >= 2L)
  if (!ok) {
    cier_abort(
      "cier_error_input",
      c("A {.arg values} matrix must be {period} x {p} whole numbers, each column \\
         inside that item's range with at least two distinct.",
        "x" = "Got {nrow(values)} x {ncol(values)}."),
      data = list(arg = "values"), call = call
    )
  }
  storage.mode(values) <- "integer"
  values
}

sim_check_value_positions <- function(values, period, k_walk, call) {
  ok <- is_finite_whole(values) && length(values) == period &&
    all(values >= 1 & values <= k_walk) && length(unique(values)) >= 2L
  if (!ok) {
    cier_abort(
      "cier_error_input",
      c("{.arg values} must be {period} positions in 1..{k_walk}, with at \\
         least two distinct.",
        "x" = "Got {length(values)} value{?s}."),
      data = list(arg = "values"), call = call
    )
  }
  as.integer(values)
}

# alternating: a cyclic walk through `values` at the given period. period d peaks the
# autocorrelation at lag d.
sim_block_alternating <- function(n_rows, mins, maxs, params = list(),
                                  call = rlang::caller_env(),
                                  ctx = sim_block_context(n_rows, mins, maxs)) {
  period <- params$period %||% 2L
  if (!is_finite_whole(period) || length(period) != 1L || period < 2) {
    cier_abort("cier_error_input",
               "{.arg period} must be a single whole number of at least 2.",
               data = list(arg = "period"), call = call)
  }
  period <- as.integer(period)
  sim_require_two_categories(ctx, "An alternation", call)
  values <- sim_alternating_values(params$values, period, sim_walk_length(ctx),
                                   mins, maxs, call)
  offset <- sim_resolve_row_param(
    params$start_offset, n_rows,
    function(n) sample.int(period, n, replace = TRUE) - 1L,
    0L, period - 1L, TRUE, "start_offset", call
  )
  p <- length(mins)
  idx <- (matrix(offset, n_rows, p) + ctx$offset) %% period + 1L
  # Column-major linear indexing into the period x p grid: cell (i, j) takes values[idx, j].
  out <- matrix(values[as.vector(idx) + period * rep(seq_len(p) - 1L, each = n_rows)],
                n_rows, p)
  storage.mode(out) <- "integer"
  out
}

# ---- Markov ------------------------------------------------------------------

# Default transition over K positions: 0.6 of staying, the rest spread uniformly -- a
# predictable but non-degenerate chain (the matched generator for cier_lazr).
sim_markov_default_transition <- function(k) {
  off <- (1 - 0.6) / (k - 1L)
  m <- matrix(off, k, k)
  diag(m) <- 0.6
  m
}

# Stationary distribution of a transition matrix (left eigenvector for eigenvalue 1),
# falling back to uniform when it is not uniquely real-positive.
sim_markov_stationary <- function(transition) {
  k <- nrow(transition)
  eig <- eigen(t(transition))
  idx <- which(abs(Re(eig$values) - 1) <= 1e-8 & abs(Im(eig$values)) <= 1e-8)
  if (length(idx) != 1L) {
    return(rep(1 / k, k))
  }
  vec <- Re(eig$vectors[, idx])
  if (sum(vec) < 0) vec <- -vec
  if (any(vec < -1e-8) || !is.finite(sum(vec)) ||
        sum(vec) <= .Machine$double.eps) {
    return(rep(1 / k, k))
  }
  vec <- pmax(vec, 0)
  vec / sum(vec)
}

sim_markov_validate_transition <- function(transition, k, call) {
  if (!is.matrix(transition) || !is.numeric(transition) ||
        nrow(transition) != k || ncol(transition) != k) {
    cier_abort("cier_error_input",
               "{.arg transition} must be a numeric {k} x {k} matrix (K = {k}).",
               data = list(arg = "transition"), call = call)
  }
  if (any(!is.finite(transition)) || any(transition < -1e-8) ||
        any(transition > 1 + 1e-8)) {
    cier_abort("cier_error_input",
               "{.arg transition} entries must be finite and lie in [0, 1].",
               data = list(arg = "transition"), call = call)
  }
  if (any(abs(rowSums(transition) - 1) > 1e-8)) {
    cier_abort("cier_error_input",
               "{.arg transition} rows must sum to 1.",
               data = list(arg = "transition"), call = call)
  }
  invisible(NULL)
}

sim_markov_validate_initial <- function(initial, k, call) {
  ok <- checkmate::test_numeric(initial, len = k, lower = -1e-8,
                                upper = 1 + 1e-8, any.missing = FALSE,
                                finite = TRUE) &&
    abs(sum(initial) - 1) <= 1e-8
  if (!ok) {
    cier_abort("cier_error_input",
               "{.arg initial} must be {k} probabilities in [0, 1] summing to 1.",
               data = list(arg = "initial"), call = call)
  }
  invisible(NULL)
}

# markov: a first-order chain over positions 1..K governed by `transition` (the first item
# drawn from `initial`), offset to min_j + state - 1. The chain steps along the PRESENTED
# sequence, so a cell takes the state the chain reached at that cell's own step -- a
# randomised layout hands a different item each step rather than re-ordering the chain, and
# a step the respondent answered outside this battery still advances it.
#
# IT REFUSES A BATTERY WHOSE ITEMS DIFFER IN WIDTH, and that is a real loss of capability
# rather than an oversight. One K x K transition matrix is one chain; making it per item
# would make it a different chain per item, and re-using it on the narrowest item's states
# would leave every wider item's upper categories unreachable -- silently, in the one place
# a caller has no way to notice.
sim_block_markov <- function(n_rows, mins, maxs, params = list(),
                             call = rlang::caller_env(),
                             ctx = sim_block_context(n_rows, mins, maxs)) {
  widths <- sort(unique(as.vector(ctx$span)))
  if (length(widths) > 1L) {
    cier_abort(
      c("cier_error_mixed_lattice", "cier_error_input"),
      c("A Markov chain needs one response width across the block.",
        "x" = "These items span {.val {widths}} categories.",
        "i" = "One transition matrix cannot govern items of different widths. On a mixed \\
               battery use a mechanism defined per item -- {.val {c('random', 'marginal', \\
               'straightline', 'alternating', 'staircase')}}."),
      data = list(arg = "transition", observed = widths), call = call
    )
  }
  k <- widths[[1L]]
  transition <- params$transition
  if (is.null(transition)) {
    transition <- sim_markov_default_transition(k)
  } else {
    sim_markov_validate_transition(transition, k, call)
  }
  initial <- params$initial
  if (is.null(initial)) {
    initial <- sim_markov_stationary(transition)
  } else {
    sim_markov_validate_initial(initial, k, call)
  }
  p <- length(mins)
  trans_cdf <- t(apply(transition, 1L, cumsum))
  trans_cdf[, k] <- 1
  init_cdf <- cumsum(initial)
  init_cdf[k] <- 1
  # The cells sitting at each step, gathered in one pass rather than by rescanning the whole
  # block once per step. Every step from 0 to the last is a level, so a step no cell sits at
  # is an empty entry that still advances the chain -- which is what a slot outside this
  # battery is.
  by_step <- split(seq_along(ctx$offset),
                   factor(ctx$offset, levels = 0:max(ctx$offset)))
  states <- matrix(1L, n_rows, p)
  current <- findInterval(stats::runif(n_rows), init_cdf) + 1L
  for (s in seq_along(by_step)) {
    if (s > 1L) {
      current <- max.col(stats::runif(n_rows) < trans_cdf[current, , drop = FALSE],
                         ties.method = "first")
    }
    cells <- by_step[[s]]
    states[cells] <- current[(cells - 1L) %% n_rows + 1L]
  }
  out <- matrix(mins, n_rows, p, byrow = TRUE) + states - 1L
  storage.mode(out) <- "integer"
  out
}

# ---- Registry / allowlist ---------------------------------------------------

# The eight recognised pattern NAMES (the weights allowlist). speeder's content is
# attentive (carelessness is timing only), so it is in the allowlist but not the content
# registry below.
sim_pattern_names <- function() {
  c("random", "straightline", "midpoint", "extreme", "diagonal",
    "alternating", "markov", "speeder")
}

# The accepted per-producer knob names (the pattern_params allowlist). Mirrors each
# producer's `params$...` reads, so a typo'd knob is a typed error rather than a
# silently-ignored default. speeder, marginal and donor take no knobs.
sim_pattern_knob_names <- function() {
  list(
    random       = "range",
    straightline = c("anchor", "q", "value", "switch_prob", "c_dist"),
    midpoint     = "jitter",
    extreme      = "p_high",
    diagonal     = c("step", "start", "bounce"),
    alternating  = c("period", "values", "start_offset"),
    markov       = c("transition", "initial"),
    speeder      = character(0L),
    marginal     = character(0L),
    donor        = character(0L)
  )
}

# The content producers, name -> block function. speeder is absent (its rows keep their
# attentive content), so sim_block_fun("speeder") is NULL; marginal and donor are here but
# not in the pattern allowlist above, because both read a second matrix that only the
# contamination layer has.
sim_pattern_registry <- function() {
  list(
    random       = sim_block_random,
    straightline = sim_block_straightline,
    midpoint     = sim_block_midpoint,
    extreme      = sim_block_extreme,
    diagonal     = sim_block_diagonal,
    alternating  = sim_block_alternating,
    markov       = sim_block_markov,
    marginal     = sim_block_marginal,
    donor        = sim_block_donor
  )
}

sim_block_fun <- function(name) {
  sim_pattern_registry()[[name]]
}
