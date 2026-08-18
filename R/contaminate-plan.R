# The contamination plan: who becomes careless, where their careless run starts, which
# arms the call produces, and which draw stream each of those decisions comes off. The
# mechanisms it plants are in R/contaminate-mechanisms.R, the truth container built from the
# plan in R/contaminate-truth.R, the public verb and its object in R/cier-contaminate.R.
#
# ONE CALL IS ONE REPLICATE OF THE WHOLE ARM FACTORIAL. The caller loops over replicates
# and the function is told which one it is producing, because the balanced target count is
# cumulative. It never holds two replicates: the consumer scores a replicate and keeps the
# summary, so returning an array of them builds a shape that is immediately reduced, at a
# cost that multiplies with the arm count.
#
# FOUR KINDS OF DRAW STREAM, AND THE SPLIT IS THE POINT. The administration orders are drawn
# on their own substreams, one per layout; each clean-row transformation family (R/perturb.R)
# on its own, keyed by family and replicate; each mechanism on its own, keyed by mechanism id
# and replicate; and the SPINE -- the careless set and the per-person onset -- is the only
# consumer of the main stream. So adding or removing an arm, a layout or a transformation
# family moves no other one's draws, exactly as adding or removing an index moves no other
# index's. Off one sequential stream, WHICH ARMS AND FAMILIES WERE REQUESTED would decide the
# result. A substream is derived from the seed, so all of this holds for a SEEDED call;
# without a seed every draw comes off the ambient stream in run order, as everywhere else in
# the package.
#
# THE MAIN STREAM IS ITSELF KEYED BY THE REPLICATE (replicate_stream_seed(), R/rng.R), so
# the spine moves from replicate to replicate exactly as the substreams do. It did not once,
# and the consequence was not a lost nicety: holding the seed and advancing the replicate
# returned the same careless respondents with the same onsets, so a loop over replicates
# measured one draw repeatedly. The replicate is a stream key at EVERY level or the level
# that misses it silently freezes.
#
# THE SPINE IS DRAWN WHETHER OR NOT AN ARM USES IT. The onset is drawn for every careless
# respondent even in a call whose every arm is at full extent, where it is inert -- so
# adding a sustained arm to a full-extent call moves nothing.
#
# THE WALK IS OVER PRESENTED POSITIONS, NOT OVER COLUMNS. A sequence-anchored mechanism takes
# one step per administered slot, so what a cell receives is decided by ITS position in the
# run and not by where its column sits in the matrix. The two agree exactly where the run
# covers consecutive slots, which is every fully-scored questionnaire; they part company where
# non-scored slots sit inside the run, and there the respondent answered those too.
#
# THE ONSET IS CONDITIONED ON A SCORED ITEM REMAINING, so its support is the respondent's
# LAST SCORED POSITION and not the administered length L. The two differ exactly when
# non-scored slots trail the sequence, and there an onset landing among them would corrupt
# nothing at all: a zero-extent draw is not a careless respondent a detector missed, it is a
# contamination that never happened, and it drags realised prevalence below the target.
# Realised e_i is then no longer exactly uniform -- it is the share of scored columns sitting
# at or past the onset, whose distribution depends on where the non-scored slots sit, and
# `$e_person` reports it. Uniform on {1/k, ..., 1} with mean (k+1)/2k survives exactly where
# L = k, which is every generated layout and every fully-scored programme.
#
# WHAT "THE LAYOUT IS INERT AT FULL EXTENT" DOES AND DOES NOT MEAN, because it is the
# free null control of a crossed call and reading it too widely would hide a harness bug
# rather than catch one. Everything that depends on WHICH CELLS were affected is identical
# across layout arms there: with e_i = 1 the same cells are affected whatever the order, so
# the applied mask, both realised extents, the corrupted presented positions and the
# selected-cell counts all agree exactly. Everything that depends on the VALUES WRITTEN does
# not, and for the same reason it does not across mechanism arms -- the changed mask is the
# one to watch, since a mechanism is defined over the presented sequence and a layout that
# reorders the sequence hands a different item each step of the walk. That is the
# manipulation rather than an artefact, and forcing the values to agree would redefine the
# mechanism. The responses themselves therefore agree only where the mechanism writes one
# value along the whole run.

# The two within-person extents. "full" affects every cell of a selected respondent, which
# makes the administration order inert -- there is no run for a layout to move. "sustained"
# draws an onset and affects every item from there to the end of the presented sequence.
contaminate_extents <- function() {
  c("full", "sustained")
}

# The number of arms a single call may build before it refuses. It clears the two crosses a
# design actually runs -- every mechanism at one layout, and three layouts by two extents --
# and refuses the full factorial of the three axes, which is dozens of arms and gigabytes.
contaminate_max_arms <- function() {
  16L
}

# ---- who becomes careless ----------------------------------------------------
#
# TWO SELECTION RULES, AND THE SECOND IS THE ONE THAT MAKES A FALSE POSITIVE COSTLY. Without
# an anchoring score carelessness is unrelated to anything a researcher reports, so deleting
# a careless respondent costs precision and nothing else. Related to a score, deleting them
# moves the mean -- upward under a positive link and downward under a negative one -- which is
# what turns a false positive from lost precision into a biased estimate. Both link signs are
# therefore first-class: supporting one would imply that screening biases means in a fixed
# direction.
#
# THE COEFFICIENT IS A LOG RELATIVE SELECTION-WEIGHT, NOT A LOGISTIC ODDS RATIO. Selection is
# a fixed-size probability-proportional-to-size draw, and in a fixed-size design the two
# differ by an amount that depends on the sampling fraction -- so `link = log(2)` is not "a
# doubling of the odds of carelessness per SD", it is only approximately that at a small
# prevalence. What is reported rather than assumed is the REALISED point-biserial between the
# standardised score and being careless, recorded in every call.

# The anchoring score, standardised. NULL where the caller named none, a supplied vector, or
# the mean of a named scale's KEYED responses -- reverse-keyed items reflected, since an
# unreflected scale mean is not the score anyone reports.
#
# IT IS TAKEN ON THE UNPERTURBED COPY, so selection cannot be contaminated by the
# transformation it is selecting for: a response style shifts the very quantity the link is
# defined against, and anchoring on the shifted copy would make the realised point-biserial a
# function of the perturbation.
contaminate_anchor <- function(anchor, unperturbed, items, n, link, call) {
  if (is.null(anchor)) {
    # A coefficient with nothing to relate carelessness TO would otherwise be a silently
    # uniform draw wearing a score-related label -- the one failure a caller could not see
    # in the output, since a uniform careless set is a perfectly ordinary careless set.
    if (!identical(as.numeric(link), 0)) {
      cier_abort(
        c("cier_error_anchor", "cier_error_input"),
        c("{.arg link} is {.val {link}}, but there is no {.arg anchor} to relate \\
           carelessness to.",
          "i" = "Name the score whose mean a screening decision would bias -- a scale in \\
                 {.arg items}, or one number per respondent."),
        data = list(arg = "anchor", observed = link), call = call
      )
    }
    return(NULL)
  }
  score <- if (is.character(anchor)) {
    contaminate_scale_score(anchor, unperturbed, items, call)
  } else {
    if (!is.numeric(anchor) || length(anchor) != n || any(!is.finite(anchor))) {
      cier_abort(
        "cier_error_input",
        c("{.arg anchor} must be one finite score per respondent, or the name of a \\
           scale in {.arg items}.",
          "x" = "Got {length(anchor)} value{?s} for {n} respondent{?s}."),
        data = list(arg = "anchor", observed = length(anchor)), call = call
      )
    }
    as.numeric(anchor)
  }
  if (any(!is.finite(score))) {
    cier_abort(
      c("cier_error_anchor", "cier_error_input"),
      c("{sum(!is.finite(score))} respondent{?s} have no anchoring score.",
        "i" = "A scale score needs at least one recorded response on that scale. Supply \\
               the score yourself if you mean something else by it."),
      data = list(arg = "anchor", observed = which(!is.finite(score))), call = call
    )
  }
  spread <- stats::sd(score)
  if (!is.finite(spread) || spread <= 0) {
    cier_abort(
      c("cier_error_anchor", "cier_error_input"),
      c("The anchoring score is constant, so nothing can be related to it.",
        "i" = "A selection weight of {.code exp(link * z)} needs the score to vary."),
      data = list(arg = "anchor"), call = call
    )
  }
  (score - mean(score)) / spread
}

# The mean keyed response over the named scales. Keying is read HERE and nowhere else in the
# contamination path: a mechanism is applied to raw categories and must give the same result
# whether or not `items` declares keying, but a scale score that ignores keying is not the
# score whose mean a screening decision biases.
contaminate_scale_score <- function(anchor, unperturbed, items, call) {
  scales <- items$scales
  if (is.null(scales)) {
    cier_abort(
      c("cier_error_anchor", "cier_error_input"),
      c("{.arg anchor} names a scale, but {.arg items} declares no {.field scale} column.",
        "i" = "Pass the score itself as one number per respondent instead."),
      data = list(arg = "anchor", observed = anchor), call = call
    )
  }
  # Named but empty is refused here rather than left to produce a mean over no columns, which
  # would arrive as "these respondents have no anchoring score" and point at the data.
  if (length(anchor) == 0L || anyNA(anchor)) {
    cier_abort(
      c("cier_error_anchor", "cier_error_input"),
      c("{.arg anchor} names no scale.",
        "i" = "Name one or more of {.val {names(scales)}}, or pass the score itself as \\
               one number per respondent."),
      data = list(arg = "anchor", observed = anchor), call = call
    )
  }
  reject_unknown_keys(anchor, names(scales), "anchor", "scale", call)
  cols <- sort(unique(unlist(scales[anchor], use.names = FALSE)))
  keyed <- unperturbed[, cols, drop = FALSE]
  flip <- items$reverse_keyed[cols]
  # Asked of the ANCHORED columns only: a hole elsewhere in the key cannot move this mean.
  assert_keying_declared(
    flip, "A scale-score anchor",
    "Declare those items' polarity, or pass the anchoring score itself as one number
     per respondent.",
    at = cols, call = call
  )
  if (any(flip)) {
    reflect <- matrix(items$min[cols] + items$max[cols], nrow(keyed), length(cols),
                      byrow = TRUE)
    keyed[, flip] <- reflect[, flip, drop = FALSE] - keyed[, flip, drop = FALSE]
  }
  rowMeans(keyed, na.rm = TRUE)
}

# Draw `target` respondents out of `pool`. With no anchoring score this is a simple random
# sample. With one it is Efraimidis-Spirakis: draw U_i, form K_i = -log(U_i) / exp(link * z_i)
# and take the `target` smallest -- a probability-proportional-to-size sample without
# replacement in one vectorised statement, no rejection loop.
#
# THE KEYS ARE RANKED IN THE LOG DOMAIN, which is the identical ranking (log is monotone) and
# is total: exp(link * z) overflows to Inf on a large coefficient and an extreme score, and
# there -log(U) / Inf is 0 for every such respondent at once, so the ranking among them would
# be decided by nothing.
#
# THE TWO RULES ARE NOT THE SAME DRAW. At link = 0 the race is a uniform sample without
# replacement, so the two agree in distribution -- but the race consumes one variate per
# eligible respondent and the simple sample consumes `target` indices, so a call that names an
# anchor never reproduces one that does not, at any seed.
contaminate_select <- function(pool, target, z, link) {
  if (target <= 0L) {
    return(integer(0L))
  }
  if (is.null(z)) {
    return(sort(pool[sample.int(length(pool), target)]))
  }
  keys <- log(-log(stats::runif(length(pool)))) - link * z[pool]
  sort(pool[order(keys)[seq_len(target)]])
}

# The realised point-biserial between the anchoring score and being careless -- the quantity
# the link is reported through, because the coefficient itself is not a correlation and not an
# odds ratio. NA where no score was named, and where a draw left every respondent on one side.
contaminate_point_biserial <- function(z, careless) {
  if (is.null(z) || all(careless) || !any(careless)) {
    return(NA_real_)
  }
  as.numeric(stats::cor(z, as.numeric(careless)))
}

# The target careless count in replicate t: floor(t*n*pi) - floor((t-1)*n*pi). Cumulative
# rather than round(n*pi) every time, so the count differs between replicates by one where
# n*pi is fractional and the average realised prevalence converges to pi instead of rounding
# the same way forever.
contaminate_target_count <- function(n, prevalence, replicate) {
  as.integer(floor(replicate * n * prevalence) -
               floor((replicate - 1) * n * prevalence))
}

# Which respondents may be selected. A row recording FEWER positions than the rest of the
# sample cannot carry a run over the columns it says nothing about, so its realised extent
# sags below what was asked for and nothing says so: `unrecorded_rows` decides whether that
# is an error or an exclusion, and an exclusion is taken BEFORE selection so the target
# count is still met exactly.
#
# A COLUMN NOBODY RECORDS IS A DIFFERENT GAP and is not this one. It shortens the run for
# every respondent equally, which is a property of what the programme exported rather than of
# any one person, and it is visible in the realised extent -- so it is reported there rather
# than refused here.
#
# NEITHER APPLIES WHERE EVERY ARM IS AT FULL EXTENT: there the order is inert, so a row with
# an unrecorded position is fully contaminable and excluding it would shrink the sample for
# no reason. The pool is decided once for the whole call, since every arm shares one careless
# set -- so a call mixing extents takes the rule that protects the sustained arm.
contaminate_pool <- function(orders, extents, unrecorded_rows, n, call) {
  short <- logical(n)
  for (order in orders) {
    coverage <- order$coverage
    if (!is.null(coverage)) {
      short <- short | (coverage$by_row < coverage$columns)
    }
  }
  if (!any(short) || all(extents == "full")) {
    return(seq_len(n))
  }
  rows <- which(short)
  if (identical(unrecorded_rows, "error")) {
    cier_abort(
      c("cier_error_unrecorded_rows", "cier_error_input"),
      c("{length(rows)} respondents record fewer administration positions than the rest \\
         of the sample, so a careless run cannot cover their whole sequence.",
        "x" = "Affected rows: {.val {utils::head(rows, 5L)}}.",
        "i" = "{.code unrecorded_rows = \"exclude\"} drops them from the eligible pool \\
               before selection, so the careless count is still met exactly."),
      data = list(arg = "unrecorded_rows", observed = rows), call = call
    )
  }
  setdiff(seq_len(n), rows)
}

# Draw the spine: which respondents become careless, and where each one's run starts in the
# PRESENTED sequence. The onset is uniform on 1..t_max, that respondent's last scored
# position, and the run reaches the end of the sequence -- so on a mask whose scored columns
# fill it the realised per-person extent is uniform on {1/k, ..., 1} with mean (k+1)/2k. A
# per-person presentation order is a permutation of the same columns, so it moves which
# cells the run lands on and not how many.
contaminate_spine <- function(n, pool, target, t_max, len, z, link, call) {
  if (target > length(pool)) {
    cier_abort(
      c("cier_error_prevalence", "cier_error_input"),
      c("{target} careless respondents were asked for, but only {length(pool)} are \\
         eligible.",
        "i" = "Every excluded row is one an administration order records less of than \\
               the rest of the sample. Lower {.arg prevalence}, or record those \\
               positions."),
      data = list(arg = "prevalence", expected = target, observed = length(pool)),
      call = call
    )
  }
  rows <- contaminate_select(pool, target, z, link)
  # Drawn here rather than through the generator's span draw, which takes one bound for the
  # whole sample where t_max is per respondent. One draw each, in row order and off the same
  # index draw the vectorised call makes -- so a sample whose t_max is one number throughout
  # takes the identical onsets, and only a sequence with slots past the last scored one moves.
  careless <- logical(n)
  careless[rows] <- TRUE
  onset <- rep(NA_integer_, n)
  offset <- rep(NA_integer_, n)
  onset[rows] <- vapply(t_max[rows], function(bound) sample.int(bound, 1L), integer(1L))
  offset[rows] <- len
  list(careless = careless, onset = onset, offset = offset, rows = rows)
}

# The digest of the realised draw set. Common random numbers cannot be VERIFIED without
# one: two runs agreeing on their outputs is weaker evidence than two runs agreeing on what
# they drew, and it is the shared draws -- not the shared outputs -- that make a paired
# contrast carry no Monte-Carlo difference between its arms. Whole numbers throughout, so no
# rounding is needed for portability.
contaminate_digest <- function(spine, len, replicate) {
  rlang::hash(list(rows = spine$rows, onset = spine$onset[spine$rows],
                   offset = spine$offset[spine$rows], length = len,
                   replicate = as.integer(replicate)))
}

# ---- the arm factorial -------------------------------------------------------

# One row per combination of mechanism, extent and layout, mechanism varying fastest. The
# arm name is the three levels joined, so a caller reads what an arm is off its name.
contaminate_grid <- function(mechanisms, extents, layouts) {
  grid <- expand.grid(mechanism = mechanisms, extent = extents, layout = layouts,
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grid$arm <- paste(grid$mechanism, grid$extent, grid$layout, sep = "/")
  grid
}

# Roughly what the arms will hold: the shared clean copy, plus per arm a response matrix,
# two cell masks and the per-cell mechanism identifier. Reported BEFORE anything is
# allocated, because a crossed call that is going to exhaust memory should say so while it
# still can.
contaminate_allocation <- function(n_arms, n, k) {
  cells <- as.double(n) * k
  (cells * 8 + n_arms * cells * 24) / 1048576
}

# Refuse an unbounded cross rather than honouring it silently, and say what was refused: a
# guard that names the arm count and the allocation is also the cheapest way to teach that
# the design is meant to be run one axis at a time against a reference level.
contaminate_check_arms <- function(grid, n, k, max_arms, call) {
  n_arms <- nrow(grid)
  megabytes <- round(contaminate_allocation(n_arms, n, k), 1)
  if (n_arms > max_arms) {
    cier_abort(
      c("cier_error_too_many_arms", "cier_error_input"),
      c("{n_arms} arms were asked for, above the {max_arms} this call builds.",
        "x" = "They would hold about {megabytes} MB of responses and cell masks.",
        "i" = "Cross one axis at a time against a reference level, or raise \\
               {.arg max_arms} if you mean it."),
      data = list(arg = "max_arms", observed = n_arms, expected = max_arms,
                  megabytes = megabytes), call = call
    )
  }
  if (n_arms > 1L) {
    cier_inform(
      "cier_message_contaminate_arms",
      "Building {n_arms} arms over {n} respondent{?s} x {k} item{?s} \\
       (about {megabytes} MB).",
      data = list(n_arms = n_arms, megabytes = megabytes)
    )
  }
  invisible(n_arms)
}

# ---- the administration orders -----------------------------------------------

# The order-list settings, which are what tells ONE order spec from a SET of layout arms.
# A list carrying any of them is one order; any other named list is one arm per element. A
# list mixing the two is a typed error from the spec validator rather than a silent choice
# between the two readings.
contaminate_order_settings <- function() {
  c("position", "length", "rule", "per", "blocks", "seed")
}

# Split the `order` argument into named layout arms. A cier_data contributes the order it
# was prepared with, so a contaminated replicate can be laid out exactly as a real
# programme was.
contaminate_order_arms <- function(order) {
  if (inherits(order, "cier_data")) {
    return(list(prepared = order$order))
  }
  if (is.list(order) && !inherits(order, "cier_order") &&
        !any(names(order) %in% contaminate_order_settings())) {
    return(order)
  }
  list(order)
}

# Resolve one layout, on its own substream. Keyed by the layout's label and the replicate,
# so a generated order takes ZERO draws from the main stream -- the careless set and the
# onsets are then bit-identical across layout arms, which is what makes the layout contrast
# carry no Monte-Carlo difference between its levels. Two replicates at one seed would
# otherwise share an order, hence the replicate in the key.
contaminate_order <- function(spec, items, responses, label, seed, replicate, call) {
  key <- sprintf("contaminate_order:%s:%d", label, as.integer(replicate))
  stream <- if (is.null(seed)) NULL else derive_stream_seed(seed, key)
  order <- with_local_seed(stream, function() {
    resolve_order(spec, items, !is.null(items[["order"]]), responses, call)
  })
  if (identical(order$mode, "lost")) {
    cier_abort(
      c("cier_error_order_lost", "cier_error_input"),
      c("A careless run cannot be planted in a sequence that is not named.",
        "x" = "{.arg order} is {.val lost}, which says the presentation order was \\
               randomised and never recorded.",
        "i" = "{.val lost} describes data you already have; here, name the order the \\
               responses were planted in -- or leave {.arg order} at {.code NULL} for \\
               the stored column order."),
      data = list(arg = "order", observed = "lost"), call = call
    )
  }
  order
}

# What each layout arm is called. Read before anything is resolved, so the arm count can be
# reported and refused before a single position matrix is allocated -- which is why the
# default label says where the order CAME FROM rather than what it turned out to be. An
# unnamed set is labelled by position.
contaminate_order_labels <- function(arms, items) {
  labels <- names(arms)
  if (!is.null(labels) && all(nzchar(labels))) {
    return(labels)
  }
  if (length(arms) > 1L) {
    return(paste0("layout", seq_along(arms)))
  }
  if (!is.null(arms[[1L]])) {
    return("order")
  }
  if (is.null(items[["order"]])) "columns" else "items"
}

# Resolve every layout the call asks for, labelled.
contaminate_orders <- function(arms, labels, items, responses, seed, replicate, call) {
  out <- vector("list", length(arms))
  names(out) <- labels
  for (i in seq_along(arms)) {
    out[[i]] <- contaminate_order(arms[[i]], items, responses, labels[[i]], seed,
                                  replicate, call)
  }
  out
}

# The item -> position mask an arm plants over, as an n x k matrix, with the administered
# sequence length L. A fixed order is the identity: every column was shown in its own slot.
contaminate_positions <- function(order, n, k) {
  len <- order$length %||% k
  position <- order$position
  if (is.null(position)) {
    return(list(position = matrix(seq_len(k), n, k, byrow = TRUE), length = k,
                complete = TRUE))
  }
  if (!is.matrix(position)) {
    position <- matrix(position, n, k, byrow = TRUE)
  }
  list(position = position, length = len,
       complete = !anyNA(position) && identical(as.integer(len), as.integer(k)))
}

# t_max, the last SCORED position in each respondent's sequence: the largest position their
# mask records, which is L only where nothing non-scored trails. This and not L is what the
# onset is drawn over (see the header).
#
# Taken as the MINIMUM over the crossed layouts, because the onset is one presented position
# shared by every arm: a draw leaving a scored item in one layout and none in another would
# zero that arm's extent alone, which is a hole in the paired contrast rather than a
# manipulation of it. Same rule as the eligible pool -- a crossed call takes the bound that
# protects every arm. A row whose mask records nothing falls back to the sequence length,
# since nothing says where its scored items sat; it can only be selected where every arm is
# at full extent, which is where the onset is inert.
contaminate_t_max <- function(positions, n) {
  out <- rep(NA_integer_, n)
  for (pos in positions) {
    largest <- suppressWarnings(matrixStats::rowMaxs(pos$position, na.rm = TRUE))
    largest[!is.finite(largest)] <- pos$length
    out <- pmin(out, as.integer(largest), na.rm = TRUE)
  }
  out
}

# ---- planting ----------------------------------------------------------------

# The columns an arm affects in respondent i, in the order they were PRESENTED -- which is
# the order a sequence-anchored mechanism walks. A column whose position was not recorded
# sorts last and keeps its stored order: it was affected (at full extent every cell is), but
# nothing says where in the walk it sat.
contaminate_row_columns <- function(applied_row, position_row) {
  cols <- which(applied_row)
  cols[order(position_row[cols], na.last = TRUE)]
}

# Each affected cell's step along the walk: its presented position, counted from the first
# position this run touched. Where the run covers consecutive slots this is 0, 1, 2, ... and
# the block is written exactly as a column-order walk would write it -- but where non-scored
# slots sit INSIDE the run, the respondent answered them too, so the walk moved on while this
# battery's columns did not, and an alternation resumes out of phase. Reading the offsets
# rather than the column index is what makes that true instead of assumed.
#
# A column whose position nobody recorded has no step, so it takes the ones after the last
# recorded step, in the stored order it already sorts into: something was answered there, and
# the only thing not known is where.
#
# THE WALK IS COUNTED FROM THE FIRST SCORED POSITION IT TOUCHED, not from the onset slot. The
# two differ only when non-scored slots sit between the onset and the first scored item, and
# counting from the onset would leave a walk that starts at a fixed category starting
# somewhere else depending on where the onset landed -- so the sequence it writes on the
# scored items would no longer be one sequence, and a reference value computed for it would
# no longer be one number.
contaminate_walk_offset <- function(block) {
  offset <- block - suppressWarnings(matrixStats::rowMins(block, na.rm = TRUE))
  gaps <- is.na(offset)
  if (any(gaps)) {
    largest <- suppressWarnings(matrixStats::rowMaxs(offset, na.rm = TRUE))
    largest[!is.finite(largest)] <- -1L
    filled <- largest + matrixStats::rowCumsums(gaps + 0L)
    offset[gaps] <- filled[gaps]
  }
  storage.mode(offset) <- "integer"
  offset
}

# Write each affected respondent's run with the arm's mechanism, and report which mechanism
# each of them got -- one id for everybody except a mixture, which draws one per person.
# Rows whose affected column vector and mechanism are identical are produced together: on a
# shared order that is every row sharing an onset, and on a per-respondent order it is
# usually one row, which is the cost of a design that gives everybody their own sequence.
#
# THE MECHANISM READS THE CLEAN COPY, NEVER THE MATRIX IT IS WRITING. An item-anchored
# mechanism draws from its item's own marginal, and estimating that from the partly-written
# copy would make it a function of its own output -- the same call would then plant a
# different distribution at a different prevalence, for a reason that has nothing to do with
# prevalence. The source is fixed before the first group is written and never re-read.
#
# THE STORAGE MODE OF THE CLEAN COPY IS KEPT. Forcing the result to integer would make the
# restoration identity -- put the changed cells back and the clean copy returns -- fail on a
# double matrix for a reason that has nothing to do with contamination.
contaminate_apply <- function(clean, items, applied, rows, position, mechanism, params,
                              donor, call) {
  x <- clean
  if (length(rows) == 0L) {
    return(list(responses = x, mechanism = character(0L)))
  }
  columns <- lapply(rows, function(i) {
    contaminate_row_columns(applied[i, ], position[i, ])
  })
  # Drawn over the affected rows in one call, before anything is grouped, so which respondent
  # gets which member does not depend on how the run happened to split into blocks.
  assigned <- contaminate_draw_mixture(mechanism, length(rows))
  key <- paste(vapply(columns, paste, character(1L), collapse = ","), assigned, sep = "\r")
  # First-appearance level order, not split()'s locale-sorted default: each group consumes
  # RNG, so a sorted order would make seeded output differ across machines.
  groups <- split(seq_along(rows), factor(key, levels = unique(key)))
  for (grp in groups) {
    cols <- columns[[grp[[1L]]]]
    spec <- contaminate_resolve_mechanism(assigned[[grp[[1L]]]], params,
                                          items$min[cols], items$max[cols])
    ctx <- sim_block_context(
      length(grp), items$min[cols], items$max[cols], columns = cols, source = clean,
      rows = rows[grp], donor = donor,
      offset = contaminate_walk_offset(position[rows[grp], cols, drop = FALSE])
    )
    x[rows[grp], cols] <- spec$producer(length(grp), items$min[cols], items$max[cols],
                                        spec$params, call, ctx)
  }
  list(responses = x, mechanism = assigned)
}
