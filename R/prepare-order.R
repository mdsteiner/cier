# The administration order a cier_data carries: what cier knows about the sequence each
# respondent was shown, the matrix that sequence implies, and the two layout statistics it
# reports. The other derived parts are in R/prepare-data.R, the feasibility half in
# R/prepare-design.R, the object and its print method in R/cier-prepare.R.
#
# A MASK, not a permutation. Presentation is randomised per person on most real
# instruments, and recorded per person wherever it is recorded at all, so one order for the
# whole data set cannot represent it -- and scoring the stored column order there counts
# runs nobody experienced.
#
# THE TWO LAYOUT STATISTICS PART COMPANY UNDER PARTIAL COVERAGE, and the reason is not
# symmetry. INTERLEAVING is a shape statistic of the covered sub-block, so it is legitimately
# taken on that block and labelled with its scope. E[e_s] is WITHHELD there, because its
# denominator lives outside the block: it is t_max, the respondent's LAST SCORED POSITION,
# and a column recording no position may have been administered anywhere after the largest
# one that does -- so the quantity is bounded rather than identified, and an endpoint of that
# bound printed as a point value is the reading a user cannot correct for. That is the
# REFUSAL half of the abstention doctrine: no number, and a reason.
#
# t_max AND NOT L IS E[e_s]'S DENOMINATOR, because the careless onset is conditioned on a
# scored item remaining. L is the onset's SUPPORT and the two coincide only where nothing
# non-scored trails. Both reference points the interleaving figure is read against are
# likewise computed rather than quoted: they depend on the scale lengths, and a literal
# reports a design sitting exactly on its own randomisation expectation as one that failed to
# randomise.
#
# THE INTERLEAVING FIGURE IS A STATEMENT ABOUT AN ORDER AND A GROUPING TOGETHER. It is
# computed over `items$scale`: the labels decide what a run is, and K enters
# (runs - K)/(J - K) directly, so ONE administration order over ONE item set spans the whole
# range under different groupings -- twelve items in stored order score 0.000 grouped into
# four consecutive three-item scales and 1.000 grouped into four scales that take every
# fourth item, at the same K and the same scale lengths. The statistic is behaving correctly:
# "how far apart are the scales presented" is only a question once the scales are named. The
# consequence is for whoever quotes it. The print keeps the scale count and both recomputed
# reference points on the line, so the figure IS readable where it stands; what it does not
# record is which items sit in which scale, so the number cannot be compared across designs
# or carried away from the `items$scale` it was taken under.
#
# There is NO exported constructor, and that is a decision rather than an omission. The one
# order error no validator can catch is the ORIENTATION FLIP: a caller hands "position p
# held item q" where cier expects "item j was shown at position p", and when both are
# permutations of 1:k the two are indistinguishable as data, so what comes back is a valid
# object scoring a sequence nobody saw. The defence against it is print()'s decoded
# sequence (design_order_lines), which no constructor would have added.

# The order as prepared: one internal object, whatever shape the caller declared it in.
#
#   $mode        "fixed" (the stored column order is the administered one) | "recorded" |
#                "lost" (randomised and never exported, which only the caller can know)
#   $position    NULL under "fixed" and "lost"; otherwise the ON-SCREEN POSITION AT WHICH
#                EACH COLUMN WAS SHOWN -- item to position, which is items$order's own
#                orientation. A length-k integer vector is one order shared by everyone; an
#                n x k integer matrix is one order per respondent.
#   $length      L, the administered sequence length: DECLARED where the caller knows it,
#                and otherwise inferred as at least k, since every scored column held a slot,
#                and at least the largest position recorded -- which is a lower bound on the
#                administered length rather than the length itself.
#   $coverage    list(cells, columns, by_row): how much of the mask was recorded. NULL
#                where there is no mask to cover.
#   $provenance  How it arrived: "recorded" (positions as given), "joined" (matched to the
#                response columns by name), "partial" (positions with gaps) or "declared"
#                (a mode or a rule, not a record).
new_cier_order <- function(mode, position = NULL, length = NULL, coverage = NULL,
                           provenance = "declared") {
  structure(list(mode = mode, position = position, length = length,
                 coverage = coverage, provenance = provenance),
            class = "cier_order")
}

# Whether one order was shared by the whole sample or drawn per respondent. Read off the
# SHAPE and never off the content, and reported separately from `$mode`, because one random
# mix fixed for everybody is not a randomised design: the second moment is the whole point
# of one and absent from the other, and "recorded" alone does not tell them apart.
order_per <- function(order) {
  if (is.null(order$position)) {
    NA_character_
  } else if (is.matrix(order$position)) {
    "respondent"
  } else {
    "sample"
  }
}

# Whether the recorded order IS the stored column order -- the case worth catching, since
# cier scores the columns it is handed. NA where the question has no single answer: an
# order that was never recorded, and a per-respondent one, where it is a fact about each
# respondent rather than about the design.
order_matches_columns <- function(order, k) {
  if (is.null(order$position) || is.matrix(order$position)) {
    NA
  } else {
    identical(order$position, seq_len(k))
  }
}

# The covered sub-block: the columns some respondent records a position for. Whole columns
# with no position for anybody are a gap every respondent shares, so they leave one shorter
# but consistent sequence rather than a per-respondent one.
order_covered_columns <- function(position) {
  if (is.matrix(position)) colSums(!is.na(position)) > 0L else !is.na(position)
}

# ---- resolving the argument --------------------------------------------------

# What `order` and `items` between them say about administration order. The two cannot both
# speak: an `order` column records the order item by item, so declaring anything alongside
# it is a contradiction rather than a preference, and the caller is told rather than having
# one of the two silently win. Resolved from the column's PRESENCE and before it is
# validated, so a caller who has declared an order and also carries a malformed column is
# told the two contradict rather than to repair a column they are about to drop.
resolve_order <- function(order, items, has_order_column, responses, call) {
  n <- nrow(responses)
  k <- ncol(responses)
  if (is.null(order)) {
    if (!has_order_column) {
      return(new_cier_order("fixed", length = k))
    }
    return(order_recorded(check_items_order(items, n, k, call = call)))
  }
  if (has_order_column) {
    cier_abort(
      "cier_error_input",
      c("{.arg order} contradicts the {.field order} column on {.arg items}.",
        "x" = "{.arg items} records each item's position in administration, so the \\
               order is recorded.",
        "i" = "Drop whichever of the two does not describe how the survey ran."),
      data = list(arg = "order", observed = order), call = call
    )
  }
  if (inherits(order, "cier_order")) {
    return(order_reprepared(order, responses, call))
  }
  if (is.character(order)) {
    return(order_declared(order, k, call))
  }
  # A frame of positions is the shape an export arrives in, and it is a list -- so it is
  # taken as the positions it holds before the list branch reads it as a settings list and
  # rejects the item names as unknown settings.
  if (is.data.frame(order)) {
    order <- order_from_frame(order, colnames(responses), call)
  }
  if (is.numeric(order)) {
    return(order_recorded(order_validate(order, responses, order_declared_length(order),
                                         call = call)))
  }
  if (is.list(order)) {
    return(order_from_spec(order, items, responses, call))
  }
  cier_abort(
    "cier_error_input",
    c("{.arg order} must be {.code NULL}, {.code \"fixed\"}, {.code \"lost\"}, item \\
       positions as a vector, matrix or data frame, or a list carrying a rule.",
      "x" = "Got {.cls {class(order)}}.",
      "i" = "A recorded display order is one entry per item, holding the position that \\
             item was shown at."),
    data = list(arg = "order", observed = class(order)), call = call
  )
}

# One column of positions per item, as a survey platform exports it. Refused by column
# rather than by matrix, because the usual mistake is an identifier or a label riding along
# with the positions, and "positions must be whole numbers" cannot say which column carried
# one.
#
# A FRAME IS ALWAYS NAMED, and its names are usually the export's own variable names rather
# than the item names. So they are kept only where they identify response columns -- which
# is what lets a narrow export be matched by name -- and dropped where they identify none,
# leaving a full-width frame to bind positionally as an unnamed matrix does.
order_from_frame <- function(order, target, call) {
  bad <- names(order)[!vapply(order, is.numeric, logical(1L))]
  if (length(bad) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg order} carries {length(bad)} column{?s} that {?is/are} not numeric: \\
         {.val {utils::head(bad, 5L)}}.",
        "i" = "An order frame holds one position column per item and nothing else; drop \\
               the identifier and label columns."),
      data = list(arg = "order", observed = bad), call = call
    )
  }
  position <- as.matrix(order)
  if (!any(colnames(position) %in% target)) {
    colnames(position) <- NULL
  }
  attr(position, "admin_length") <- order_declared_length(order)
  position
}

# A declared mode: everything the data cannot record for itself, which is the vocabulary
# minus "recorded".
order_declared <- function(order, k, call) {
  declarable <- setdiff(cier_order_modes(), "recorded")
  if (!rlang::is_string(order) || !order %in% declarable) {
    cier_abort(
      "cier_error_input",
      c("{.arg order} must be {.code NULL}, {.code \"fixed\"} or {.code \"lost\"}.",
        "i" = "{.code \"lost\"} says presentation was randomised and never exported. \\
               An order you DID record goes in an integer {.field order} column on \\
               {.arg items}, or in {.arg order} itself as one position per item."),
      data = list(arg = "order", observed = order), call = call
    )
  }
  new_cier_order(order, length = if (identical(order, "fixed")) k)
}

# A prepared object's own `$order`, handed back -- so preparing the same data twice, or
# preparing what another verb hands back, needs no re-declaration. RE-VALIDATED rather than
# trusted, because a caller can edit the field and the fingerprint exists precisely because
# they can; its provenance is carried through, since re-validating a joined order
# positionally would relabel it as one recorded for every column.
order_reprepared <- function(order, responses, call) {
  if (is.null(order$position)) {
    return(order_declared(order$mode, ncol(responses), call))
  }
  out <- order_recorded(order_validate(order$position, responses, order$length,
                                       call = call))
  # `%||%` rather than a bare assignment: assigning NULL would DELETE the field, and the
  # print branch switches on it.
  out$provenance <- order$provenance %||% out$provenance
  out
}

# A validated mask, with the provenance labelled. "joined" is how it arrived rather than how
# complete it is: an order matched to the response columns by name must not print with the
# confidence of one recorded for every column.
#
# "partial" IS ABOUT GAPS IN THE MASK AND NOT ABOUT L. A sequence longer than the response
# block is the ordinary case -- items were administered and never exported -- and it leaves
# every scored column's position recorded, so labelling it partial would report a complete
# record as an incomplete one. The unclaimed slots are their own line in print().
order_recorded <- function(validated) {
  position <- validated$position
  k <- if (is.matrix(position)) ncol(position) else length(position)
  coverage <- validated$coverage
  provenance <- if (isTRUE(validated$joined)) {
    "joined"
  } else if (all(coverage$by_row == k)) {
    "recorded"
  } else {
    "partial"
  }
  new_cier_order("recorded", position = position, length = validated$length,
                 coverage = coverage, provenance = provenance)
}

# How much of the mask was recorded: the cells carrying a position, the columns carrying one
# for anybody, and the per-row count over those columns. `by_row` is what tells the two kinds
# of gap apart -- a row short of `columns` is missing an order the rest of the sample has,
# which is the case that withdraws the sequence indices for that respondent alone.
order_coverage <- function(position, n) {
  recorded <- !is.na(position)
  covered <- order_covered_columns(position)
  by_row <- if (is.matrix(recorded)) {
    as.integer(rowSums(recorded[, covered, drop = FALSE]))
  } else {
    rep(sum(covered), n)
  }
  list(cells = sum(recorded), columns = sum(covered), by_row = by_row)
}

# ---- the position contract ---------------------------------------------------

# The administered sequence length a caller declared beside their positions. L is a fact
# about the questionnaire rather than about the export, so every input form can state it: a
# list spec carries `length`, and the two forms with no list to put it in -- a bare vector or
# matrix, and the `order` column on `items` -- carry an `admin_length` attribute on the
# positions themselves. Absent, L is INFERRED from the largest position recorded, which is a
# LOWER BOUND on the administered length rather than the length: the two differ exactly when
# the last slots are unrecorded, which is when the difference matters most.
order_declared_length <- function(position) {
  attr(position, "admin_length", exact = TRUE)
}

# Validate a supplied order. Column alignment first, so a mask naming a subset of the
# response columns is placed before it is measured against them.
order_validate <- function(position, responses, declared_length = NULL, arg = "order",
                           call = rlang::caller_env()) {
  aligned <- order_align(position, colnames(responses), arg, call)
  c(check_order_positions(aligned$position, nrow(responses), ncol(responses),
                          declared_length, arg, call),
    list(joined = aligned$joined))
}

# Place a named order against the response columns. A recorded display order names the items
# whose positions were exported, which on a real instrument can be a subset -- so a named
# order is MATCHED and padded with NA rather than bound by position, and the count of
# columns matched is what keeps it from printing as a complete record. An unnamed order binds
# positionally, as every other per-item input to cier does.
order_align <- function(position, target, arg, call) {
  supplied <- if (is.matrix(position)) colnames(position) else names(position)
  if (is.null(supplied) || is.null(target) || identical(supplied, target)) {
    return(list(position = position, joined = FALSE))
  }
  stray <- setdiff(supplied, target)
  if (length(stray) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg {arg}} names {length(stray)} item{?s} that {?is/are} not a column of \\
         {.arg responses}: {.val {utils::head(stray, 5L)}}.",
        "i" = "A named order is matched to the response columns by name, so every \\
               name it carries must be one of them."),
      data = list(arg = arg, observed = stray), call = call
    )
  }
  # A repeated name is refused rather than matched. Both copies would land on the one
  # column the name picks out, so the later one would overwrite the earlier and the
  # positions it carried would be dropped without a word -- silently scoring a sequence
  # that is neither of the two the caller supplied.
  twice <- unique(supplied[duplicated(supplied)])
  if (length(twice) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg {arg}} names {cli::qty(twice)}item{?s} {.val {utils::head(twice, 5L)}} \\
         more than once.",
        "i" = "A named order is matched by name, so one name cannot stand for two \\
               columns of positions."),
      data = list(arg = arg, observed = twice), call = call
    )
  }
  filled <- matrix(NA_integer_, if (is.matrix(position)) nrow(position) else 1L,
                   length(target))
  filled[, match(supplied, target)] <- position
  list(position = if (is.matrix(position)) filled else drop(filled), joined = TRUE)
}

# What a recorded order must satisfy: within a row the non-NA entries are DISTINCT POSITIVE
# WHOLE NUMBERS. They need NOT be a permutation of 1:k, and each of the three relaxations is
# forced by data that exists -- a cell is NA where a person's position for an item was not
# recorded, whole columns may carry no position at all where a programme exported positions
# for only some of its items, and a position may EXCEED k where an item was administered and
# its responses were never exported. A permutation-of-1:k contract is a typed error on every
# recorded order in the archived corpus.
#
# Returns the positions with L, the administered sequence length: at least k, because every
# scored column occupied a slot, and at least the largest position recorded.
check_order_positions <- function(position, n, k, declared_length = NULL, arg = "order",
                                  call = rlang::caller_env()) {
  header <- if (identical(arg, "items")) {
    "The {.field order} column on {.arg items} must give each item's position in \\
     administration."
  } else {
    "{.arg order} must give each item's position in administration."
  }
  refuse <- function(...) {
    cier_abort(
      "cier_error_input",
      c(header, ...,
        "i" = "One whole number per item, distinct within a respondent, {.code NA} \\
               where a position was not recorded. It need not be a permutation of \\
               {.code 1:{k}}: a position may exceed it where an item was administered \\
               and its responses were never exported."),
      data = list(arg = arg, observed = position), call = call
    )
  }
  if (is.matrix(position)) {
    if (!identical(dim(position), c(n, k))) {
      refuse("x" = "Got a {nrow(position)} x {ncol(position)} matrix for {n} \\
                    respondent{?s} and {k} item{?s}.")
    }
  } else if (length(position) != k) {
    refuse("x" = "Got {length(position)} position{?s} for {k} item{?s}.")
  }
  # Compared as doubles, not coerced: as.integer() on a whole number past 2^31 returns NA
  # with a base coercion warning, which would ride out alongside the typed error.
  present <- position[!is.na(position)]
  if (length(present) == 0L) {
    refuse("x" = "No position is recorded for any item.",
           "i" = "An order recording nothing is {.code order = \"lost\"}, which \\
                  withdraws the indices that read the sequence rather than scoring a \\
                  sequence nobody saw.")
  }
  if (!is_finite_whole(present) || any(present < 1)) {
    refuse("x" = "Positions must be whole numbers of at least 1.")
  }
  len <- max(k, max(present))
  if (!is.null(declared_length)) {
    if (!is_finite_whole(declared_length) || length(declared_length) != 1L) {
      refuse("x" = "The declared {.field length} must be one whole number, the length \\
                    of the sequence the items were administered in.")
    }
    if (declared_length < len) {
      refuse("x" = "The declared {.field length} {declared_length} is below the {len} \\
                    slot{?s} this order already needs.")
    }
    len <- declared_length
  }
  # Every position is at most `len`, so one bound on `len` bounds them all. Without it a
  # position past the integer range is a whole number the checks above pass and the
  # coercion below turns into NA -- with a bare base warning rather than a typed error,
  # which is exactly what reading the positions as doubles was meant to avoid.
  # `largest` is a local because cli reads a `{}` expression opening with a dot as a style.
  largest <- .Machine$integer.max
  if (len > largest) {
    refuse("x" = "A position of {len} is past the largest whole number cier can index a \\
                  sequence with ({largest}).",
           "i" = "A column of identifiers or timestamps read as an order is the usual \\
                  cause -- {.arg {arg}} takes each item's POSITION, counting from 1.")
  }
  dup <- utils::head(order_duplicates(position, n, len), 5L)
  if (length(dup) > 0L) {
    refuse("x" = if (is.matrix(position)) {
      "{cli::qty(dup)}Respondent{?s} {.val {dup}} record{?s/} one position for two items."
    } else {
      "{cli::qty(dup)}Position{?s} {.val {dup}} {?is/are} recorded for two items."
    })
  }
  # Names are dropped rather than carried: they identify the columns, which the responses
  # already do, and a named identity vector would not compare equal to one. A declared length
  # goes the same way -- it has been read into `$length` by now, and leaving it on the
  # positions would put one fact in two places for the fingerprint to disagree about.
  position <- unname(position)
  attr(position, "admin_length") <- NULL
  storage.mode(position) <- "integer"
  list(position = position, length = as.integer(len),
       coverage = order_coverage(position, n))
}

# An order recording one position twice: the offending rows of a mask, or the offending
# positions of a shared order. Counted with tabulate() over a (row, slot) linear index
# rather than row by row, and chunked on the same budget as the scatter below, so the peak
# is bounded by the chunk rather than by n.
order_duplicates <- function(position, n, len, cell_budget = cier_row_chunk_cells()) {
  if (!is.matrix(position)) {
    present <- position[!is.na(position)]
    return(unique(present[duplicated(present)]))
  }
  bad <- integer(0L)
  for (rng in lazr_row_chunks(n, len, cell_budget)) {
    rows <- seq.int(rng[[1L]], rng[[2L]])
    block <- position[rows, , drop = FALSE]
    hit <- which(!is.na(block))
    if (length(hit) == 0L) {
      next
    }
    m <- length(rows)
    counts <- tabulate(((hit - 1L) %% m) + 1L + (block[hit] - 1L) * m, nbins = m * len)
    dim(counts) <- c(m, len)
    bad <- c(bad, rows[rowSums(counts > 1L) > 0L])
  }
  bad
}

# ---- generated orders --------------------------------------------------------

# A list spec: an order you recorded, with a sequence length you can declare, or a rule to
# build one from. Taken as a list rather than through a constructor, so the whole vocabulary
# -- including a mistyped `rule` or `per`, which is the one thing a constructor's match.arg()
# would have bought -- is checked in one place and with typed errors.
order_from_spec <- function(spec, items, responses, call) {
  if (length(spec) > 0L) {
    check_unique_names(names(spec), "order", call = call)
  }
  reject_unknown_keys(names(spec), c("position", "length", "rule", "per", "blocks",
                                     "seed"),
                      "order", "order setting", call = call)
  if (is.null(spec$position) == is.null(spec$rule)) {
    cier_abort(
      "cier_error_input",
      c("{.arg order} must carry exactly one of {.field position} and {.field rule}.",
        "i" = "{.field position} is an order you recorded; {.field rule} builds one."),
      data = list(arg = "order"), call = call
    )
  }
  if (!is.null(spec$position)) {
    # `length` is the spelling this form has of its own, and an `admin_length` attribute the
    # spelling every other form has -- so positions carrying one keep it here rather than
    # falling back to inference because they arrived inside a list.
    declared <- spec$length %||% order_declared_length(spec$position)
    return(order_recorded(order_validate(spec$position, responses, declared, call = call)))
  }
  order_from_rule(spec, items, nrow(responses), ncol(responses), call)
}

# Build an order from a rule. "columns" is the identity and draws nothing, so it is the
# `fixed` state said in so many words; "blocked" and "rotate" are the deterministic layouts
# at the two ends of the interleaving figure; "permute" is the random one, and `per` decides
# whether the sample shares one draw or every respondent gets their own.
order_from_rule <- function(spec, items, n, k, call) {
  rule <- check_choice(spec$rule, "order$rule", cier_order_rules(), call)
  per <- check_choice(spec$per %||% "sample", "order$per", c("sample", "respondent"),
                      call)
  # A deterministic rule builds ONE layout, so it cannot honour a per-respondent request.
  # Accepting it silently is the expensive mistake: the caller believes each respondent saw
  # their own sequence and every arm of a layout factor is then the same layout.
  if (identical(per, "respondent") && !identical(rule, "permute")) {
    cier_abort(
      "cier_error_input",
      c("{.arg order}'s {.field rule} {.val {rule}} lays out one sequence for the whole \\
         sample, so it cannot be drawn per respondent.",
        "i" = "{.code rule = \"permute\"} is the rule that draws, and the one \\
               {.field per} decides for."),
      data = list(arg = "order", observed = rule), call = call
    )
  }
  if (!is.null(spec$seed)) {
    check_int(spec$seed, "order$seed", call = call)
  }
  if (identical(rule, "columns")) {
    return(new_cier_order("fixed", length = k))
  }
  blocks <- order_blocks(spec$blocks, items, k, rule, call)
  position <- with_local_seed(order_seed(spec$seed), function() {
    if (identical(rule, "blocked")) {
      order_blocked(blocks, k)
    } else if (identical(rule, "rotate")) {
      order_rotate(blocks, k)
    } else if (identical(per, "respondent")) {
      matrix(vapply(seq_len(n), function(i) order_permute(blocks, k), integer(k)),
             nrow = n, ncol = k, byrow = TRUE)
    } else {
      order_permute(blocks, k)
    }
  })
  new_cier_order("recorded", position = position, length = k,
                 coverage = order_coverage(position, n), provenance = "declared")
}

# The grouping items are kept together in and permuted inside. Block-wise randomisation
# (`blocks = items$scale`) and page-wise randomisation (`blocks = rep(1:12, each = 5)`) are
# the same argument, which is why there is no `page` setting here -- `items_per_page` is a
# timing construct and stays one.
#
# The item scales stand in only for the two rules that lay a grouping OUT. An unstated
# grouping under "permute" is one block and a free permutation: defaulting it to the scales
# there would silently randomise within scales, which is a blocked design and the opposite
# end of the interleaving figure from the one the caller asked for.
order_blocks <- function(blocks, items, k, rule, call) {
  if (is.null(blocks) && !identical(rule, "permute") && is.data.frame(items)) {
    blocks <- items[["scale"]]
  }
  if (is.null(blocks)) {
    if (!identical(rule, "permute")) {
      cier_abort(
        "cier_error_input",
        c("{.arg order}'s {.field rule} {.val {rule}} needs a grouping to lay out.",
          "i" = "Give {.field blocks} -- one label per item -- or an {.arg items} \\
                 frame carrying {.field scale}."),
        data = list(arg = "order", observed = rule), call = call
      )
    }
    return(rep(1L, k))
  }
  if (length(blocks) != k) {
    cier_abort(
      "cier_error_input",
      c("{.arg order}'s {.field blocks} must carry one label per item.",
        "x" = "Got {length(blocks)} label{?s} for {k} item{?s}."),
      data = list(arg = "order", observed = length(blocks), expected = k), call = call
    )
  }
  match(blocks, unique(blocks))
}

# Every block one contiguous stretch of the sequence, blocks and items in their declared
# order: the layout that presents each scale as a single run, which is interleaving 0 at
# every (K, J).
order_blocked <- function(blocks, k) {
  position <- integer(k)
  position[order(blocks, seq_len(k))] <- seq_len(k)
  position
}

# A fixed rotation through the blocks, item by item: no two adjacent slots share a block
# while every block still has an item left, which is the layout that interleaves most. A
# block longer than the rest necessarily runs on alone at the end.
order_rotate <- function(blocks, k) {
  within <- integer(k)
  for (b in unique(blocks)) {
    within[blocks == b] <- seq_len(sum(blocks == b))
  }
  position <- integer(k)
  position[order(within, blocks)] <- seq_len(k)
  position
}

# One permutation: blocks keep their declared order, items permute inside them.
order_permute <- function(blocks, k) {
  position <- integer(k)
  slot <- 0L
  for (b in unique(blocks)) {
    idx <- which(blocks == b)
    position[idx] <- slot + sample.int(length(idx))
    slot <- slot + length(idx)
  }
  position
}

# The order draw's own substream, so it is independent of every other seeded draw in the
# package and of how many of them ran. A NULL seed passes through and draws from the ambient
# stream, exactly as every other seeded call in cier does.
order_seed <- function(seed) {
  if (is.null(seed)) NULL else derive_stream_seed(seed, "presentation_order")
}

# ---- the presented matrix ----------------------------------------------------

# The responses in the order they were shown: an n x L matrix carrying NA in any slot no
# scored column claims. DERIVED, never stored -- keeping it would retain a second full-size
# matrix and break the fingerprint's premise that everything derived is a pure function of
# `$raw`, `items` and `$order`.
#
# The abort on "lost" is the point of the accessor. A consumer reading the order state
# through `if (is.null(position))` cannot tell "lost" from "fixed", so the discriminator
# sits in the value they actually take rather than only in a label. A fixed identity order
# returns `$raw` itself, so a caller who declares no order pays nothing at all.
order_presented <- function(x, order, call = rlang::caller_env()) {
  if (identical(order$mode, "lost")) {
    cier_abort(
      c("cier_error_order_lost", "cier_error_input"),
      c("There is no administration order to score: presentation was randomised and \\
         never recorded.",
        "i" = "The indices that read the response sequence abstain here. Nothing \\
               recovers the order afterwards -- it is a property of how the survey was \\
               run, not of the export."),
      data = list(arg = "order", observed = "lost"), call = call
    )
  }
  if (is.null(order$position)) {
    return(x)
  }
  order_scatter(x, order$position, order$length, rownames(x))
}

# Scatter a per-item value into the slot its item occupied. The engine behind both the
# presented matrix and the layout figure, written as ONE LINEAR-INDEX assignment per row
# chunk: a two-column cbind() index would need the inverse order materialised and cannot be
# used for assignment at all once any slot is NA, which is fatal the first time an unclaimed
# slot falls inside a write. Chunked over rows exactly as kernel_lazr bounds its transition
# tabulate, so the transient is bounded by the chunk rather than by n.
#
# A slot no scored column claims stays NA, which BREAKS a run rather than bridging it: an
# answer nobody exported cannot be asserted to have continued one, so the index under-flags
# and never over-flags. That is not a knob and must not become one -- no published definition
# covers a run across an unobserved slot, so any setting would be package convention and only
# the under-flagging one is defensible.
order_scatter <- function(values, position, len, row_names = NULL,
                          cell_budget = cier_row_chunk_cells()) {
  n <- if (is.matrix(values)) {
    nrow(values)
  } else if (is.matrix(position)) {
    nrow(position)
  } else {
    1L
  }
  k <- if (is.matrix(position)) ncol(position) else length(position)
  out <- matrix(values[NA_integer_], n, len, dimnames = list(row_names, NULL))
  for (rng in lazr_row_chunks(n, len + 2L * k, cell_budget)) {
    rows <- seq.int(rng[[1L]], rng[[2L]])
    m <- length(rows)
    slots <- order_block(position, rows, m, k)
    hit <- which(!is.na(slots))
    if (length(hit) == 0L) {
      next
    }
    block <- matrix(values[NA_integer_], m, len)
    block[((hit - 1L) %% m) + 1L + (slots[hit] - 1L) * m] <-
      order_block(values, rows, m, k)[hit]
    out[rows, ] <- block
  }
  out
}

# Rows `rows` of a per-item value as an m x k block: a matrix is subset, a length-k vector is
# recycled down the block's rows. The two shapes are one order in two spellings and both
# route through the same scatter -- a shared order may be a DECLARED compaction and is never
# recognised from its content. Noticing that every row of a supplied mask agrees and falling
# through to `raw[, perm]` would close any unclaimed slot, so changing ONE unrelated
# respondent's order would move everybody else's longest string with their own data and their
# own order unchanged.
order_block <- function(x, rows, m, k) {
  if (is.matrix(x)) x[rows, , drop = FALSE] else matrix(x, m, k, byrow = TRUE)
}

# ---- the layout the order implies --------------------------------------------

# The realised layout as two statistics rather than as a label, because a label inverts the
# recommendation: a fixed rotation interleaves MORE than randomisation does, so any ordered
# category name ranks the two the wrong way round.
#
# Both ABSTAIN rather than fall back. On "lost" the column order is the one order known to be
# wrong -- an instrument storing its columns in scale blocks but randomising across all of
# them reports a wide per-scale spread for a design whose real spread is 1 -- so there is no
# reading to give. Under partial coverage they part company: interleaving is taken on the
# covered sub-block, over the respondents recording all of it, and reported with both counts
# beside it, while E[e_s] is withheld because its denominator is outside that block (header).
order_layout <- function(order, scales, k, n) {
  out <- list(interleaving = NA_real_, scales = NA_integer_, e_share = numeric(0L),
              onset = NA_character_, reason = NA_character_, rows = NA_integer_,
              e_share_reason = NA_character_, randomised = NA_real_, maximum = NA_real_,
              blocks = NA_integer_)
  if (identical(order$mode, "lost")) {
    out$reason <- order_lost_reason()
    return(out)
  }
  if (is.null(scales)) {
    out$reason <- "item metadata declares no usable `scale` column"
    return(out)
  }
  position <- order$position %||% seq_len(k)
  len <- order$length
  covered <- order_covered_columns(position)
  # A respondent missing a position the rest of the sample records is scored on a SHORTER
  # sequence than they are, so their run count and their per-scale means are a different
  # statistic under the same name. The column-level gap leaves everyone one consistent
  # shorter unit; the row-level one drops that respondent, exactly as it withdraws the
  # sequence indices for them. Read off the coverage the object already counted rather than
  # counted again: `by_row` IS this tally, and re-deriving it costs a second n x k pass.
  used <- if (is.null(order$coverage)) {
    seq_len(n)
  } else {
    which(order$coverage$by_row == order$coverage$columns)
  }
  labels <- integer(k)
  for (i in seq_along(scales)) {
    labels[scales[[i]]] <- i
  }
  cols <- which(covered)
  out$scales <- length(unique(labels[cols]))
  out$rows <- length(used)
  if (length(used) == 0L) {
    out$reason <- "no respondent records a position for every item that has one"
    return(out)
  }
  share <- order_e_share(position, scales, cols, used, k)
  out$e_share <- share$value
  out$e_share_reason <- share$reason
  out$onset <- share$onset
  if (out$scales < 2L) {
    # A plain string joined with paste(), not a `\` continuation: only a cli FORMAT string
    # folds one, and every reason here is rendered as a value.
    out$reason <- paste("one item scale, so neither a run structure nor a per-scale",
                        "spread has a reference")
    return(out)
  }
  if (length(cols) == out$scales) {
    out$reason <- "one item per scale, so every presented sequence has the same runs"
    return(out)
  }
  out$interleaving <- order_interleaving(position, labels, used, len, out$scales,
                                         length(cols))
  references <- order_reference_points(position, labels, used, cols,
                                       identical(order$mode, "recorded"))
  out$randomised <- references$randomised
  out$maximum <- references$maximum
  out$blocks <- references$blocks
  out
}

# The rows both layout statistics are taken over, as a matrix. A shared order collapses to
# ONE row rather than being recycled down `used`: it is one order everybody saw, so it
# contributes one value to a mean over respondents and n copies of it would only cost the
# memory.
order_used_rows <- function(position, used) {
  if (is.matrix(position)) position[used, , drop = FALSE] else matrix(position, nrow = 1L)
}

# E[e_s]: the share of scale s a careless span is expected to corrupt. Closed form -- a cell
# is corrupted whenever its position is at or past the onset, and the onset is uniform on
# 1..t_max, so the cell is corrupted with probability position / t_max and the expected share
# is mean(position of s's items) / t_max exactly.
#
# The header says why the denominator is t_max rather than L. What that costs here is that
# the ratio must be taken PER RESPONDENT and then averaged: t_max varies by respondent
# wherever the mask does, and mean(position) / mean(t_max) is a different number.
#
# Withheld where whole columns record no position (header): t_max is then the largest
# position among the columns that DO record one, which is a lower bound rather than the
# number, since an unrecorded column may have been administered anywhere after it.
order_e_share <- function(position, scales, cols, used, k) {
  if (length(cols) < k) {
    return(list(value = numeric(0L), onset = NA_character_,
                reason = paste("E[e_s] is bounded rather than identified where whole",
                               "columns record no position, since its denominator is the",
                               "last scored position")))
  }
  rows <- order_used_rows(position, used)
  t_max <- matrixStats::rowMaxs(rows, na.rm = TRUE)
  value <- vapply(scales, function(js) {
    js <- intersect(js, cols)
    if (length(js) == 0L) {
      NA_real_
    } else {
      mean(rowMeans(rows[, js, drop = FALSE]) / t_max)
    }
  }, numeric(1L))
  onset <- if (length(unique(t_max)) == 1L) {
    sprintf("uniform over positions 1..%d, up to the last scored item", t_max[[1L]])
  } else {
    "uniform over each respondent's positions up to their own last scored item"
  }
  list(value = value, onset = onset, reason = NA_character_)
}

# The two reference points the interleaving figure is read against. Both are EXACT for any
# J, K and set of scale lengths -- neither is an approximation and neither is asymptotic --
# and neither is the constant it is usually quoted as.
#
#   randomisation       1 - (S/J - 1)/(J - K), with S = sum of n_s^2. A random adjacent pair
#                       shares a scale with probability (S - J)/(J(J - 1)), so the expected
#                       run count is J + 1 - S/J. This reduces to 1 - 1/K ONLY for
#                       equal-length scales, and on an unequal instrument the literal errs in
#                       the direction that misreads a good design: a data set sitting exactly
#                       on its own expectation reads as retaining residual blocking.
#   attainable maximum  1 where the longest scale fits in half the sequence, and
#                       (2(J - max n_s) + 1 - K)/(J - K) otherwise, since a scale holding
#                       more than half the items must run on alone. A fixed rotation does
#                       NOT score 1 everywhere, so the printed ceiling is unreachable where
#                       one scale is that long.
#
# THE RANDOMISATION FORM IS THE UNCONSTRAINED REFERENCE and assumes the presented order is a
# uniformly random permutation of all J items. Where randomisation ran WITHIN BLOCKS, scales
# in different blocks cannot be adjacent at all, so the expectation is taken within the
# blocks the recorded positions show and the run counts add over them. Quoting the
# unconstrained value against a design whose scales occupy disjoint spans reports the only
# value that design could produce as a failure to randomise. There are no blocks to recover
# from a fixed order -- it records no randomisation to have been constrained -- so there the
# unconstrained value is the design counterfactual rather than a null the data failed.
order_reference_points <- function(position, labels, used, cols, recorded) {
  ids <- sort(unique(labels[cols]))
  sizes <- vapply(ids, function(id) sum(labels[cols] == id), integer(1L))
  n_items <- length(cols)
  n_scales <- length(ids)
  blocks <- if (recorded) {
    order_position_blocks(position, labels, used, cols, ids)
  } else {
    rep(1L, n_scales)
  }
  runs <- sum(vapply(split(sizes, blocks), function(sz) {
    sum(sz) + 1 - sum(sz^2) / sum(sz)
  }, numeric(1L)))
  maximum <- if (max(sizes) <= ceiling(n_items / 2)) {
    1
  } else {
    (2 * (n_items - max(sizes)) + 1 - n_scales) / (n_items - n_scales)
  }
  list(randomised = (runs - n_scales) / (n_items - n_scales), maximum = maximum,
       blocks = length(unique(blocks)))
}

# Which scales could ever have been adjacent: two share a block when the position spans
# their items occupy overlap. Found by sweeping the spans in start order, so scales chained
# through a third land in one block rather than in two overlapping pairs.
order_position_blocks <- function(position, labels, used, cols, ids) {
  rows <- order_used_rows(position, used)
  spans <- vapply(ids, function(id) {
    p <- rows[, cols[labels[cols] == id], drop = FALSE]
    c(min(p, na.rm = TRUE), max(p, na.rm = TRUE))
  }, numeric(2L))
  blocks <- integer(length(ids))
  block <- 0L
  reach <- -Inf
  for (i in order(spans[1L, ])) {
    if (spans[1L, i] > reach) {
      block <- block + 1L
      reach <- spans[2L, i]
    } else {
      reach <- max(reach, spans[2L, i])
    }
    blocks[[i]] <- block
  }
  blocks
}

# Interleaving: the mean over respondents of (runs - K) / (J - K), runs being the contiguous
# scale runs in that respondent's presented order. Exactly 0 where the K scales were
# presented as K contiguous blocks and exactly 1 where no two adjacent presented items shared
# a scale, at every (K, J).
#
# Counted by walking the slots and comparing each item's scale with the last one SEEN, so a
# slot no scored column claims is skipped rather than counted as a change: it is not a place
# any respondent saw a scale change. One shared order gives every respondent the same runs,
# so it is walked once.
order_interleaving <- function(position, labels, used, len, n_scales, n_items) {
  rows <- if (is.matrix(position)) position[used, , drop = FALSE] else position
  slots <- order_scatter(labels, rows, len)
  previous <- rep(NA_integer_, nrow(slots))
  changes <- integer(nrow(slots))
  for (p in seq_len(len)) {
    current <- slots[, p]
    seen <- !is.na(current)
    changes <- changes + (seen & !is.na(previous) & current != previous)
    previous[seen] <- current[seen]
  }
  mean((changes + 1L - n_scales) / (n_items - n_scales))
}
